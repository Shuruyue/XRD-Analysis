"""Kα Doublet Handling Module.
==========================================

Two approaches for handling Cu Kα₁/Kα₂ doublet in XRD data.

1. Ka2Stripper: Remove Kα₂ contribution from spectrum
2. DoubletFitter: Fit both Kα₁ and Kα₂ peaks simultaneously

Cu Kα wavelengths (Bearden 1967, Rev. Mod. Phys. 39, 78):
- Kα₁ = 1.540562 Å (stronger, 2x intensity)
- Kα₂ = 1.544390 Å (weaker, 1x intensity)
- Kα₂/Kα₁ intensity ratio ≈ 0.5 (Burger-Dorgelo rule)
"""

import logging
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

from xrd_analysis.core.constants import CU_KA1, CU_KA2, KA2_KA1_RATIO

from .pseudo_voigt import (
    TrueVoigt,
    tch_fwhm_eta_from_voigt,
    tch_fwhm_eta_uncertainty,
)

logger = logging.getLogger(__name__)

# Gaussian FWHM = 2·sqrt(2·ln 2)·σ
GAUSS_FWHM_PER_SIGMA = 2.0 * np.sqrt(2.0 * np.log(2.0))

# Wavelength: use CU_KA1/CU_KA2 directly


@dataclass
class DoubletFitResult:
    """Result of Kα doublet fitting."""

    center_ka1: float  # 2θ position of Kα₁
    center_ka2: float  # 2θ position of Kα₂
    amplitude_ka1: float  # Amplitude of Kα₁
    amplitude_ka2: float  # Amplitude of Kα₂
    fwhm: float  # Shared FWHM
    eta: float  # Shared mixing parameter
    r_squared: float  # Goodness of fit
    success: bool
    message: str
    fwhm_error: float = 0.0  # Standard error of FWHM
    center_error: float = 0.0  # Standard error of center
    eta_error: float = 0.0  # Standard error of eta
    # Standard error of the Gaussian FWHM 2·sqrt(2 ln 2)·σ (NaN when not available)
    fwhm_gaussian_error: float = float("nan")
    fitted_curve: np.ndarray | None = None
    opt_result: Any | None = None  # Optimization result with Jacobian

    @property
    def fwhm_ka1(self) -> float:
        """FWHM of Kα₁ peak (primary result)."""
        return self.fwhm


def theta2_from_wavelength_shift(
    theta1: float, lambda1: float, lambda2: float
) -> float:
    """Calculate 2θ shift due to wavelength difference.

    Uses Bragg's law: n·λ = 2d·sin(θ)
    For same d-spacing: sin(θ₂)/sin(θ₁) = λ₂/λ₁

    Args:
        theta1: 2θ position for wavelength λ₁ (degrees)
        lambda1: First wavelength (Å)
        lambda2: Second wavelength (Å)

    Returns:
        2θ position for wavelength λ₂ (degrees)

    """
    theta1_rad = np.radians(theta1 / 2)  # Convert to θ (half of 2θ)
    sin_theta2 = np.sin(theta1_rad) * (lambda2 / lambda1)

    # Check if sin value is valid
    if abs(sin_theta2) > 1:
        return theta1  # Return original if invalid

    theta2_rad = np.arcsin(sin_theta2)
    return np.degrees(theta2_rad) * 2  # Convert back to 2θ


def calculate_ka2_position(two_theta_ka1: float) -> float:
    """Calculate Kα₂ peak position from Kα₁ position.

    Args:
        two_theta_ka1: 2θ position of Kα₁ peak (degrees)

    Returns:
        2θ position of Kα₂ peak (degrees)

    """
    return theta2_from_wavelength_shift(two_theta_ka1, CU_KA1, CU_KA2)


class Ka2Stripper:
    """Remove Kα₂ contribution from XRD spectrum.

    The Kα₂ peak is shifted to higher angles and has ~50% intensity of Kα₁.
    This class estimates and subtracts the Kα₂ contribution.
    """

    def __init__(self, intensity_ratio: float = KA2_KA1_RATIO):
        """Initialize stripper.

        Args:
            intensity_ratio: Kα₂/Kα₁ intensity ratio (default: 0.5)

        """
        self.intensity_ratio = intensity_ratio

    def strip(
        self, two_theta: np.ndarray, intensity: np.ndarray, smooth_sigma: float = 0.0
    ) -> tuple[np.ndarray, np.ndarray]:
        """Strip Kα₂ from spectrum using the Rachinger (1948) correction.

        Algorithm (recursive, from low to high angle):
            I₁(2θ) = I(2θ) − R · I₁(2θ − Δ(2θ))
        where 2θ − Δ is the Kα₁ position whose Kα₂ falls at 2θ and R the
        Kα₂/Kα₁ ratio. The Kα₁ intensity is taken from the already stripped
        values: subtracting R · I instead (the observed intensity) would also
        remove the Kα₂ of that point and leave a −R² ghost at +2Δ.

        Args:
            two_theta: 2θ array (degrees), increasing
            intensity: Intensity array
            smooth_sigma: Gaussian smoothing sigma in points applied to the
                input before stripping (0 = no smoothing)

        Returns:
            (two_theta, stripped_intensity) tuple

        """
        base = np.asarray(intensity, dtype=float)
        if smooth_sigma > 0:
            base = gaussian_filter1d(base, smooth_sigma)
        stripped = base.copy()

        # Kα₂ lies at higher angle than its Kα₁, so the Kα₁ point needed at
        # index i is below it and already stripped when i increases
        for i in range(len(two_theta)):
            theta_ka1 = theta2_from_wavelength_shift(two_theta[i], CU_KA2, CU_KA1)
            if theta_ka1 < two_theta[0]:
                continue  # its Kα₁ lies below the measured range

            idx = int(np.searchsorted(two_theta, theta_ka1))
            if idx == 0:
                stripped[i] -= self.intensity_ratio * stripped[0]
                continue

            x1, x2 = two_theta[idx - 1], two_theta[idx]
            y1 = stripped[idx - 1]
            frac = (theta_ka1 - x1) / (x2 - x1) if x2 != x1 else 0.0
            if idx < i:
                ka1_intensity = y1 + (stripped[idx] - y1) * frac
                stripped[i] -= self.intensity_ratio * ka1_intensity
            else:
                # idx == i: the step is wider than the Kα shift, so the Kα₁
                # position lies between i − 1 and i itself. Solve
                # I₁ᵢ = Iᵢ − R·[(1 − f)·I₁,ᵢ₋₁ + f·I₁ᵢ] for I₁ᵢ rather than
                # interpolating towards Iᵢ, which still holds its own Kα₂.
                r = self.intensity_ratio
                stripped[i] = (base[i] - r * (1.0 - frac) * y1) / (1.0 + r * frac)

        # Ensure non-negative
        stripped = np.maximum(stripped, 0)

        return two_theta, stripped

    def strip_peak_region(
        self,
        two_theta: np.ndarray,
        intensity: np.ndarray,
        peak_center: float,
        window: float = 3.0,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Strip Kα₂ from a specific peak region.

        Args:
            two_theta: Full 2θ array
            intensity: Full intensity array
            peak_center: Approximate Kα₁ peak center
            window: Half-width of region to process

        Returns:
            (theta_region, stripped_region) tuple

        """
        mask = (two_theta >= peak_center - window) & (
            two_theta <= peak_center + window + 0.5
        )
        return self.strip(two_theta[mask], intensity[mask])


class DoubletFitter:
    """Fit Kα₁/Kα₂ doublet simultaneously.

    Constraints:
    - Kα₂ position calculated from Kα₁ via Bragg's law
    - Kα₂ amplitude = Kα₁ amplitude × 0.5
    - Both peaks share same FWHM and eta
    """

    def __init__(
        self,
        intensity_ratio: float = KA2_KA1_RATIO,
        max_iterations: int = 100000,  # Increased for better convergence
        tolerance: float = 1e-8,
    ):
        """Initialize fitter.

        Args:
            intensity_ratio: Fixed Kα₂/Kα₁ intensity ratio
            max_iterations: Maximum fitting iterations
            tolerance: Convergence tolerance

        """
        self.intensity_ratio = intensity_ratio
        self.max_iterations = max_iterations
        self.tolerance = tolerance

    def _doublet_profile(
        self,
        x: np.ndarray,
        center_ka1: float,
        amplitude_ka1: float,
        sigma: float,
        gamma: float,
        slope: float,
        intercept: float,
    ) -> np.ndarray:
        """Calculate Kα₁ + Kα₂ doublet profile using True Voigt.

        Args:
            x: 2θ array
            center_ka1: Kα₁ peak center
            amplitude_ka1: Kα₁ amplitude
            sigma: Gaussian width parameter
            gamma: Lorentzian width parameter
            slope, intercept: Linear background

        Returns:
            Combined intensity profile

        """
        # Calculate Kα₂ position from Kα₁
        center_ka2 = calculate_ka2_position(center_ka1)
        amplitude_ka2 = amplitude_ka1 * self.intensity_ratio

        # Sum of both peaks + background using True Voigt
        ka1 = TrueVoigt.profile(x, center_ka1, amplitude_ka1, sigma, gamma)
        ka2 = TrueVoigt.profile(x, center_ka2, amplitude_ka2, sigma, gamma)
        background = slope * x + intercept

        return ka1 + ka2 + background

    def fit(
        self,
        two_theta: np.ndarray,
        intensity: np.ndarray,
        initial_center: float | None = None,
        initial_fwhm: float = 0.3,
    ) -> DoubletFitResult:
        """Fit Kα₁/Kα₂ doublet to data using True Voigt model.

        Args:
            two_theta: 2θ array
            intensity: Intensity array
            initial_center: Initial Kα₁ center guess (auto if None)
            initial_fwhm: Initial FWHM guess

        Returns:
            DoubletFitResult with fit parameters

        """
        # Auto-detect peak center
        if initial_center is None:
            initial_center = two_theta[np.argmax(intensity)]

        peak_amp = np.max(intensity)

        # Estimate background
        n_edge = max(5, len(intensity) // 8)
        left_bg = np.mean(intensity[:n_edge])
        right_bg = np.mean(intensity[-n_edge:])
        left_x = np.mean(two_theta[:n_edge])
        right_x = np.mean(two_theta[-n_edge:])

        if right_x != left_x:
            slope_init = (right_bg - left_bg) / (right_x - left_x)
        else:
            slope_init = 0.0
        intercept_init = left_bg - slope_init * left_x

        # Improved initial FWHM estimation
        bg_level = min(left_bg, right_bg)
        half_max = (peak_amp + bg_level) / 2
        above_half = intensity > half_max
        if np.any(above_half):
            left_idx = np.argmax(above_half)
            right_idx = len(intensity) - 1 - np.argmax(above_half[::-1])
            if right_idx > left_idx:
                initial_fwhm = max(two_theta[right_idx] - two_theta[left_idx], 0.15)

        # Multi-start optimization for robustness
        best_result = None
        best_r_sq = -1

        # Define residual function ONCE outside loop
        profile_func = self._doublet_profile

        # Poisson weights: σ_i = sqrt(max(I_i, 1)), w_i = 1/σ_i
        # Weighting improves fit quality in low-count regions
        sigma_weights = np.sqrt(np.maximum(intensity, 1.0))

        def make_residual(x_data, y_data, weights):
            def residual(params):
                return (y_data - profile_func(x_data, *params)) / weights

            return residual

        residual_func = make_residual(two_theta, intensity, sigma_weights)

        # Define bounds for [center, amp, sigma, gamma, slope, intercept]
        # sigma, gamma > 0. The background line grows with the count level, and so do
        # its limits: with a fixed 1e6 the starting point of a scan with a background
        # above about 1e6 counts was out of bounds, and the fit fell back to a single
        # profile whose width includes the Kα2 splitting
        slope_max = max(1e6, 10.0 * abs(slope_init))
        intercept_max = max(1e6, 10.0 * abs(intercept_init))
        lb = np.array([two_theta.min(), 10, 1e-4, 1e-4, -slope_max, -intercept_max])
        ub = np.array(
            [two_theta.max(), peak_amp * 3, 2.0, 2.0, slope_max, intercept_max]
        )

        # Try multiple initial ratios
        for ratio in [0.3, 0.5, 0.7]:
            # Adjust init params based on ratio (ratio ~ gamma/(sigma+gamma) roughly)
            this_gamma = initial_fwhm * ratio / 2.0
            this_sigma = initial_fwhm * (1 - ratio) / 2.35482

            x0 = np.array(
                [
                    initial_center,
                    peak_amp * 0.8,
                    this_sigma,
                    this_gamma,
                    slope_init,
                    intercept_init,
                ]
            )

            try:
                # Use least_squares with strict iteration limit
                result = least_squares(
                    residual_func,
                    x0,
                    bounds=(lb, ub),
                    method="trf",
                    ftol=self.tolerance,  # Inherited from class init
                    xtol=1e-12,  # High precision
                    gtol=1e-12,
                    max_nfev=self.max_iterations,
                    verbose=0,
                )

                if result.success or result.status >= 1:
                    popt = result.x
                    fitted = self._doublet_profile(two_theta, *popt)
                    residuals = intensity - fitted
                    chi_sq = np.sum(residuals**2)
                    ss_tot = np.sum((intensity - np.mean(intensity)) ** 2)
                    r_sq = 1 - (chi_sq / ss_tot) if ss_tot > 0 else 0

                    if r_sq > best_r_sq:
                        best_r_sq = r_sq

                        # Extract params
                        center_val = popt[0]
                        amp_val = popt[1]
                        sigma_val = popt[2]
                        gamma_val = popt[3]

                        center_ka2 = calculate_ka2_position(center_val)

                        # Total FWHM and the TCH pseudo-Voigt η of the fitted Voigt.
                        # η must be the TCH mixing parameter (not f_L / FWHM): the
                        # Scherrer instrument correction inverts it with
                        # tch_components_from_eta() to split the peak into its
                        # Gaussian and Lorentzian parts again.
                        fwhm_total, eta_eff = tch_fwhm_eta_from_voigt(
                            sigma_val, gamma_val
                        )

                        # Standard errors from the Jacobian; NaN when not available
                        # (never a made-up placeholder)
                        fwhm_err = float("nan")
                        center_err = float("nan")
                        eta_err = float("nan")
                        fwhm_g_err = float("nan")

                        try:
                            jac = result.jac
                            s_sq = 2 * result.cost / max(len(intensity) - len(popt), 1)
                            pcov = s_sq * np.linalg.inv(jac.T @ jac)
                            perr = np.sqrt(np.diag(pcov))

                            center_err = float(perr[0])
                            # FWHM and η depend on σ and γ, which are strongly
                            # anti-correlated in a Voigt fit: propagate with the
                            # full covariance of (σ, γ)
                            fwhm_err, eta_err = tch_fwhm_eta_uncertainty(
                                sigma_val, gamma_val, pcov[2:4, 2:4]
                            )
                            fwhm_g_err = float(GAUSS_FWHM_PER_SIGMA * perr[2])

                        except (np.linalg.LinAlgError, ValueError):
                            pass

                        best_result = DoubletFitResult(
                            center_ka1=center_val,
                            center_ka2=center_ka2,
                            amplitude_ka1=amp_val,
                            amplitude_ka2=amp_val * self.intensity_ratio,
                            fwhm=fwhm_total,
                            eta=eta_eff,
                            r_squared=r_sq,
                            success=True,
                            message=f"True Voigt fit converged (R²={r_sq:.4f})",
                            fitted_curve=fitted,
                            fwhm_error=fwhm_err,
                            center_error=center_err,
                            eta_error=eta_err,
                            fwhm_gaussian_error=fwhm_g_err,
                            opt_result=result,
                        )
            except (ValueError, RuntimeError, np.linalg.LinAlgError):
                continue

        if best_result is not None:
            return best_result

        # Fallback
        return DoubletFitResult(
            center_ka1=initial_center,
            center_ka2=calculate_ka2_position(initial_center),
            amplitude_ka1=peak_amp,
            amplitude_ka2=peak_amp * self.intensity_ratio,
            fwhm=initial_fwhm,
            eta=0.5,
            r_squared=0,
            success=False,
            message="Multi-start True Voigt failed",
        )


def compare_fitting_methods(
    two_theta: np.ndarray,
    intensity: np.ndarray,
    peak_center: float,
    window: float = 2.5,
) -> dict:
    """Compare single peak, Ka2-stripped, and doublet fitting methods.

    Args:
        two_theta: Full 2θ array
        intensity: Full intensity array
        peak_center: Expected peak center
        window: Half-width of fitting region

    Returns:
        Dict with results from all three methods

    """
    from .lm_optimizer import LMOptimizer

    # Select region
    mask = (two_theta >= peak_center - window) & (two_theta <= peak_center + window)
    theta_region = two_theta[mask]
    int_region = intensity[mask]

    results = {}

    # Method 1: Simple Pseudo-Voigt fit
    optimizer = LMOptimizer()
    pv_result = optimizer.fit_single_peak(theta_region, int_region)
    results["pseudo_voigt"] = {
        "fwhm": pv_result.params.fwhm,
        "eta": pv_result.params.eta,
        "r_squared": pv_result.r_squared,
        "center": pv_result.params.center,
    }

    # Method 2: Strip Kα₂ then fit
    stripper = Ka2Stripper()
    _, stripped = stripper.strip_peak_region(two_theta, intensity, peak_center, window)
    stripped_result = optimizer.fit_single_peak(theta_region, stripped)
    results["ka2_stripped"] = {
        "fwhm": stripped_result.params.fwhm,
        "eta": stripped_result.params.eta,
        "r_squared": stripped_result.r_squared,
        "center": stripped_result.params.center,
    }

    # Method 3: Fit doublet directly
    doublet_fitter = DoubletFitter()
    doublet_result = doublet_fitter.fit(theta_region, int_region, peak_center)
    results["doublet"] = {
        "fwhm": doublet_result.fwhm,
        "eta": doublet_result.eta,
        "r_squared": doublet_result.r_squared,
        "center_ka1": doublet_result.center_ka1,
        "center_ka2": doublet_result.center_ka2,
    }

    return results
