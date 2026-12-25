"""Regression tests for the Voigt instrument correction and the fit metadata.

- η reported by the fits must be the TCH pseudo-Voigt η, which the Scherrer
  correction inverts; passing r = f_L / FWHM instead made 150 nm come out ~10 % small.
- A fitted Gaussian part narrower than the instrument's must not leave the
  instrument width in the sample width.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from xrd_analysis.analysis.peak_finder import PeakData
from xrd_analysis.analysis.pipeline import AnalysisConfig, XRDAnalysisPipeline
from xrd_analysis.fitting.ka_doublet import Ka2Stripper, calculate_ka2_position
from xrd_analysis.fitting.pseudo_voigt import (
    TrueVoigt,
    tch_components_from_eta,
    tch_eta_from_components,
    tch_fwhm_eta_from_voigt,
    tch_fwhm_eta_uncertainty,
)
from xrd_analysis.methods.scherrer import ScherrerCalculator, ValidityFlag

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import make_example_data as truth  # noqa: E402

FWHM_G_PER_SIGMA = 2.0 * np.sqrt(2.0 * np.log(2.0))


@pytest.mark.parametrize("sigma, gamma", [(0.02, 0.001), (0.03, 0.03), (0.01, 0.08)])
def test_fit_eta_is_inverted_by_the_correction(sigma, gamma):
    """tch_components_from_eta(tch_fwhm_eta_from_voigt(σ, γ)) gives back f_G and f_L."""
    fwhm, eta = tch_fwhm_eta_from_voigt(sigma, gamma)
    f_g, f_l = tch_components_from_eta(fwhm, eta)
    assert f_g == pytest.approx(FWHM_G_PER_SIGMA * sigma, rel=1e-6, abs=1e-9)
    assert f_l == pytest.approx(2.0 * gamma, rel=1e-6, abs=1e-9)
    # and it is the TCH η, not the Lorentzian fraction of the FWHM
    assert eta == pytest.approx(
        tch_eta_from_components(FWHM_G_PER_SIGMA * sigma, 2 * gamma)[1]
    )
    assert eta != pytest.approx(2.0 * gamma / fwhm, rel=1e-3)


def test_fwhm_uncertainty_uses_the_covariance():
    """Anti-correlated σ and γ give a smaller FWHM error than uncorrelated ones."""
    sigma, gamma = 0.03, 0.03
    var = np.array([1e-6, 1e-6])
    err_uncorrelated, _ = tch_fwhm_eta_uncertainty(sigma, gamma, np.diag(var))
    cov = np.array([[1e-6, -0.9e-6], [-0.9e-6, 1e-6]])
    err_anticorrelated, _ = tch_fwhm_eta_uncertainty(sigma, gamma, cov)
    assert 0 < err_anticorrelated < err_uncorrelated
    assert np.isnan(tch_fwhm_eta_uncertainty(sigma, gamma, np.full((2, 2), np.nan))[0])


def _noise_free_pattern(tmp_path: Path, size_nm: float) -> Path:
    """Cu Kα1 + Kα2 exact Voigt doublets on a flat background, without noise."""

    class NoNoise:
        def poisson(self, y):
            return np.asarray(y)

    x = np.round(np.arange(40.0, 100.0 + 0.01, 0.02), 2)
    y = truth.pattern(
        x,
        truth.CU_REFLECTIONS,
        truth.A_CU,
        size_nm,
        4000.0,
        lambda t: 0 * t + 100.0,
        NoNoise(),
    )
    path = tmp_path / f"cu_{size_nm:g}nm.txt"
    path.write_text(
        "[Data]\nAngle,PSD\n" + "\n".join(f"{a:.2f},{c}" for a, c in zip(x, y)) + "\n",
        encoding="utf-8",
    )
    return path


@pytest.mark.parametrize("size_nm, tolerance", [(40.0, 0.01), (150.0, 0.015)])
def test_pipeline_recovers_size_from_noise_free_doublets(tmp_path, size_nm, tolerance):
    """With the true instrument and no preprocessing the size comes back within ~1 %.

    Before η was the TCH η, 150 nm came out as 134.5 nm (-10 %).
    """
    config = AnalysisConfig(
        enable_smoothing=False,
        enable_background=False,
        caglioti_u=truth.U,
        caglioti_v=truth.V,
        caglioti_w=truth.W,
    )
    result = XRDAnalysisPipeline(config).analyze(
        str(_noise_free_pattern(tmp_path, size_nm))
    )
    assert len(result.scherrer_results) == 5
    assert all(p.fit_method == "doublet-true-voigt" for p in result.peaks)
    assert result.average_size_nm == pytest.approx(size_nm, rel=tolerance)


def test_doublet_fit_does_not_depend_on_the_count_level():
    """A background above 1e6 counts must not push the doublet fit out of its bounds.

    With the background line limited to ±1e6 the fit failed there, and the single-profile
    fallback gave 28 nm for the 40 nm (200) peak.
    """
    from xrd_analysis.analysis.peak_finder import find_peak_in_range

    class NoNoise:
        def poisson(self, y):
            return np.asarray(y)

    x = np.round(np.arange(40.0, 100.0 + 0.01, 0.02), 2)
    y = truth.pattern(
        x,
        truth.CU_REFLECTIONS,
        truth.A_CU,
        40.0,
        4000.0,
        lambda t: 0 * t + 100.0,
        NoNoise(),
    )
    low = find_peak_in_range(x, y.astype(float), 50.448, window=2.0)
    high = find_peak_in_range(x, y.astype(float) * 1e5, 50.448, window=2.0)
    assert low.fit_method == high.fit_method == "doublet-true-voigt"
    assert high.fwhm == pytest.approx(low.fwhm, rel=1e-6)


def test_gaussian_part_below_instrument_is_raised_to_it():
    """Fitted f_G < instrument f_G: keep the FWHM, set f_G to the instrument's, WARNING."""
    calc = ScherrerCalculator(caglioti_params=(0.0, 0.0, 0.0))
    f_inst = 0.10  # Gaussian instrument
    f_l_true = 0.20  # pure Lorentzian sample
    fwhm_obs, _ = tch_eta_from_components(f_inst, f_l_true)
    # the fit put all the width into the Lorentzian part (η = 1)
    result = calc.calculate(
        two_theta=95.14,
        fwhm_observed=fwhm_obs,
        fwhm_instrumental=f_inst,
        hkl=(2, 2, 2),
        eta_observed=1.0,
        eta_instrumental=0.0,
    )
    assert result.fwhm_sample == pytest.approx(f_l_true, rel=1e-4)
    assert result.validity_flag == ValidityFlag.WARNING
    assert "instrument" in result.warning_message


@pytest.mark.parametrize(
    ("f_g_fit", "f_g_err", "flag"),
    [
        (0.085, 0.010, ValidityFlag.VALID),  # 15 % short, but within 2σ: fit noise
        (0.085, 0.005, ValidityFlag.WARNING),  # 15 % short and beyond 2σ
        (0.095, 0.001, ValidityFlag.VALID),  # beyond 2σ, but only 5 % short
        (0.085, float("nan"), ValidityFlag.WARNING),  # no error: 10 % rule alone
    ],
)
def test_gaussian_shortfall_is_flagged_only_when_significant(f_g_fit, f_g_err, flag):
    """The Gaussian part is always raised to the instrument's; the flag needs a real shortfall."""
    calc = ScherrerCalculator(caglioti_params=(0.0, 0.0, 0.0))
    f_inst = 0.10
    fwhm_obs, eta_obs = tch_eta_from_components(f_g_fit, 0.20)
    result = calc.calculate(
        two_theta=95.14,
        fwhm_observed=fwhm_obs,
        fwhm_instrumental=f_inst,
        hkl=(2, 2, 2),
        eta_observed=eta_obs,
        eta_instrumental=0.0,
        fwhm_gaussian_error=f_g_err,
    )
    assert result.validity_flag == flag
    # same projection whatever the flag: f_G = instrument, FWHM kept (the sample is
    # then pure Lorentzian; 1e-5 covers the Olivero-Longbothum recombination)
    f_l_projected = calc._lorentzian_at_fixed_fwhm(fwhm_obs, f_inst)
    assert result.fwhm_sample == pytest.approx(f_l_projected, rel=1e-5)


def test_fallback_fits_are_flagged():
    """Single-profile widths include Kα2 (WARNING); half-maximum widths are UNRELIABLE."""
    config = AnalysisConfig(caglioti_u=0.0, caglioti_v=0.0, caglioti_w=0.003)
    pipeline = XRDAnalysisPipeline(config)
    peaks = [
        PeakData(
            hkl=(1, 1, 1),
            two_theta=43.316,
            intensity=1000,
            fwhm=0.25,
            eta=0.6,
            fit_method="doublet-true-voigt",
        ),
        PeakData(
            hkl=(2, 0, 0),
            two_theta=50.448,
            intensity=500,
            fwhm=0.27,
            eta=0.6,
            fit_method="true-voigt-enhanced",
        ),
        PeakData(
            hkl=(2, 2, 0),
            two_theta=74.124,
            intensity=300,
            fwhm=0.30,
            eta=float("nan"),
            fit_method="half_max",
        ),
    ]
    results, average = pipeline._run_scherrer_analysis(peaks)
    flags = [r.validity_flag for r in results]
    assert flags == [ValidityFlag.VALID, ValidityFlag.WARNING, ValidityFlag.UNRELIABLE]
    assert "Kα2 not separated" in results[1].warning_message
    assert "half maximum" in results[2].warning_message
    assert np.isfinite(results[2].size_nm)  # quadratic correction, but excluded:
    assert average == pytest.approx(np.mean([results[0].size_nm, results[1].size_nm]))


def test_lattice_constant_prefers_311():
    """The (311) peak, the highest-angle strong one, is used over (220)."""
    pipeline = XRDAnalysisPipeline(AnalysisConfig())
    peaks = [
        PeakData(hkl=hkl, two_theta=tt, intensity=1000, fwhm=0.2)
        for hkl, tt in (
            ((1, 1, 1), 43.316),
            ((2, 2, 0), 74.124),
            ((3, 1, 1), 89.934),
            ((2, 2, 2), 95.143),
        )
    ]
    _, lattice = pipeline._run_defect_analysis(peaks)
    assert lattice.hkl_used == (3, 1, 1)


def test_ka2_stripper_is_recursive():
    """Stripping a Kα1 + Kα2 pair leaves Kα1 without a -R² ghost at +2Δ."""
    x = np.arange(40.0, 48.0, 0.01)
    c1 = 43.316
    c2 = calculate_ka2_position(c1)
    ka1 = TrueVoigt.profile(x, c1, 1000.0, 0.04, 0.05)
    total = ka1 + 0.5 * TrueVoigt.profile(x, c2, 1000.0, 0.04, 0.05)
    _, stripped = Ka2Stripper().strip(x, total)
    assert np.max(np.abs(stripped - ka1)) < 5.0  # was 139 (non-recursive)


@pytest.mark.parametrize("step", [0.01, 0.05, 0.2])
def test_ka2_stripper_inverts_its_model_on_coarse_scans(step):
    """Stripping inverts I = I₁ + R·I₁(2θ − Δ) exactly, also for a step > Δ.

    At 43° the Kα shift is about 0.11°, so a 0.2° step puts the Kα₁ position
    between i − 1 and i itself; interpolating towards the unstripped point
    there over-subtracted.
    """
    x = np.arange(40.0, 48.0, step)
    ka1 = TrueVoigt.profile(x, 43.316, 1000.0, 0.15, 0.1) + 20.0
    shifted = np.array([calculate_ka2_position(t) for t in x])
    # Kα₁ position whose Kα₂ falls on each grid point, by bisection on the
    # monotonic Kα₁ -> Kα₂ map
    lo, hi = x - 1.0, x.copy()
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        above = np.array([calculate_ka2_position(t) for t in mid]) > x
        hi = np.where(above, mid, hi)
        lo = np.where(above, lo, mid)
    ka1_pos = 0.5 * (lo + hi)
    assert np.all(shifted > x)
    in_range = ka1_pos >= x[0]
    observed = ka1 + 0.5 * np.where(in_range, np.interp(ka1_pos, x, ka1), 0.0)

    _, stripped = Ka2Stripper(intensity_ratio=0.5).strip(x, observed)
    np.testing.assert_allclose(stripped, ka1, rtol=1e-9, atol=1e-9)


def _peaks_with_fit_methods():
    return [
        PeakData(
            hkl=(1, 1, 1),
            two_theta=43.316,
            intensity=1000,
            fwhm=0.25,
            eta=0.6,
            area=300.0,
            fit_method="doublet-true-voigt",
        ),
        PeakData(
            hkl=(2, 0, 0),
            two_theta=50.448,
            intensity=500,
            fwhm=0.27,
            eta=0.6,
            area=210.0,
            fit_method="true-voigt-enhanced",
        ),
        PeakData(
            hkl=(2, 2, 0),
            two_theta=74.124,
            intensity=300,
            fwhm=0.30,
            eta=0.6,
            area=120.0,
            fit_method="pseudo_voigt",
        ),
        PeakData(
            hkl=(3, 1, 1),
            two_theta=89.934,
            intensity=300,
            fwhm=0.35,
            eta=float("nan"),
            area=999.0,
            fit_method="half_max",
        ),
    ]


def test_texture_areas_are_kalpha1_areas():
    """Single profiles over a Kα1 + Kα2 pair are scaled to Kα1; half-maximum areas are left out."""
    pipeline = XRDAnalysisPipeline(AnalysisConfig())  # doublet fit on, Kα2 in the data
    areas = pipeline._texture_areas(_peaks_with_fit_methods())
    assert areas == pytest.approx({(1, 1, 1): 300.0, (2, 0, 0): 140.0, (2, 2, 0): 80.0})


def test_single_profile_on_stripped_data_is_not_a_fallback():
    """With doublet fitting off, Kα2 is stripped first and one profile is the right model."""
    config = AnalysisConfig(
        use_doublet_fitting=False,
        enable_kalpha_strip=True,
        caglioti_u=0.0,
        caglioti_v=0.0,
        caglioti_w=0.003,
    )
    pipeline = XRDAnalysisPipeline(config)
    assert pipeline.kalpha_strip_active
    peaks = _peaks_with_fit_methods()
    areas = pipeline._texture_areas(peaks)
    assert areas == pytest.approx(
        {(1, 1, 1): 300.0, (2, 0, 0): 210.0, (2, 2, 0): 120.0}
    )
    results, _ = pipeline._run_scherrer_analysis(peaks)
    assert [r.validity_flag for r in results] == [
        ValidityFlag.VALID,
        ValidityFlag.VALID,
        ValidityFlag.VALID,
        ValidityFlag.UNRELIABLE,
    ]


@pytest.mark.parametrize("min_r2, method", [(0.8, "pseudo_voigt"), (0.95, "half_max")])
def test_single_profile_fallback_obeys_the_r2_cutoff(min_r2, method):
    """The single-profile fallback uses the configured R² cutoff, not a fixed 0.8.

    A peak with a shoulder 0.45° away fits one profile with R² ≈ 0.88.
    """
    from xrd_analysis.analysis.peak_finder import find_peak_in_range

    x = np.arange(40.0, 47.0, 0.02)
    y = TrueVoigt.profile(x, 43.3, 1000.0, 0.05, 0.05) + TrueVoigt.profile(
        x, 43.75, 350.0, 0.05, 0.05
    )
    peak = find_peak_in_range(
        x, y, 43.316, window=1.5, use_doublet_fitting=False, min_fit_r_squared=min_r2
    )
    assert peak.fit_method == method
