"""xrd_analysis Complete Analysis Pipeline
==========================================

Unified pipeline integrating all analysis phases.

- Phase 02: Preprocessing
- Phase 03: Peak Fitting
- Phase 04: Scherrer Size Calculation
- Phase 05: Texture Analysis
- Phase 06: Defect Diagnosis
"""

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from xrd_analysis.core.constants import CU_KA1, KA2_KA1_RATIO
from xrd_analysis.core.copper_crystal import CU_JCPDS_EXTENDED
from xrd_analysis.methods.defect_analysis import (
    AnnealingState,
    LatticeConstantResult,
    LatticeMonitor,
    StackingFaultAnalyzer,
    StackingFaultResult,
    determine_annealing_state,
)
from xrd_analysis.methods.scherrer import (
    ScherrerCalculator,
    ScherrerResult,
    ValidityFlag,
)
from xrd_analysis.methods.texture import (
    TextureAnalysisResult,
    TextureAnalyzer,
)
from xrd_analysis.preprocessing.pipeline import PreprocessingPipeline

# Fits of one profile per reflection (fallbacks of the Kα doublet fit, or the only
# fit when doublet fitting is off): on data that still contain Kα2 they span the
# Kα1 + Kα2 pair
SINGLE_PROFILE_FITS = ("true-voigt-enhanced", "pseudo_voigt")

logger = logging.getLogger(__name__)

# =============================================================================
# Configuration
# =============================================================================


@dataclass
class AnalysisConfig:
    """Configuration for xrd_analysis analysis pipeline."""

    # X-ray parameters
    # Default: Cu Kα1 from constants (Bearden 1967)
    wavelength: float = CU_KA1

    # Scherrer parameters
    use_cubic_habit: bool = True

    # Peak detection
    peak_window: float = 2.0  # degrees around expected position
    min_intensity: float = 100  # minimum counts
    use_doublet_fitting: bool = True
    doublet_max_iterations: int = 20000
    min_fit_r_squared: float = 0.80

    # Preprocessing
    enable_smoothing: bool = False  # widens peaks; see SavitzkyGolayFilter
    smoothing_window: int = 11
    smoothing_poly_order: int = 3
    enable_background: bool = True
    background_method: str = "chebyshev"
    background_degree: int = 5
    enable_kalpha_strip: bool = True

    # Instrumental broadening (Caglioti U, V, W)
    # FWHM_inst² = U·tan²θ + V·tanθ + W
    #
    # Default values (Empirical ranges for typical lab diffractometers):
    #   High-end lab:     W ≈ 0.001-0.002  (FWHM ≈ 0.032-0.045°)
    #   Standard lab:     W ≈ 0.002-0.005  (FWHM ≈ 0.045-0.071°)  ← Default
    #   Aging equipment:  W ≈ 0.008-0.015  (FWHM ≈ 0.089-0.122°)
    #
    # These are placeholder values. Calibrate on a standard such as LaB6 (NIST SRM 660c)
    # and pass the result with --calibration:
    #   >>> xrd-analysis calibrate lab6_scan.txt -o outputs/calibration.yaml
    #
    # Reference: Caglioti et al. (1958). Nucl. Instrum. 3, 223-228.
    caglioti_u: float = 0.0  # Default: 0 (typically -0.005 to +0.005)
    caglioti_v: float = 0.0  # Default: 0 (typically -0.002 to +0.002)
    caglioti_w: float = 0.003  # Default: standard lab (FWHM_inst ≈ 0.055°)

    # Cu peak positions from JCPDS 04-0836
    # Dynamically generated from CU_JCPDS constants
    EXPECTED_PEAKS: Dict[Tuple[int, int, int], float] = field(
        default_factory=lambda: {
            hkl: data["two_theta"] for hkl, data in CU_JCPDS_EXTENDED.items()
        }
    )


# =============================================================================
# Data Loader (delegated to data_loader module)
# =============================================================================
# Backward-compatible re-exports
from xrd_analysis.analysis.data_loader import (  # noqa: E402,F401
    load_bruker_txt,
    load_pattern,
    parse_filename,
)

# =============================================================================
# Peak Finding (delegated to peak_finder module)
# =============================================================================
# Backward-compatible re-exports
from xrd_analysis.analysis.peak_finder import (  # noqa: E402,F401
    PeakData,
    find_peak_in_range,
)


# =============================================================================
# Result Container
# =============================================================================


@dataclass
class PipelineResult:
    """Complete pipeline analysis result."""

    # Input
    filepath: str
    sample_name: str

    # Sample metadata
    leveler_concentration: float | None = None
    plating_time_hours: float | None = None
    sample_age_hours: float | None = None

    # Peak data
    peaks: List[PeakData] = field(default_factory=list)

    # Preprocessing and angle-quality diagnostics
    preprocessing_notes: List[str] = field(default_factory=list)
    background_applied: bool = False
    background_method: str = ""
    background_fraction_mean: float | None = None
    angle_offset_mean_deg: float | None = None
    angle_offset_rmse_deg: float | None = None
    angle_offset_max_abs_deg: float | None = None
    angle_validation_peaks: int = 0

    # Phase 04: Scherrer
    scherrer_results: List[ScherrerResult] = field(default_factory=list)
    average_size_nm: float | None = None

    # Phase 05: Texture
    texture_result: TextureAnalysisResult | None = None

    # Phase 06: Defects
    stacking_fault: StackingFaultResult | None = None
    lattice_result: LatticeConstantResult | None = None
    annealing_state: AnnealingState = AnnealingState.UNKNOWN


# =============================================================================
# Main Pipeline
# =============================================================================


class XRDAnalysisPipeline:
    """Complete xrd_analysis analysis pipeline.

    Integrates all Phase 04-06 analysis modules into a unified workflow.
    """

    def __init__(self, config: AnalysisConfig | None = None):
        """Initialize pipeline with configuration."""
        self.config = config or AnalysisConfig()

        # Double-correction guard: the doublet fit models Kα2 explicitly, so Kα2 must not
        # also be stripped beforehand (that would remove it twice). The caller's config is
        # left unchanged; the effective setting is kept on the pipeline.
        self.kalpha_strip_active = (
            self.config.enable_kalpha_strip and not self.config.use_doublet_fitting
        )
        if self.config.enable_kalpha_strip and self.config.use_doublet_fitting:
            logger.info(
                "Kα2 pre-stripping disabled because doublet fitting models Kα2 explicitly"
            )

        # Initialize analyzers
        self.scherrer = ScherrerCalculator(
            wavelength=self.config.wavelength,
            use_cubic_habit=self.config.use_cubic_habit,
            caglioti_params=(
                self.config.caglioti_u,
                self.config.caglioti_v,
                self.config.caglioti_w,
            ),
        )

        # Initialize Texture analyzer
        self.texture = TextureAnalyzer()
        self.sf_analyzer = StackingFaultAnalyzer()
        self.lattice = LatticeMonitor()
        self.preprocessing = PreprocessingPipeline(
            window_size=self.config.smoothing_window,
            poly_order=self.config.smoothing_poly_order,
            background_method=self.config.background_method,
            background_degree=self.config.background_degree,
            enable_smoothing=self.config.enable_smoothing,
            enable_background=self.config.enable_background,
            enable_kalpha_strip=self.kalpha_strip_active,
        )

    def _load_and_validate_data(self, filepath: str):
        """Load XRD data and validate. Returns (two_theta, intensity, error_message)."""
        try:
            two_theta, intensity = load_pattern(filepath)
        except (OSError, ValueError, UnicodeDecodeError) as e:
            return None, None, f"Error loading file: {e}"

        if len(two_theta) == 0:
            return None, None, "No data found in file"

        return two_theta, intensity, ""

    def _find_peaks_from_data(self, two_theta, intensity):
        """Find peaks in XRD data using expected peak positions."""
        peaks = []
        for hkl, expected_pos in self.config.EXPECTED_PEAKS.items():
            peak = find_peak_in_range(
                two_theta,
                intensity,
                expected_pos,
                window=self.config.peak_window,
                use_doublet_fitting=self.config.use_doublet_fitting,
                doublet_max_iterations=self.config.doublet_max_iterations,
                min_fit_r_squared=self.config.min_fit_r_squared,
                min_intensity=self.config.min_intensity,
            )
            if peak:
                peak.hkl = hkl
                peaks.append(peak)
        return peaks

    def _run_preprocessing(self, two_theta: np.ndarray, intensity: np.ndarray):
        """Run configured preprocessing and return processed arrays with metadata."""
        pre_result = self.preprocessing.run(two_theta, intensity)
        notes = [
            f"{step.name}: {'ON' if step.applied else 'OFF'} ({step.notes})"
            for step in pre_result.steps
        ]

        background_fraction_mean = None
        if pre_result.background is not None:
            denom = float(np.mean(np.maximum(pre_result.raw_intensity, 1.0)))
            if denom > 0:
                background_fraction_mean = float(np.mean(pre_result.background) / denom)

        return (
            pre_result.two_theta,
            pre_result.intensity,
            notes,
            pre_result.background is not None,
            background_fraction_mean,
        )

    def _validate_peak_angles(self, peaks):
        """Validate measured peak positions against expected references."""
        offsets = []
        for peak in peaks:
            expected = self.config.EXPECTED_PEAKS.get(peak.hkl)
            if expected is None:
                continue
            offsets.append(float(peak.two_theta - expected))

        if not offsets:
            return None, None, None, 0

        offset_arr = np.array(offsets, dtype=float)
        mean_offset = float(np.mean(offset_arr))
        rmse = float(np.sqrt(np.mean(offset_arr**2)))
        max_abs = float(np.max(np.abs(offset_arr)))
        return mean_offset, rmse, max_abs, len(offsets)

    def _run_scherrer_analysis(self, peaks):
        """Run Scherrer analysis on all peaks. Returns (results, average_size)."""
        scherrer_results = []
        for peak in peaks:
            result = self.scherrer.calculate(
                two_theta=peak.two_theta,
                fwhm_observed=peak.fwhm,
                # Let ScherrerCalculator compute angle-dependent instrumental broadening
                # via Caglioti U, V, W when available.
                fwhm_instrumental=None,
                hkl=peak.hkl,
                # No profile shape (half-maximum fallback): quadratic subtraction
                eta_observed=peak.eta if np.isfinite(peak.eta) else None,
                eta_instrumental=0.0,  # Assume Gaussian instrument (Caglioti standard)
                fwhm_gaussian_error=peak.fwhm_gaussian_error,
            )
            self._flag_fallback_fit(
                result, peak.fit_method, ka2_in_data=not self.kalpha_strip_active
            )
            scherrer_results.append(result)

        # Average over peaks with a usable size (VALID or WARNING, finite)
        valid_sizes = [
            r.size_nm
            for r in scherrer_results
            if r.validity_flag not in (ValidityFlag.UNRELIABLE, ValidityFlag.ERROR)
            and np.isfinite(r.size_nm)
        ]
        avg_size = float(np.mean(valid_sizes)) if valid_sizes else None
        return scherrer_results, avg_size

    @staticmethod
    def _flag_fallback_fit(
        result: ScherrerResult, fit_method: str, ka2_in_data: bool = True
    ) -> None:
        """Downgrade the validity flag when the width did not come from a doublet fit.

        A single-profile fit of a Kα1 + Kα2 pair includes the Kα2 splitting in the
        width (size too small, more so at high angle): WARNING. When Kα2 was stripped
        before the fit (ka2_in_data False: doublet fitting off, Kα2 stripping on), a
        single profile is the right model and nothing is flagged. A width read off the
        data at half maximum (no fit converged) is not a measurement the instrument
        correction can work with: UNRELIABLE, so it stays out of the average.
        """
        if fit_method in SINGLE_PROFILE_FITS:
            if not ka2_in_data:
                return
            note = f"width from a single-profile fit ({fit_method}), Kα2 not separated"
            if result.validity_flag == ValidityFlag.VALID:
                result.validity_flag = ValidityFlag.WARNING
        elif fit_method == "half_max":
            note = "no profile fit converged; width read at half maximum"
            if result.validity_flag in (ValidityFlag.VALID, ValidityFlag.WARNING):
                result.validity_flag = ValidityFlag.UNRELIABLE
            result.is_reliable = False
        else:
            return
        result.warning_message = (
            f"{result.warning_message}; {note}" if result.warning_message else note
        )

    def _texture_areas(self, peaks) -> dict[tuple[int, int, int], float]:
        """Integrated areas on one footing (the Kα1 area) for the texture coefficients.

        The doublet fit gives the Kα1 area. A single profile fitted to data that still
        contain Kα2 spans the Kα1 + Kα2 pair, (1 + R) times the Kα1 area, so it is
        scaled down by that factor. This is close while the pair is unresolved; where
        it is resolved a single profile covers less of Kα2. For noise-free Cu patterns
        of 40 and 100 nm crystallites the scaled pseudo-Voigt area of the five peaks is
        2-21 % below the doublet fit's; unscaled it would be 19-48 % above. A
        half-maximum fallback integrates the whole search window (background residue
        and neighbouring intensity included); it is left out, as it is left out of the
        size average.
        """
        ka2_in_data = not self.kalpha_strip_active
        areas: dict[tuple[int, int, int], float] = {}
        for p in peaks:
            if p.fit_method == "half_max":
                continue
            area = p.area
            if ka2_in_data and p.fit_method in SINGLE_PROFILE_FITS:
                area /= 1.0 + KA2_KA1_RATIO
            areas[p.hkl] = area
        return areas

    def _run_defect_analysis(self, peaks):
        """Run defect and lattice analysis. Returns (stacking_fault, lattice)."""
        # Stacking fault
        peak_111 = next((p for p in peaks if p.hkl == (1, 1, 1)), None)
        peak_200 = next((p for p in peaks if p.hkl == (2, 0, 0)), None)
        sf_result = None

        if peak_111 and peak_200:
            sf_result = self.sf_analyzer.analyze(peak_111.two_theta, peak_200.two_theta)

        # Lattice constant: prefer the highest-angle strong peak, (311), then (220)
        # (Δa/a = −cotθ Δθ, so the same position error matters less at high angle)
        by_hkl = {p.hkl: p for p in peaks}
        high_angle_peak = next(
            (by_hkl[hkl] for hkl in ((3, 1, 1), (2, 2, 0)) if hkl in by_hkl),
            peaks[-1] if peaks else None,
        )
        lattice_result = None
        if high_angle_peak:
            lattice_result = self.lattice.analyze_lattice(
                high_angle_peak.two_theta, high_angle_peak.hkl
            )

        return sf_result, lattice_result

    def analyze(
        self, filepath: str, sample_age_hours: float | None = None
    ) -> PipelineResult:
        """Run complete analysis on XRD data file.

        Args:
            filepath: Path to XRD data file
            sample_age_hours: Time since deposition (hours)

        Returns:
            PipelineResult with all analysis data

        """
        # Parse filename and initialize result
        file_info = parse_filename(filepath)
        effective_sample_age = (
            sample_age_hours
            if sample_age_hours is not None
            else file_info["time_hours"]
        )

        result = PipelineResult(
            filepath=filepath,
            sample_name=file_info["name"],
            leveler_concentration=file_info["concentration_ml"],
            plating_time_hours=None,
            sample_age_hours=effective_sample_age,
        )

        # Step 1: Load data
        two_theta, intensity, error = self._load_and_validate_data(filepath)
        if error:
            return result

        # Step 1.5: Preprocessing (smoothing/background/Kα2 strip)
        (
            two_theta_proc,
            intensity_proc,
            preprocessing_notes,
            background_applied,
            background_fraction_mean,
        ) = self._run_preprocessing(two_theta, intensity)
        result.preprocessing_notes = preprocessing_notes
        result.background_applied = background_applied
        result.background_method = (
            self.config.background_method if background_applied else "none"
        )
        result.background_fraction_mean = background_fraction_mean

        # Step 2: Find peaks
        result.peaks = self._find_peaks_from_data(two_theta_proc, intensity_proc)
        if len(result.peaks) < 2:
            return result

        # Step 2.5: Angle correctness check (measured vs expected positions)
        (
            result.angle_offset_mean_deg,
            result.angle_offset_rmse_deg,
            result.angle_offset_max_abs_deg,
            result.angle_validation_peaks,
        ) = self._validate_peak_angles(result.peaks)

        # Step 3: Scherrer analysis
        result.scherrer_results, result.average_size_nm = self._run_scherrer_analysis(
            result.peaks
        )

        # Step 4: Texture analysis (the analyzer expects integrated areas, all on the
        # same footing)
        result.texture_result = self.texture.analyze(self._texture_areas(result.peaks))

        # Step 5: Defect analysis
        result.stacking_fault, result.lattice_result = self._run_defect_analysis(
            result.peaks
        )

        # Step 6: Annealing state
        result.annealing_state, _ = determine_annealing_state(effective_sample_age)

        return result

    def process_file(
        self,
        filepath: str,
        output_dir: str,
        sample_age_hours: float | None = None,
    ) -> PipelineResult:
        """Analyze one file and ensure output directory exists."""
        result = self.analyze(filepath, sample_age_hours=sample_age_hours)

        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)

        return result


# =============================================================================
# Convenience Functions
# =============================================================================


def run_full_analysis(
    filepath: str,
    sample_age_hours: float | None = None,
    config: AnalysisConfig | None = None,
) -> PipelineResult:
    """Run complete xrd_analysis analysis on a single file.

    Example:
        >>> result = run_full_analysis("data/raw/sample.txt")
        >>> print(result.sample_name)

    """
    pipeline = XRDAnalysisPipeline(config)
    return pipeline.analyze(filepath, sample_age_hours)


def batch_analyze(
    filepaths: List[str],
    sample_age_hours: float | None = None,
    config: AnalysisConfig | None = None,
) -> List[PipelineResult]:
    """Run analysis on multiple files."""
    pipeline = XRDAnalysisPipeline(config)
    results = []

    for fp in filepaths:
        result = pipeline.analyze(fp, sample_age_hours)
        results.append(result)

    return results
