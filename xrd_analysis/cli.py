#!/usr/bin/env python3
"""XRD-Analysis Command Line Interface.
=============================

Unified entry point for all analysis operations.
"""

import argparse
import math
import sys
from pathlib import Path

from xrd_analysis.__version__ import __version__

# =============================================================================
# LaB6 Standard Reference Material Peak Positions
# NIST SRM 660c - Lanthanum Hexaboride
# =============================================================================
# Reference: NIST Standard Reference Material 660c
#            Certificate of Analysis, National Institute of Standards and Technology
#            a = 4.156826 Å (certified lattice parameter at 22.5 °C)
#            Cu Kα₁ wavelength: λ = 1.540562 Å (Bearden 1967)
#
# Peak positions calculated using Bragg's Law for cubic LaB6
# These values are used for instrument calibration (Caglioti parameters)
# ═══════════════════════════════════════════════════════════════════════════
LAB6_STANDARD_PEAKS = {
    (1, 0, 0): 21.358,  # First reflection
    (1, 1, 0): 30.385,  # Second reflection
    (1, 1, 1): 37.442,  # Third reflection
    (2, 0, 0): 43.507,  # Fourth reflection
    (2, 1, 0): 48.957,  # Fifth reflection
    (2, 1, 1): 53.989,  # Sixth reflection
    (2, 2, 0): 63.218,  # Seventh reflection
    (3, 0, 0): 67.548,  # Eighth reflection
    (3, 1, 0): 71.745,  # Ninth reflection
    (3, 1, 1): 75.844,  # Tenth reflection
}

# Minimum peaks required for stable Caglioti regression
MIN_CALIBRATION_PEAKS = 5


def _positive_int(value: str) -> int:
    """Argparse helper: positive integer."""
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return parsed


def _positive_float(value: str) -> float:
    """Argparse helper: positive float."""
    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be > 0")
    return parsed


def _unit_interval(value: str) -> float:
    """Argparse helper: float in [0, 1]."""
    parsed = float(value)
    if parsed < 0.0 or parsed > 1.0:
        raise argparse.ArgumentTypeError("must be between 0 and 1")
    return parsed


def configure_console() -> None:
    """Never fail on characters the console encoding lacks (θ, ², ° on cp950/cp1252 pipes)."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")


def main(argv: list[str] | None = None) -> int:
    """Main CLI entry point."""
    configure_console()
    parser = argparse.ArgumentParser(
        prog="xrd-analysis",
        description="XRD crystallite size analysis (Scherrer with Caglioti instrument correction)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  xrd-analysis calibrate examples/lab6_synthetic.txt -o outputs/calibration.yaml
  xrd-analysis analyze examples/cu_synthetic.txt --calibration outputs/calibration.yaml -o outputs/
        """,
    )

    parser.add_argument(
        "-V", "--version", action="version", version=f"%(prog)s {__version__}"
    )

    subparsers = parser.add_subparsers(dest="command", help="Available commands")

    # analyze command
    analyze_parser = subparsers.add_parser("analyze", help="Analyze XRD data")
    analyze_parser.add_argument("input", type=Path, help="Input file or directory")
    analyze_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("outputs"),
        help="Output directory",
    )
    analyze_parser.add_argument("-c", "--config", type=Path, help="Config file path")
    analyze_parser.add_argument(
        "--calibration",
        type=Path,
        help="Calibration YAML written by 'xrd-analysis calibrate'; its U, V, W "
        "override the Caglioti parameters of the config",
    )
    analyze_parser.add_argument(
        "--batch", action="store_true", help="Batch processing mode"
    )

    # calibrate command
    cal_parser = subparsers.add_parser("calibrate", help="Calibrate instrument")
    cal_parser.add_argument("standard", type=Path, help="Standard material data file")
    cal_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("calibration.yaml"),
        help="Output calibration file",
    )
    cal_parser.add_argument(
        "--peak-window",
        type=_positive_float,
        default=2.0,
        help="Peak search/fitting window in degrees (default: 2.0)",
    )
    cal_parser.add_argument(
        "--doublet-max-iterations",
        type=_positive_int,
        default=20000,
        help="Maximum iterations for Kalpha doublet fitting (default: 20000)",
    )
    cal_parser.add_argument(
        "--max-position-error-deg",
        type=_positive_float,
        default=0.40,
        help="Maximum allowed |2theta_expected - 2theta_fitted| per peak (default: 0.40 deg)",
    )

    args = parser.parse_args(argv)

    if args.command is None:
        parser.print_help()
        return 0

    try:
        if args.command == "analyze":
            return _run_analyze(args)
        elif args.command == "calibrate":
            return _run_calibrate(args)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    return 0


def _build_analysis_config(config_path: Path | None):
    """Build AnalysisConfig from YAML config (best-effort mapping)."""
    from xrd_analysis.analysis.pipeline import AnalysisConfig
    from xrd_analysis.core.config_loader import load_config

    loaded = load_config(config_path)
    config = AnalysisConfig()

    if not isinstance(loaded, dict):
        return config

    physical = loaded.get("physical_constants", {})
    if isinstance(physical, dict):
        wavelength = physical.get("wavelength")
        if isinstance(wavelength, (int, float)):
            config.wavelength = float(wavelength)

    instrument = loaded.get("instrument", {})
    if isinstance(instrument, dict):
        caglioti = instrument.get("caglioti", {})
        if isinstance(caglioti, dict):
            u = caglioti.get("U")
            v = caglioti.get("V")
            w = caglioti.get("W")
            if isinstance(u, (int, float)):
                config.caglioti_u = float(u)
            if isinstance(v, (int, float)):
                config.caglioti_v = float(v)
            if isinstance(w, (int, float)):
                config.caglioti_w = float(w)

    fitting = loaded.get("fitting", {})
    if isinstance(fitting, dict):
        max_iterations = fitting.get("max_iterations")
        if isinstance(max_iterations, int) and max_iterations > 0:
            config.doublet_max_iterations = max_iterations

        peak_detection = fitting.get("peak_detection", {})
        if isinstance(peak_detection, dict):
            min_height = peak_detection.get("min_height")
            peak_window = peak_detection.get("peak_window")
            if isinstance(min_height, (int, float)):
                config.min_intensity = float(min_height)
            if isinstance(peak_window, (int, float)) and peak_window > 0:
                config.peak_window = float(peak_window)

    peak_fitting = loaded.get("peak_fitting", {})
    if isinstance(peak_fitting, dict):
        peak_window = peak_fitting.get("peak_window")
        min_intensity = peak_fitting.get("min_intensity")
        if isinstance(peak_window, (int, float)):
            config.peak_window = float(peak_window)
        if isinstance(min_intensity, (int, float)):
            config.min_intensity = float(min_intensity)

    preprocessing = loaded.get("preprocessing", {})
    if isinstance(preprocessing, dict):
        smoothing = preprocessing.get("smoothing", {})
        if isinstance(smoothing, dict):
            enable = smoothing.get("enable")
            window_size = smoothing.get("window_size")
            poly_order = smoothing.get("poly_order")
            if isinstance(enable, bool):
                config.enable_smoothing = enable
            if isinstance(window_size, int):
                config.smoothing_window = window_size
            if isinstance(poly_order, int):
                config.smoothing_poly_order = poly_order

        background = preprocessing.get("background", {})
        if isinstance(background, dict):
            enable = background.get("enable")
            method = background.get("method")
            poly_degree = background.get("poly_degree")
            if isinstance(enable, bool):
                config.enable_background = enable
            if isinstance(method, str):
                config.background_method = method
            if isinstance(poly_degree, int):
                config.background_degree = poly_degree

        kalpha = preprocessing.get("kalpha_strip", {})
        if isinstance(kalpha, dict):
            enable = kalpha.get("enable")
            if isinstance(enable, bool):
                config.enable_kalpha_strip = enable

    validation = loaded.get("validation", {})
    if isinstance(validation, dict):
        min_r2 = validation.get("min_r_squared")
        if isinstance(min_r2, (int, float)) and 0 <= float(min_r2) <= 1:
            config.min_fit_r_squared = float(min_r2)

    # Defensive normalization for Savitzky-Golay constraints.
    if config.smoothing_window < 3:
        config.smoothing_window = 3
    if config.smoothing_window % 2 == 0:
        config.smoothing_window += 1
    if config.smoothing_poly_order < 1:
        config.smoothing_poly_order = 1
    if config.smoothing_poly_order >= config.smoothing_window:
        config.smoothing_poly_order = max(1, config.smoothing_window - 1)

    return config


def _apply_calibration(config, calibration_path: Path) -> None:
    """Override the Caglioti U, V, W of config with those of a calibration YAML."""
    import yaml

    with open(calibration_path, encoding="utf-8") as f:
        calibration = yaml.safe_load(f) or {}
    caglioti = calibration.get("caglioti")
    if not isinstance(caglioti, dict):  # also accept a config-style file
        caglioti = (calibration.get("instrument") or {}).get("caglioti")
    if not isinstance(caglioti, dict) or not all(
        isinstance(caglioti.get(k), (int, float)) for k in ("U", "V", "W")
    ):
        raise ValueError(f"{calibration_path}: no numeric caglioti U, V, W found")
    config.caglioti_u = float(caglioti["U"])
    config.caglioti_v = float(caglioti["V"])
    config.caglioti_w = float(caglioti["W"])


def _instrument_is_placeholder(config) -> bool:
    """True when U, V, W are still the AnalysisConfig placeholder (nothing calibrated)."""
    from xrd_analysis.analysis.pipeline import AnalysisConfig

    default = AnalysisConfig()
    return (config.caglioti_u, config.caglioti_v, config.caglioti_w) == (
        default.caglioti_u,
        default.caglioti_v,
        default.caglioti_w,
    )


def _collect_input_files(input_path: Path, batch: bool) -> list[Path]:
    """Resolve analyze input into concrete files."""
    input_str = str(input_path)

    if input_path.is_dir():
        files: list[Path] = []
        for pattern in ("*.txt", "*.xy", "*.csv"):
            files.extend(sorted(input_path.glob(pattern)))
        return files

    if any(ch in input_str for ch in "*?[]"):
        base_dir = (
            input_path.parent if str(input_path.parent) not in ("", ".") else Path(".")
        )
        return sorted(base_dir.glob(input_path.name))

    if batch and input_path.exists():
        return [input_path]

    return [input_path]


def _run_analyze(args) -> int:
    """Run analysis command."""
    from xrd_analysis.analysis.pipeline import XRDAnalysisPipeline

    print("Loading configuration...")
    config = _build_analysis_config(args.config)
    calibration = getattr(args, "calibration", None)
    if calibration is not None:
        _apply_calibration(config, calibration)
        print(
            f"Instrument calibration from {calibration}: U = {config.caglioti_u:.6g}, "
            f"V = {config.caglioti_v:.6g}, W = {config.caglioti_w:.6g}"
        )
    elif _instrument_is_placeholder(config):
        print(
            "Warning: no instrument calibration (no --calibration, and instrument.caglioti "
            "in the config is empty). Using the placeholder U = 0, V = 0, W = 0.003 deg^2 "
            "(FWHM 0.055 deg); the sizes are only as good as that guess. Run "
            "'xrd-analysis calibrate' on a LaB6 or Si scan first."
        )

    print(f"Analyzing: {args.input}")
    print(f"Output to: {args.output}")

    # Ensure output directory exists
    args.output.mkdir(parents=True, exist_ok=True)

    pipeline = XRDAnalysisPipeline(config)

    files = _collect_input_files(args.input, args.batch)
    if not files:
        print("Error: No input files found.")
        return 1

    results = []
    for f in files:
        if not f.exists():
            print(f"  Skip missing file: {f}")
            continue
        print(f"  Processing: {f.name}")
        result = pipeline.process_file(str(f), str(args.output))
        results.append(result)
        if not result.scherrer_results:
            print(
                f"  Warning: no crystallite size for {f.name} ({len(result.peaks)} Cu "
                "peaks found; need at least 2). Check the file format: Bruker TXT with a "
                "[Data] section, .xy or .csv."
            )
        elif result.average_size_nm is not None:
            print(f"    mean crystallite size {result.average_size_nm:.1f} nm")
        else:
            print("    no peak gave a reliable size; see validity_flag in the JSON output")

    if not results:
        print("Error: No valid input files were processed.")
        return 1

    # Write output files (JSON + CSV summary)
    output_files = _write_analysis_outputs(results, args.output)
    for label, path in output_files.items():
        print(f"  {label}: {path}")

    print(f"Analysis complete ({len(results)} sample(s)).")
    return 0


def _run_calibrate(args) -> int:
    """Run calibration command.

    Calibrates Caglioti parameters (U, V, W) using a standard material
    like LaB6 (NIST SRM 660c) or Si.
    """
    from datetime import datetime

    import numpy as np
    import yaml

    from xrd_analysis.analysis.pipeline import find_peak_in_range, load_pattern
    from xrd_analysis.methods.caglioti import CagliotiCorrection

    print(f"Calibrating with standard: {args.standard}")

    # Load standard data
    try:
        two_theta, intensity = load_pattern(str(args.standard))
    except Exception as e:
        print(f"Error loading file: {e}")
        return 1

    if len(two_theta) == 0:
        print("Error: No data found in file")
        return 1

    print(f"  Loaded {len(two_theta)} data points")
    print(f"  2θ range: {two_theta.min():.1f}° - {two_theta.max():.1f}°")

    # Use module-level LAB6_STANDARD_PEAKS constant (defined at top of file)

    # Find peaks and measure FWHM
    peaks_data = []
    matched_peaks = []
    max_position_error_deg = args.max_position_error_deg
    print("\nFitting standard peaks...")

    for hkl, expected_pos in LAB6_STANDARD_PEAKS.items():
        if two_theta.min() <= expected_pos <= two_theta.max():
            peak = find_peak_in_range(
                two_theta,
                intensity,
                expected_pos,
                window=args.peak_window,
                use_doublet_fitting=True,
                doublet_max_iterations=args.doublet_max_iterations,
            )
            if peak is not None and peak.fwhm > 0:
                delta_deg = float(peak.two_theta - expected_pos)
                peak_info = {
                    "hkl": hkl,
                    "expected_two_theta": float(expected_pos),
                    "two_theta": peak.two_theta,
                    "fwhm": peak.fwhm,
                    "intensity": peak.intensity,
                    "delta_two_theta": delta_deg,
                }
                peaks_data.append(peak_info)
                if abs(delta_deg) <= max_position_error_deg:
                    matched_peaks.append(peak_info)
                print(
                    f"  - {hkl}: expected={expected_pos:.3f} deg, "
                    f"fitted={peak.two_theta:.3f} deg, "
                    f"delta={delta_deg:+.3f} deg, FWHM={peak.fwhm:.4f} deg"
                )

    if len(matched_peaks) < MIN_CALIBRATION_PEAKS:
        print(
            f"\nError: Only {len(matched_peaks)} peaks match the standard position tolerance "
            f"(±{max_position_error_deg:.2f} deg). Need at least {MIN_CALIBRATION_PEAKS}."
        )
        print(
            "Calibration aborted. Verify that input is a true standard scan (LaB6/Si)."
        )
        return 1

    # Fit Caglioti using calibrated class
    two_theta_used = np.array([p["two_theta"] for p in matched_peaks], dtype=float)
    fwhm_used = np.array([p["fwhm"] for p in matched_peaks], dtype=float)

    caglioti = CagliotiCorrection()
    params = caglioti.calibrate(two_theta_used, fwhm_used)
    U, V, W = params.U, params.V, params.W

    # Fit diagnostics on FWHM² regression
    theta_rad = np.radians(two_theta_used / 2.0)
    tan_theta = np.tan(theta_rad)
    fwhm_sq_measured = fwhm_used**2
    fwhm_sq_pred = U * tan_theta**2 + V * tan_theta + W
    residual_sq = fwhm_sq_measured - fwhm_sq_pred

    ss_res = float(np.sum(residual_sq**2))
    ss_tot = float(np.sum((fwhm_sq_measured - np.mean(fwhm_sq_measured)) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    rmse_fwhm_sq = float(np.sqrt(np.mean(residual_sq**2)))
    max_abs_residual_sq = float(np.max(np.abs(residual_sq)))

    # Sanity check over measured angular window
    tt_grid = np.linspace(float(two_theta.min()), float(two_theta.max()), 200)
    tt_grid = tt_grid[(tt_grid >= 15.0) & (tt_grid <= 120.0)]
    grid_fwhm_sq = (
        U * np.tan(np.radians(tt_grid / 2.0)) ** 2
        + V * np.tan(np.radians(tt_grid / 2.0))
        + W
    )
    has_negative_region = bool(np.any(grid_fwhm_sq <= 0))

    print(f"\nCaglioti parameters fitted from {len(matched_peaks)} matched peaks:")
    print(f"  U = {U:.6f}")
    print(f"  V = {V:.6f}")
    print(f"  W = {W:.6f}")
    fwhm_43 = np.sqrt(
        max(U * np.tan(np.radians(21.5)) ** 2 + V * np.tan(np.radians(21.5)) + W, 0.0)
    )
    print(f"  FWHM at 43 deg ~ {fwhm_43:.4f} deg")
    print("\nCalibration diagnostics:")
    print(f"  R² (FWHM² fit) = {r_squared:.6f}")
    print(f"  RMSE(FWHM²) = {rmse_fwhm_sq:.6e} deg²")
    print(f"  Max |residual| (FWHM²) = {max_abs_residual_sq:.6e} deg²")
    if has_negative_region:
        print(
            "  WARNING: FWHM² becomes non-positive in part of scan range; verify standard data quality."
        )

    # Save calibration
    calibration = {
        "caglioti": {
            "U": float(U),
            "V": float(V),
            "W": float(W),
        },
        "standard": str(args.standard),
        "n_peaks_used": len(matched_peaks),
        "n_peaks_found": len(peaks_data),
        "position_tolerance_deg": max_position_error_deg,
        "calibrated_at": datetime.now().isoformat(timespec="seconds"),
        "fit_quality": {
            "r_squared_fwhm_sq": r_squared,
            "rmse_fwhm_sq_deg2": rmse_fwhm_sq,
            "max_abs_residual_fwhm_sq_deg2": max_abs_residual_sq,
            "has_non_positive_fwhm_sq_region": has_negative_region,
        },
        "peaks": [
            {
                "hkl": f"({p['hkl'][0]}{p['hkl'][1]}{p['hkl'][2]})",
                "expected_two_theta_deg": float(p["expected_two_theta"]),
                "two_theta_deg": float(p["two_theta"]),
                "delta_two_theta_deg": float(p["delta_two_theta"]),
                "fwhm_deg": float(p["fwhm"]),
            }
            for p in matched_peaks
        ],
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as f:
        yaml.safe_dump(calibration, f, default_flow_style=False, sort_keys=False)

    print(f"\nCalibration saved to: {args.output}")
    print("Calibration complete.")
    return 0


# =============================================================================
# Output Serialization Helpers
# =============================================================================


def _safe_float(v, default=None):
    """Convert a value to a finite float, returning default on failure.

    NaN and infinity (e.g. the size of a peak without resolvable sample broadening)
    become default, so the JSON output stays valid (null rather than NaN).
    """
    if v is None:
        return default
    try:
        f = float(v)
    except (TypeError, ValueError):
        return default
    return f if math.isfinite(f) else default


def _hkl_to_str(hkl: tuple) -> str:
    """Convert (h, k, l) tuple to string representation."""
    return f"({hkl[0]}{hkl[1]}{hkl[2]})"


def _serialize_pipeline_result(result) -> dict:
    """Serialize a PipelineResult into a JSON-safe dictionary.

    Args:
        result: PipelineResult object.

    Returns:
        Dictionary suitable for JSON serialization.

    """
    peaks_list = []
    for p in result.peaks:
        peaks_list.append(
            {
                "hkl": _hkl_to_str(p.hkl),
                "two_theta": _safe_float(p.two_theta),
                "intensity": _safe_float(p.intensity),
                "fwhm": _safe_float(p.fwhm),
                "area": _safe_float(p.area, 0.0),
                "eta": _safe_float(p.eta),
                "fit_method": p.fit_method,
                "r_squared": _safe_float(p.r_squared),
                "fwhm_error": _safe_float(p.fwhm_error),
                "center_error": _safe_float(p.center_error),
            }
        )

    scherrer_results = []
    for s in result.scherrer_results:
        scherrer_results.append(
            {
                "hkl": _hkl_to_str(s.hkl),
                "size_nm": _safe_float(s.size_nm),
                "two_theta": _safe_float(s.two_theta),
                "k_factor": _safe_float(s.k_factor),
                "fwhm_observed": _safe_float(s.fwhm_observed),
                "fwhm_instrumental": _safe_float(s.fwhm_instrumental),
                "fwhm_sample": _safe_float(s.fwhm_sample),
                "validity_flag": (
                    s.validity_flag.value
                    if hasattr(s.validity_flag, "value")
                    else str(s.validity_flag)
                ),
                "is_reliable": s.is_reliable,
                "warning_message": s.warning_message,
            }
        )

    payload = {
        "sample_name": result.sample_name,
        "filepath": result.filepath,
        "peaks": peaks_list,
        "scherrer": {
            "results": scherrer_results,
            "average_size_nm": _safe_float(result.average_size_nm),
        },
    }

    return payload


def _write_analysis_outputs(results: list, output_dir: Path) -> dict:
    """Write analysis results to JSON and CSV summary files.

    Args:
        results: List of PipelineResult objects.
        output_dir: Directory to write output files.

    Returns:
        Dictionary with paths to created files.

    """
    import csv
    import json

    output_dir.mkdir(parents=True, exist_ok=True)

    all_payloads = []
    for r in results:
        payload = _serialize_pipeline_result(r)
        all_payloads.append(payload)

        # Write per-sample JSON
        sample_json = output_dir / f"{r.sample_name}_analysis.json"
        with open(sample_json, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)

    # Write summary JSON
    summary_json = output_dir / "analysis_summary.json"
    with open(summary_json, "w", encoding="utf-8") as f:
        json.dump(all_payloads, f, indent=2, ensure_ascii=False)

    # Write summary CSV
    summary_csv = output_dir / "analysis_summary.csv"
    with open(summary_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["sample_name", "average_size_nm"])
        for payload in all_payloads:
            writer.writerow(
                [
                    payload["sample_name"],
                    payload["scherrer"]["average_size_nm"],
                ]
            )

    return {
        "summary_json": summary_json,
        "summary_csv": summary_csv,
    }


# Kept at the end: `python -m xrd_analysis.cli` must see every helper defined above.
if __name__ == "__main__":
    sys.exit(main())
