#!/usr/bin/env python3
"""Generate Scherrer size evolution plots from batch scans.

Each scan goes through the same pipeline as ``xrd-analysis analyze`` (same
preprocessing, Kα doublet fit, instrument correction and validity flags), with the
instrument taken from --config / --calibration in the same way, so the plotted sizes
are the sizes ``analyze`` reports.
"""

from __future__ import annotations

import argparse
import math
import sys
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from _script_utils import (
    ensure_dir,
    get_project_root,
    positive_float,
    positive_int,
    resolve_data_dir,
    resolve_path,
    unit_interval,
)

from xrd_analysis.analysis.pipeline import XRDAnalysisPipeline
from xrd_analysis.cli import (
    _apply_calibration,
    _build_analysis_config,
    _instrument_is_placeholder,
)
from xrd_analysis.methods.scherrer import ValidityFlag
from xrd_analysis.visualization.scherrer_plots import (
    plot_scherrer_by_concentration,
    plot_scherrer_evolution_by_peak,
)

warnings.filterwarnings("ignore")

TARGET_PEAKS = ((1, 1, 1), (2, 0, 0), (2, 2, 0))


def generate_scherrer_plots(
    data_dir: Path,
    output_dir: Path,
    config_path: Path | None = None,
    calibration_path: Path | None = None,
    window: float | None = None,
    min_r2: float | None = None,
    doublet_max_iterations: int | None = None,
) -> int:
    if not data_dir.exists():
        raise FileNotFoundError(f"Data directory not found: {data_dir}")

    ensure_dir(output_dir)

    config = _build_analysis_config(config_path)
    if calibration_path is not None:
        _apply_calibration(config, calibration_path)
    if _instrument_is_placeholder(config):
        print(
            "Warning: no instrument calibration (give --calibration or fill "
            "instrument.caglioti in the config); the sizes use the placeholder "
            f"instrument U = {config.caglioti_u}, V = {config.caglioti_v}, "
            f"W = {config.caglioti_w} and are only as good as that guess."
        )
    if window is not None:
        config.peak_window = window
    if min_r2 is not None:
        config.min_fit_r_squared = min_r2
    if doublet_max_iterations is not None:
        config.doublet_max_iterations = doublet_max_iterations
    pipeline = XRDAnalysisPipeline(config)

    files = sorted(data_dir.glob("*.txt"))
    print(f"Found {len(files)} samples in {data_dir}")
    if not files:
        return 1

    results: list[dict] = []
    for idx, filepath in enumerate(files, 1):
        result = pipeline.analyze(str(filepath))
        if result.leveler_concentration is None or result.sample_age_hours is None:
            print(
                f"  [SKIP] {filepath.name}: no concentration or time in the file name"
            )
            continue

        sample_data = {
            "filename": filepath.name,
            "concentration": result.leveler_concentration,
            "time": result.sample_age_hours,
            "peaks": [],
        }

        for scherrer_res in result.scherrer_results:
            if scherrer_res.hkl not in TARGET_PEAKS:
                continue
            if scherrer_res.validity_flag in (
                ValidityFlag.UNRELIABLE,
                ValidityFlag.ERROR,
            ):
                continue
            if not math.isfinite(scherrer_res.size_nm) or scherrer_res.size_nm <= 0:
                continue

            sample_data["peaks"].append(
                {
                    "hkl": scherrer_res.hkl,
                    "two_theta": scherrer_res.two_theta,
                    "size_nm": scherrer_res.size_nm,
                    # Fit uncertainties are not propagated to the size: no error bar
                    "size_err": float("nan"),
                    "k_factor": scherrer_res.k_factor,
                }
            )

        if sample_data["peaks"]:
            results.append(sample_data)
        if idx % 10 == 0:
            print(f"  Processed {idx}/{len(files)}")

    print(f"Successfully processed {len(results)} samples.")
    if not results:
        return 2

    plot_scherrer_evolution_by_peak(
        results,
        output_path=str(output_dir / "size_evolution_by_peak.png"),
        show=False,
    )
    plot_scherrer_by_concentration(
        results,
        output_path=str(output_dir / "size_evolution_by_concentration.png"),
        show=False,
    )
    print(f"Done! Plots saved to: {output_dir}")
    return 0


def main() -> int:
    root = get_project_root()
    parser = argparse.ArgumentParser(description="Generate Scherrer size plots.")
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=None,
        help="Directory containing raw .txt scans.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs/plots/microstructure/scherrer"),
        help="Output plot directory.",
    )
    parser.add_argument(
        "-c",
        "--config",
        type=Path,
        default=None,
        help="Config file (default: config.yaml in the current directory, as analyze).",
    )
    parser.add_argument(
        "--calibration",
        type=Path,
        default=None,
        help="Calibration YAML from 'xrd-analysis calibrate'; overrides the config's U, V, W.",
    )
    parser.add_argument(
        "--window",
        type=positive_float,
        default=None,
        help="Peak fitting window (deg, >0; default: from the config).",
    )
    parser.add_argument(
        "--min-r2",
        type=unit_interval,
        default=None,
        help="Minimum accepted fit R^2 (0 to 1; default: from the config).",
    )
    parser.add_argument(
        "--doublet-max-iterations",
        type=positive_int,
        default=None,
        help="Maximum iterations for doublet fitting (>0; default: from the config).",
    )
    args = parser.parse_args()

    data_dir = resolve_data_dir(root, args.data_dir)
    output_dir = resolve_path(root, args.output_dir)
    assert output_dir is not None
    return generate_scherrer_plots(
        data_dir=data_dir,
        output_dir=output_dir,
        config_path=args.config,
        calibration_path=args.calibration,
        window=args.window,
        min_r2=args.min_r2,
        doublet_max_iterations=args.doublet_max_iterations,
    )


if __name__ == "__main__":
    raise SystemExit(main())
