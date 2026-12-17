#!/usr/bin/env python3
"""Background-correction diagnostics for one XRD scan.

Runs the preprocessing that `xrd-analysis analyze` uses by default (no smoothing,
Chebyshev background; no Kα2 stripping, because the doublet fit models Kα2) and
reports:
- mean raw intensity
- mean estimated background
- mean corrected intensity
- background/raw mean ratio
- points clipped to zero after the subtraction

There is no pass/fail criterion: the numbers are for inspection. The exit code
is non-zero only when the file cannot be read or no background was estimated.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrd_analysis.analysis.pipeline import load_bruker_txt
from xrd_analysis.preprocessing.pipeline import PreprocessingPipeline


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Background-correction diagnostics for one scan (no pass/fail)."
    )
    parser.add_argument("input", type=Path, help="XRD data file (.txt)")
    args = parser.parse_args()

    two_theta, intensity = load_bruker_txt(str(args.input))
    if len(two_theta) == 0:
        print("No data points loaded.")
        return 1

    pipeline = PreprocessingPipeline(
        enable_smoothing=False,  # as in analyze: off by default
        enable_background=True,
        enable_kalpha_strip=False,  # as in analyze: the doublet fit models Kα2
    )
    pre = pipeline.run(two_theta, intensity)

    raw_mean = float(np.mean(pre.raw_intensity))
    corrected_mean = float(np.mean(pre.intensity))
    print(f"Sample points: {len(two_theta)}")
    print(f"Mean raw intensity: {raw_mean:.3f}")
    print(f"Mean corrected intensity: {corrected_mean:.3f}")

    if pre.background is None:
        print("Background estimation is not available.")
        return 2

    bg_mean = float(np.mean(pre.background))
    ratio = bg_mean / max(raw_mean, 1e-12)
    print(f"Mean background intensity: {bg_mean:.3f}")
    print(f"Background/raw mean ratio: {ratio:.4f}")

    clipped = int(np.sum(pre.intensity <= 0))
    print(f"Points at or below zero after correction: {clipped} of {len(two_theta)}")
    print("Done (diagnostics only, no pass/fail criterion).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
