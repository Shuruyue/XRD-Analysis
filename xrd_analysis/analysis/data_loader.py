"""XRD Data Loader.
================================

Load and parse XRD data files from various instrument formats.
"""

import re
from pathlib import Path
from typing import Any

import numpy as np


def load_bruker_txt(filepath: str) -> tuple[np.ndarray, np.ndarray]:
    """Load Bruker TXT format XRD data.

    Returns:
        Tuple of (two_theta, intensity) arrays

    """
    two_theta = []
    intensity = []
    in_data_section = False

    with open(filepath, encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()

            if "[Data]" in line:
                in_data_section = True
                continue

            if in_data_section and line:
                # Skip header row
                if "Angle" in line or "PSD" in line:
                    continue

                # Parse data
                parts = line.replace(",", " ").split()
                if len(parts) >= 2:
                    try:
                        theta = float(parts[0])
                        counts = float(parts[1])
                        two_theta.append(theta)
                        intensity.append(counts)
                    except ValueError:
                        continue

    return np.array(two_theta), np.array(intensity)


def load_pattern(filepath: str) -> tuple[np.ndarray, np.ndarray]:
    """Load a pattern by file extension.

    .xy (two columns) and .csv (header row) go through the multi-format loader of
    xrd_analysis.preprocessing; anything else is read as Bruker TXT with a [Data] section.
    """
    if Path(filepath).suffix.lower() in (".xy", ".csv"):
        from xrd_analysis.preprocessing.data_loader import load_xrd_data

        return load_xrd_data(filepath)
    return load_bruker_txt(filepath)


def parse_filename(filepath: str) -> dict[str, Any]:
    """Parse sample info from filename.

    Format: YYYYMMDD_Xml_Xh.txt or YYYYMMDD_Xml_Xh_Xmin.txt
    """
    name = Path(filepath).stem

    result: dict[str, Any] = {
        "name": name,
        "concentration_ml": None,
        "time_hours": None,
    }

    # Extract concentration (e.g., "0ml", "4.5ml", "9ml", "18ml")
    conc_match = re.search(r"(\d+\.?\d*)ml", name)
    if conc_match:
        result["concentration_ml"] = float(conc_match.group(1))

    # Extract time (e.g., "2h", "1.5h", "0h_15min", "24h"); None when the name has none,
    # so an unlabelled file is not taken for an as-deposited (0 h) sample
    hour_match = re.search(r"(\d+(?:\.\d+)?)h", name)
    min_match = re.search(r"(\d+)min", name)
    if hour_match or min_match:
        time_hours = float(hour_match.group(1)) if hour_match else 0.0
        if min_match:
            time_hours += int(min_match.group(1)) / 60
        result["time_hours"] = time_hours

    return result
