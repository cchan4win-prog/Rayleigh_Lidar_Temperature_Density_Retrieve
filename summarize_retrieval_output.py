#!/usr/bin/env python
"""Summarize retrieval CSV files at selected heights."""

from __future__ import annotations

import argparse
import csv
import statistics
from pathlib import Path


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Summarize Rayleigh retrieval CSV outputs.")
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--heights-km", type=float, nargs="+", default=[20, 30, 40, 50, 60])
    return parser


def main() -> None:
    args = build_arg_parser().parse_args()
    print("file,target_km,height_km,temp_K,snr,rel_err,density_err,temp_err_K")
    for path in sorted(args.output_dir.glob("*.csv")):
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        if not rows:
            continue

        for target in args.heights_km:
            row = min(rows, key=lambda item: abs(float(item["height_km"]) - target))
            print(
                f"{path.name},{target:g},{float(row['height_km']):.3f},"
                f"{float(row['temperature_K']):.2f},{float(row['snr']):.2f},"
                f"{float(row['relative_detection_error']):.4f},"
                f"{float(row['density_error_m-3']):.3e},"
                f"{float(row['temperature_error_K']):.2f}"
            )

        snr = [float(row["snr"]) for row in rows]
        rel = [float(row["relative_detection_error"]) for row in rows]
        terr = [float(row["temperature_error_K"]) for row in rows if row["temperature_error_K"].lower() != "nan"]
        print(
            f"SUMMARY,{path.name},snr_min={min(snr):.2f},"
            f"snr_median={statistics.median(snr):.2f},"
            f"rel_median={statistics.median(rel):.4f},"
            f"temp_err_median={statistics.median(terr):.2f},"
            f"temp_err_max={max(terr):.2f}"
        )


if __name__ == "__main__":
    main()
