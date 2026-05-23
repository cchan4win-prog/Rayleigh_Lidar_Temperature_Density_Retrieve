#!/usr/bin/env python
"""Generate simulated photon-counting TXT files for retrieval testing."""

from __future__ import annotations

import argparse
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Simulate Rayleigh lidar photon-counting TXT files.")
    parser.add_argument("-o", "--output-dir", type=Path, default=Path("simulated_photon_files"))
    parser.add_argument("--files", type=int, default=60)
    parser.add_argument("--start-time", default="20240212000000")
    parser.add_argument("--bin-width-m", type=float, default=3.75)
    parser.add_argument("--bins", type=int, default=24_000)
    parser.add_argument("--seed", type=int, default=20240524)
    parser.add_argument("--background", type=float, default=0.02)
    parser.add_argument("--signal-scale", type=float, default=9.0e9)
    parser.add_argument("--shots", type=float, default=48_000.0)
    parser.add_argument("--sampling-rate-mhz", type=float, default=40.0)
    return parser


def main() -> None:
    args = build_arg_parser().parse_args()
    rng = np.random.default_rng(args.seed)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    start = datetime.strptime(args.start_time, "%Y%m%d%H%M%S")
    height_m = (np.arange(args.bins) + 0.5) * args.bin_width_m
    height_km = height_m / 1000.0

    density_shape = np.exp(-height_m / 7200.0)
    range_factor = np.maximum(height_m, 75.0) ** 2
    rayleigh_mean = args.signal_scale * density_shape / range_factor
    nearfield_rolloff = 1.0 - np.exp(-(height_m / 1200.0) ** 2)
    rayleigh_mean *= nearfield_rolloff

    # Extra low-altitude channels mimic saturated/near-field channels; retrieval
    # tests use channel 2 by default.
    ch1_mean = np.minimum(rayleigh_mean * 1.4 + 0.1, 255.0)
    ch2_mean = rayleigh_mean + args.background
    ch3_mean = np.full_like(ch2_mean, args.background * 0.4)
    ch4_mean = np.minimum(rayleigh_mean * 0.55 + args.background * 1.5, 255.0)

    for i in range(args.files):
        t = start + timedelta(minutes=i)
        slow_transmission = 1.0 + 0.08 * np.sin(2.0 * np.pi * i / 45.0)
        scintillation = rng.lognormal(mean=0.0, sigma=0.03, size=args.bins)
        mean_counts = np.column_stack(
            [
                ch1_mean * slow_transmission,
                ch2_mean * slow_transmission * scintillation,
                ch3_mean,
                ch4_mean * slow_transmission,
            ]
        )
        counts = rng.poisson(np.maximum(mean_counts, 0.0))
        licel_mhz = counts * args.sampling_rate_mhz / args.shots

        path = args.output_dir / f"{t:%Y%m%d%H%M%S}_y90.00_photon_nor.txt"
        with path.open("w", encoding="utf-8") as handle:
            handle.write("PC bits:8\n")
            handle.write(f"Binwidth:{args.bin_width_m:.6f}\n")
            handle.write(f"Total Shots:{args.shots:.0f}\n")
            handle.write("Photon Counts Data (counts per bin):\n\n")
            for row in licel_mhz:
                handle.write("\t".join(f"{value:10.6g}" for value in row))
                handle.write("\n")

    print(f"Wrote {args.files} simulated TXT files to {args.output_dir}")
    print(f"Example retrieval channel: 2; height span: 0-{height_km[-1]:.1f} km")


if __name__ == "__main__":
    main()
