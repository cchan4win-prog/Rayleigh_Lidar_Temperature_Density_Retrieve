#!/usr/bin/env python
"""Rayleigh lidar density and temperature retrieval from photon-counting TXT files.

The script assumes one TXT file is one time slice, accumulates files in a moving
time window, vertically bins photon counts, normalizes density at a reference
height, then retrieves temperature downward with hydrostatic equilibrium.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from dataclasses import dataclass
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np


K_B = 1.380649e-23  # J/K
R_UNIVERSAL = 8.31446261815324  # J/(mol K)
M_AIR = 0.0289647  # kg/mol
G0 = 9.80665  # m/s^2
EARTH_RADIUS_M = 6_371_000.0


@dataclass
class PhotonFile:
    path: Path
    time: datetime
    bin_width_m: float
    total_shots: float | None
    data: np.ndarray


@dataclass
class Atmosphere:
    height_m: np.ndarray
    temperature_k: np.ndarray
    pressure_pa: np.ndarray
    number_density_m3: np.ndarray


def parse_time_from_name(path: Path) -> datetime:
    match = re.search(r"(20\d{12})", path.name)
    if match:
        return datetime.strptime(match.group(1), "%Y%m%d%H%M%S")
    return datetime.fromtimestamp(path.stat().st_mtime)


def read_photon_file(path: Path, shots_override: float | None = None) -> PhotonFile:
    bin_width_m = None
    total_shots = None
    rows: list[list[float]] = []
    number_re = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")

    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if "Binwidth" in line:
                values = number_re.findall(line)
                if values:
                    bin_width_m = float(values[0])
                continue
            if "Total Shots" in line:
                values = number_re.findall(line)
                if values:
                    total_shots = float(values[0])
                continue
            values = [float(x) for x in number_re.findall(line)]
            if len(values) >= 2:
                rows.append(values)

    if bin_width_m is None:
        raise ValueError(f"Cannot find Binwidth in {path}")
    if shots_override is not None:
        total_shots = shots_override
    if not rows:
        raise ValueError(f"No photon-count rows found in {path}")

    width = min(len(row) for row in rows)
    data = np.array([row[:width] for row in rows], dtype=float)
    return PhotonFile(path=path, time=parse_time_from_name(path), bin_width_m=bin_width_m, total_shots=total_shots, data=data)


def discover_files(input_path: Path) -> list[Path]:
    if input_path.is_file():
        return [input_path]
    return sorted(input_path.glob("*.txt"))


def load_photon_files(input_path: Path, shots_override: float | None = None) -> list[PhotonFile]:
    files = [read_photon_file(path, shots_override=shots_override) for path in discover_files(input_path)]
    if not files:
        raise ValueError(f"No TXT files found at {input_path}")
    return sorted(files, key=lambda item: item.time)


def infer_file_minutes(
    files: list[PhotonFile],
    explicit_file_minutes: float | None,
    laser_repetition_rate_hz: float | None,
) -> float:
    if explicit_file_minutes is not None:
        return explicit_file_minutes

    if len(files) >= 2:
        deltas = [
            (files[i + 1].time - files[i].time).total_seconds() / 60.0
            for i in range(len(files) - 1)
            if files[i + 1].time > files[i].time
        ]
        if deltas:
            return float(np.median(deltas))

    if laser_repetition_rate_hz is not None and files[0].total_shots is not None:
        return files[0].total_shots / laser_repetition_rate_hz / 60.0

    return 1.0


def gravity(height_m: np.ndarray) -> np.ndarray:
    return G0 * (EARTH_RADIUS_M / (EARTH_RADIUS_M + height_m)) ** 2


def standard_atmosphere(max_height_m: float = 90_000.0, step_m: float = 250.0) -> Atmosphere:
    """1976 standard atmosphere approximation up to 86 km, extended isothermally."""
    h = np.arange(0.0, max_height_m + step_m, step_m)
    hb = np.array([0, 11_000, 20_000, 32_000, 47_000, 51_000, 71_000, 86_000], dtype=float)
    lapse = np.array([-0.0065, 0.0, 0.0010, 0.0028, 0.0, -0.0028, -0.0020], dtype=float)
    tb = [288.15]
    pb = [101325.0]
    for i, lrate in enumerate(lapse[:-1]):
        h0, h1 = hb[i], hb[i + 1]
        t0, p0 = tb[-1], pb[-1]
        if abs(lrate) < 1e-12:
            p1 = p0 * math.exp(-G0 * M_AIR * (h1 - h0) / (R_UNIVERSAL * t0))
            t1 = t0
        else:
            t1 = t0 + lrate * (h1 - h0)
            p1 = p0 * (t1 / t0) ** (-G0 * M_AIR / (R_UNIVERSAL * lrate))
        tb.append(t1)
        pb.append(p1)

    temp = np.empty_like(h)
    pressure = np.empty_like(h)
    for j, z in enumerate(h):
        i = min(np.searchsorted(hb, z, side="right") - 1, len(lapse) - 1)
        h0, t0, p0, lrate = hb[i], tb[i], pb[i], lapse[i]
        if abs(lrate) < 1e-12:
            temp[j] = t0
            pressure[j] = p0 * math.exp(-G0 * M_AIR * (z - h0) / (R_UNIVERSAL * t0))
        else:
            temp[j] = t0 + lrate * (z - h0)
            pressure[j] = p0 * (temp[j] / t0) ** (-G0 * M_AIR / (R_UNIVERSAL * lrate))

    density = pressure / (K_B * temp)
    return Atmosphere(h, temp, pressure, density)


def load_atmosphere(path: Path | None) -> Atmosphere:
    if path is None:
        return standard_atmosphere()

    rows: list[list[float]] = []
    with path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for raw in handle:
            values = re.findall(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", raw)
            if len(values) >= 3:
                rows.append([float(v) for v in values])
    if not rows:
        raise ValueError(f"No numeric atmosphere rows found in {path}")

    arr = np.array(rows, dtype=float)
    height_m = arr[:, 0] * 1000.0 if np.nanmax(arr[:, 0]) < 500 else arr[:, 0]
    temperature_k = arr[:, 1]
    pressure_pa = arr[:, 2] * 1000.0 if np.nanmax(arr[:, 2]) < 2000 else arr[:, 2]
    if arr.shape[1] >= 4:
        number_density_m3 = arr[:, 3]
        if np.nanmedian(number_density_m3) < 1e20:
            number_density_m3 = number_density_m3 * 1e6  # cm^-3 to m^-3
    else:
        number_density_m3 = pressure_pa / (K_B * temperature_k)
    order = np.argsort(height_m)
    return Atmosphere(height_m[order], temperature_k[order], pressure_pa[order], number_density_m3[order])


def interp_atm(atm: Atmosphere, height_m: np.ndarray, field: str) -> np.ndarray:
    return np.interp(height_m, atm.height_m, getattr(atm, field))


def vertical_bin(counts: np.ndarray, raw_bin_width_m: float, vertical_resolution_m: float) -> tuple[np.ndarray, np.ndarray]:
    bins = max(1, int(round(vertical_resolution_m / raw_bin_width_m)))
    usable = (len(counts) // bins) * bins
    trimmed = counts[:usable].reshape(-1, bins)
    binned = trimmed.sum(axis=1)
    raw_centers = (np.arange(usable) + 0.5) * raw_bin_width_m
    heights = raw_centers.reshape(-1, bins).mean(axis=1)
    return heights, binned


def cumulative_integral_from_top(height_m: np.ndarray, values: np.ndarray, top_index: int) -> np.ndarray:
    integral = np.full_like(values, np.nan, dtype=float)
    integral[top_index] = 0.0
    for i in range(top_index - 1, -1, -1):
        dz = height_m[i + 1] - height_m[i]
        integral[i] = integral[i + 1] + 0.5 * (values[i + 1] + values[i]) * dz
    return integral


def cumulative_integral_error_from_top(height_m: np.ndarray, value_error: np.ndarray, top_index: int) -> np.ndarray:
    variance = np.full_like(value_error, np.nan, dtype=float)
    variance[top_index] = 0.0
    for i in range(top_index - 1, -1, -1):
        dz = height_m[i + 1] - height_m[i]
        segment_variance = (0.5 * dz * value_error[i + 1]) ** 2 + (0.5 * dz * value_error[i]) ** 2
        variance[i] = variance[i + 1] + segment_variance
    return np.sqrt(variance)


def retrieve_window(
    files: list[PhotonFile],
    channel_index0: int,
    vertical_resolution_m: float,
    min_height_m: float,
    reference_height_m: float,
    background_bins: int,
    ref_average_bins: int,
    atm: Atmosphere,
    rayleigh_cross_section_m2: float,
    input_units: str,
    sampling_rate_mhz: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    min_len = min(item.data.shape[0] for item in files)
    bin_widths = {round(item.bin_width_m, 6) for item in files}
    if len(bin_widths) != 1:
        raise ValueError(f"Mixed Binwidth values in one window: {sorted(bin_widths)}")
    if channel_index0 >= min(item.data.shape[1] for item in files):
        raise ValueError("Selected channel column does not exist in all files")

    channel_values = []
    for item in files:
        values = item.data[:min_len, channel_index0]
        if input_units == "licel_mhz":
            if item.total_shots is None:
                raise ValueError(
                    f"{item.path} has no Total Shots header. Provide --shots-per-file for Licel MHz conversion."
                )
            values = values * item.total_shots / sampling_rate_mhz
        channel_values.append(values)
    summed = np.sum(channel_values, axis=0)
    height_m, count = vertical_bin(summed, files[0].bin_width_m, vertical_resolution_m)

    bg_n = min(background_bins, max(1, len(count) // 5))
    background = float(np.nanmean(count[-bg_n:]))
    background_error = math.sqrt(max(background, 1.0) / bg_n)
    signal = count - background
    signal_error = np.sqrt(np.maximum(count, 1.0) + background_error**2)
    snr = signal / signal_error

    valid = (height_m >= min_height_m) & (height_m <= reference_height_m) & np.isfinite(signal) & (signal > 0)
    if valid.sum() < 4:
        raise ValueError("Too few positive signal bins in retrieval height range")

    height_m = height_m[valid]
    count = count[valid]
    signal = signal[valid]
    signal_error = signal_error[valid]
    snr = snr[valid]

    ref_index = int(np.argmin(np.abs(height_m - reference_height_m)))
    lo = max(0, ref_index - ref_average_bins // 2)
    hi = min(len(signal), lo + ref_average_bins)
    lo = max(0, hi - ref_average_bins)
    ref_signal = float(np.nanmean(signal[lo:hi]))
    ref_height = float(np.nanmean(height_m[lo:hi]))
    if not np.isfinite(ref_signal) or ref_signal <= 0:
        raise ValueError("Reference signal is not positive")

    ref_density = float(interp_atm(atm, np.array([ref_height]), "number_density_m3")[0])
    model_density = interp_atm(atm, height_m, "number_density_m3")
    alpha = rayleigh_cross_section_m2 * model_density
    tau_from_ref = cumulative_integral_from_top(height_m, alpha, ref_index)
    transmission_factor = np.exp(-2.0 * np.nan_to_num(tau_from_ref, nan=0.0))

    density = ref_density * (signal / ref_signal) * (height_m / ref_height) ** 2 * transmission_factor
    density[~np.isfinite(density) | (density <= 0)] = np.nan
    relative_detection_error = signal_error / signal
    density_error = density * relative_detection_error

    ref_temperature = float(interp_atm(atm, np.array([ref_height]), "temperature_k")[0])
    pressure_like_integrand = M_AIR / R_UNIVERSAL * gravity(height_m) * density
    pressure_like = cumulative_integral_from_top(height_m, pressure_like_integrand, ref_index)
    temperature = (ref_temperature * ref_density + pressure_like) / density
    pressure_like_integrand_error = M_AIR / R_UNIVERSAL * gravity(height_m) * density_error
    pressure_like_error = cumulative_integral_error_from_top(height_m, pressure_like_integrand_error, ref_index)
    temperature_error = np.sqrt((pressure_like_error / density) ** 2 + (temperature * density_error / density) ** 2)
    temperature[(temperature < 100.0) | (temperature > 400.0)] = np.nan
    temperature_error[~np.isfinite(temperature)] = np.nan

    return height_m, temperature, density, snr, relative_detection_error, density_error, temperature_error


def write_csv(
    path: Path,
    height_m: np.ndarray,
    temp_k: np.ndarray,
    density_m3: np.ndarray,
    snr: np.ndarray,
    relative_error: np.ndarray,
    density_error_m3: np.ndarray,
    temperature_error_k: np.ndarray,
) -> None:
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "height_km",
                "temperature_K",
                "density_m-3",
                "snr",
                "relative_detection_error",
                "density_error_m-3",
                "temperature_error_K",
            ]
        )
        for row in zip(height_m / 1000.0, temp_k, density_m3, snr, relative_error, density_error_m3, temperature_error_k):
            writer.writerow(
                [
                    f"{row[0]:.6f}",
                    f"{row[1]:.6g}",
                    f"{row[2]:.6e}",
                    f"{row[3]:.6g}",
                    f"{row[4]:.6g}",
                    f"{row[5]:.6e}",
                    f"{row[6]:.6g}",
                ]
            )


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Rayleigh lidar temperature retrieval from photon-count TXT files.")
    parser.add_argument("input", type=Path, help="A TXT file or a directory containing TXT files.")
    parser.add_argument("-o", "--output-dir", type=Path, default=Path("rayleigh_output"), help="Output directory.")
    parser.add_argument("--channel", type=int, required=True, help="1-based photon-count data column used for retrieval.")
    parser.add_argument("--window-minutes", type=float, default=30.0, help="Temporal accumulation window.")
    parser.add_argument("--step-minutes", type=float, default=15.0, help="Temporal step between windows.")
    parser.add_argument(
        "--file-minutes",
        type=float,
        default=None,
        help="Duration represented by one TXT file. Default is inferred from filename timestamps, shots/repetition rate, or 1 minute.",
    )
    parser.add_argument("--min-files", type=int, default=None, help="Minimum files required in one window. Default equals window/file duration.")
    parser.add_argument("--vertical-resolution-m", type=float, default=225.0, help="Vertical accumulation resolution.")
    parser.add_argument("--min-height-km", type=float, default=20.0, help="Do not retrieve below this height.")
    parser.add_argument("--reference-height-km", type=float, default=60.0, help="Density and temperature normalization height.")
    parser.add_argument("--background-bins", type=int, default=50, help="Number of top vertically-binned bins used as background.")
    parser.add_argument("--ref-average-bins", type=int, default=3, help="Bins averaged around reference height.")
    parser.add_argument("--model-atmosphere", type=Path, default=None, help="Optional CSV/TXT: height, temperature, pressure, [number_density].")
    parser.add_argument("--rayleigh-cross-section-m2", type=float, default=3.5e-30, help="Molecular extinction cross section; set 0 to disable transmission correction.")
    parser.add_argument(
        "--input-units",
        choices=["licel_mhz", "counts"],
        default="licel_mhz",
        help="Licel photon-counting files are usually normalized count rates in MHz. Use counts only for raw photon counts.",
    )
    parser.add_argument("--sampling-rate-mhz", type=float, default=40.0, help="Photon-counting sampling rate used to convert Licel MHz values to counts.")
    parser.add_argument("--shots-per-file", type=float, default=None, help="Override Total Shots in file headers, or provide it when headers are missing.")
    parser.add_argument(
        "--laser-repetition-rate-hz",
        type=float,
        default=None,
        help="Optional laser repetition rate. Used only to infer file duration when --file-minutes is not set and timestamps are unavailable.",
    )
    return parser


def main() -> None:
    args = build_arg_parser().parse_args()
    photon_files = load_photon_files(args.input, shots_override=args.shots_per_file)
    atmosphere = load_atmosphere(args.model_atmosphere)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    file_minutes = infer_file_minutes(
        photon_files,
        explicit_file_minutes=args.file_minutes,
        laser_repetition_rate_hz=args.laser_repetition_rate_hz,
    )
    min_files = args.min_files
    if min_files is None:
        min_files = max(1, int(math.ceil(args.window_minutes / file_minutes)))

    start = photon_files[0].time
    last = photon_files[-1].time
    window = timedelta(minutes=args.window_minutes)
    step = timedelta(minutes=args.step_minutes)
    channel_index0 = args.channel - 1
    made = 0

    while start <= last:
        end = start + window
        members = [item for item in photon_files if start <= item.time < end]
        if len(members) >= min_files:
            height_m, temp_k, density_m3, snr, relative_error, density_error_m3, temperature_error_k = retrieve_window(
                members,
                channel_index0=channel_index0,
                vertical_resolution_m=args.vertical_resolution_m,
                min_height_m=args.min_height_km * 1000.0,
                reference_height_m=args.reference_height_km * 1000.0,
                background_bins=args.background_bins,
                ref_average_bins=args.ref_average_bins,
                atm=atmosphere,
                rayleigh_cross_section_m2=args.rayleigh_cross_section_m2,
                input_units=args.input_units,
                sampling_rate_mhz=args.sampling_rate_mhz,
            )
            name = f"rayleigh_{start:%Y%m%d%H%M%S}_{end:%Y%m%d%H%M%S}_ch{args.channel}.csv"
            write_csv(
                args.output_dir / name,
                height_m,
                temp_k,
                density_m3,
                snr,
                relative_error,
                density_error_m3,
                temperature_error_k,
            )
            made += 1
        start += step

    if made == 0:
        raise SystemExit("No output windows were produced. Lower --min-files or check file timestamps.")
    print(f"Done. Wrote {made} CSV file(s) to {args.output_dir}")
    print(f"File duration used for min-files inference: {file_minutes:.6g} minute(s)")


if __name__ == "__main__":
    main()
