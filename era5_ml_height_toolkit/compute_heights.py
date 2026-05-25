#!/usr/bin/env python3
"""Compute ERA5 L137 model-level heights with a low memory footprint."""

from __future__ import annotations

import argparse
import os
import sys
import unicodedata
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    import netCDF4 as nc


# =============================================================================
# User configuration
# =============================================================================
# Fill these paths in your editor/IDE, then run this file directly.
# If command-line arguments are provided, they override this configuration.

T_FILE = r"C:\JOBS\era5\2014\201409-201411utv.nc"
Q_FILE = r"C:\JOBS\era5\2014\201409-201411utv.nc"
LNSP_FILE = r"C:\JOBS\era5\2014\152\201409-201411-152.nc"
Z_FILE = r"C:\JOBS\era5\2014\152\201409-201411-152.nc"
OUT_FILE = r"C:\JOBS\era5\2014\era5_real_heights_201409-201411.nc"

# NetCDF variable names. ERA5 NetCDF files usually use these defaults.
T_VAR = "t"
Q_VAR = "q"
LNSP_VAR = "lnsp"
Z_VAR = "z"

# Set USE_Q = False to use dry-air approximation q = 0.
USE_Q = True

# Number of time steps processed at once. Reduce it if memory is limited.
CHUNK_TIME = 10


A_HALF = np.array(
    [
        0.000000,
        2.000365,
        3.102241,
        4.666084,
        6.827977,
        9.746966,
        13.605424,
        18.608931,
        24.985718,
        32.985710,
        42.879242,
        54.955463,
        69.520576,
        86.895882,
        107.415741,
        131.425507,
        159.279404,
        191.338562,
        227.968948,
        269.539581,
        316.420746,
        368.982361,
        427.592499,
        492.616028,
        564.413452,
        643.339905,
        729.744141,
        823.967834,
        926.344910,
        1037.201172,
        1156.853638,
        1285.610352,
        1423.770142,
        1571.622925,
        1729.448975,
        1897.519287,
        2076.095947,
        2265.431641,
        2465.770508,
        2677.348145,
        2900.391357,
        3135.119385,
        3381.743652,
        3640.468262,
        3911.490479,
        4194.930664,
        4490.817383,
        4799.149414,
        5119.895020,
        5452.990723,
        5798.344727,
        6156.074219,
        6526.946777,
        6911.870605,
        7311.869141,
        7727.412109,
        8159.354004,
        8608.525391,
        9076.400391,
        9562.682617,
        10065.978516,
        10584.631836,
        11116.662109,
        11660.067383,
        12211.547852,
        12766.873047,
        13324.668945,
        13881.331055,
        14432.139648,
        14975.615234,
        15508.256836,
        16026.115234,
        16527.322266,
        17008.789063,
        17467.613281,
        17901.621094,
        18308.433594,
        18685.718750,
        19031.289063,
        19343.511719,
        19620.042969,
        19859.390625,
        20059.931641,
        20219.664063,
        20337.863281,
        20412.308594,
        20442.078125,
        20425.718750,
        20361.816406,
        20249.511719,
        20087.085938,
        19874.025391,
        19608.572266,
        19290.226563,
        18917.460938,
        18489.707031,
        18006.925781,
        17471.839844,
        16888.687500,
        16262.046875,
        15596.695313,
        14898.453125,
        14173.324219,
        13427.769531,
        12668.257813,
        11901.339844,
        11133.304688,
        10370.175781,
        9617.515625,
        8880.453125,
        8163.375000,
        7470.343750,
        6804.421875,
        6168.531250,
        5564.382813,
        4993.796875,
        4457.375000,
        3955.960938,
        3489.234375,
        3057.265625,
        2659.140625,
        2294.242188,
        1961.500000,
        1659.476563,
        1387.546875,
        1143.250000,
        926.507813,
        734.992188,
        568.062500,
        424.414063,
        302.476563,
        202.484375,
        122.101563,
        62.781250,
        22.835938,
        3.757813,
        0.000000,
        0.000000,
    ],
    dtype=np.float32,
)

B_HALF = np.array(
    [
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000000,
        0.000007,
        0.000024,
        0.000059,
        0.000112,
        0.000199,
        0.000340,
        0.000562,
        0.000890,
        0.001353,
        0.001992,
        0.002857,
        0.003971,
        0.005378,
        0.007133,
        0.009261,
        0.011806,
        0.014816,
        0.018318,
        0.022355,
        0.026964,
        0.032176,
        0.038026,
        0.044548,
        0.051773,
        0.059728,
        0.068448,
        0.077958,
        0.088286,
        0.099462,
        0.111505,
        0.124448,
        0.138313,
        0.153125,
        0.168910,
        0.185689,
        0.203491,
        0.222333,
        0.242244,
        0.263242,
        0.285354,
        0.308598,
        0.332939,
        0.358254,
        0.384363,
        0.411125,
        0.438391,
        0.466003,
        0.493800,
        0.521619,
        0.549301,
        0.576692,
        0.603648,
        0.630036,
        0.655736,
        0.680643,
        0.704669,
        0.727739,
        0.749797,
        0.770798,
        0.790717,
        0.809536,
        0.827256,
        0.843881,
        0.859432,
        0.873929,
        0.887408,
        0.899900,
        0.911448,
        0.922096,
        0.931881,
        0.940860,
        0.949064,
        0.956550,
        0.963352,
        0.969513,
        0.975078,
        0.980072,
        0.984542,
        0.988500,
        0.991984,
        0.995003,
        0.997630,
        1.000000,
    ],
    dtype=np.float32,
)

R_D = np.float32(287.058)
G_0 = np.float32(9.80665)
R_EARTH = np.float32(6.371e6)
TOP_PRESSURE_SAFE = np.float32(0.1)


def clean_path(path: str) -> str:
    """Remove invisible Unicode characters that sometimes enter copied paths."""
    bad_chars = "\u202a\u202b\u202c\u202d\u202e\u200e\u200f\u200b\u200c\u200d\ufeff"
    for char in bad_chars:
        path = path.replace(char, "")
    path = "".join(
        char
        for char in path
        if (
            unicodedata.category(char) not in ("Cc", "Cf", "Cs", "Co", "Cn")
            or char in (" ", "\t", "\n", "\r")
        )
    )
    return path.strip()


def first_existing_var(dataset: "nc.Dataset", names: tuple[str, ...]) -> str:
    for name in names:
        if name in dataset.variables:
            return name
    raise KeyError(f"None of {names} found. Available: {list(dataset.variables)}")


def squeeze_surface_field(data: np.ndarray) -> np.ndarray:
    """Convert possible (time, 1, lat, lon) fields to (time, lat, lon)."""
    while data.ndim > 3 and data.shape[1] == 1:
        data = np.squeeze(data, axis=1)
    if data.ndim != 3:
        raise ValueError(f"Expected a 3-D surface field after squeezing, got {data.shape}")
    return data


def process_chunk(
    t: np.ndarray,
    q: np.ndarray | None,
    lnsp: np.ndarray,
    z_surf: np.ndarray,
) -> dict[str, np.ndarray]:
    """Process one time chunk.

    Parameters
    ----------
    t, q
        Arrays with shape ``(time, 137, latitude, longitude)`` in ERA5 native
        order, where level 1 is at the top and level 137 is near the surface.
    lnsp, z_surf
        Surface fields with shape ``(time, latitude, longitude)``. ``z_surf``
        is surface geopotential in ``m2 s-2``.
    """
    nt, nlev, nlat, nlon = t.shape
    if nlev != 137:
        raise ValueError(f"Expected 137 model levels, got {nlev}")
    if A_HALF.size != nlev + 1 or B_HALF.size != nlev + 1:
        raise ValueError("Half-level coefficient arrays do not match model levels")

    t_rev = t[:, ::-1, :, :]
    if q is None:
        q_rev = np.zeros_like(t_rev, dtype=np.float32)
    else:
        q_rev = q[:, ::-1, :, :]
        np.clip(q_rev, 0.0, 0.05, out=q_rev)

    a_rev = A_HALF[::-1]
    b_rev = B_HALF[::-1]
    sp = np.exp(lnsp, dtype=np.float32)

    p_half_rev = a_rev[:, None, None, None] + b_rev[:, None, None, None] * sp
    p_half_rev = np.maximum(p_half_rev, 0.0).astype(np.float32, copy=False)

    tv_rev = t_rev * (1.0 + np.float32(0.608) * q_rev)
    del t_rev, q_rev

    phi_half_rev = np.empty((138, nt, nlat, nlon), dtype=np.float32)
    phi_half_rev[0] = z_surf

    for k in range(1, 138):
        p_lower = p_half_rev[k - 1]
        p_upper = p_half_rev[k]
        p_upper_safe = np.where(p_upper > 0.0, p_upper, TOP_PRESSURE_SAFE)
        dphi = R_D * tv_rev[:, k - 1, :, :] * np.log(p_lower / p_upper_safe)
        phi_half_rev[k] = phi_half_rev[k - 1] + dphi

    phi_full_rev = np.empty((nt, nlev, nlat, nlon), dtype=np.float32)
    p_full_rev = np.empty((nt, nlev, nlat, nlon), dtype=np.float32)

    for j in range(nlev):
        p_lower = p_half_rev[j]
        p_upper = p_half_rev[j + 1]
        dp = p_lower - p_upper

        is_top_layer = p_upper <= 0.0
        p_upper_safe = np.where(is_top_layer, TOP_PRESSURE_SAFE, p_upper)
        dp_safe = np.where(dp > 0.0, dp, TOP_PRESSURE_SAFE)

        alpha = 1.0 - (p_upper_safe / dp_safe) * np.log(p_lower / p_upper_safe)
        alpha = np.where(is_top_layer, np.log(2.0), alpha)

        phi_full_rev[:, j, :, :] = phi_half_rev[j] + alpha * R_D * tv_rev[:, j, :, :]
        p_full_rev[:, j, :, :] = 0.5 * (p_lower + p_upper)

    phi_full = phi_full_rev[:, ::-1, :, :]
    p_full = p_full_rev[:, ::-1, :, :]

    z_full = phi_full / G_0
    h_full = (R_EARTH * z_full) / (R_EARTH - z_full)

    return {
        "p_full": p_full.astype(np.float32, copy=False),
        "z_full": z_full.astype(np.float32, copy=False),
        "h_full": h_full.astype(np.float32, copy=False),
    }


def compute_ml_heights_chunked(
    t_file: str,
    lnsp_file: str,
    z_file: str,
    output_file: str,
    q_file: str | None = None,
    t_var: str = "t",
    q_var: str = "q",
    lnsp_var: str = "lnsp",
    z_var: str = "z",
    chunk_time: int = 10,
) -> None:
    """Compute ERA5 model-level heights and write a NetCDF output file."""
    try:
        import netCDF4 as nc
    except ImportError as exc:
        raise ImportError(
            "netCDF4 is required for file I/O. Install dependencies with "
            "`pip install -r requirements.txt`."
        ) from exc

    t_file = clean_path(t_file)
    q_file = clean_path(q_file) if q_file else None
    lnsp_file = clean_path(lnsp_file)
    z_file = clean_path(z_file)
    output_file = clean_path(output_file)

    print("[INFO] Opening input files...")
    ds_t = nc.Dataset(t_file, "r")
    ds_q = nc.Dataset(q_file, "r") if q_file else None
    ds_lnsp = nc.Dataset(lnsp_file, "r")
    ds_z = nc.Dataset(z_file, "r")

    try:
        time_name = first_existing_var(ds_t, ("valid_time", "time"))
        lat_name = first_existing_var(ds_t, ("latitude", "lat"))
        lon_name = first_existing_var(ds_t, ("longitude", "lon"))
        level_name = first_existing_var(ds_t, ("model_level", "level"))

        time = ds_t.variables[time_name][:]
        lat = ds_t.variables[lat_name][:]
        lon = ds_t.variables[lon_name][:]
        level = ds_t.variables[level_name][:]
        nt, nlev, nlat, nlon = len(time), len(level), len(lat), len(lon)

        if nlev != 137:
            raise ValueError(f"Expected ERA5 L137 input, got {nlev} levels")

        print(f"[INFO] Dimensions: time={nt}, level={nlev}, lat={nlat}, lon={nlon}")
        print(f"[INFO] Processing in chunks of {chunk_time} time steps...")

        if os.path.exists(output_file):
            os.remove(output_file)
        ds_out = nc.Dataset(output_file, "w", format="NETCDF4")
        try:
            ds_out.createDimension(time_name, nt)
            ds_out.createDimension(level_name, nlev)
            ds_out.createDimension(lat_name, nlat)
            ds_out.createDimension(lon_name, nlon)

            t_coord = ds_out.createVariable(time_name, "f8", (time_name,))
            t_coord[:] = time
            for attr in ("units", "calendar", "standard_name", "long_name"):
                if hasattr(ds_t.variables[time_name], attr):
                    setattr(t_coord, attr, getattr(ds_t.variables[time_name], attr))

            lev_coord = ds_out.createVariable(level_name, "i4", (level_name,))
            lev_coord[:] = level
            lev_coord.units = "1"
            lev_coord.long_name = "ERA5 model level (1=top, 137=bottom)"

            lat_coord = ds_out.createVariable(lat_name, "f4", (lat_name,))
            lat_coord[:] = lat
            lat_coord.units = getattr(ds_t.variables[lat_name], "units", "degrees_north")

            lon_coord = ds_out.createVariable(lon_name, "f4", (lon_name,))
            lon_coord[:] = lon
            lon_coord.units = getattr(ds_t.variables[lon_name], "units", "degrees_east")

            dims = (time_name, level_name, lat_name, lon_name)
            chunks = (1, 1, nlat, nlon)
            p_var = ds_out.createVariable(
                "p_full", "f4", dims, zlib=True, complevel=4, chunksizes=chunks
            )
            p_var.units = "Pa"
            p_var.long_name = "pressure on full model levels"

            z_var_out = ds_out.createVariable(
                "z_full", "f4", dims, zlib=True, complevel=4, chunksizes=chunks
            )
            z_var_out.units = "m"
            z_var_out.long_name = "geopotential height on full model levels"

            h_var = ds_out.createVariable(
                "h_full", "f4", dims, zlib=True, complevel=4, chunksizes=chunks
            )
            h_var.units = "m"
            h_var.long_name = "geometric height on full model levels"

            ds_out.description = "ERA5 L137 model-level heights"
            ds_out.method = (
                "Hydrostatic integration from surface geopotential using virtual "
                "temperature and half-level pressure A/B coefficients. Top-level "
                "alpha uses ln(2)."
            )

            n_chunks = (nt + chunk_time - 1) // chunk_time
            for idx in range(n_chunks):
                t_start = idx * chunk_time
                t_end = min((idx + 1) * chunk_time, nt)
                print(f"[INFO] Chunk {idx + 1}/{n_chunks}: {t_start} -> {t_end - 1}")

                t_chunk = np.array(
                    ds_t.variables[t_var][t_start:t_end, :, :, :], dtype=np.float32
                )
                q_chunk = None
                if ds_q is not None:
                    q_chunk = np.array(
                        ds_q.variables[q_var][t_start:t_end, :, :, :],
                        dtype=np.float32,
                    )
                lnsp_chunk = np.array(
                    ds_lnsp.variables[lnsp_var][t_start:t_end, ...], dtype=np.float32
                )
                z_chunk = np.array(
                    ds_z.variables[z_var][t_start:t_end, ...], dtype=np.float32
                )

                lnsp_chunk = squeeze_surface_field(lnsp_chunk)
                z_chunk = squeeze_surface_field(z_chunk)

                result = process_chunk(t_chunk, q_chunk, lnsp_chunk, z_chunk)
                p_var[t_start:t_end, :, :, :] = result["p_full"]
                z_var_out[t_start:t_end, :, :, :] = result["z_full"]
                h_var[t_start:t_end, :, :, :] = result["h_full"]

                del t_chunk, q_chunk, lnsp_chunk, z_chunk, result
        finally:
            ds_out.close()
    finally:
        ds_t.close()
        if ds_q is not None:
            ds_q.close()
        ds_lnsp.close()
        ds_z.close()

    print(f"[INFO] Finished. Output saved to: {output_file}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compute pressure, geopotential height, and geometric height on ERA5 L137 model levels."
    )
    parser.add_argument("--t-file", required=True, help="NetCDF file containing temperature t.")
    parser.add_argument("--q-file", default=None, help="NetCDF file containing specific humidity q.")
    parser.add_argument("--lnsp-file", required=True, help="NetCDF file containing lnsp.")
    parser.add_argument("--z-file", required=True, help="NetCDF file containing surface geopotential z.")
    parser.add_argument("--out-file", required=True, help="Output NetCDF file.")
    parser.add_argument("--t-var", default="t", help="Temperature variable name.")
    parser.add_argument("--q-var", default="q", help="Specific humidity variable name.")
    parser.add_argument("--lnsp-var", default="lnsp", help="Log surface pressure variable name.")
    parser.add_argument("--z-var", default="z", help="Surface geopotential variable name.")
    parser.add_argument("--chunk-time", type=int, default=10, help="Time steps per chunk.")
    parser.add_argument(
        "--no-q",
        action="store_true",
        help="Use dry-air approximation q=0 and ignore --q-file.",
    )
    return parser.parse_args()


def run_from_user_config() -> None:
    q_file = Q_FILE if USE_Q else None
    compute_ml_heights_chunked(
        t_file=T_FILE,
        q_file=q_file,
        lnsp_file=LNSP_FILE,
        z_file=Z_FILE,
        output_file=OUT_FILE,
        t_var=T_VAR,
        q_var=Q_VAR,
        lnsp_var=LNSP_VAR,
        z_var=Z_VAR,
        chunk_time=CHUNK_TIME,
    )


def main() -> None:
    if len(sys.argv) == 1:
        run_from_user_config()
        return

    args = parse_args()
    q_file = None if args.no_q else args.q_file
    if q_file is None and not args.no_q:
        raise SystemExit("Provide --q-file, or pass --no-q to use the dry-air approximation.")

    compute_ml_heights_chunked(
        t_file=args.t_file,
        q_file=q_file,
        lnsp_file=args.lnsp_file,
        z_file=args.z_file,
        output_file=args.out_file,
        t_var=args.t_var,
        q_var=args.q_var,
        lnsp_var=args.lnsp_var,
        z_var=args.z_var,
        chunk_time=args.chunk_time,
    )


if __name__ == "__main__":
    main()
