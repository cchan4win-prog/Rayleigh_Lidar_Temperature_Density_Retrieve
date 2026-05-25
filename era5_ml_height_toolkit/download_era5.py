#!/usr/bin/env python3
"""Example CDS API requests for ERA5 model-level height inputs.

Edit the date range, area, grid, and target file paths before running.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import cdsapi


# =============================================================================
# User configuration
# =============================================================================
# Fill these values in your editor/IDE, then run this file directly.
# If command-line arguments are provided, they override this configuration.

DATE_RANGE = "2014-09-01/to/2014-11-01"
AREA = "39/112/38/113"  # North/West/South/East. Use None for global.
GRID = "1/1"
TQ_OUT = r"C:\JOBS\era5\2014\era5_tq_ml_201409-201411.nc"
SURFACE_OUT = r"C:\JOBS\era5\2014\era5_z_lnsp_201409-201411.nc"


def retrieve_model_level_tq(
    client: cdsapi.Client,
    date_range: str,
    target: str | Path,
    area: str | None = None,
    grid: str = "1/1",
) -> None:
    """Download temperature and specific humidity on all ERA5 model levels."""
    request = {
        "class": "ea",
        "expver": "1",
        "stream": "oper",
        "type": "an",
        "levtype": "ml",
        "levelist": "1/to/137",
        "param": "130/133",
        "grid": grid,
        "data_format": "netcdf",
        "date": date_range,
        "time": "00/to/23/by/1",
    }
    if area:
        request["area"] = area

    client.retrieve("reanalysis-era5-complete", request, str(target))


def retrieve_surface_z_lnsp(
    client: cdsapi.Client,
    date_range: str,
    target: str | Path,
    area: str | None = None,
    grid: str = "1/1",
) -> None:
    """Download surface geopotential and log surface pressure.

    For ERA5 model-level data, param 129 and 152 are requested from model
    level 1, following the usual ECMWF model-level workflow.
    """
    request = {
        "class": "ea",
        "expver": "1",
        "stream": "oper",
        "type": "an",
        "levtype": "ml",
        "levelist": "1",
        "param": "129/152",
        "grid": grid,
        "data_format": "netcdf",
        "date": date_range,
        "time": "00/to/23/by/1",
    }
    if area:
        request["area"] = area

    client.retrieve("reanalysis-era5-complete", request, str(target))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download ERA5 inputs needed for model-level height conversion."
    )
    parser.add_argument(
        "--date",
        required=True,
        help="MARS date range, for example 2014-09-01/to/2014-11-01.",
    )
    parser.add_argument(
        "--area",
        default=None,
        help="Optional area as North/West/South/East, for example 39/112/38/113.",
    )
    parser.add_argument("--grid", default="1/1", help="Output grid, default: 1/1.")
    parser.add_argument("--tq-out", required=True, help="Output NetCDF for t and q.")
    parser.add_argument(
        "--surface-out", required=True, help="Output NetCDF for z and lnsp."
    )
    return parser.parse_args()


def main() -> None:
    import sys

    client = cdsapi.Client()
    if len(sys.argv) == 1:
        retrieve_model_level_tq(
            client=client,
            date_range=DATE_RANGE,
            target=TQ_OUT,
            area=AREA,
            grid=GRID,
        )
        retrieve_surface_z_lnsp(
            client=client,
            date_range=DATE_RANGE,
            target=SURFACE_OUT,
            area=AREA,
            grid=GRID,
        )
        return

    args = parse_args()

    retrieve_model_level_tq(
        client=client,
        date_range=args.date,
        target=args.tq_out,
        area=args.area,
        grid=args.grid,
    )
    retrieve_surface_z_lnsp(
        client=client,
        date_range=args.date,
        target=args.surface_out,
        area=args.area,
        grid=args.grid,
    )


if __name__ == "__main__":
    main()
