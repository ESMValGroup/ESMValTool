"""Diagnostic script identifying extreme precipitation events.

Calculates climatological monthly percentiles of daily precipitation
and masks values that do not exceed the corresponding monthly threshold.
"""

import logging
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import dask.array as da
import iris
import numpy as np
from esmvalcore.preprocessor import climate_statistics
from iris.cube import CubeList

from esmvaltool.diag_scripts.shared import (
    group_metadata,
    run_diagnostic,
)

logger = logging.getLogger(Path(__file__).stem)

DEFAULT_PERCENTILE = 80


def get_provenance_record(
    caption: str,
    ancestor_files: Sequence[str],
) -> dict[str, Any]:
    """Create a provenance record."""
    return {
        "caption": caption,
        "authors": ["lauer_axel"],
        "ancestors": ancestor_files,
    }


def calculate_monthly_percentile(
    precipitation,
    percentile: float = DEFAULT_PERCENTILE,
):
    """Calculate monthly precipitation percentile."""
    logger.info("percentile used = %d", percentile)
    threshold = climate_statistics(
        precipitation,
        operator="percentile",
        period="month",
        percent=percentile,
    )

    threshold.var_name = f"monthly_p{percentile}"
    threshold.long_name = f"Monthly {percentile}th percentile"

    return threshold


def get_month_indices(precipitation):
    """Return zero-based month indices for each timestep."""
    time_coord = precipitation.coord("time")

    dates = time_coord.units.num2date(time_coord.points)

    return np.fromiter(
        (date.month - 1 for date in dates),
        dtype=np.int32,
        count=len(dates),
    )


def as_dask_array(data, shape):
    """Convert data to a reasonably chunked Dask array."""
    if isinstance(data, da.Array):
        return data

    # If needed, chunk dimensions to limit memory consumption
    chunks = (
        min(shape[0], 100),
        min(shape[1], 1000),
        min(shape[2], 1000),
    )

    return da.from_array(data, chunks=chunks)


def apply_monthly_threshold(
    precipitation,
    threshold,
    percentile: float = DEFAULT_PERCENTILE,
):
    """Apply monthly thresholds using lazy Dask operations."""

    month_indices = get_month_indices(precipitation)

    # Access underlying data without forcing computation.
    precip_data = precipitation.core_data()
    threshold_data = threshold.core_data()

    # Convert to Dask arrays only when necessary.
    precip_data = as_dask_array(
        precip_data,
        precipitation.shape,
    )

    threshold_data = as_dask_array(
        threshold_data,
        threshold.shape,
    )

    # Select the appropriate monthly threshold for each timestep.
    threshold_daily = da.take(
        threshold_data,
        month_indices,
        axis=0,
    )

    # Mask values below or equal to the threshold.
    extreme_data = da.ma.masked_where(
        precip_data <= threshold_daily,
        precip_data,
    )

    # Preserve cube metadata without copying the underlying data.
    extreme_cube = precipitation.copy(data=extreme_data)

    extreme_cube.var_name = "extreme_precipitation"
    extreme_cube.long_name = (
        f"Daily precipitation exceeding monthly P{percentile}"
    )

    return extreme_cube


def main(cfg: dict[str, Any]) -> None:
    """Identify extreme precipitation events."""

    percentile = cfg.get("percentile", DEFAULT_PERCENTILE)

    output_dir = Path(cfg["work_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)

    input_data = group_metadata(
        cfg["input_data"].values(),
        "dataset",
    )

    for dataset, metadata in input_data.items():
        for entry in metadata:
            filename = entry.get("filename", "")
            var_name = entry.get("short_name", "")
            project = entry.get("project", "")
            exp = entry.get("exp", "")
            ensemble = entry.get("ensemble", "")
            startyear = entry.get("start_year", 0)
            endyear = entry.get("end_year", 0)

            logger.info("Processing %s (%s)", dataset, var_name)

            # Load daily data
            precipitation = iris.load_cube(
                filename,
                var_name,
            )

            logger.info(
                "Input shape: %s | dtype: %s | chunks: %s",
                precipitation.shape,
                precipitation.dtype,
                getattr(precipitation.core_data(), "chunks", None),
            )

            logger.info("calculating climatological monthly percentiles")

            # Calculate climatological monthly percentiles
            threshold = calculate_monthly_percentile(
                precipitation,
                percentile,
            )

            logger.info("applying thresholds to daily data")

            # Apply threshold to daily time series
            extreme_precip = apply_monthly_threshold(
                precipitation,
                threshold,
                percentile,
            )

            logger.info("saving results")

            # Save masked daily time series and monthly thresholds
            # use netCDF compression and chunking matching dask chunking
            output_file = (
                output_dir
                / f"{project}_{dataset}_{exp}_{ensemble}_{var_name}_p{percentile}_{startyear}-{endyear}.nc"
            )

            iris.save(
                CubeList(
                    [
                        extreme_precip,
                        threshold,
                    ]
                ),
                str(output_file),
                zlib=True,
                complevel=4,
                shuffle=True,
                chunksizes=tuple(
                    dim_chunks[0]
                    for dim_chunks in getattr(
                        extreme_precip.core_data(), "chunks", None
                    )
                ),
            )

            logger.info("Saved output: %s", output_file)


if __name__ == "__main__":
    with run_diagnostic() as config:
        main(config)
