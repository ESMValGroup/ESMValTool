"""Plot monthly climatologies for Indian Ocean CMIP diagnostics."""
import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from basic_functions import (
    get_provenance_record,
    load_and_update_dict,
)

from esmvaltool.diag_scripts.shared import (
    group_metadata,
    run_diagnostic,
    save_figure,
)

logger = logging.getLogger(Path(__file__).stem)
logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[logging.StreamHandler()],
)

N_MONTHS = 12


def _monthly_values(cube, dataset):
    """Return a 12-element array indexed by month (Jan=0), NaN if missing."""
    values = np.ma.filled(np.ma.asarray(cube.data, dtype=float), np.nan)
    values = values.squeeze()
    months = cube.coord("month_number").points.astype(int)
    if values.shape != months.shape:
        logger.warning(
            "Skipping %s: expected 1D monthly data, got shape %s.",
            dataset,
            values.shape,
        )
        return None

    monthly = np.full(N_MONTHS, np.nan)
    monthly[months - 1] = values
    return monthly


def _plot_monthly_series(
    cfg,
    series_items,
    title,
    y_title,
    output_basename,
    input_filenames,
):
    """Render a monthly series figure and save it."""
    month_labels = [
        "Jan",
        "Feb",
        "Mar",
        "Apr",
        "May",
        "Jun",
        "Jul",
        "Aug",
        "Sep",
        "Oct",
        "Nov",
        "Dec",
    ]
    obs_datasets = {"ERA5", "NCEP", "HadISST", "EN4"}
    common_x = np.arange(N_MONTHS)

    if not series_items:
        logger.warning("No monthly series for %s; not saved.", output_basename)
        return

    plt.figure(figsize=(10, 5))
    highlight_colors = [
        "tab:orange",
        "tab:red",
        "tab:green",
        "tab:brown",
        "tab:pink",
        "tab:olive",
        "tab:gray",
    ]
    highlight_idx = 0
    multimodel_profiles = []

    for item in series_items:
        dataset = item["dataset"]
        values = item["values"]
        if dataset not in obs_datasets:
            multimodel_profiles.append(values)

        if dataset in obs_datasets:
            color = "black"
            linewidth = 2.5
            alpha = 1.0
        elif dataset in cfg.get("highlight_datasets", []):
            color = highlight_colors[highlight_idx % len(highlight_colors)]
            highlight_idx += 1
            linewidth = 1.2
            alpha = 0.6
        else:
            continue

        plt.plot(
            common_x,
            values,
            label=dataset,
            color=color,
            linewidth=linewidth,
            alpha=alpha,
        )

    if multimodel_profiles:
        # Statistics use only the models available in each month.
        profiles = np.asarray(multimodel_profiles, dtype=float)
        multimodel_median = np.nanmedian(profiles, axis=0)
        q1 = np.nanpercentile(profiles, 25, axis=0)
        q3 = np.nanpercentile(profiles, 75, axis=0)

        plt.fill_between(
            common_x,
            q1,
            q3,
            color="tab:blue",
            alpha=0.2,
            linewidth=0,
            label="Multimodel IQR",
        )

        plt.plot(
            common_x,
            multimodel_median,
            label="Multimodel median",
            color="tab:blue",
            linewidth=3,
        )

    plt.xlim(-0.5, N_MONTHS - 0.5)
    plt.xticks(common_x, month_labels)
    plt.xlabel("Month", fontsize=12)
    plt.ylabel(y_title, fontsize=12)
    plt.title(title, fontsize=14)
    plt.legend(bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.grid()
    plt.tight_layout()

    provenance_record = get_provenance_record(
        f"{title}: monthly seasonal cycle for each dataset with the "
        "multi-model median.",
        input_filenames,
        statistics=["clim", "median"],
        plot_types=["seas"],
    )
    save_figure(output_basename, provenance_record, cfg)
    logger.info("Monthly plot saved: %s", output_basename)
    plt.close()


def plot_ts(cfg, plot_dict, title, y_title, output_basename):
    """Plot monthly values for all datasets in a single figure."""
    logger.info("Plotting monthly timeseries")
    input_filenames = set()
    series_items = []

    for dataset, dict_info in plot_dict.items():
        cube = dict_info["cube"]
        file = dict_info["filename"]
        input_filenames.update(file if isinstance(file, list) else [file])

        values = _monthly_values(cube, dataset)
        if values is None:
            continue

        series_items.append({"dataset": dataset, "values": values})

    _plot_monthly_series(
        cfg,
        series_items,
        title,
        y_title,
        output_basename,
        input_filenames,
    )


def plot_ts_gradient(
    cfg, plot_dict_west, plot_dict_east, title, y_title, output_basename,
):
    """Plot monthly gradient (west-east) for all datasets."""
    logger.info("Plotting monthly gradient timeseries")
    input_filenames = set()
    series_items = []

    # Compute gradient for each dataset
    for dataset in plot_dict_west:
        if dataset not in plot_dict_east:
            logger.warning(
                "Dataset %s not found in east dict, skipping gradient.",
                dataset,
            )
            continue

        dict_info_west = plot_dict_west[dataset]
        dict_info_east = plot_dict_east[dataset]

        cube_west = dict_info_west["cube"]
        cube_east = dict_info_east["cube"]
        file_west = dict_info_west["filename"]
        file_east = dict_info_east["filename"]

        input_filenames.update(
            file_west if isinstance(file_west, list) else [file_west],
        )
        input_filenames.update(
            file_east if isinstance(file_east, list) else [file_east],
        )

        values_west = _monthly_values(cube_west, dataset)
        values_east = _monthly_values(cube_east, dataset)
        if values_west is None or values_east is None:
            continue

        # Both are month-indexed, so a month missing from either is a gap.
        series_items.append(
            {"dataset": dataset, "values": values_west - values_east},
        )

    _plot_monthly_series(
        cfg,
        series_items,
        title,
        y_title,
        output_basename,
        input_filenames,
    )
    logger.info("Monthly gradient plot saved: %s", output_basename)


def main(cfg):
    """Plot monthly climatologies for multiple datasets and observations."""
    input_data = cfg["input_data"].values()
    grouped_data = group_metadata(input_data, "dataset")
    (
        ceio_wind_monthly,
        east_sst_monthly,
        west_sst_monthly,
        east_pr_monthly,
        west_pr_monthly,
    ) = {}, {}, {}, {}, {}
    for group_md in grouped_data.values():
        load_and_update_dict(group_md, "ceio_wind_monthly", ceio_wind_monthly)
        load_and_update_dict(group_md, "east_sst_monthly", east_sst_monthly)
        load_and_update_dict(group_md, "west_sst_monthly", west_sst_monthly)
        load_and_update_dict(group_md, "east_pr_monthly", east_pr_monthly)
        load_and_update_dict(group_md, "west_pr_monthly", west_pr_monthly)

    # Plot results for all datasets
    plot_ts(
        cfg,
        ceio_wind_monthly,
        "Monthly climatological 1000-hPa zonal wind in CEIO (70°-90°E, 5°S-5°N)",
        "Zonal wind speed / m $\\mathregular{s^{-1}}$",
        "ceio_winds_monthly",
    )
    plot_ts(
        cfg,
        east_sst_monthly,
        "Monthly climatological SST in the EEIO (90°-110°E, 10°S-0°N)",
        "SST / $^\\circ$C",
        "east_sst_monthly",
    )
    plot_ts(
        cfg,
        west_sst_monthly,
        "Monthly climatological SST in the WEIO (50°-70°E, 10°S-10°N)",
        "SST / $^\\circ$C",
        "west_sst_monthly",
    )
    plot_ts(
        cfg,
        east_pr_monthly,
        "Monthly climatological precipitation in the EEIO (90°-110°E, 10°S-0°N)",
        "Precipitation / mm day$^{-1}$",
        "east_pr_monthly",
    )
    plot_ts(
        cfg,
        west_pr_monthly,
        "Monthly climatological precipitation in the WEIO (50°-70°E, 10°S-10°N)",
        "Precipitation / mm day$^{-1}$",
        "west_pr_monthly",
    )

    # Plot gradients (west - east)
    plot_ts_gradient(
        cfg,
        west_sst_monthly,
        east_sst_monthly,
        "Monthly SST gradient (WEIO - EEIO)",
        "SST gradient / $^\\circ$C",
        "sst_gradient_monthly",
    )
    plot_ts_gradient(
        cfg,
        west_pr_monthly,
        east_pr_monthly,
        "Monthly precipitation gradient (WEIO - EEIO)",
        "Precipitation gradient / mm day$^{-1}$",
        "pr_gradient_monthly",
    )


if __name__ == "__main__":
    with run_diagnostic() as config:
        main(config)
