"""Plot relationships among Indian Ocean climate diagnostics."""

import csv
import logging
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import iris
import matplotlib.pyplot as plt
import numpy as np
from basic_functions import (
    compute_cube_diff,
    compute_cube_skew,
    get_prefix,
    get_provenance_record,
    iso_depth_3d,
    load_and_update_dict,
    load_data,
    to_set,
)
from iris.coords import AuxCoord, DimCoord
from iris.cube import Cube
from matplotlib.colors import TwoSlopeNorm

from esmvaltool.diag_scripts.shared import (
    group_metadata,
    run_diagnostic,
    save_data,
    save_figure,
)

logger = logging.getLogger(Path(__file__).stem)
logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[logging.StreamHandler()],
)

OBS_ENTRIES = {
    "sst": ["HadISST"],
    "wind": ["NCEP", "ERA5"],
    "ocean": ["EN4", "SODA", "ORAS5"],
    "dmi": ["HadISST"],
}

BIAS_SCALING_DESCRIPTION = (
    "For each diagnostic, each model's signed bias is divided by the mean "
    "absolute bias (MAE) across available models. Zero means no bias; the "
    "sign gives bias direction; an absolute value of 1 means the model's "
    "bias magnitude equals the ensemble MAE. Values are relative to each "
    "diagnostic's ensemble and do not retain the original physical magnitude."
)

# Diagnostic boxes as (lon_min, lon_max, lat_min, lat_max), matching the
# extract_region settings in recipe_indian_ocean_cmip_evaluation.yml.
REGION_BOXES = {
    "WEIO": {"extent": (50, 70, -10, 10), "color": "tab:blue"},
    "EEIO": {"extent": (90, 110, -10, 0), "color": "tab:red"},
    "CEIO": {"extent": (70, 90, -5, 5), "color": "tab:green"},
    "SCTR": {
        "extent": (50, 70, -10, -5),
        "color": "tab:purple",
        "linestyle": "--",
    },
}


def as_scalar(cube, method="mean"):
    """Return a scalar float from a cube using a selected reduction method."""
    if method == "mean":
        if cube.ndim == 0:
            return float(cube.data)
        return float(cube.collapsed(cube.dim_coords, iris.analysis.MEAN).data)
    if method == "std":
        return float(cube.collapsed("time", iris.analysis.STD_DEV).data)
    if method == "raw":
        return float(cube.data)
    msg = f"Unsupported scalar reduction method: {method}"
    raise ValueError(msg)


def get_obs_dataset_name(data_dict, candidates):
    """Return the first obs dataset name in the dictionary."""
    if not data_dict:
        return None
    for candidate in candidates:
        if candidate in data_dict:
            return candidate
    return None


def save_scalar_bias(
    cfg,
    metric_key,
    dataset,
    value,
    ancestors,
    units="1",
    caption=None,
):
    """Store a scalar bias value as a cube using save_data.

    ``units`` should be the physical units of the compared quantity (for
    example degC for an SST bias) so the saved bias is self-describing.
    """
    cube = Cube(np.array(value), long_name=f"{metric_key} bias", units=units)
    save_name = f"bias_{metric_key}_{dataset}"
    provenance_record = get_provenance_record(
        caption or save_name,
        ancestors,
        statistics=["diff"],
    )
    save_data(save_name, provenance_record, cfg, cube)


def build_bias_table(cfg, diagnostics):
    """Build and save model-by-diagnostic bias matrix and plot a heatmap."""
    metric_names = [
        "CEIO zonal wind bias",
        "EEIO mean SST bias",
        "WEIO mean SST bias",
        "WEIO-EEIO SST gradient bias",
        "DMI standard deviation bias",
        "DMI skewness bias",
        "equatorial D20 tilt bias",
        "SCTR D20 bias",
    ]

    model_names = sorted(
        diagnostics.keys(),
        key=lambda model: (
            diagnostics[model].get("CEIO zonal wind bias", np.inf),
            diagnostics[model].get("EEIO mean SST bias", np.inf),
            model,
        ),
    )
    if not model_names:
        logger.warning(
            "No model diagnostics available for bias portrait plot.",
        )
        return

    matrix = np.full((len(model_names), len(metric_names)), np.nan)
    ancestors = set()

    for i, model in enumerate(model_names):
        model_vals = diagnostics[model]
        ancestors.update(model_vals.get("ancestors", set()))
        for j, metric in enumerate(metric_names):
            matrix[i, j] = model_vals.get(metric, np.nan)

    # Normalize each diagnostic by its ensemble mean absolute bias. This
    # retains the sign and assigns zero when every available model has zero
    # bias.
    scaled_matrix = np.full_like(matrix, np.nan, dtype=float)
    for j in range(matrix.shape[1]):
        col = matrix[:, j]
        valid = np.isfinite(col)
        if not np.any(valid):
            continue
        col_mae = np.mean(np.abs(col[valid]))
        if col_mae == 0:
            scaled_matrix[valid, j] = 0.0
        else:
            scaled_matrix[valid, j] = col[valid] / col_mae

    # Save a plain-text table for easy downstream use.
    table_path = Path(cfg["work_dir"]) / "iod_bias_portrait_table.csv"
    with table_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        model_column = (
            "model (values are signed bias / per-diagnostic mean absolute "
            "bias (MAE); 0 = no bias; |value| = 1 equals MAE)"
        )
        header = [model_column]
        header.extend(f"{metric} (bias / MAE)" for metric in metric_names)
        writer.writerow(header)
        for i, model in enumerate(model_names):
            values = [
                f"{scaled_matrix[i, j]:.6g}"
                if np.isfinite(scaled_matrix[i, j])
                else "nan"
                for j in range(scaled_matrix.shape[1])
            ]
            writer.writerow([model, *values])

    # Save scaled bias matrix as a cube.
    bias_cube = Cube(
        scaled_matrix,
        long_name=(
            "IOD signed model bias divided by per-diagnostic ensemble "
            "mean absolute bias"
        ),
        units="1",
        dim_coords_and_dims=[
            (
                DimCoord(np.arange(len(model_names)), long_name="model_index"),
                0,
            ),
            (
                DimCoord(
                    np.arange(len(metric_names)),
                    long_name="diagnostic_index",
                ),
                1,
            ),
        ],
    )
    bias_cube.attributes["normalization"] = BIAS_SCALING_DESCRIPTION

    bias_cube.add_aux_coord(
        AuxCoord(np.array(model_names), long_name="model_name"),
        0,
    )
    bias_cube.add_aux_coord(
        AuxCoord(np.array(metric_names), long_name="diagnostic_name"),
        1,
    )
    save_name = "iod_bias_portrait_matrix"
    provenance_record = get_provenance_record(
        "SON Indian Ocean model-by-diagnostic biases relative to reference "
        f"datasets. {BIAS_SCALING_DESCRIPTION}",
        ancestors,
        statistics=["diff", "mean"],
    )
    save_data(save_name, provenance_record, cfg, bias_cube)

    plot_bias_heatmap(
        cfg,
        scaled_matrix,
        model_names,
        metric_names,
        ancestors,
    )


def plot_bias_heatmap(cfg, matrix, model_names, metric_names, ancestors):
    """Plot a model-by-diagnostic bias heatmap with fixed model ordering."""
    ordered_matrix = matrix.copy()
    ordered_models = list(model_names)
    model_mean_abs_scaled = np.nanmean(np.abs(ordered_matrix), axis=1)[
        :,
        np.newaxis,
    ]

    fig_width = max(10, len(metric_names) * 1.2)
    fig_height = max(8, len(ordered_models) * 0.45)
    fig, (ax_main, ax_gap, ax_mean) = plt.subplots(
        1,
        3,
        figsize=(fig_width, fig_height),
        gridspec_kw={
            "width_ratios": [len(metric_names), 0.8, 1.1],
            "wspace": 0.02,
        },
    )

    finite_vals = ordered_matrix[np.isfinite(ordered_matrix)]
    vmax = np.nanmax(np.abs(finite_vals)) if finite_vals.size else 1.0
    vmax = 1.0 if vmax == 0 else vmax
    norm_main = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)

    img_main = ax_main.imshow(
        ordered_matrix,
        aspect="auto",
        cmap="BrBG",
        norm=norm_main,
    )
    ax_main.set_xticks(np.arange(len(metric_names)))
    ax_main.set_xticklabels(metric_names, rotation=45, ha="right", fontsize=10)
    ax_main.set_yticks(np.arange(len(ordered_models)))
    ax_main.set_yticklabels(ordered_models, fontsize=9)
    ax_main.set_title(
        "SON Indian Ocean model biases relative to reference datasets\n"
        "Signed bias / per-diagnostic ensemble MAE "
        "(0 = no bias; |value| = 1 means MAE)",
        fontsize=14,
    )
    ax_main.set_xlabel("Diagnostics")
    ax_main.set_ylabel("Models")

    # Spacer axis creates a visible gap between the main table and the
    # mean absolute normalized bias column.
    ax_gap.axis("off")

    finite_mean_abs = model_mean_abs_scaled[np.isfinite(model_mean_abs_scaled)]
    vmax_mean_abs = np.nanmax(finite_mean_abs) if finite_mean_abs.size else 1.0
    vmax_mean_abs = 1.0 if vmax_mean_abs == 0 else vmax_mean_abs

    ax_mean.imshow(
        model_mean_abs_scaled,
        aspect="auto",
        cmap="OrRd",
        vmin=0.0,
        vmax=vmax_mean_abs,
    )
    ax_mean.set_xticks([0])
    ax_mean.set_xticklabels(
        ["Mean |bias / MAE|"],
        rotation=45,
        ha="right",
        fontsize=10,
    )
    ax_mean.set_yticks(np.arange(len(ordered_models)))
    ax_mean.set_yticklabels([])
    ax_mean.tick_params(axis="y", length=0)

    for row_idx, value in enumerate(model_mean_abs_scaled[:, 0]):
        if np.isfinite(value):
            ax_mean.text(
                0,
                row_idx,
                f"{value:.2f}",
                ha="center",
                va="center",
                fontsize=8,
                color="black",
            )

    cbar_main = fig.colorbar(img_main, ax=ax_main, fraction=0.025, pad=0.02)
    cbar_main.set_label(
        "Signed bias / ensemble MAE\n"
        "(0 = no bias; sign gives direction; |value| = 1 means MAE)",
    )

    fig.tight_layout()
    save_name = "iod_bias_portrait_heatmap"
    provenance_record = get_provenance_record(
        "Portrait diagram of SON Indian Ocean model biases relative to "
        f"reference datasets. {BIAS_SCALING_DESCRIPTION} The side column "
        "shows each model's mean absolute normalized bias across diagnostics.",
        ancestors,
        statistics=["diff", "mean"],
        plot_types=["portrait"],
    )
    save_figure(save_name, provenance_record, cfg, bbox_inches="tight")
    plt.close(fig)


def get_iso_data(cfg, group_md, variable):
    """Compute T20D from 3D temperature fields.

    Return a dataset-mean cube dictionary.
    """
    logger.info("Processing iso data for variable: %s", variable)
    iso_results = {}

    iso_level = 20  # Define the isotherm level for T20D
    fill_value = 1e20  # Define the fill value for masking

    # Load temperatures using load_data
    temp_data = load_data(group_md, variable, get_filenames=True)

    if not temp_data or not list(temp_data.keys()):
        logger.warning("No temperature data found. Skipping.")
        return None

    ((dataset, info),) = temp_data.items()
    cube = info["cube"]
    file = info["filename"]

    t20d_cube = iso_depth_3d(cube, iso_level)

    # Apply masking
    masked_data = np.ma.masked_values(t20d_cube.data, fill_value)

    # Assign masked data back to cube
    t20d_cube.data = masked_data

    # Collapse the cube, weighting by cos(latitude) so that cell area
    # sets each cell's contribution.
    lat = t20d_cube.coord("latitude")
    weights = iris.util.broadcast_to_shape(
        np.cos(np.deg2rad(lat.points)),
        t20d_cube.shape,
        t20d_cube.coord_dims(lat),
    )
    t20d_mean = t20d_cube.collapsed(
        ["latitude", "longitude"],
        iris.analysis.MEAN,
        weights=weights,
    )

    iso_results[dataset] = {"cube": t20d_mean, "filename": file}

    # Save output
    save_prefix = get_prefix(file)
    output_basename = f"{save_prefix}_{dataset}_{variable}_t20d"
    provenance_record = get_provenance_record(
        f"20 degC isotherm depth (T20D) for {dataset} ({variable}).",
        file,
        statistics=["mean"],
        realms=["ocean"],
    )
    save_data(
        output_basename,
        provenance_record,
        cfg,
        t20d_cube,
    )  ## or t20d_mean?

    logger.info("T20D processed and saved for %s", dataset)
    return iso_results


def _format_scatter_figure(fig, x_label, y_label, title, correlation=None):
    """Apply a shared fixed layout so all scatter figures match in size."""
    ax = fig.gca()
    ax.set_xlabel(x_label, fontsize=18)
    ax.set_ylabel(y_label, fontsize=18)
    ax.tick_params(axis="both", labelsize=16)
    ax.set_title(title, fontsize=18)
    ax.legend(bbox_to_anchor=(1.05, 0.93), loc="upper left", fontsize=10)
    ax.grid()
    if correlation is not None:
        plt.text(
            1.22,
            0.99,
            f"r = {correlation:.3f}",
            transform=ax.transAxes,
            fontsize=14,
            verticalalignment="top",
            horizontalalignment="right",
            boxstyle="round", facecolor="white", alpha=0.8,
        )
    # Fixed margins (no tight bbox) keep every saved image the same size;
    # the right margin leaves room for the legend and correlation box.
    fig.subplots_adjust(left=0.1, right=0.72, bottom=0.13, top=0.9)


def scat_mean_vs_std(
    cfg,
    xy_dict,
    x_label,
    y_label,
    title,
    output_basename,
    obs_candidates=tuple(OBS_ENTRIES["sst"]),
):
    """
    Create mean vs standard deviation for multiple datasets.

    Each time series is reduced to its time mean (x) and standard deviation
    (y), then plotted with :func:`scat_plot` so model matching, validation,
    observation selection, legend labels and correlation match the other
    scatter plots.
    """
    logger.info("Creating mean vs std scatter plot...")
    mean_dict = {}
    std_dict = {}
    for dataset, info in xy_dict.items():
        cube = info["cube"]
        mean_dict[dataset] = {
            "cube": cube.collapsed("time", iris.analysis.MEAN),
            "filename": info["filename"],
        }
        std_dict[dataset] = {
            "cube": cube.collapsed("time", iris.analysis.STD_DEV),
            "filename": info["filename"],
        }

    scat_plot(
        cfg,
        mean_dict,
        std_dict,
        {
            "x_label": x_label,
            "y_label": y_label,
            "title": title,
            "output_basename": output_basename,
        },
        x_obs_candidates=obs_candidates,
        y_obs_candidates=obs_candidates,
        statistics=("mean", "stddev", "corr"),
    )


def find_matching_y_data(dataset, y_dict, colors, i):
    """Find y data for the exact dataset key, returning None if unmatched."""
    if dataset in y_dict:
        return y_dict[dataset], dataset, colors[i]

    logger.warning("%s not found in y_dict. Skipping...", dataset)
    return None, None, None


def _finite_scatter_value(info, dataset, axis_label):
    """Return one finite scalar for a scatter coordinate, or None."""
    data = np.ma.asarray(info["cube"].data)
    if data.size != 1:
        logger.warning(
            "Skipping %s: %s data has %d values, expected one.",
            dataset,
            axis_label,
            data.size,
        )
        return None

    value = data.reshape(-1)[0]
    if np.ma.is_masked(value):
        logger.warning(
            "Skipping %s: %s value is masked.",
            dataset,
            axis_label,
        )
        return None

    try:
        value = float(value)
    except (TypeError, ValueError):
        logger.warning(
            "Skipping %s: %s value is not numeric.",
            dataset,
            axis_label,
        )
        return None

    if not np.isfinite(value):
        logger.warning(
            "Skipping %s: %s value is not finite.",
            dataset,
            axis_label,
        )
        return None
    return value


def _get_scatter_observation(x_dict, y_dict, x_candidates, y_candidates):
    """Return an explicit x/y observation pair when both references exist."""
    x_reference = _get_valid_scatter_reference(
        x_dict,
        x_candidates,
        "x",
    )
    y_reference = _get_valid_scatter_reference(
        y_dict,
        y_candidates,
        "y",
    )
    if x_reference is None or y_reference is None:
        logger.info(
            "No complete scatter observation pair found (x=%s, y=%s).",
            x_reference[0] if x_reference else None,
            y_reference[0] if y_reference else None,
        )
        return None

    return (*x_reference, *y_reference)


def _get_valid_scatter_reference(data_dict, candidates, axis_label):
    """Select the first available candidate with one finite scalar value."""
    for dataset in candidates:
        if dataset not in data_dict:
            continue
        value = _finite_scatter_value(data_dict[dataset], dataset, axis_label)
        if value is not None:
            return dataset, value
    return None


def _collect_scatter_model_pairs(
    x_dict,
    y_dict,
    colors,
    observation_names,
):
    """Build validated pairs for datasets that match by exact name."""
    model_pairs = []
    for i, (dataset, x_info) in enumerate(x_dict.items()):
        if dataset in observation_names:
            continue
        y_info, label, color = find_matching_y_data(dataset, y_dict, colors, i)
        if y_info is None:
            continue

        x_value = _finite_scatter_value(x_info, dataset, "x")
        y_value = _finite_scatter_value(y_info, dataset, "y")
        if x_value is None or y_value is None:
            continue
        model_pairs.append(
            (dataset, x_value, y_value, x_info, y_info, label, color),
        )
    return model_pairs


def _plot_scatter_model_pairs(pairs, highlighted_datasets):
    """Plot valid model pairs and return their input files."""
    input_filenames = set()
    for dataset, x_value, y_value, x_info, y_info, label, color in pairs:
        for info in (x_info, y_info):
            filenames = info["filename"]
            input_filenames.update(
                filenames if isinstance(filenames, list) else [filenames],
            )
        marker = "o" if dataset not in highlighted_datasets else "X"
        plt.scatter(
            x_value,
            y_value,
            color=color,
            label=label,
            alpha=0.7,
            s=80,
            marker=marker,
        )
    return input_filenames


def _plot_scatter_observation(x_dict, y_dict, candidates):
    """Plot one explicit reference pair and return its input files."""
    observation = _get_scatter_observation(x_dict, y_dict, *candidates)
    if observation is None:
        return set()

    x_dataset, x_value, y_dataset, y_value = observation
    plt.scatter(
        x_value,
        y_value,
        color="k",
        label=f"Reference ({x_dataset} / {y_dataset})",
        alpha=0.8,
        s=90,
        marker="D",
    )
    return {
        filename
        for info in (x_dict[x_dataset], y_dict[y_dataset])
        for filename in (
            info["filename"]
            if isinstance(info["filename"], list)
            else [info["filename"]]
        )
    }


def _get_model_correlation(model_pairs, output_basename):
    """Return correlation when at least two valid, varying model pairs exist."""
    min_required_pairs = 2
    if len(model_pairs) < min_required_pairs:
        logger.info(
            "Correlation omitted for %s: fewer than two valid model pairs.",
            output_basename,
        )
        return None

    all_x = np.asarray([pair[1] for pair in model_pairs], dtype=float)
    all_y = np.asarray([pair[2] for pair in model_pairs], dtype=float)
    if np.ptp(all_x) == 0 or np.ptp(all_y) == 0:
        logger.info(
            "Correlation omitted for %s because a model variable is constant.",
            output_basename,
        )
        return None
    return np.corrcoef(all_x, all_y)[0, 1]


def scat_plot(
    cfg,
    x_dict,
    y_dict,
    plot_metadata,
    *,
    x_obs_candidates=(),
    y_obs_candidates=(),
    statistics=("mean", "corr"),
):
    """
    Create a scatter plot with exact model matches and explicit observations.

    Observation candidates are selected independently for the x and y
    variables, allowing (for example) NCEP wind to pair with HadISST SST.
    ``plot_metadata`` contains the axis labels, title, and output basename.
    ``statistics`` sets the provenance statistics tags for the figure.
    """
    x_label = plot_metadata["x_label"]
    y_label = plot_metadata["y_label"]
    title = plot_metadata["title"]
    output_basename = plot_metadata["output_basename"]

    logger.info("Creating general scatter plot...")
    # Define plot
    fig = plt.figure(figsize=(10, 6))
    colors = plt.cm.tab20(
        np.linspace(0, 1, len(x_dict)),
    )  # Generate distinct colors

    observation_names = {
        candidate
        for candidates in OBS_ENTRIES.values()
        for candidate in candidates
    }
    observation_names.update(x_obs_candidates)
    observation_names.update(y_obs_candidates)
    model_pairs = _collect_scatter_model_pairs(
        x_dict,
        y_dict,
        colors,
        observation_names,
    )
    input_filenames = _plot_scatter_model_pairs(
        model_pairs,
        cfg.get("highlight_datasets", []),
    )
    input_filenames.update(
        _plot_scatter_observation(
            x_dict,
            y_dict,
            (x_obs_candidates, y_obs_candidates),
        ),
    )

    # Calculate and log correlation
    correlation = _get_model_correlation(model_pairs, output_basename)
    if correlation is not None:
        logger.info("Correlation between x and y: %.2f", correlation)

    _format_scatter_figure(fig, x_label, y_label, title, correlation)

    # Save figure
    provenance_record = get_provenance_record(
        f"Scatter plot: {title}. Each point is one model; the black "
        "diamond is the observational reference. r is the inter-model "
        "correlation.",
        input_filenames,
        statistics=statistics,
        plot_types=["scatter"],
    )
    save_figure(output_basename, provenance_record, cfg)
    logger.info("Scatter plot saved: %s", output_basename)
    plt.close()


def _load_grouped_data(cfg, grouped_data):
    """Load and organise all diagnostic input data, grouped by dataset."""
    (
        therm_tilt,
        sst_grad,
        ceio_winds,
        skew_dmi,
        east_sst_son,
        west_sst_son,
        sctr_t20d,
        dmi,
        east_sst_son_ts,
        west_sst_son_ts,
    ) = {}, {}, {}, {}, {}, {}, {}, {}, {}, {}
    for group_name, group_md in grouped_data.items():
        logger.info("Processing group: %s", group_name)
        # If checks are necessary as not all
        # models/obs (group names) have all variables.

        # Load west and east SST using load_data and calculate gradient
        west_sst_son_item = load_data(
            group_md,
            "west_sst_son",
            get_filenames=True,
        )
        east_sst_son_item = load_data(
            group_md,
            "east_sst_son",
            get_filenames=True,
        )
        if west_sst_son_item:
            west_sst_son.update(west_sst_son_item)
        if east_sst_son_item:
            east_sst_son.update(east_sst_son_item)
        if west_sst_son_item and east_sst_son_item:
            sst_grad_item = compute_cube_diff(
                cfg,
                west_sst_son_item,
                east_sst_son_item,
                "sst_grad",
            )
            if sst_grad_item:
                sst_grad.update(sst_grad_item)

        # Load 3d ocean temps, calculate and find area average t20d
        # Calculate gradient for thermocline tilt
        west_t20d = get_iso_data(cfg, group_md, "west_temps")
        east_t20d = get_iso_data(cfg, group_md, "east_temps")

        if west_t20d and east_t20d:
            t20d_tilt = compute_cube_diff(
                cfg,
                west_t20d,
                east_t20d,
                "therm_tilt",
            )
            if t20d_tilt:
                therm_tilt.update(t20d_tilt)

        load_and_update_dict(group_md, "east_sst_son_ts", east_sst_son_ts)
        load_and_update_dict(group_md, "west_sst_son_ts", west_sst_son_ts)
        load_and_update_dict(group_md, "ceio_winds", ceio_winds)
        sctr_t20d_item = get_iso_data(cfg, group_md, "sctr_temps")
        if sctr_t20d_item:
            sctr_t20d.update(sctr_t20d_item)

        # Load SST anomalies, calculate diff for DMI and find skewness
        west_anoms = load_data(group_md, "west_anoms_ts", get_filenames=True)
        east_anoms = load_data(group_md, "east_anoms_ts", get_filenames=True)

        if west_anoms and east_anoms:
            dmi_item = compute_cube_diff(cfg, west_anoms, east_anoms, "dmi")
            if dmi_item:
                dmi.update(dmi_item)
                skew_dmi_item = compute_cube_skew(cfg, dmi_item, "skew_dmi")
                skew_dmi.update(skew_dmi_item)

    return {
        "therm_tilt": therm_tilt,
        "sst_grad": sst_grad,
        "ceio_winds": ceio_winds,
        "skew_dmi": skew_dmi,
        "east_sst_son": east_sst_son,
        "west_sst_son": west_sst_son,
        "sctr_t20d": sctr_t20d,
        "dmi": dmi,
        "east_sst_son_ts": east_sst_son_ts,
        "west_sst_son_ts": west_sst_son_ts,
    }


def _compute_obs_values(data):
    """Identify obs datasets and compute scalar reference values.

    Returns
    -------
    obs_values : dict
        Metric name -> scalar reference value.
    obs_refs : dict
        Metric name -> {"dataset", "files", "units"} for the reference used,
        so each bias can be traced to both compared inputs.
    excluded : set
        Dataset names used as references (not treated as models).
    """
    obs_sst = get_obs_dataset_name(data["east_sst_son"], OBS_ENTRIES["sst"])
    obs_wind = get_obs_dataset_name(data["ceio_winds"], OBS_ENTRIES["wind"])
    obs_ocean = get_obs_dataset_name(data["therm_tilt"], OBS_ENTRIES["ocean"])
    obs_dmi = get_obs_dataset_name(data["dmi"], OBS_ENTRIES["dmi"])

    metric_specs = {
        metric_name: (data_key, method)
        for metric_name, data_key, method, _ in _MODEL_METRIC_SPECS
    }
    obs_values = {}
    obs_refs = {}

    def _add_reference(metric_name, obs_name):
        data_key, method = metric_specs[metric_name]
        info = data[data_key][obs_name]
        obs_values[metric_name] = as_scalar(info["cube"], method)
        obs_refs[metric_name] = {
            "dataset": obs_name,
            "files": to_set(info["filename"]),
            "units": info["cube"].units,
        }

    if (
        obs_sst
        and obs_sst in data["east_sst_son"]
        and obs_sst in data["west_sst_son"]
        and obs_sst in data["sst_grad"]
    ):
        _add_reference("EEIO mean SST bias", obs_sst)
        _add_reference("WEIO mean SST bias", obs_sst)
        _add_reference("WEIO-EEIO SST gradient bias", obs_sst)
    if obs_wind and obs_wind in data["ceio_winds"]:
        _add_reference("CEIO zonal wind bias", obs_wind)
    if (
        obs_ocean
        and obs_ocean in data["therm_tilt"]
        and obs_ocean in data["sctr_t20d"]
    ):
        _add_reference("equatorial D20 tilt bias", obs_ocean)
        _add_reference("SCTR D20 bias", obs_ocean)
    if obs_dmi and obs_dmi in data["dmi"] and obs_dmi in data["skew_dmi"]:
        _add_reference("DMI standard deviation bias", obs_dmi)
        _add_reference("DMI skewness bias", obs_dmi)

    excluded = {obs_sst, obs_wind, obs_ocean, obs_dmi}
    return obs_values, obs_refs, excluded


# Each entry maps a metric name to the data key holding it, the scalar
# reduction method to use, and the key used when saving the bias cube.
_MODEL_METRIC_SPECS = (
    ("EEIO mean SST bias", "east_sst_son", "mean", "eeio_mean_sst"),
    ("WEIO mean SST bias", "west_sst_son", "mean", "weio_mean_sst"),
    (
        "WEIO-EEIO SST gradient bias",
        "sst_grad",
        "mean",
        "weio_minus_eeio_sst_grad",
    ),
    ("CEIO zonal wind bias", "ceio_winds", "mean", "ceio_zonal_wind"),
    (
        "equatorial D20 tilt bias",
        "therm_tilt",
        "mean",
        "equatorial_d20_tilt",
    ),
    ("SCTR D20 bias", "sctr_t20d", "mean", "sctr_d20"),
    (
        "DMI standard deviation bias",
        "dmi",
        "std",
        "dmi_std",
    ),
    ("DMI skewness bias", "skew_dmi", "raw", "dmi_skewness"),
)


def _compute_model_metrics(cfg, model, data, obs_values, obs_refs):
    """Compute bias metrics for a single model relative to observations.

    Each saved bias lists only its own model and reference files as
    ancestors. The returned ancestor set (all files used for this model,
    including references) is used for the combined matrix and heatmap.
    """
    model_metrics = {}
    model_ancestors = set()

    for metric_name, data_key, method, save_key in _MODEL_METRIC_SPECS:
        source_dict = data[data_key]
        if model not in source_dict or metric_name not in obs_values:
            continue

        model_cube = source_dict[model]["cube"]
        reference = obs_refs[metric_name]
        if model_cube.units != reference["units"]:
            logger.warning(
                "Skipping %s for %s: model units (%s) differ from %s "
                "reference units (%s).",
                metric_name,
                model,
                model_cube.units,
                reference["dataset"],
                reference["units"],
            )
            continue

        val = as_scalar(model_cube, method) - obs_values[metric_name]
        model_metrics[metric_name] = val
        metric_files = (
            to_set(source_dict[model]["filename"]) | reference["files"]
        )
        model_ancestors |= metric_files
        save_scalar_bias(
            cfg,
            save_key,
            model,
            val,
            metric_files,
            units=str(model_cube.units),
            caption=(
                f"SON {metric_name} for {model} relative to "
                f"{reference['dataset']} (model minus reference)."
            ),
        )

    return model_metrics, model_ancestors


def _compute_diagnostics_bias(cfg, data, obs_values, obs_refs, excluded):
    """Compute bias diagnostics for every candidate model."""
    diagnostics_bias = {}
    candidate_models = sorted(
        set(data["east_sst_son"].keys())
        | set(data["west_sst_son"].keys())
        | set(data["sst_grad"].keys())
        | set(data["ceio_winds"].keys())
        | set(data["therm_tilt"].keys())
        | set(data["sctr_t20d"].keys())
        | set(data["dmi"].keys())
        | set(data["skew_dmi"].keys()),
    )

    for model in candidate_models:
        if model in excluded:
            continue

        model_metrics, model_ancestors = _compute_model_metrics(
            cfg,
            model,
            data,
            obs_values,
            obs_refs,
        )

        if model_metrics:
            model_metrics["ancestors"] = model_ancestors
            diagnostics_bias[model] = model_metrics

    return diagnostics_bias


def _generate_scatter_plots(cfg, data):
    """Generate all scatter and mean-vs-std diagnostic plots."""
    scat_plot(
        cfg,
        data["sst_grad"],
        data["therm_tilt"],
        {
            "x_label": "SST gradient / $^\\circ$C",
            "y_label": "Thermocline tilt / m",
            "title": (
                "SON WEIO-EEIO SST gradient versus west-east T20D-depth tilt"
            ),
            "output_basename": "sst_vs_tilt",
        },
        x_obs_candidates=OBS_ENTRIES["sst"],
        y_obs_candidates=OBS_ENTRIES["ocean"],
    )
    scat_plot(
        cfg,
        data["sst_grad"],
        data["ceio_winds"],
        {
            "x_label": "SST gradient / $^\\circ$C",
            "y_label": "Zonal wind speed in CEIO / m $\\mathregular{s^{-1}}$",
            "title": (
                "SON WEIO-EEIO SST gradient versus CEIO 1000-hPa zonal wind"
            ),
            "output_basename": "sst_vs_winds",
        },
        x_obs_candidates=OBS_ENTRIES["sst"],
        y_obs_candidates=OBS_ENTRIES["wind"],
    )
    scat_plot(
        cfg,
        data["ceio_winds"],
        data["therm_tilt"],
        {
            "x_label": "Zonal wind speed in CEIO / m $\\mathregular{s^{-1}}$",
            "y_label": "Thermocline tilt / m",
            "title": (
                "SON CEIO 1000-hPa zonal wind versus "
                "west-east T20°C-depth tilt"
            ),
            "output_basename": "winds_vs_tilt",
        },
        x_obs_candidates=OBS_ENTRIES["wind"],
        y_obs_candidates=OBS_ENTRIES["ocean"],
    )
    scat_plot(
        cfg,
        data["ceio_winds"],
        data["skew_dmi"],
        {
            "x_label": "Zonal wind speed in CEIO / m $\\mathregular{s^{-1}}$",
            "y_label": "Skewness of DMI",
            "title": "SON CEIO 1000-hPa zonal wind versus skewness of DMI",
            "output_basename": "winds_vs_skew",
        },
        x_obs_candidates=OBS_ENTRIES["wind"],
        y_obs_candidates=OBS_ENTRIES["dmi"],
    )
    scat_plot(
        cfg,
        data["ceio_winds"],
        data["sctr_t20d"],
        {
            "x_label": "Zonal wind speed in CEIO / m $\\mathregular{s^{-1}}$",
            "y_label": "SCTR 20$^\\circ$C isotherm depth / m",
            "title": (
                "SON CEIO 1000-hPa zonal wind versus "
                "SCTR 20°C isotherm depth"
            ),
            "output_basename": "winds_vs_sctr",
        },
        x_obs_candidates=OBS_ENTRIES["wind"],
        y_obs_candidates=OBS_ENTRIES["ocean"],
    )
    scat_plot(
        cfg,
        data["east_sst_son"],
        data["west_sst_son"],
        {
            "x_label": "EEIO SST / $^\\circ$C",
            "y_label": "WEIO SST / $^\\circ$C",
            "title": "SON EEIO SST versus WEIO SST",
            "output_basename": "east_sst_vs_west_sst",
        },
        x_obs_candidates=OBS_ENTRIES["sst"],
        y_obs_candidates=OBS_ENTRIES["sst"],
    )
    scat_plot(
        cfg,
        data["ceio_winds"],
        data["east_sst_son"],
        {
            "x_label": "Zonal wind speed in CEIO / m $\\mathregular{s^{-1}}$",
            "y_label": "EEIO SST / $^\\circ$C",
            "title": "SON CEIO 1000-hPa zonal wind versus EEIO SST",
            "output_basename": "winds_vs_east_sst",
        },
        x_obs_candidates=OBS_ENTRIES["wind"],
        y_obs_candidates=OBS_ENTRIES["sst"],
    )
    scat_plot(
        cfg,
        data["ceio_winds"],
        data["west_sst_son"],
        {
            "x_label": "Zonal wind speed in CEIO / m $\\mathregular{s^{-1}}$",
            "y_label": "WEIO SST / $^\\circ$C",
            "title": "SON CEIO 1000-hPa zonal wind versus WEIO SST",
            "output_basename": "winds_vs_west_sst",
        },
        x_obs_candidates=OBS_ENTRIES["wind"],
        y_obs_candidates=OBS_ENTRIES["sst"],
    )
    scat_mean_vs_std(
        cfg,
        data["east_sst_son_ts"],
        "SST mean in EEIO / $^\\circ$C",
        "STD of EEIO SST / $^\\circ$C",
        "Interannual SON EEIO SST mean versus standard deviation",
        "east_sst_mean_vs_std",
        obs_candidates=OBS_ENTRIES["sst"],
    )
    scat_mean_vs_std(
        cfg,
        data["west_sst_son_ts"],
        "SST mean in WEIO / $^\\circ$C",
        "STD of WEIO SST / $^\\circ$C",
        "Interannual SON WEIO SST mean versus standard deviation",
        "west_sst_mean_vs_std",
        obs_candidates=OBS_ENTRIES["sst"],
    )


def plot_region_boxes_map(
    cfg,
    output_basename="indian_ocean_region_boxes",
    regions=None,
    map_extent=(30, 130, -30, 30),
):
    """
    Plot a map of the Indian Ocean showing the labelled diagnostic boxes.

    ``regions`` maps a label to a dict with an ``extent`` of
    ``(lon_min, lon_max, lat_min, lat_max)`` and optional ``color`` and
    ``linestyle``. It defaults to :data:`REGION_BOXES`.
    """
    regions = REGION_BOXES if regions is None else regions
    logger.info("Creating region boxes map...")

    projection = ccrs.PlateCarree()
    fig, ax = plt.subplots(
        figsize=(10, 6),
        subplot_kw={"projection": projection},
    )
    ax.set_extent(map_extent, crs=projection)
    ax.add_feature(cfeature.LAND, facecolor="lightgrey")
    ax.coastlines(linewidth=0.6)
    gridlines = ax.gridlines(
        draw_labels=True,
        linewidth=0.4,
        color="grey",
        alpha=0.5,
        linestyle=":",
    )
    gridlines.top_labels = False
    gridlines.right_labels = False

    for label, spec in regions.items():
        lon_min, lon_max, lat_min, lat_max = spec["extent"]
        color = spec.get("color", "k")
        ax.add_patch(
            plt.Rectangle(
                (lon_min, lat_min),
                lon_max - lon_min,
                lat_max - lat_min,
                fill=False,
                edgecolor=color,
                linewidth=2,
                linestyle=spec.get("linestyle", "-"),
                transform=projection,
                zorder=3,
            ),
        )
        ax.text(
            (lon_min + lon_max) / 2,
            (lat_min + lat_max) / 2,
            label,
            color=color,
            fontsize=12,
            fontweight="bold",
            ha="center",
            va="center",
            transform=projection,
            zorder=4,
            boxstyle="round", facecolor="white", alpha=0.8,
        )

    ax.set_title("Indian Ocean diagnostic regions", fontsize=16)

    provenance_record = get_provenance_record(
        "Map of the Indian Ocean diagnostic regions (WEIO, EEIO, CEIO, SCTR).",
        [],
    )
    save_figure(output_basename, provenance_record, cfg, figure=fig)
    logger.info("Region boxes map saved: %s", output_basename)


def main(cfg):
    """Compute and plot scatter diagnostics."""
    logger.info("Starting main diagnostic process.")
    input_data = cfg["input_data"].values()
    grouped_data = group_metadata(input_data, "dataset")

    data = _load_grouped_data(cfg, grouped_data)

    # Build scalar diagnostics and biases (model - observation).
    obs_values, obs_refs, excluded = _compute_obs_values(data)
    diagnostics_bias = _compute_diagnostics_bias(
        cfg,
        data,
        obs_values,
        obs_refs,
        excluded,
    )

    build_bias_table(cfg, diagnostics_bias)

    _generate_scatter_plots(cfg, data)

    plot_region_boxes_map(cfg)


if __name__ == "__main__":
    with run_diagnostic() as config:
        main(config)
