import logging
import os
from pathlib import Path

import iris
import numpy as np
from numpy import ma
import scipy

from esmvaltool.diag_scripts.shared import save_data

logger = logging.getLogger(Path(__file__).stem)
logging.basicConfig(
    level=logging.DEBUG,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[logging.StreamHandler()],
)


AUTHORS = ["righi_mattia"]
DEFAULT_DOMAINS = ("reg", "trop")
DEFAULT_REALMS = ("atmos", "ocean")
DEFAULT_THEMES = ("phys", "varmodes")


def flatten_filenames(*file_groups):
    """Return a sorted, de-duplicated flat list of file paths.

    Accepts any mix of single paths and (nested) lists, sets or tuples.
    """
    flat = set()

    def _add(item):
        if isinstance(item, (list, set, tuple)):
            for sub_item in item:
                _add(sub_item)
        elif item:
            flat.add(str(item))

    _add(file_groups)
    return sorted(flat)


def get_provenance_record(
    caption,
    ancestor_files,
    *,
    statistics=None,
    plot_types=None,
    domains=DEFAULT_DOMAINS,
    realms=DEFAULT_REALMS,
    themes=DEFAULT_THEMES,
):
    """Create an ESMValTool provenance record for a diagnostic output.

    Tag values must be keys defined in ``esmvaltool/config-references.yml``.
    ``statistics`` and ``plot_types`` are only added when provided.
    """
    logger.debug("Creating provenance record.")
    record = {
        "caption": caption.replace("**", "").strip(),
        "ancestors": flatten_filenames(ancestor_files),
        "authors": list(AUTHORS),
        "domains": list(domains),
        "realms": list(realms),
        "themes": list(themes),
    }
    if statistics:
        record["statistics"] = list(statistics)
    if plot_types:
        record["plot_types"] = list(plot_types)
    return record


def load_data(group_md, variable_group, get_filenames=None):
    """
    Load data for a variable group and return a dictionary with 
    dataset names as keys.
    """
    logger.info(f"Loading data for {variable_group}...")

    var_dict = next(
        (
            item
            for item in group_md
            if item["variable_group"] == variable_group
        ),
        None,
    )
    if var_dict is None:
        return None
    cube_dict = {}

    dataset = var_dict["dataset"]
    filename = var_dict["filename"]
    cube = iris.load_cube(filename)
    new_cube = iris.util.squeeze(cube)

    if get_filenames:
        cube_dict[dataset] = {"cube": new_cube, "filename": filename}
    else:
        cube_dict[dataset] = new_cube

    return cube_dict


def to_set(value):
    return set(value) if isinstance(value, list) else {value}


def get_prefix(file_or_files):
    files = (
        file_or_files if isinstance(file_or_files, list) else [file_or_files]
    )
    return os.path.basename(files[0]).split("_")[0]


def fix_cube_attributes(cube):
    """
    Convert cube attributes to a standard Python dict for compatibility with
    ESMValCore. This is needed for Python 3.13 and newer Iris versions where
    CubeAttrsDict doesn't support .pop() with default values.
    """
    if hasattr(cube, "attributes"):
        print("FIXING CUBE ATTRIBUTES!")
        cube.attributes = dict(cube.attributes)
        print("FIXED CUBE ATTRIBUTES!")
        print(cube.attributes)
    return cube


def load_and_update_dict(metadata, variable, target_dict):
    """Load data for variable and update target_dict if successful."""
    if item := load_data(metadata, variable, get_filenames=True):
        target_dict.update(item)


def compute_cube_diff(cfg, dict1, dict2, output_basename):
    """
    Compute the difference between two cubes or skewness of the result and
    return a dictionary of results. 1 minus 2.
    """
    diff_results = {}

    ((dataset1, info1),) = dict1.items()
    ((dataset2, info2),) = dict2.items()

    if dataset1 != dataset2:
        logger.warning(
            "Datasets do not match: "
            f"{dataset1} vs {dataset2}. Skipping cube_diff."
        )
        return None

    cube1 = info1["cube"]
    cube2 = info2["cube"]
    files = list((info1["filename"], info2["filename"]))
    diff_cube = cube1 - cube2
    logger.info(f"Computed difference for {dataset1}")

    # if skew:
    #     skew_value = scipy.stats.skew(diff_cube.data, bias=False)
    #     logger.info(f"Computed skewness for {dataset1}")

    #     # Create a scalar cube to hold the skewness value
    #     skew_cube = iris.cube.Cube(
    #         np.array(skew_value),
    #         long_name="Skewness of difference",
    #         var_name="skewness",
    #         units="1",
    #         attributes=dict(diff_cube.attributes))

    #     result_cube = skew_cube
    # else:
    #     result_cube = diff_cube

    diff_results[dataset1] = {"cube": diff_cube, "filename": files}

    # Save output
    save_prefix = get_prefix(files)
    save_string = f"{save_prefix}_{output_basename}_{dataset1}"
    provenance_record = get_provenance_record(
        f"Difference between two {output_basename} inputs for {dataset1} "
        "(first minus second).",
        files,
        statistics=["diff"],
    )
    save_data(save_string, provenance_record, cfg, diff_cube)

    return diff_results


def compute_cube_skew(cfg, input_dict, output_basename):
    """Compute the skewness of a cube and return a dictionary of results."""

    ((dataset, info),) = input_dict.items()
    cube = info["cube"]
    file = info["filename"]

    skew_results = {}
    skew_value = scipy.stats.skew(cube.data, bias=False)
    logger.info("Computed skewness for cube")

    # Create a scalar cube to hold the skewness value
    skew_cube = iris.cube.Cube(
        np.array(skew_value),
        long_name="Skewness of cube",
        var_name="skewness",
        units="1",
        attributes=dict(cube.attributes),
    )

    skew_results[dataset] = {"cube": skew_cube, "filename": file}

    # Save output
    save_prefix = get_prefix(file)
    save_string = f"{save_prefix}_{output_basename}_{dataset}"
    provenance_record = get_provenance_record(
        f"Skewness of {output_basename} for {dataset}.",
        file,
        statistics=["other"],
    )
    save_data(save_string, provenance_record, cfg, skew_cube)

    return skew_results


def _get_iso_depth_layout(cube, time_measure):
    """Return depth metadata and the output axis order."""
    expected_ndim = 4 if time_measure is not None else 3
    if cube.ndim != expected_ndim:
        message = (
            f"Expected a {expected_ndim}D temperature cube, got {cube.ndim}D"
        )
        raise ValueError(message)

    depth_coord = cube.coord("depth")
    depth_dims = cube.coord_dims(depth_coord)
    if len(depth_dims) != 1:
        message = "The depth coordinate must span exactly one cube axis"
        raise ValueError(message)
    depth_dim = depth_dims[0]
    depths = np.asarray(depth_coord.points, dtype=float)
    if depths.ndim != 1 or len(depths) != cube.shape[depth_dim]:
        message = "Depth points must match the cube's depth dimension"
        raise ValueError(message)

    if time_measure is None:
        output_source_dims = tuple(
            dim for dim in range(cube.ndim) if dim != depth_dim
        )
    else:
        time_coord = cube.coord(time_measure)
        time_dims = cube.coord_dims(time_coord)
        if len(time_dims) != 1 or time_dims[0] == depth_dim:
            message = (
                f"The {time_measure!r} coordinate must span one "
                "non-depth cube axis"
            )
            raise ValueError(message)
        time_dim = time_dims[0]
        output_source_dims = (
            time_dim,
            *(
                dim
                for dim in range(cube.ndim)
                if dim not in (depth_dim, time_dim)
            ),
        )

    depth_order = np.argsort(np.abs(depths), kind="stable")
    return (
        depth_coord,
        depth_dim,
        depths[depth_order],
        output_source_dims,
        depth_order,
    )


def _first_isotherm_crossing(profile, depths, target):
    """Return the first valid crossing in a depth-ordered profile."""
    profile = ma.asarray(profile, dtype=float)
    temperatures = np.asarray(ma.filled(profile, np.nan), dtype=float)
    valid = (
        ~ma.getmaskarray(profile)
        & np.isfinite(temperatures)
        & np.isfinite(depths)
    )

    for level, temperature in enumerate(temperatures):
        if not valid[level]:
            continue
        if temperature == target:
            return depths[level]
        if level == len(depths) - 1 or not valid[level + 1]:
            continue

        next_temperature = temperatures[level + 1]
        if not (
            (temperature < target < next_temperature)
            or (next_temperature < target < temperature)
        ):
            continue

        fraction = (target - temperature) / (
            next_temperature - temperature
        )
        return depths[level] + fraction * (depths[level + 1] - depths[level])
    return None


def _create_iso_depth_cube(
    cube,
    target,
    output_data,
    output_mask,
    depth_coord,
    depth_dim,
    output_source_dims,
):
    """Create the isotherm result cube with the source's remaining coords."""
    iso_cube = iris.cube.Cube(
        ma.array(output_data, mask=output_mask),
        long_name=f"Isotherm Depth ({target} $^\\circ$C)",
        units=depth_coord.units,
    )
    source_to_output_dim = {
        source_dim: output_dim
        for output_dim, source_dim in enumerate(output_source_dims)
    }
    for coord in cube.coords():
        coord_dims = cube.coord_dims(coord)
        if depth_dim in coord_dims:
            continue

        output_dims = tuple(
            source_to_output_dim[source_dim] for source_dim in coord_dims
        )
        if isinstance(coord, iris.coords.DimCoord) and len(output_dims) == 1:
            iso_cube.add_dim_coord(coord.copy(), output_dims[0])
        else:
            iso_cube.add_aux_coord(coord.copy(), output_dims)
    return iso_cube


def _iso_depth_cube(cube, target, time_measure=None):
    """Calculate the first isotherm crossing from shallow to deep."""
    if not np.isfinite(target):
        message = f"Isotherm target must be finite, got {target}"
        raise ValueError(message)

    (
        depth_coord,
        depth_dim,
        depths,
        output_source_dims,
        depth_order,
    ) = _get_iso_depth_layout(cube, time_measure)
    data = ma.asarray(cube.data, dtype=float)
    canonical_data = ma.transpose(
        data, axes=(depth_dim, *output_source_dims),
    )[depth_order]

    output_shape = canonical_data.shape[1:]
    output_data = np.full(output_shape, np.nan, dtype=float)
    output_mask = np.ones(output_shape, dtype=bool)
    for output_index in np.ndindex(output_shape):
        profile = canonical_data[(slice(None), *output_index)]
        crossing = _first_isotherm_crossing(profile, depths, target)
        if crossing is None:
            continue
        output_data[output_index] = crossing
        output_mask[output_index] = False

    return _create_iso_depth_cube(
        cube,
        target,
        output_data,
        output_mask,
        depth_coord,
        depth_dim,
        output_source_dims,
    )


def iso_depth_3d(CT_cube, t):
    """Compute first shallow-to-deep isotherm crossings in a 3D cube.

    The input must contain depth, latitude, and longitude coordinates. The
    dimension order is read from the Iris coordinates. Profiles without a
    valid crossing are masked in the returned latitude-longitude cube.
    """
    return _iso_depth_cube(CT_cube, t)


def iso_depth_4d(CT_cube, t, time_measure):
    """Compute first shallow-to-deep isotherm crossings in a 4D cube.

    The input must contain depth, the coordinate named by ``time_measure``,
    latitude, and longitude. The dimension order is read from the Iris
    coordinates. The returned cube orders time first, followed by the other
    non-depth dimensions; profiles without a valid crossing are masked.
    """
    return _iso_depth_cube(CT_cube, t, time_measure=time_measure)
