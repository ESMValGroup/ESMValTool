#!/usr/bin/env python
"""Prepares data for calculation of carbon feedbacks.

Description
-----------
blub

Author
------
Bettina Gier (Uni Bremen)

Projects
--------
TRR181

Configuration options in recipe
-------------------------------
write_legacy_csv: bool, optional
    Write output in csv format, as used by original Arora et al scripts.

"""

import logging
import os
from copy import deepcopy
from pathlib import Path

import iris
import iris.coord_categorisation
import iris.cube
import iris.plot
import iris.quickplot
import numpy as np
import pandas as pd

# import iris.plot as iplt
from esmvaltool.diag_scripts.shared import (
    get_diagnostic_filename,
    run_diagnostic,
)

logger = logging.getLogger(Path(__file__).stem)


def get_default_cfg(cfg):
    """Get default values for configuration :obj:`dict`."""
    cfg = deepcopy(cfg)

    # set defaults
    cfg.setdefault("write_legacy_csv", True)
    cfg.setdefault(
        "legacy_csv_column_order",
        ["YEAR", "tas", "CO2", "nbp", "fgco2", "gpp", "npp", "rh"],
    )

    return cfg


def alias(cfg, key):
    """Get alias for key."""
    return cfg["aliases"].get(key, key)


def get_data_dict(cfg):
    """Write dictionary with input data."""
    input_data = cfg["input_data"].values()
    data_grouped = {}
    for data in input_data:
        name = data["dataset"]
        exp = data["exp"]
        cube = iris.load_cube(data["filename"])
        if name not in data_grouped:
            data_grouped[name] = {}
        if exp not in data_grouped[name]:
            data_grouped[name][exp] = {}
        # Add Year coordinate if not present
        if "YEAR" not in data_grouped[name][exp]:
            iris.coord_categorisation.add_year(cube, "time")
            years = cube.coord("year").points
            data_grouped[name][exp]["YEAR"] = years
        data_grouped[name][exp][data["short_name"]] = cube.data

    # Add co2 column to data if requested in configuration
    if cfg["add_co2_coord"]:
        add_co2_coord(data_grouped, cfg)

    return data_grouped


def custom_exp_name(exp):
    """Define custom experiment name for legacy filename system."""
    if exp == "1pctCO2-bgc":
        custom_exp = "1pc_BGC"
    elif exp == "1pctCO2-rad":
        custom_exp = "1pc_RAD"
    elif exp == "1pctCO2":
        custom_exp = "1pc_COU"
    elif exp == "piControl":
        custom_exp = "PI_CONTROL"
    else:
        custom_exp = exp
    return custom_exp


def add_co2_coord(data, cfg):
    """Add CO2 coordinate to data."""
    for model in data:
        for exp in data[model]:
            co2_start = cfg["co2_start"].get(model, None)
            length = len(data[model][exp]["YEAR"])
            data[model][exp]["CO2"] = co2_start * ((1.01) ** np.arange(length))

    return data


def column_rename(data):
    """Rename columns for legacy csv output."""
    column_mappings = {
        "tas": "ST",
        "nbp": "LA_CO2_FLUX",
        "fgco2": "OA_CO2_FLUX",
        "netAtmosLandCO2Flux": "LA_CO2_FLUX",
        "gpp": "GPP",
        "npp": "NPP",
        "rh": "HETRES",
        # clive, cdead
    }
    logger.info("I'm in the right function")
    reordered_data = data.rename(columns=column_mappings)
    logger.info(reordered_data.columns)
    return reordered_data


def write_csv(data, cfg):
    """Write legacy csv data."""
    for model in data:
        for exp in data[model]:
            exp_name = custom_exp_name(exp)
            file_path = get_diagnostic_filename(
                f"{model}/{model}_{exp_name}", cfg, extension="csv"
            )
            dirname = os.path.join(cfg["work_dir"], model)
            if not os.path.exists(dirname):
                os.makedirs(dirname)
            logger.info(file_path)
            dfs = pd.DataFrame.from_dict(
                data[model][exp],
                orient="columns",
                dtype="float",
            )
            # reorder columnms according to legacy standard
            logger.info(dfs.head())
            dfs = dfs[cfg["legacy_csv_column_order"]]
            # In legacy format, years are expected to always start at 1850
            dfs["YEAR"] = dfs["YEAR"] + 1850 - dfs["YEAR"][0]
            dfs["YEAR"] = dfs["YEAR"].astype(int)
            df_final = column_rename(dfs)
            logger.info(df_final.head())
            df_final.to_csv(
                file_path, sep="\t", index=False, float_format="%.4f"
            )


def main(cfg):
    """Run the diagnostic."""
    cfg = get_default_cfg(cfg)

    # Read data, add additional facets, and load cubes
    data = get_data_dict(cfg)

    # Write output to custom csv files
    if cfg["write_legacy_csv"]:
        write_csv(data, cfg)


if __name__ == "__main__":
    with run_diagnostic() as config:
        main(config)
