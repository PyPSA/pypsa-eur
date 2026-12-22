# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

import copy
from functools import partial, lru_cache

import os, sys, glob
import requests

import country_converter as coco
import pandas as pd
import json
import yaml

path = workflow.source_path("../scripts/_helpers.py")
sys.path.insert(0, os.path.dirname(path))

from scripts._helpers import load_data_versions
from snakemake.utils import update_config


def navigate_config(config, keys, default=None):
    """Retrieve a nested value from a dictionary using a tuple of keys."""
    value = config
    for key in keys:
        if isinstance(value, list):
            value = value[key]
        else:
            value = value.get(key, default)
        if value == default:
            return default
    return value


def merge_configs(base_config, scenario_config):
    """Merge base config with a specific scenario without modifying the original."""
    merged = copy.deepcopy(base_config)
    update_config(merged, scenario_config)
    return merged


@lru_cache
def scenario_config(scenario_name):
    """Retrieve a scenario config based on the overrides from the scenario file."""
    return merge_configs(config, scenarios[scenario_name])


@lru_cache(maxsize=128)
def _get_config_cached(wildcards_tuple):
    """
    Get full scenario-aware config for given wildcards (internal cached version).

    Parameters
    ----------
    wildcards_tuple : tuple
        Wildcards as frozen tuple for caching

    Returns
    -------
    dict
        Fully resolved config with scenario and wildcard overrides applied
    """
    # Convert back to wildcards dict
    wildcards = dict(wildcards_tuple)

    # Start with base or scenario config
    if config["run"].get("scenarios", {}).get("enable", False) and "run" in wildcards:
        scenario_name = wildcards["run"]
        if scenario_name not in scenarios:
            raise ValueError(
                f"Scenario {scenario_name} not found in {config['run']['scenarios']['file']}"
            )
        base = scenario_config(scenario_name)  # Already cached
    else:
        base = copy.deepcopy(config)

    return base


def get_config(w):
    """
    Get full scenario-aware config for given wildcards.

    This function returns the complete config dictionary with scenario overrides
    (if enabled) and wildcard-based overrides applied.

    Parameters
    ----------
    w : wildcards or dict
        Snakemake wildcards object or dict containing wildcard values

    Returns
    -------
    dict
        Fully resolved config dictionary

    Examples
    --------
    In a Snakemake rule:
        params:
            cfg=lambda w: get_config(w)

    In a helper function:
        def my_function(w):
            cfg = get_config(w)
            return cfg["electricity"]["renewable_carriers"]
    """
    # Convert wildcards to hashable tuple for caching
    wildcards_tuple = tuple(sorted(w.items()))
    return _get_config_cached(wildcards_tuple)


def static_getter(wildcards, keys, default):
    """Getter function for static config values."""
    return navigate_config(config, keys, default)


def dynamic_getter(wildcards, keys, default):
    """Getter function for dynamic config values based on scenario."""
    if "run" not in wildcards.keys():
        return navigate_config(config, keys, default)
    scenario_name = wildcards.run
    if scenario_name not in scenarios:
        raise ValueError(
            f"Scenario {scenario_name} not found in file {config['run']['scenarios']['file']}."
        )
    config_with_scenario = scenario_config(scenario_name)
    return navigate_config(config_with_scenario, keys, default)


def config_provider(*keys, default=None, subset=None):
    """Dynamically provide config values based on 'run' -> 'name'.

    With ``subset``, only the listed keys of the returned section are passed.
    Changes to other keys of the section then do not trigger a rerun.

    Usage in Snakemake rules would look something like:
    params:
        my_param=config_provider("key1", "key2", default="some_default_value")
        my_section=config_provider("key1", subset=["key2", "key3"])
    """
    # Using functools.partial to freeze certain arguments in our getter functions.
    if config["run"].get("scenarios", {}).get("enable", False):
        getter = partial(dynamic_getter, keys=keys, default=default)
    else:
        getter = partial(static_getter, keys=keys, default=default)

    if subset is None:
        return getter

    def select(wildcards):
        section = getter(wildcards)
        return {key: section[key] for key in subset}

    return select


def dataset_version(name: str, **dataset_config_overrides: str) -> pd.Series:
    """
    Return the dataset version information and url for a given dataset name.

    The dataset name is used to determine the source and version of the dataset from the configuration.
    Then the 'data/versions.csv' file is queried to find the matching dataset entry.

    Parameters
    ----------
    name : str
        The name of the dataset to retrieve version information for.
    **dataset_config_overrides : str
        entries to override the dataset config for the given `name`.

    Returns
    -------
    pd.Series
        A pandas Series containing the dataset version information, including source, version, tags, and URL
    """
    dataset_config = {**config["data"][name], **dataset_config_overrides}
    data_version_files = config["data"]["version_files"]

    data_versions = load_data_versions(
        *(
            (PROJ_DIR / path if not (path := Path(file)).is_absolute() else path)
            for file in data_version_files
        )
    )

    dataset = data_versions.loc[
        (data_versions["dataset"] == name)
        & (data_versions["source"] == dataset_config["source"])
        & (data_versions["supported"])  # Limit to supported versions only
        & (
            data_versions["version"] == dataset_config["version"]
            if "latest" != dataset_config["version"]
            else True
        )
        & (data_versions["latest"] if "latest" == dataset_config["version"] else True)
    ]

    if dataset.empty:
        raise ValueError(
            f"Dataset '{name}' with source '{dataset_config['source']}' for '{dataset_config['version']}' not found in {data_version_files}."
        )

    # Return single-row DataFrame as a Series
    dataset = dataset.squeeze()

    # Generate output folder path in the `data` directory
    dataset["folder"] = Path(
        "data", name, dataset["source"], dataset["version"]
    ).as_posix()

    return dataset


def atlite_threads(w):
    return config_provider("atlite", "nprocesses", default=4)(w)


def atlite_mem_mb(mb_per_thread):
    return lambda w, threads: threads * mb_per_thread


def solver_threads(w):
    solver_options = config_provider("solving", "solver_options")(w)
    option_set = config_provider("solving", "solver", "options")(w)
    solver_option_set = solver_options[option_set]
    threads = (
        solver_option_set.get("threads")
        or solver_option_set.get("Threads")
        or solver_option_set.get("MSK_IPAR_NUM_THREADS")
        or 4
    )
    return threads


EU27 = set(coco.CountryConverter().EU27as("ISO2").ISO2)


def without_eu27(w) -> bool:
    """Whether the run has no EU27 country, so that all EU27 countries serve as reference."""
    return not set(config_provider("countries")(w)) & EU27


def input_custom_extra_functionality(w):
    path = config_provider(
        "solving", "options", "custom_extra_functionality", default=False
    )(w)
    if path:
        return os.path.join(os.path.dirname(workflow.snakefile), path)
    return []


def input_hydro_filling_levels(w):
    if config_provider("solving", "options", "hydro_reservoir_level", "enable")(w):
        folder = dataset_version("hydro_filling_levels")["folder"]
        return f"{folder}/hydro_filling_levels.csv"
    return []


def input_custom_costs(w) -> list[str]:
    """Return the custom cost files as a list, empty if disabled."""
    fns = config_provider("costs", "custom_cost_fn")(w)
    if not fns:
        return []
    if isinstance(fns, str):
        return [fns]
    return fns


def cost_year(w):
    """Return the year of the cost assumptions used for the requested horizon."""
    return config_provider("costs", "year")(w) or w.horizon


def solved_previous_horizon(w):
    horizons = config_provider("planning_horizons")(w)
    i = horizons.index(int(w.horizon))
    horizon_p = str(horizons[i - 1])

    return RESULTS + "networks/solved_" + horizon_p + ".nc"


def input_cutout(wildcards, cutout_names="default"):

    cutouts_path = dataset_version("cutout")["folder"]

    if cutout_names == "default":
        cutout_names = config_provider("atlite", "default_cutout")(wildcards)

    if isinstance(cutout_names, list):
        return [f"{cutouts_path}/{cn}.nc" for cn in cutout_names]
    else:
        return f"{cutouts_path}/{cutout_names}.nc"
