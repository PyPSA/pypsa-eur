# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Build hourly space cooling demand profiles and air conditioner efficiency
profiles per clustered region.

Cooling demand follows hourly cooling degree hours, computed on the weather
cutout grid as ``max(0, T - threshold)`` with atlite's
``Cutout.cooling_demand(freq=None)``, with separate thresholds for the
residential and services sectors, and aggregated to the clustered onshore
regions weighted by population. Thresholds can be set per country; regions of
other countries use the European default. Computing the degree hours per grid cell
before aggregation avoids underestimating cooling demand in regions where
only some grid cells exceed the threshold. Building thermal inertia is
represented by an optional exponential moving average with the configured
time constant. The profiles only describe the temporal and spatial shape of
cooling demand; annual volumes come from [build_energy_totals][].

The energy efficiency ratio (EER) of air conditioners is approximated from
the population-weighted air temperature of [build_temperature_profiles][]
as a fraction of the Carnot efficiency of the refrigeration cycle (see
`AirConditionerEerApproximator` in `scripts/build_cop_profiles`).
"""

import logging
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import scipy.sparse as sp
import xarray as xr

from scripts._helpers import (
    configure_logging,
    get_snapshots,
    load_cutout,
    set_scenario_config,
    setup_dask,
)
from scripts.build_cop_profiles.air_conditioner_eer_approximator import (
    AirConditionerEerApproximator,
)

logger = logging.getLogger(__name__)


def region_thresholds(
    regions: pd.Index,
    sector: str,
    threshold: dict[str, float],
    threshold_by_country: dict[str, dict[str, float]],
) -> pd.Series:
    """
    Cooling threshold of each region for one sector.

    Parameters
    ----------
    regions : pd.Index
        Names of the clustered regions, starting with the two-letter country
        code.
    sector : str
        Sector, e.g. "residential" or "services".
    threshold : dict[str, float]
        European default threshold in °C per sector.
    threshold_by_country : dict[str, dict[str, float]]
        Thresholds in °C per country and sector that override the default.

    Returns
    -------
    pd.Series
        Threshold in °C per region.
    """
    overrides = {
        country: values[sector]
        for country, values in threshold_by_country.items()
        if sector in values
    }
    countries = regions.str[:2]
    values = [overrides.get(country, threshold[sector]) for country in countries]
    return pd.Series(values, index=regions, dtype=float)


def population_weights(indicator_matrix: Any, population: np.ndarray) -> sp.csr_matrix:
    """
    Aggregation weights (regions x cells) that give each grid cell its own
    population, so that regional sums do not grow with the number of cells.
    """
    return sp.csr_matrix(indicator_matrix.multiply(population))


def aggregate_cooling_degree_hours(
    cutout: Any,
    matrix: sp.csr_matrix,
    thresholds: pd.Series,
    **kwargs: Any,
) -> pd.DataFrame:
    """
    Compute hourly cooling degree hours per region with region-specific
    thresholds.

    Uses atlite's ``Cutout.cooling_demand`` at the native resolution of the
    cutout (``freq=None``), which applies the threshold per grid cell before
    aggregation. Regions sharing a threshold are computed together, so the
    cutout is converted once per distinct threshold value.

    Parameters
    ----------
    cutout : atlite.Cutout
        Weather cutout with ``temperature``.
    matrix : scipy.sparse.csr_matrix
        Aggregation weights with one row per region in the order of
        ``thresholds`` and one column per grid cell.
    thresholds : pd.Series
        Threshold in °C per region.
    **kwargs : Any
        Further keyword arguments passed to ``Cutout.cooling_demand``.

    Returns
    -------
    pd.DataFrame
        Cooling degree hours (index: time, columns: regions in the order of
        ``thresholds``).
    """
    parts = []
    for value, regions in thresholds.groupby(thresholds).groups.items():
        rows = thresholds.index.get_indexer(regions)
        degree_hours = cutout.cooling_demand(
            threshold=value,
            freq=None,
            matrix=matrix[rows],
            index=pd.Index(regions, name=thresholds.index.name),
            aggregate_time=None,
            **kwargs,
        )
        parts.append(degree_hours.transpose("time", ...).to_pandas())
    return pd.concat(parts, axis=1)[thresholds.index]


def apply_thermal_inertia(df: pd.DataFrame, time_constant: float) -> pd.DataFrame:
    """
    Smooth hourly cooling degree hours with an exponential moving average to
    represent the delayed response of buildings to outdoor temperature.

    Parameters
    ----------
    df : pd.DataFrame
        Hourly time series (index: time, columns: regions).
    time_constant : float
        Time constant of the exponential moving average in hours. Values of
        zero or below return the input unchanged.

    Returns
    -------
    pd.DataFrame
        Smoothed time series.
    """
    if time_constant <= 0:
        return df
    alpha = 1 - np.exp(-1 / time_constant)
    return df.ewm(alpha=alpha, adjust=False).mean()


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake("build_cooling_profiles")
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    params = snakemake.params.cooling

    nprocesses = int(snakemake.threads)
    dask_kwargs = setup_dask(nprocesses)

    time = get_snapshots(snakemake.params.snapshots, snakemake.params.drop_leap_day)

    cutout = load_cutout(snakemake.input.cutout, time=time)

    clustered_regions = (
        gpd.read_file(snakemake.input.onshore_regions).set_index("name").buffer(0)
    )

    I = cutout.indicatormatrix(clustered_regions)  # noqa: E741

    pop_layout = xr.open_dataarray(snakemake.input.pop_layout)

    stacked_pop = pop_layout.stack(spatial=("y", "x"))
    M = population_weights(I, stacked_pop.values)

    cooling_demand = {}
    for sector in params["threshold"]:
        thresholds = region_thresholds(
            clustered_regions.index,
            sector,
            params["threshold"],
            params["threshold_by_country"],
        )
        cooling_degree_hours = aggregate_cooling_degree_hours(
            cutout,
            M,
            thresholds,
            dask_kwargs=dask_kwargs,
            show_progress=False,
        )

        cooling_demand[f"{sector} cooling"] = apply_thermal_inertia(
            cooling_degree_hours, params["thermal_inertia_hours"]
        )

    cooling_demand = pd.concat(cooling_demand, axis=1, names=["sector use", "node"])
    cooling_demand.index.name = "snapshots"

    no_cooling = cooling_demand.columns[cooling_demand.sum() == 0]
    if not no_cooling.empty:
        logger.info(
            f"No cooling degree hours above the threshold for {len(no_cooling)} "
            f"of {len(cooling_demand.columns)} sector-region combinations. These get "
            "no cooling demand."
        )

    ds = cooling_demand.stack(future_stack=True).to_xarray()
    ds.to_netcdf(snakemake.output.cooling_demand)

    temp_air = xr.open_dataarray(snakemake.input.temp_air_total)

    eer = AirConditionerEerApproximator(
        indoor_temperature_celsius=params["indoor_temperature"],
        outdoor_temperature_celsius=temp_air,
        **params["eer_approximation"],
    ).cop

    xr.DataArray(eer, name="eer").to_netcdf(snakemake.output.cooling_eer)
