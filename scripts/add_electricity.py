# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Add electricity components to the clustered network: load, existing conventional and hydro power plants, renewable generators and extendable storage.

Load time series are attached from the clustered electricity demand. Power
plants from [build_powerplants][] are aggregated per bus and carrier
(optionally by efficiency class) and attached as conventional generators with
fuel costs, efficiencies and emissions from the cost assumptions; hydro plants
become run-of-river generators, reservoir and pumped hydro storage units with
inflow from [build_hydro_profile][]. Annual generation limits of existing
conventional generators can be set as shares of their capacity times the
modelled hours, clipped to what the plants can and must produce. Wind and solar generators are added with
the profiles from [build_renewable_profiles][] and zero existing capacity,
unless existing capacities are estimated from IRENASTAT or powerplantmatching.
Transmission costs of lines and links are set from the cost assumptions.
Carriers in `electricity.extendable_carriers` are added with zero initial
capacity. Storage is either a `StorageUnit` whose energy-to-power ratio is
fixed by `electricity.max_hours` (one investment variable) or a `Store` on an
extra bus with separate charging and discharging links (three investment
variables). In sector-coupled models, conventional power plants with fuels
tracked by the sector model and hydrogen storage are skipped, because
[prepare_sector_network][] adds them itself.

!!! note "Called from compose_network"
    This module has no Snakemake rule of its own. Its `main` function is
    called by [compose_network][].
"""

import logging
from collections.abc import Iterable
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import powerplantmatching as pm
import pypsa
import xarray as xr
from pypsa.clustering.spatial import DEFAULT_ONE_PORT_STRATEGIES, normed_or_uniform

from scripts._helpers import (
    rename_techs,
    update_p_nom_max,
)

pypsa.options.params.add.return_names = True

SECTOR_CARRIERS = {
    "OCGT",
    "CCGT",
    "oil",
    "coal",
    "lignite",
    "biomass",
    "waste",
    "H2",
}

STORE_LOOKUP: dict[str, dict[str, str | float]] = {
    "battery": {
        "store": "battery storage",
        "bicharger": "battery inverter",
        "roundtrip_correction": 0.5,
    },
    "home battery": {
        "store": "home battery storage",
        "bicharger": "home battery inverter",
        "roundtrip_correction": 0.5,
    },
    "li-ion": {
        "store": "battery storage",
        "bicharger": "battery inverter",
        "roundtrip_correction": 0.5,
    },
    "lfp": {
        "store": "Lithium-Ion-LFP-store",
        "bicharger": "Lithium-Ion-LFP-bicharger",
    },
    "vanadium": {
        "store": "Vanadium-Redox-Flow-store",
        "bicharger": "Vanadium-Redox-Flow-bicharger",
    },
    "lair": {
        "store": "Liquid-Air-store",
        "charger": "Liquid-Air-charger",
        "discharger": "Liquid-Air-discharger",
    },
    "pair": {
        "store": "Compressed-Air-Adiabatic-store",
        "bicharger": "Compressed-Air-Adiabatic-bicharger",
    },
    "iron-air": {
        "store": "iron-air battery",
        "charger": "iron-air battery charge",
        "discharger": "iron-air battery discharge",
        # duration and EUR/kWh are quoted on dispatched, not stored, energy
        "energy_basis": "dispatched",
    },
    "H2": {
        "store": "hydrogen storage underground",
        "charger": "electrolysis",
        "discharger": "fuel cell",
    },
    "H2 tank": {
        "store": "hydrogen storage tank type 1 including compressor",
        "charger": "electrolysis",
        "discharger": "fuel cell",
    },
}

logger = logging.getLogger(__name__)


def normed(s: pd.Series) -> pd.Series:
    """
    Normalize a pandas Series by dividing each element by the sum of all elements.

    Parameters
    ----------
    s : pd.Series
        Input series to normalize

    Returns
    -------
    pd.Series
        Normalized series where all elements sum to 1
    """
    return s / s.sum()


def flatten(t: Iterable[Any]) -> str:
    return " ".join(map(str, t))


def add_missing_carriers(n: pypsa.Network, carriers: Iterable[str]) -> None:
    """
    Function to add missing carriers to the network without raising errors.
    """
    missing_carriers = set(carriers) - set(n.carriers.index)
    if len(missing_carriers) > 0:
        n.add("Carrier", missing_carriers)


def sanitize_carriers(n: pypsa.Network, nice_names: dict, tech_colors: dict) -> None:
    """
    Sanitize the carrier information in a PyPSA Network object.

    The function ensures that all unique carrier names are present in the network's
    carriers attribute, and adds nice names and colors for each carrier according
    to the provided configuration dictionary.

    Parameters
    ----------
    n : pypsa.Network
        A PyPSA Network object that represents an electrical power system.
    nice_names : dict
        Display names of carriers.
    tech_colors : dict
        Colors of carriers.

    Returns
    -------
    None
        The function modifies the 'n' PyPSA Network object in-place, updating the
        carriers attribute with nice names and colors.

    Warnings
    --------
    Raises a warning if any carrier's "tech_colors" are not defined in the config dictionary.
    """

    for c in n.components:
        if "carrier" in c.static:
            add_missing_carriers(n, c.static.carrier)

    carrier_i = n.carriers.index
    nice_names = pd.Series(nice_names).reindex(carrier_i).fillna(carrier_i.to_series())
    n.carriers["nice_name"] = n.carriers.nice_name.where(
        n.carriers.nice_name != "", nice_names
    )

    colors = pd.Series(tech_colors).reindex(carrier_i)
    # try to fill missing colors with tech_colors after renaming
    missing_colors_i = colors[colors.isna()].index
    colors[missing_colors_i] = missing_colors_i.map(rename_techs).map(tech_colors)
    if colors.isna().any():
        missing_i = list(colors.index[colors.isna()])
        logger.warning(f"tech_colors for carriers {missing_i} not defined in config.")
    n.carriers["color"] = n.carriers.color.where(n.carriers.color != "", colors)


def sanitize_locations(n: pypsa.Network) -> None:
    if "location" in n.buses.columns:
        n.buses["x"] = n.buses.x.where(n.buses.x != 0, n.buses.location.map(n.buses.x))
        n.buses["y"] = n.buses.y.where(n.buses.y != 0, n.buses.location.map(n.buses.y))
        n.buses["country"] = n.buses.country.where(
            n.buses.country.ne("") & n.buses.country.notnull(),
            n.buses.location.map(n.buses.country),
        )


def estimate_efficiency(df: pd.DataFrame, config: dict) -> pd.Series:
    """
    Estimate power plant efficiencies from carrier and build year.

    Parameters
    ----------
    df : pd.DataFrame
        Power plants with columns `carrier`, `datein` and `dateretrofit`.
    config : dict
        Settings of `conventional: estimate_efficiencies`.

    Returns
    -------
    pd.Series
        Estimated efficiencies, NaN where carrier parameters or build year are missing.
    """
    p = pd.DataFrame(config["parameters"]).T.reindex(df.carrier).set_index(df.index)
    year = df.dateretrofit.combine_first(df.datein)

    eta = (p.efficiency + p.slope * (year - p.year)).clip(
        lower=p.efficiency, upper=p["max"]
    )

    age = config["reference_year"] - year - config["degradation_start"]
    return eta * (1 - age.clip(lower=0) * config["degradation_rate"])


def add_co2_emissions(
    n: pypsa.Network, costs: pd.DataFrame, carriers: list[str]
) -> None:
    """
    Add CO2 emissions to the network's carriers attribute.
    """
    suptechs = n.carriers.loc[carriers].index.str.split("-").str[0]
    n.carriers.loc[carriers, "co2_emissions"] = costs.loc[
        suptechs, "CO2 intensity"
    ].values


def load_and_aggregate_powerplants(
    ppl_fn: str,
    costs: pd.DataFrame,
    consider_efficiency_classes: bool | list[float] = False,
    aggregation_strategies: dict = None,
    exclude_carriers: list = None,
    estimate_efficiencies: dict | None = None,
) -> pd.DataFrame:
    if not aggregation_strategies:
        aggregation_strategies = {}

    if not exclude_carriers:
        exclude_carriers = []

    carrier_dict = {
        "ocgt": "OCGT",
        "ccgt": "CCGT",
        "bioenergy": "biomass",
        "ccgt, thermal": "CCGT",
        "hard coal": "coal",
    }
    tech_dict = {
        "Run-Of-River": "ror",
        "Reservoir": "hydro",
        "Pumped Storage": "PHS",
    }
    ppl = (
        pd.read_csv(ppl_fn, index_col=0, dtype={"bus": "str"})
        .powerplant.to_pypsa_names()
        .rename(columns=str.lower)
        .replace({"carrier": carrier_dict, "technology": tech_dict})
    )

    # Replace carriers "natural gas" and "hydro" with the respective technology;
    # OCGT or CCGT and hydro, PHS, or ror)
    ppl["carrier"] = ppl.carrier.where(
        ~ppl.carrier.isin(["hydro", "natural gas"]), ppl.technology
    )

    cost_columns = [
        "VOM",
        "FOM",
        "efficiency",
        "capital_cost",
        "marginal_cost",
        "fuel",
        "lifetime",
    ]
    ppl = ppl.join(costs[cost_columns], on="carrier", rsuffix="_r")

    efficiency = ppl.efficiency
    if estimate_efficiencies and estimate_efficiencies["enable"]:
        efficiency = efficiency.combine_first(
            estimate_efficiency(ppl, estimate_efficiencies)
        )
    ppl["efficiency"] = efficiency.combine_first(ppl.efficiency_r)
    ppl["lifetime"] = (ppl.dateout - ppl.datein).fillna(np.inf)
    ppl["build_year"] = ppl.datein.fillna(0).astype(int)
    ppl["marginal_cost"] = (
        ppl.carrier.map(costs.VOM) + ppl.carrier.map(costs.fuel) / ppl.efficiency
    )

    strategies = {
        **DEFAULT_ONE_PORT_STRATEGIES,
        **{"country": "first"},
        **aggregation_strategies.get("generators", {}),
    }
    strategies = {k: v for k, v in strategies.items() if k in ppl.columns}

    to_aggregate = ~ppl.carrier.isin(exclude_carriers)
    df = ppl[to_aggregate].copy()

    if consider_efficiency_classes:
        quantiles = (
            [0.1, 0.9]
            if consider_efficiency_classes is True
            else consider_efficiency_classes
        )
        for c in df.carrier.unique():
            df_c = df.query("carrier == @c")
            thresholds = df_c.efficiency.quantile(quantiles).tolist()
            if thresholds[0] < thresholds[-1]:
                unique_thresholds, indices = np.unique(thresholds, return_index=True)
                labels = ["Q0"] + [
                    f"Q{int(quantiles[i] * 100)}" for i in sorted(indices)
                ]
                bins = [0.0] + unique_thresholds.tolist() + [1.0]
                suffix = pd.cut(df_c.efficiency, bins=bins, labels=labels).astype(str)
                df.update({"carrier": df_c.carrier + " " + suffix + " efficiency"})

    grouper = ["bus", "carrier"]
    weights = df.groupby(grouper).p_nom.transform(normed_or_uniform)

    for k, v in strategies.items():
        if v == "capacity_weighted_average":
            df[k] = df[k] * weights
            strategies[k] = pd.Series.sum

    aggregated = df.groupby(grouper, as_index=False).agg(strategies)
    aggregated.index = aggregated.bus + " " + aggregated.carrier
    aggregated.build_year = aggregated.build_year.astype(int)
    aggregated.carrier = aggregated.carrier.str.replace(
        r" Q\d+ efficiency", "", regex=True
    )

    disaggregated = ppl[~to_aggregate].copy()
    disaggregated.index = (
        disaggregated.bus
        + " "
        + disaggregated.carrier
        + " "
        + disaggregated.index.astype(str)
        + " "
        + disaggregated.name
    )
    disaggregated = disaggregated[aggregated.columns]

    return pd.concat([aggregated, disaggregated])


def attach_load(
    n: pypsa.Network,
    load_fn: str,
    scaling: float = 1.0,
) -> None:
    """
    Attach clustered load data to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to attach the load data to.
    load_fn : str
        Path to the clustered load data file.
    scaling : float, optional
        Scaling factor for the load data, by default 1.0.
    """
    load = (
        xr.open_dataarray(load_fn)
        .to_dataframe()
        .squeeze(axis=1)
        .unstack(level="time")
        .T
    )

    logger.info(f"Load data scaled by factor {scaling}.")
    load *= scaling

    n.add("Load", load.columns, bus=load.columns, p_set=load, carrier="electricity")


def set_transmission_costs(
    n: pypsa.Network,
    costs: pd.DataFrame,
    line_length_factor: float = 1.0,
    link_length_factor: float = 1.0,
) -> None:
    """
    Set the transmission costs for lines and links in the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to set the transmission costs for.
    costs : pd.DataFrame
        DataFrame containing the cost data.
    line_length_factor : float, optional
        Factor to scale the line length, by default 1.0.
    link_length_factor : float, optional
        Factor to scale the link length, by default 1.0.
    """
    n.lines["capital_cost"] = (
        n.lines["length"]
        * line_length_factor
        * costs.at["HVAC overhead", "capital_cost"]
    )

    if n.links.empty:
        return

    dc_b = n.links.carrier == "DC"

    # If there are no dc links, then the 'underwater_fraction' column
    # may be missing. Therefore we have to return here.
    if n.links.loc[dc_b].empty:
        return

    costs = (
        n.links.loc[dc_b, "length"]
        * link_length_factor
        * (
            (1.0 - n.links.loc[dc_b, "underwater_fraction"])
            * costs.at["HVDC overhead", "capital_cost"]
            + n.links.loc[dc_b, "underwater_fraction"]
            * costs.at["HVDC submarine", "capital_cost"]
        )
        + costs.at["HVDC inverter pair", "capital_cost"]
    )
    n.links.loc[dc_b, "capital_cost"] = costs


def attach_wind_and_solar(
    n: pypsa.Network,
    costs: pd.DataFrame,
    profile_filenames: dict,
    carriers: list | set,
    extendable_carriers: list | set,
    line_length_factor: float = 1.0,
    landfall_lengths: dict = None,
) -> None:
    """
    Attach wind and solar generators to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to attach the generators to.
    costs : pd.DataFrame
        DataFrame containing the cost data.
    profile_filenames : dict
        Dictionary containing the paths to the wind and solar profiles.
    carriers : list | set
        List of renewable energy carriers to attach.
    extendable_carriers : list | set
        List of extendable renewable energy carriers.
    line_length_factor : float, optional
        Factor to scale the line length, by default 1.0.
    landfall_lengths : dict, optional
        Dictionary containing the landfall lengths for offshore wind, by default None.
    """
    add_missing_carriers(n, carriers)

    if landfall_lengths is None:
        landfall_lengths = {}

    for car in carriers:
        if car == "hydro":
            continue

        landfall_length = landfall_lengths.get(car, 0.0)

        with xr.open_dataset(profile_filenames["profile_" + car]) as ds:
            if ds.indexes["bus"].empty:
                continue

            # if-statement for compatibility with old profiles
            if "year" in ds.indexes:
                ds = ds.sel(year=ds.year.min(), drop=True)

            ds = ds.stack(bus_bin=["bus", "bin"])

            supcar = car.split("-", 2)[0]
            if supcar == "offwind":
                distance = ds["average_distance"].to_pandas()
                distance.index = distance.index.map(flatten)
                submarine_cost = costs.at[car + "-connection-submarine", "capital_cost"]
                underground_cost = costs.at[
                    car + "-connection-underground", "capital_cost"
                ]
                connection_cost = line_length_factor * (
                    distance * submarine_cost + landfall_length * underground_cost
                )

                # Take 'offwind-float' capital cost for 'float', and 'offwind' capital cost for the rest ('ac' and 'dc')
                midcar = car.split("-", 2)[1]
                if midcar == "float":
                    capital_cost = (
                        costs.at[car, "capital_cost"]
                        + costs.at[car + "-station", "capital_cost"]
                        + connection_cost
                    )
                else:
                    capital_cost = (
                        costs.at["offwind", "capital_cost"]
                        + costs.at[car + "-station", "capital_cost"]
                        + connection_cost
                    )
                logger.info(
                    f"Added connection cost of {connection_cost.min():0.0f}-{connection_cost.max():0.0f} Eur/MW/a to {car}"
                )
            else:
                capital_cost = costs.at[car, "capital_cost"]

            buses = ds.indexes["bus_bin"].get_level_values("bus")
            bus_bins = ds.indexes["bus_bin"].map(flatten)

            p_nom_max = ds["p_nom_max"].to_pandas()
            p_nom_max.index = p_nom_max.index.map(flatten)

            p_max_pu = ds["profile"].to_pandas()
            p_max_pu.columns = p_max_pu.columns.map(flatten)

            n.add(
                "Generator",
                bus_bins,
                suffix=" " + car,
                bus=buses,
                carrier=car,
                p_nom_extendable=car in extendable_carriers["Generator"],
                p_nom_max=p_nom_max,
                marginal_cost=costs.at[supcar, "marginal_cost"],
                capital_cost=capital_cost,
                efficiency=costs.at[supcar, "efficiency"],
                p_max_pu=p_max_pu,
                lifetime=costs.at[supcar, "lifetime"],
            )


GENERATION_LIMITS = {"e_sum_min_pu": "e_sum_min", "e_sum_max_pu": "e_sum_max"}


def read_country_values(fn: str, year: int) -> pd.Series:
    """Return the column `year` of a country table, or its last column if there is none."""
    df = pd.read_csv(fn, index_col=0)
    try:
        df.columns = df.columns.astype(int)
        return df[year]
    except (ValueError, TypeError, KeyError):
        return df.iloc[:, -1]  # take last column if year selection fails


def clip_generation_limits(n: pypsa.Network, index: pd.Index) -> None:
    """
    Clip `e_sum_min` and `e_sum_max` of generators to what they can and must produce.

    `e_sum_min` is lowered to the energy available under `p_max_pu`, and
    `e_sum_max` is raised to the energy required by `p_min_pu` of generators
    that are not committable.
    """
    gens = n.generators.loc[index]
    weightings = n.snapshot_weightings.generators

    def energy(attr: str) -> pd.Series:
        p_pu = n.get_switchable_as_dense("Generator", attr, inds=index)
        return p_pu.mul(weightings, axis=0).sum() * gens.p_nom

    bounds = {
        "e_sum_min": ("upper", energy("p_max_pu"), "available"),
        "e_sum_max": (
            "lower",
            energy("p_min_pu").where(~gens.committable, 0.0),
            "must-run",
        ),
    }
    for attr, (side, bound, name) in bounds.items():
        clipped = gens[attr].clip(**{side: bound})
        changed = clipped != gens[attr]
        n.generators.loc[index, attr] = clipped
        adjustment = (clipped - gens[attr])[changed].abs()
        for carrier, values in adjustment.groupby(gens.carrier[changed]):
            logger.warning(
                f"Clipped {attr} of {len(values)} {carrier} generators to their "
                f"{name} energy, largest change {values.max():.1f} MWh."
            )


def set_generation_limits(
    n: pypsa.Network,
    conventional_params: dict,
    conventional_inputs: dict,
    sector_enabled: bool = False,
    foresight: str = "overnight",
    rolling_horizon: bool = False,
) -> None:
    """
    Set `e_sum_min` and `e_sum_max` of existing conventional generators.

    `conventional: <carrier>: e_sum_min_pu` and `e_sum_max_pu` are shares of the
    capacity times the modelled hours, given as a number or per country in a
    table. Extendable generators are skipped, and only electricity-only runs with
    overnight foresight and without rolling horizon are supported. The limits are
    then clipped with `clip_generation_limits`.
    """
    limits = {
        carrier: {
            attr: value
            for attr, value in params.items()
            if attr in GENERATION_LIMITS and value is not None
        }
        for carrier, params in conventional_params.items()
        if isinstance(params, dict)
    }
    limits = {carrier: attrs for carrier, attrs in limits.items() if attrs}
    if not limits:
        return

    reasons = [
        reason
        for reason, applies in [
            ("sector coupling is enabled", sector_enabled),
            (f"foresight is '{foresight}'", foresight != "overnight"),
            ("rolling horizon is enabled", rolling_horizon),
        ]
        if applies
    ]
    if reasons:
        logger.warning(
            f"Not setting annual generation limits for {', '.join(limits)} because "
            f"{' and '.join(reasons)}. They apply to electricity-only runs with "
            "overnight foresight and without rolling horizon."
        )
        return

    hours = n.snapshot_weightings.generators.sum()
    country = n.generators.bus.map(n.buses.country)
    year = n.snapshots[0].year
    for carrier, attrs in limits.items():
        gens = n.generators.query("carrier == @carrier")
        extendable = gens.index[gens.p_nom_extendable]
        if not extendable.empty:
            logger.warning(
                f"Skipping annual generation limits of {len(extendable)} extendable "
                f"{carrier} generators."
            )
        gens = gens.drop(extendable)
        for attr_pu, value in attrs.items():
            attr = GENERATION_LIMITS[attr_pu]
            if attr in conventional_params[carrier]:
                logger.warning(
                    f"conventional: {carrier}: {attr_pu} replaces {attr} of {carrier}."
                )
            fn = conventional_inputs.get(f"conventional_{carrier}_{attr_pu}")
            if fn is not None:
                share = country[gens.index].map(read_country_values(fn, year))
            else:
                share = pd.Series(float(value), index=gens.index)
            default = n.components["Generator"].defaults.loc[attr, "default"]
            n.generators.loc[gens.index, attr] = (
                (share * gens.p_nom * hours).fillna(default).astype(float)
            )
        clip_generation_limits(n, gens.index)


def attach_conventional_generators(
    n: pypsa.Network,
    costs: pd.DataFrame,
    ppl: pd.DataFrame,
    conventional_carriers: list,
    extendable_carriers: dict,
    renewable_carriers: set,
    conventional_params: dict,
    conventional_inputs: dict,
    unit_commitment: pd.DataFrame | None = None,
    fuel_price: pd.DataFrame | None = None,
    sector_enabled: bool = False,
    foresight: str = "overnight",
    rolling_horizon: bool = False,
) -> None:
    """
    Attach conventional generators to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to attach the generators to.
    costs : pd.DataFrame
        DataFrame containing the cost data.
    ppl : pd.DataFrame
        DataFrame containing the power plant data.
    conventional_carriers : list
        List of conventional energy carriers.
    extendable_carriers : dict
        Dictionary of extendable energy carriers.
    renewable_carriers : set
        Set of carriers added separately in attach_wind_and_solar().
    conventional_params : dict
        Dictionary of conventional generator parameters.
    conventional_inputs : dict
        Dictionary of conventional generator inputs.
    unit_commitment : pd.DataFrame, optional
        DataFrame containing unit commitment data, by default None.
    fuel_price : pd.DataFrame, optional
        DataFrame containing fuel price data, by default None.
    sector_enabled : bool, optional
        Whether the run is sector-coupled, by default False.
    foresight : str, optional
        Foresight mode of the run, by default "overnight".
    rolling_horizon : bool, optional
        Whether the network is solved with rolling horizon, by default False.
    """
    if ppl.empty:
        return

    carriers = list(
        set(conventional_carriers)
        | set(extendable_carriers["Generator"]) - set(renewable_carriers)
    )

    ppl = ppl.query("carrier in @carriers").copy()

    # reduce carriers to those in power plant dataset
    carriers = list(set(carriers) & set(ppl.carrier.unique()))
    add_missing_carriers(n, carriers)
    add_co2_emissions(n, costs, carriers)

    if unit_commitment is not None:
        committable_attrs = ppl.carrier.isin(unit_commitment).to_frame("committable")
        for attr in unit_commitment.index:
            default = n.components["Generator"].defaults.loc[attr, "default"]
            committable_attrs[attr] = ppl.carrier.map(unit_commitment.loc[attr]).fillna(
                default
            )
            # These values are given per MW, but PyPSA expects them in total.
            if attr in {"start_up_cost", "shut_down_cost", "stand_by_cost"}:
                committable_attrs[attr] *= ppl.p_nom
    else:
        committable_attrs = {}

    if fuel_price is not None:
        fuel_price = fuel_price.assign(
            OCGT=fuel_price["gas"], CCGT=fuel_price["gas"]
        ).drop("gas", axis=1)
        missing_carriers = list(set(carriers) - set(fuel_price))
        fuel_price = fuel_price.assign(**costs.fuel[missing_carriers])
        fuel_price = fuel_price.reindex(ppl.carrier, axis=1)
        fuel_price.columns = ppl.index
        marginal_cost = fuel_price.div(ppl.efficiency).add(ppl.carrier.map(costs.VOM))
    else:
        marginal_cost = ppl.marginal_cost

    # Define generators using modified ppl DataFrame
    caps = ppl.groupby("carrier").p_nom.sum().div(1e3).round(2)
    logger.info(f"Adding {len(ppl)} generators with capacities [GW]pp \n{caps}")

    n.add(
        "Generator",
        ppl.index,
        carrier=ppl.carrier,
        bus=ppl.bus,
        p_nom_min=ppl.p_nom.where(ppl.carrier.isin(conventional_carriers), 0),
        p_nom=ppl.p_nom.where(ppl.carrier.isin(conventional_carriers), 0),
        p_nom_extendable=ppl.carrier.isin(extendable_carriers["Generator"]),
        efficiency=ppl.efficiency,
        marginal_cost=marginal_cost,
        capital_cost=ppl.capital_cost,
        build_year=ppl.build_year,
        lifetime=ppl.lifetime,
        **committable_attrs,
    )

    for carrier in set(conventional_params) & set(carriers):
        # Generators with technology affected
        idx = n.generators.query("carrier == @carrier").index

        for attr in list(set(conventional_params[carrier]) & set(n.generators)):
            values = conventional_params[carrier][attr]

            if f"conventional_{carrier}_{attr}" in conventional_inputs:
                # Values affecting generators of technology k country-specific
                # First map generator buses to countries; then map countries to p_max_pu
                values = read_country_values(
                    conventional_inputs[f"conventional_{carrier}_{attr}"],
                    n.snapshots[0].year,
                )
                bus_values = n.buses.country.map(values)
                n.generators.update(
                    {attr: n.generators.loc[idx].bus.map(bus_values).dropna()}
                )
            else:
                # Single value affecting all generators of technology k indiscriminantely of country
                n.generators.loc[idx, attr] = values

    set_generation_limits(
        n,
        conventional_params,
        conventional_inputs,
        sector_enabled=sector_enabled,
        foresight=foresight,
        rolling_horizon=rolling_horizon,
    )


def attach_existing_batteries(
    n: pypsa.Network,
    costs: pd.DataFrame,
    ppl: pd.DataFrame,
) -> None:
    """Attach existing battery storage units from the power plant dataset."""
    batt = ppl.query('carrier == "battery"')
    if batt.empty:
        return

    add_missing_carriers(n, ["battery"])
    efficiency = np.sqrt(costs.at["battery inverter", "efficiency"])
    batt["max_hours"] = batt.max_hours.fillna(batt.max_hours.median())

    n.add(
        "StorageUnit",
        batt.index,
        carrier="battery",
        bus=batt.bus,
        p_nom=batt.p_nom,
        capital_cost=batt.capital_cost,
        max_hours=batt.max_hours,
        efficiency_store=efficiency,
        efficiency_dispatch=efficiency,
        cyclic_state_of_charge=True,
    )

    stats = (
        batt.groupby("country")
        .p_nom.sum()
        .div(1e3)
        .round(3)
        .sort_values(ascending=False)
    )
    logger.info(f"Added {len(batt)} existing battery storage units\n({stats} MW)")


def attach_hydro(
    n: pypsa.Network,
    costs: pd.DataFrame,
    ppl: pd.DataFrame,
    profile_hydro: str,
    hydro_capacities: str,
    carriers: list,
    **params,
) -> None:
    """
    Attach hydro generators and storage units to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to attach the hydro units to.
    costs : pd.DataFrame
        DataFrame containing the cost data.
    ppl : pd.DataFrame
        DataFrame containing the power plant data.
    profile_hydro : str
        Path to the hydro profile data.
    hydro_capacities : str
        Path to the hydro capacities data.
    carriers : list
        List of hydro energy carriers.
    **params :
        Additional parameters for hydro units.
    """
    add_missing_carriers(n, carriers)
    add_co2_emissions(n, costs, carriers)

    ror = ppl.query('carrier == "ror"')
    phs = ppl.query('carrier == "PHS"')
    hydro = ppl.query('carrier == "hydro"')

    country = ppl["bus"].map(n.buses.country).rename("country")

    inflow_idx = ror.index.union(hydro.index)
    inflow_t = pd.DataFrame()
    if not inflow_idx.empty:
        dist_key = ppl.loc[inflow_idx, "p_nom"].groupby(country).transform(normed)

        with xr.open_dataarray(profile_hydro) as inflow:
            inflow_countries = pd.Index(country[inflow_idx])
            missing_c = inflow_countries.unique().difference(
                inflow.indexes["countries"]
            )
            assert missing_c.empty, (
                f"'{profile_hydro}' is missing "
                f"inflow time-series for at least one country: {', '.join(missing_c)}"
            )

            inflow_t = (
                inflow.sel(countries=inflow_countries)
                .rename({"countries": "name"})
                .assign_coords(name=inflow_idx)
                .transpose("time", "name")
                .to_pandas()
                .multiply(dist_key, axis=1)
            )

    if "ror" in carriers and not ror.empty:
        n.add(
            "Generator",
            ror.index,
            carrier="ror",
            bus=ror["bus"],
            p_nom=ror["p_nom"],
            efficiency=costs.at["ror", "efficiency"],
            capital_cost=costs.at["ror", "capital_cost"],
            weight=ror["p_nom"],
            p_max_pu=(
                inflow_t[ror.index]
                .divide(ror["p_nom"], axis=1)
                .where(lambda df: df <= 1.0, other=1.0)
            ),
        )

    if "PHS" in carriers and not phs.empty:
        # fill missing max hours to params value and
        # assume no natural inflow due to lack of data
        max_hours = params["PHS_max_hours"]
        phs = phs.replace({"max_hours": {0: max_hours, np.nan: max_hours}})
        n.add(
            "StorageUnit",
            phs.index,
            carrier="PHS",
            bus=phs["bus"],
            p_nom=phs["p_nom"],
            capital_cost=costs.at["PHS", "capital_cost"],
            max_hours=phs["max_hours"],
            efficiency_store=np.sqrt(costs.at["PHS", "efficiency"]),
            efficiency_dispatch=np.sqrt(costs.at["PHS", "efficiency"]),
            cyclic_state_of_charge=True,
        )

    if "hydro" in carriers and not hydro.empty:
        hydro_max_hours = params["hydro_max_hours"]

        assert hydro_capacities is not None, "No path for hydro capacities given."

        hydro_stats = pd.read_csv(
            hydro_capacities, comment="#", na_values="-", index_col=0
        )
        e_target = hydro_stats["E_store[TWh]"].clip(lower=0.2) * 1e6
        listed_max_hours = hydro.max_hours.fillna(0)

        if hydro_max_hours == "energy_capacity_totals_by_country":
            # spread the storage missing from the plant data over all units by p_nom,
            # since plants with and without listed storage are aggregated per bus
            # watch out some p_nom values like IE's are totally underrepresented
            e_listed = (hydro.p_nom * listed_max_hours).groupby(hydro.country).sum()
            e_missing = (e_target - e_listed).clip(lower=0)
            max_hours_country = e_missing / hydro.groupby("country").p_nom.sum()
            hydro_max_hours = listed_max_hours + hydro.country.map(max_hours_country)

        elif hydro_max_hours == "estimate_by_large_installations":
            max_hours_country = e_target / (hydro_stats["p_nom_discharge[GW]"] * 1e3)
            hydro_max_hours = hydro.country.map(max_hours_country)
        else:
            raise ValueError(f"Unknown hydro_max_hours method: {hydro_max_hours}")

        missing_countries = pd.Index(hydro["country"].unique()).difference(
            max_hours_country.dropna().index
        )
        if not missing_countries.empty:
            logger.warning(
                f"No hydro storage totals for {', '.join(missing_countries)}; keeping listed max_hours or assuming max_hours=6."
            )
        hydro_max_hours = hydro_max_hours.fillna(
            listed_max_hours.where(listed_max_hours > 0)
        ).fillna(6)

        if params["flatten_dispatch"]:
            buffer = params["flatten_dispatch_buffer"]
            average_capacity_factor = inflow_t[hydro.index].mean() / hydro["p_nom"]
            p_max_pu = (average_capacity_factor + buffer).clip(upper=1)
        else:
            p_max_pu = 1

        n.add(
            "StorageUnit",
            hydro.index,
            carrier="hydro",
            bus=hydro["bus"],
            p_nom=hydro["p_nom"],
            max_hours=hydro_max_hours,
            capital_cost=costs.at["hydro", "capital_cost"],
            marginal_cost=costs.at["hydro", "marginal_cost"],
            p_max_pu=p_max_pu,  # dispatch
            p_min_pu=0.0,  # store
            # inflow is scaled to EIA generation, which is net generation
            # including turbine losses
            efficiency_dispatch=1.0,
            efficiency_store=0.0,
            cyclic_state_of_charge=True,
            inflow=inflow_t.loc[:, hydro.index],
        )


def attach_renewable_powerplants(
    n: pypsa.Network, tech_map: dict[str, list[str]], smk_inputs: list[str]
) -> None:
    """
    Attach renewable capacities from the GEM dataset to the network.

    Args:
    - n: The PyPSA network to attach the capacities to.
    - tech_map: A dictionary mapping fuel types to carrier names.

    Returns:
    - None
    """
    tech_string = ", ".join(tech_map.values())
    logger.info(
        f"Using powerplantmatching renewable capacities for carriers {tech_string}."
    )

    df = pd.read_csv(smk_inputs["powerplants"], index_col=0).drop("bus", axis=1)
    technology_b = ~df.Technology.isin(["Onshore", "Offshore"])
    df["Fueltype"] = df.Fueltype.where(technology_b, df.Technology).replace(
        {"Solar": "PV"}
    )

    for fueltype, carrier in tech_map.items():
        fn = smk_inputs.get(f"class_regions_{carrier}")
        class_regions = gpd.read_file(fn)

        df_fueltype = df.query("Fueltype == @fueltype")
        geometry = gpd.points_from_xy(df_fueltype.lon, df_fueltype.lat)
        caps = gpd.GeoDataFrame(df_fueltype, geometry=geometry, crs=4326)
        caps = caps.sjoin(class_regions)
        caps = caps.groupby(["bus", "bin"]).Capacity.sum()
        caps.index = caps.index.map(flatten) + " " + carrier

        n.generators.update({"p_nom": caps.dropna()})
        n.generators.update({"p_nom_min": caps.dropna()})


def estimate_renewable_capacities(
    n: pypsa.Network,
    year: int,
    tech_map: dict,
    expansion_limit: float | bool,
    countries: list,
) -> None:
    """
    Estimate a different between renewable capacities in the network and
    reported country totals from IRENASTAT dataset. Distribute the difference
    with a heuristic.

    Heuristic: n.generators_t.p_max_pu.mean() * n.generators.p_nom_max

    Args:
    - n: The PyPSA network.
    - year: The year of optimisation.
    - tech_map: A dictionary mapping fuel types to carrier names.
    - expansion_limit: Boolean value from config file
    - countries: A list of country codes to estimate capacities for.

    Returns:
    - None
    """
    if not len(countries) or not len(tech_map):
        return

    capacities = pm.data.IRENASTAT().powerplant.convert_country_to_alpha2()
    capacities = capacities.query(
        "Year == @year and Technology in @tech_map and Country in @countries"
    )
    capacities = capacities.groupby(["Technology", "Country"]).Capacity.sum()

    logger.info(
        f"Heuristics applied to distribute renewable capacities [GW]: "
        f"\n{capacities.groupby('Technology').sum().div(1e3).round(2)}"
    )

    for ppm_technology, tech in tech_map.items():
        tech_i = n.generators.query("carrier == @tech").index
        if ppm_technology in capacities.index.get_level_values("Technology"):
            stats = capacities.loc[ppm_technology].reindex(countries, fill_value=0.0)
        else:
            stats = pd.Series(0.0, index=countries)
        country = n.generators.bus[tech_i].map(n.buses.country)
        existent = n.generators.p_nom[tech_i].groupby(country).sum()
        missing = stats - existent
        dist = n.generators_t.p_max_pu.mean() * n.generators.p_nom_max

        n.generators.loc[tech_i, "p_nom"] += (
            dist[tech_i]
            .groupby(country)
            .transform(lambda s: normed(s) * missing[s.name])
            .where(lambda s: s > 0.1, 0.0)  # only capacities above 100kW
        )
        n.generators.loc[tech_i, "p_nom_min"] = n.generators.loc[tech_i, "p_nom"]

        if expansion_limit:
            assert np.isscalar(expansion_limit)
            logger.info(
                f"Reducing capacity expansion limit to {expansion_limit * 100:.2f}% of installed capacity."
            )
            n.generators.loc[tech_i, "p_nom_max"] = (
                expansion_limit * n.generators.loc[tech_i, "p_nom_min"]
            )


def get_available_storage_carriers(carriers: list[str]) -> list[str]:
    """
    Filter and register available storage carriers from a given list.
    """
    implemented = set(STORE_LOOKUP.keys())
    input_carriers = set(carriers)

    not_implemented = input_carriers - implemented
    if not_implemented:
        logger.warning(
            "The following carriers are not implemented as storage technologies in PyPSA-Eur and will be skipped:\n - "
            + "\n - ".join(sorted(not_implemented))
        )

    available_carriers = sorted(input_carriers & implemented)

    return available_carriers


def attach_storageunits(
    n: pypsa.Network,
    costs: pd.DataFrame,
    buses_i: pd.Index,
    extendable_carriers: list,
    max_hours: dict,
) -> None:
    """
    Attach storage units to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to attach the storage units to.
    costs : pd.DataFrame
        DataFrame containing the cost data.
    buses_i : list
        List of high voltage electricity buses.
    extendable_carriers : list
        List of extendable storage units carrier names.
    max_hours : dict
        Dictionary of maximum hours for storage units.
    """
    available_carriers = get_available_storage_carriers(extendable_carriers)
    n.add("Carrier", available_carriers)

    for carrier in available_carriers:
        max_hour = max_hours.get(carrier)
        if max_hour is None:
            logger.warning(f"No max_hours defined for carrier '{carrier}'. Skipping.")
            continue

        lookup = STORE_LOOKUP[carrier]
        if "bicharger" in lookup:
            lookup_charge = lookup_discharge = lookup["bicharger"]
        else:
            lookup_charge = lookup["charger"]
            lookup_discharge = lookup["discharger"]

        roundtrip_correction = lookup.get("roundtrip_correction", 1)

        efficiency_store = costs.at[lookup_charge, "efficiency"] ** roundtrip_correction
        efficiency_dispatch = (
            costs.at[lookup_discharge, "efficiency"] ** roundtrip_correction
        )

        # A dispatched-basis `max_hours` counts hours at rated output, so the store must
        # be larger by 1/efficiency_dispatch
        if lookup.get("energy_basis") == "dispatched":
            max_hour /= efficiency_dispatch
            logger.info(
                f"'{carrier}' max_hours counts hours at rated output; sizing its store "
                f"to {max_hour:.2f} h at efficiency_dispatch={efficiency_dispatch:.2f}."
            )

        n.add(
            "StorageUnit",
            buses_i,
            " " + carrier,
            bus=buses_i,
            carrier=carrier,
            p_nom_extendable=True,
            capital_cost=costs.at[carrier, "capital_cost"],
            marginal_cost=costs.at[carrier, "marginal_cost"],
            efficiency_store=efficiency_store,
            efficiency_dispatch=efficiency_dispatch,
            max_hours=max_hour,
            cyclic_state_of_charge=True,
            lifetime=costs.at[carrier, "lifetime"],
        )

    logger.info(
        "Add the following technologies as storage units:\n - "
        + "\n - ".join(available_carriers)
    )


def attach_stores(
    n: pypsa.Network,
    costs: pd.DataFrame,
    buses_i: pd.Index,
    extendable_carriers: list,
) -> None:
    """
    Attach stores to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to attach the stores to.
    costs : pd.DataFrame
        DataFrame containing the cost data.
    buses_i : list
        List of high voltage electricity buses.
    extendable_carriers : list
        List of extendable storage carrier names.
    """
    available_carriers = get_available_storage_carriers(extendable_carriers)
    n.add("Carrier", available_carriers)

    for carrier in available_carriers:
        lookup = STORE_LOOKUP[carrier]
        lookup_store = lookup["store"]
        if "bicharger" in lookup:
            lookup_charge = lookup_discharge = lookup["bicharger"]
        else:
            lookup_charge = lookup["charger"]
            lookup_discharge = lookup["discharger"]

        roundtrip_correction = lookup.get("roundtrip_correction", 1)

        bus_names = buses_i + f" {carrier}"
        charge_name = "Electrolysis" if lookup_charge == "electrolysis" else "charger"
        discharge_name = (
            "Fuel Cell" if lookup_discharge == "fuel cell" else "discharger"
        )

        discharge_capital_cost = (
            0.0 if "bicharger" in lookup else costs.at[lookup_discharge, "capital_cost"]
        )
        if lookup_discharge == "fuel cell":
            # NB: fuel cell investment cost is per MWel
            discharge_capital_cost *= costs.at[lookup_discharge, "efficiency"]

        store_capital_cost = costs.at[lookup_store, "capital_cost"]
        if lookup.get("energy_basis") == "dispatched":
            # convert cost per MWh dispatched to cost per MWh stored
            store_capital_cost *= (
                costs.at[lookup_discharge, "efficiency"] ** roundtrip_correction
            )

        n.add(
            "Bus",
            bus_names,
            location=buses_i,
            carrier=carrier,
            x=n.buses.loc[list(buses_i)].x.values,
            y=n.buses.loc[list(buses_i)].y.values,
        )

        n.add(
            "Store",
            bus_names,
            bus=bus_names,
            e_cyclic=True,
            e_nom_extendable=True,
            carrier=carrier,
            capital_cost=store_capital_cost,
            lifetime=costs.at[lookup_store, "lifetime"],
        )

        n.add("Carrier", [f"{carrier} {charge_name}", f"{carrier} {discharge_name}"])

        n.add(
            "Link",
            bus_names,
            suffix=f" {charge_name}",
            bus0=buses_i,
            bus1=bus_names,
            carrier=f"{carrier} {charge_name}",
            efficiency=costs.at[lookup_charge, "efficiency"] ** roundtrip_correction,
            capital_cost=costs.at[lookup_charge, "capital_cost"],
            p_nom_extendable=True,
            marginal_cost=costs.at[lookup_charge, "marginal_cost"],
            lifetime=costs.at[lookup_charge, "lifetime"],
        )

        n.add(
            "Link",
            bus_names,
            suffix=f" {discharge_name}",
            bus0=bus_names,
            bus1=buses_i,
            carrier=f"{carrier} {discharge_name}",
            efficiency=costs.at[lookup_discharge, "efficiency"] ** roundtrip_correction,
            capital_cost=discharge_capital_cost,
            p_nom_extendable=True,
            marginal_cost=costs.at[lookup_discharge, "marginal_cost"],
            lifetime=costs.at[lookup_discharge, "lifetime"],
        )

    logger.info(
        "Add the following storage technologies as stores and links:\n - "
        + "\n - ".join(available_carriers)
    )


def main(
    n: pypsa.Network,
    inputs,
    params,
    costs: pd.DataFrame,
) -> None:
    logger.info("Adding electricity components")
    foresight = params.foresight

    landfall_lengths = {
        tech: settings["landfall_length"]
        for tech, settings in params.renewable.items()
        if "landfall_length" in settings
    }

    if inputs.powerplants:
        ppl = load_and_aggregate_powerplants(
            inputs.powerplants,
            costs,
            consider_efficiency_classes=params.clustering[
                "consider_efficiency_classes"
            ],
            aggregation_strategies=params.clustering["aggregation_strategies"],
            exclude_carriers=params.clustering["exclude_carriers"],
            estimate_efficiencies=params.conventional["estimate_efficiencies"],
        )
    else:
        ppl = pd.DataFrame()

    attach_load(
        n,
        inputs["load"],
        params.load["scaling_factor"],
    )

    set_transmission_costs(
        n,
        costs,
        params.lines["length_factor"],
        params.links["length_factor"],
    )

    renewable_carriers = set(params.electricity["renewable_carriers"])
    extendable_carriers = params.electricity["extendable_carriers"]
    conventional_carriers = params.electricity["conventional_carriers"]
    if params.sector["enabled"]:
        # with myopic or perfect foresight, add_existing_baseyear adds nuclear as links
        sector_carriers = SECTOR_CARRIERS | (
            {"nuclear"} if foresight != "overnight" else set()
        )
        conventional_carriers = sorted(set(conventional_carriers) - sector_carriers)
        extendable_carriers = {
            c: sorted(set(carriers) - sector_carriers)
            for c, carriers in extendable_carriers.items()
        }
    conventional_inputs = {
        k: v for k, v in inputs.items() if k.startswith("conventional_")
    }

    if params.conventional["unit_commitment"]:
        unit_commitment = pd.read_csv(inputs.unit_commitment, index_col=0)
    else:
        unit_commitment = None

    if params.conventional["dynamic_fuel_price"]:
        fuel_price = pd.read_csv(
            inputs.fuel_price, index_col=0, header=0, parse_dates=True
        )
        fuel_price = fuel_price.reindex(n.snapshots, method="ffill")
    else:
        fuel_price = None

    attach_conventional_generators(
        n,
        costs,
        ppl,
        conventional_carriers,
        extendable_carriers,
        renewable_carriers,
        conventional_params=params.conventional,
        conventional_inputs=conventional_inputs,
        unit_commitment=unit_commitment,
        fuel_price=fuel_price,
        sector_enabled=params.sector["enabled"],
        foresight=foresight,
        rolling_horizon=params.rolling_horizon or params.operations_rolling_horizon,
    )

    attach_wind_and_solar(
        n,
        costs,
        inputs,
        renewable_carriers,
        extendable_carriers,
        params.lines["length_factor"],
        landfall_lengths,
    )

    if "hydro" in renewable_carriers:
        p = params.renewable["hydro"].copy()
        carriers = p.pop("carriers")
        attach_hydro(
            n,
            costs,
            ppl,
            inputs.profile_hydro,
            inputs.hydro_capacities,
            carriers,
            **p,
        )

    estimate_renewable_caps = params.electricity["estimate_renewable_capacities"]
    if estimate_renewable_caps["enable"]:
        if foresight != "overnight":
            logger.info(
                "Skipping renewable capacity estimation because they are added later "
                "in add_existing_baseyear with foresight mode 'myopic'."
            )
        else:
            tech_map = estimate_renewable_caps["technology_mapping"]
            tech_map = {k: v for k, v in tech_map.items() if v in renewable_carriers}
            expansion_limit = estimate_renewable_caps["expansion_limit"]
            year = estimate_renewable_caps["year"]

            if estimate_renewable_caps["from_powerplantmatching"]:
                attach_renewable_powerplants(n, tech_map, inputs)

            if estimate_renewable_caps["from_irenastat"]:
                estimate_renewable_capacities(
                    n, year, tech_map, expansion_limit, params.countries
                )

    update_p_nom_max(n)

    max_hours = params.electricity["max_hours"]
    attach_storageunits(
        n, costs, n.buses.index, extendable_carriers["StorageUnit"], max_hours
    )
    attach_stores(n, costs, n.buses.index, extendable_carriers["Store"])

    if params.electricity["estimate_battery_capacities"]:
        attach_existing_batteries(n, costs, ppl)

    logger.info("Completed electricity components")
