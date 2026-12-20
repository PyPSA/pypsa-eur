# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Add the sector-coupling components to the network: demand and supply technologies for buildings, transport, industry, agriculture, shipping and aviation, plus the carrier infrastructure connecting them.

Starting from the electricity network, the script adds carrier buses, CO2
tracking and conventional generation, then the sectors enabled in the
configuration: land transport, heating, biomass, ammonia, methanol, industry,
shipping, aviation, waste heat and agriculture. Optional infrastructure follows:
hydrogen and gas networks, direct air capture, a CO2 network, Allam cycle gas
turbines, electricity and gas distribution grids, enhanced geothermal and
energy imports. Demands come from the population-weighted energy and heat
totals and the industrial demand per node; technology costs come from the cost
assumptions of the planning horizon.

!!! note "Called from compose_network"
    This module has no Snakemake rule of its own. Its `main` function is
    called by [compose_network][].
"""

import logging
from collections.abc import Sequence
from itertools import product
from types import SimpleNamespace

import geopandas as gpd
import networkx as nx
import numpy as np
import pandas as pd
import pypsa
import xarray as xr
from networkx.algorithms import complement
from networkx.algorithms.connectivity.edge_augmentation import k_edge_augmentation
from pypsa.geo import haversine_pts

from scripts._helpers import (
    get,
    get_temporal_resolution,
)
from scripts.add_electricity import flatten
from scripts.build_transport_demand import transport_degree_factor
from scripts.definitions.heat_sector import HeatSector
from scripts.definitions.heat_system import HeatSystem

logger = logging.getLogger(__name__)


def define_spatial(nodes: pd.Index, options: dict) -> SimpleNamespace:
    """
    Namespace for spatial.

    Parameters
    ----------
    nodes : list-like
    """

    spatial = SimpleNamespace(nodes=nodes)

    # biomass

    spatial.biomass = SimpleNamespace()

    if options["biomass_spatial"]:
        spatial.biomass.nodes = nodes + " solid biomass"
        spatial.biomass.nodes_unsustainable = nodes + " unsustainable solid biomass"
        spatial.biomass.bioliquids = nodes + " unsustainable bioliquids"
        spatial.biomass.locations = nodes
    else:
        spatial.biomass.nodes = ["EU solid biomass"]
        spatial.biomass.nodes_unsustainable = ["EU unsustainable solid biomass"]
        spatial.biomass.bioliquids = ["EU unsustainable bioliquids"]
        spatial.biomass.locations = ["EU"]
    spatial.biomass.industry = nodes + " solid biomass for industry"
    spatial.biomass.industry_cc = nodes + " solid biomass for industry CC"
    spatial.biomass.industry.locations = nodes

    spatial.biomass.df = pd.DataFrame(vars(spatial.biomass), index=nodes)

    # waste

    spatial.waste = SimpleNamespace()

    if options["waste_spatial"]:
        spatial.waste.nodes = nodes + " non-sequestered HVC"
        spatial.waste.msw = nodes + " municipal solid waste"
        spatial.waste.locations = nodes
    else:
        spatial.waste.nodes = ["EU non-sequestered HVC"]
        spatial.waste.msw = ["EU municipal solid waste"]
        spatial.waste.locations = ["EU"]

    # co2

    spatial.co2 = SimpleNamespace()

    if options["co2_spatial"]:
        spatial.co2.nodes = nodes + " co2 stored"
        spatial.co2.locations = nodes
        spatial.co2.vents = nodes + " co2 vent"
        spatial.co2.process_emissions = nodes + " process emissions"
        spatial.co2.dense = nodes + " co2 dense"
    else:
        spatial.co2.nodes = ["co2 stored"]
        spatial.co2.locations = ["EU"]
        spatial.co2.vents = ["co2 vent"]
        spatial.co2.process_emissions = ["process emissions"]
        spatial.co2.dense = ["co2 dense"]

    spatial.co2.df = pd.DataFrame(vars(spatial.co2), index=nodes)

    # gas

    spatial.gas = SimpleNamespace()

    if options["gas_network"]:
        spatial.gas.nodes = nodes + " gas"
        spatial.gas.locations = nodes
        spatial.gas.biogas = nodes + " biogas"
        spatial.gas.biogas_to_gas = nodes + " biogas to gas"
        spatial.gas.biogas_to_gas_cc = nodes + " biogas to gas CC"
    else:
        spatial.gas.nodes = ["EU gas"]
        spatial.gas.locations = ["EU"]
        spatial.gas.biogas = ["EU biogas"]
        spatial.gas.biogas_to_gas = ["EU biogas to gas"]
        if options["biomass_spatial"]:
            spatial.gas.biogas_to_gas_cc = nodes + " biogas to gas CC"
        else:
            spatial.gas.biogas_to_gas_cc = ["EU biogas to gas CC"]
    spatial.gas.industry = nodes + " gas for industry"
    spatial.gas.industry_cc = nodes + " gas for industry CC"
    spatial.gas.industry.locations = nodes

    spatial.gas.df = pd.DataFrame(vars(spatial.gas), index=nodes)

    # ammonia

    if options["ammonia"]:
        spatial.ammonia = SimpleNamespace()
        if options["ammonia"] == "regional":
            spatial.ammonia.nodes = nodes + " NH3"
            spatial.ammonia.locations = nodes
        else:
            spatial.ammonia.nodes = ["EU NH3"]
            spatial.ammonia.locations = ["EU"]

        spatial.ammonia.df = pd.DataFrame(vars(spatial.ammonia), index=nodes)

    # hydrogen
    spatial.h2 = SimpleNamespace()
    spatial.h2.nodes = nodes + " H2"
    spatial.h2.locations = nodes

    # methanol

    # beware: unlike other carriers, uses locations rather than locations+carriername
    # this allows to avoid separation between nodes and locations

    spatial.methanol = SimpleNamespace()

    spatial.methanol.nodes = ["EU methanol"]
    spatial.methanol.locations = ["EU"]

    methanol = options["methanol"]
    if methanol and methanol["regional_methanol_demand"]:
        spatial.methanol.demand_locations = nodes
        spatial.methanol.industry = nodes + " industry methanol"
        spatial.methanol.shipping = nodes + " shipping methanol"
    else:
        spatial.methanol.demand_locations = ["EU"]
        spatial.methanol.shipping = ["EU shipping methanol"]
        spatial.methanol.industry = ["EU industry methanol"]

    # oil
    spatial.oil = SimpleNamespace()

    spatial.oil.nodes = ["EU oil"]
    spatial.oil.locations = ["EU"]

    if options["regional_oil_demand"]:
        spatial.oil.demand_locations = nodes
        spatial.oil.naphtha = nodes + " naphtha for industry"
        spatial.oil.kerosene = nodes + " kerosene for aviation"
        spatial.oil.shipping = nodes + " shipping oil"
        spatial.oil.agriculture_machinery = nodes + " agriculture machinery oil"
        spatial.oil.land_transport = nodes + " land transport oil"
    else:
        spatial.oil.demand_locations = ["EU"]
        spatial.oil.naphtha = ["EU naphtha for industry"]
        spatial.oil.kerosene = ["EU kerosene for aviation"]
        spatial.oil.shipping = ["EU shipping oil"]
        spatial.oil.agriculture_machinery = ["EU agriculture machinery oil"]
        spatial.oil.land_transport = ["EU land transport oil"]

    # uranium
    spatial.uranium = SimpleNamespace()
    spatial.uranium.nodes = ["EU uranium"]
    spatial.uranium.locations = ["EU"]

    # coal
    spatial.coal = SimpleNamespace()
    spatial.coal.nodes = ["EU coal"]
    spatial.coal.locations = ["EU"]

    if options["regional_coal_demand"]:
        spatial.coal.demand_locations = nodes
        spatial.coal.industry = nodes + " coal for industry"
    else:
        spatial.coal.demand_locations = ["EU"]
        spatial.coal.industry = ["EU coal for industry"]

    # lignite
    spatial.lignite = SimpleNamespace()
    spatial.lignite.nodes = ["EU lignite"]
    spatial.lignite.locations = ["EU"]

    # deep geothermal
    spatial.geothermal_heat = SimpleNamespace()
    spatial.geothermal_heat.nodes = ["EU enhanced geothermal systems"]
    spatial.geothermal_heat.locations = ["EU"]

    # industry
    spatial.hbi = SimpleNamespace()
    if options["hbi_relocation"]:
        spatial.hbi.nodes = ["EU hbi"]
        spatial.hbi.location = ["EU"]
    else:
        spatial.hbi.nodes = nodes + " hbi"
        spatial.hbi.location = nodes

    spatial.steel = SimpleNamespace()
    spatial.steel.nodes = nodes + " steel"
    spatial.steel.location = nodes

    spatial.cement = SimpleNamespace()
    spatial.cement.nodes = nodes + " cement"
    spatial.cement.heat = nodes + " cement heat"
    spatial.cement.location = nodes

    return spatial


def determine_emission_sectors(options: dict, international_bunkers: bool) -> list[str]:
    """
    List the inventory sectors that the model covers.

    International aviation and navigation count only if `international_bunkers` is set.
    """
    sectors = ["electricity"]
    if options["transport"]:
        sectors += ["rail non-elec", "road non-elec"]
    if options["heating"]:
        sectors += ["residential non-elec", "services non-elec"]
    if options["industry"]:
        sectors += [
            "industrial non-elec",
            "industrial processes",
            "domestic aviation",
            "domestic navigation",
        ]
        if international_bunkers:
            sectors += ["international aviation", "international navigation"]
    if options["agriculture"]:
        sectors += ["agriculture"]

    return sectors


def co2_emissions_year(
    countries: list[str],
    co2_totals: str,
    options: dict,
    international_bunkers: bool,
    year: int,
) -> float:
    """
    Calculate CO2 emissions in Gt of the modelled sectors in one specific year (e.g. 1990).
    """
    co2 = pd.read_csv(co2_totals, index_col=[0, 1])
    sectors = determine_emission_sectors(options, international_bunkers)

    # convert MtCO2 to GtCO2
    return co2.loc[(countries, year), sectors].sum().sum() / 1e3


def haversine(p, n):
    coord0 = n.buses.loc[p.bus0, ["x", "y"]].values
    coord1 = n.buses.loc[p.bus1, ["x", "y"]].values
    return 1.5 * haversine_pts(coord0, coord1)


def create_network_topology(
    n: pypsa.Network,
    prefix: str,
    carriers: Sequence[str] = ("DC",),
    connector: str = " -> ",
    bidirectional: bool = True,
    include_lines: bool = True,
) -> pd.DataFrame:
    """
    Create a network topology from transmission lines and link carrier
    selection.

    Parameters
    ----------
    n : pypsa.Network
    prefix : str
    carriers : list-like
    connector : str
    bidirectional : bool, default True
        True: one link for each connection
        False: one link for each connection and direction (back and forth)
    include_lines : bool, default True
        Include the AC lines in addition to the links of the selected carriers.

    Returns
    -------
    pd.DataFrame with columns bus0, bus1, length, underwater_fraction
    """

    ln_attrs = ["bus0", "bus1", "length"]
    lk_attrs = ["bus0", "bus1", "length", "underwater_fraction"]
    lk_attrs = n.links.columns.intersection(lk_attrs)

    lines = n.lines[ln_attrs] if include_lines else None
    candidates = pd.concat(
        [lines, n.links.loc[n.links.carrier.isin(carriers), lk_attrs]]
    ).fillna(0)

    # base network topology purely on location not carrier
    candidates["bus0"] = candidates.bus0.map(n.buses.location)
    candidates["bus1"] = candidates.bus1.map(n.buses.location)

    positive_order = candidates.bus0 < candidates.bus1
    candidates_p = candidates[positive_order]
    swap_buses = {"bus0": "bus1", "bus1": "bus0"}
    candidates_n = candidates[~positive_order].rename(columns=swap_buses)
    candidates = pd.concat([candidates_p, candidates_n])

    def make_index(c: pd.Series) -> str:
        return prefix + c.bus0 + connector + c.bus1

    topo = candidates.groupby(["bus0", "bus1"], as_index=False).mean()
    topo.index = topo.apply(make_index, axis=1)

    if not bidirectional:
        topo_reverse = topo.copy()
        topo_reverse.rename(columns=swap_buses, inplace=True)
        topo_reverse.index = topo_reverse.apply(make_index, axis=1)
        topo = pd.concat([topo, topo_reverse])

    return topo


def read_transport_corridors(
    fn: str, length_factor: float, carriers: list[str]
) -> dict[str, pd.DataFrame]:
    """
    Read the candidate transport corridors between locations per carrier.

    Parameters
    ----------
    fn : str
        Path to the candidate corridors from ``build_transmission_topology``.
    length_factor : float
        Factor applied to the great-circle lengths of the corridors.
    carriers : list[str]
        Carriers with a boolean selection column in the file.

    Returns
    -------
    dict[str, pd.DataFrame]
        Per carrier, the corridors with index ``"bus0 -> bus1"`` and columns
        bus0, bus1, length, underwater_fraction.
    """
    columns = ["bus0", "bus1", "length", "underwater_fraction"]
    corridors = gpd.read_file(fn)
    if corridors.empty:  # e.g. single bus; an empty GeoJSON has no columns
        return {c: pd.DataFrame(columns=columns) for c in carriers}
    corridors = corridors.set_index("name")
    corridors["length"] *= length_factor
    return {c: pd.DataFrame(corridors.loc[corridors[c], columns]) for c in carriers}


def add_carrier_buses(
    n: pypsa.Network,
    carrier: str,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    cf_industry: dict | None = None,
    nodes: pd.Index | list | set | None = None,
) -> None:
    """
    Add buses and associated components for a specific carrier to the network.

    Creates a new carrier type in the network and adds corresponding buses, stores,
    and potentially generators depending on the carrier type. Special handling is
    implemented for fossil fuels, particularly oil which may include refining processes.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    carrier : str
        Name of the energy carrier (e.g., 'gas', 'oil', 'coal', 'nuclear')
    costs : pd.DataFrame
        DataFrame containing cost assumptions for different technologies and fuels
    spatial : SimpleNamespace
        Namespace containing spatial information for different carriers, including
        nodes and locations
    options : dict
        Configuration dictionary, must contain 'fossil_fuels' boolean
    cf_industry : dict, optional
        Dictionary of industrial conversion factors, must contain 'oil_refining_emissions'
        if carrier is 'oil'
    nodes : pd.Index or list or set, optional
        Nodes where the carrier should be added. If None, nodes are taken from
        spatial data for the carrier

    Returns
    -------
    None
        Modifies the network object in-place by adding new components

    Notes
    -----
    - For gas carriers, energy is tracked in MWh_LHV (Lower Heating Value)
    - For other carriers, energy is tracked in MWh_th (thermal)
    - Special handling is implemented for oil refining emissions
    - Storage costs are technology-specific and based on volumetric capacity
    """
    if nodes is None:
        nodes = vars(spatial)[carrier].nodes
    location = vars(spatial)[carrier].locations

    # skip if carrier already exists
    if carrier in n.carriers.index:
        return

    if not isinstance(nodes, pd.Index):
        nodes = pd.Index(nodes)

    n.add("Carrier", carrier)

    unit = "MWh_LHV" if carrier == "gas" else "MWh_th"

    # Calculate carrier-specific storage costs
    if carrier == "gas":
        capital_cost = costs.at["gas storage", "capital_cost"]
    elif carrier == "oil":
        # based on https://www.engineeringtoolbox.com/fuels-higher-calorific-values-d_169.html
        mwh_per_m3 = 44.9 * 724 * 0.278 * 1e-3  # MJ/kg * kg/m3 * kWh/MJ * MWh/kWh
        capital_cost = (
            costs.at["General liquid hydrocarbon storage (product)", "capital_cost"]
            / mwh_per_m3
        )
    elif carrier == "methanol":
        # based on https://www.engineeringtoolbox.com/fossil-fuels-energy-content-d_1298.html
        mwh_per_m3 = 5.54 * 791 * 1e-3  # kWh/kg * kg/m3 * MWh/kWh
        capital_cost = (
            costs.at["General liquid hydrocarbon storage (product)", "capital_cost"]
            / mwh_per_m3
        )
    else:
        capital_cost = 0.1

    n.add("Bus", nodes, location=location, carrier=carrier, unit=unit)

    n.add(
        "Store",
        nodes + " Store",
        bus=nodes,
        e_nom_extendable=True,
        e_cyclic=True,
        carrier=carrier,
        capital_cost=capital_cost,
    )

    fossils = ["coal", "gas", "oil", "lignite"]
    if (options["fossil_fuels"] and carrier in fossils) or carrier == "uranium":
        suffix = ""

        if carrier == "oil" and cf_industry["oil_refining_emissions"] > 0:
            n.add(
                "Bus",
                nodes + " primary",
                location=location,
                carrier=carrier + " primary",
                unit=unit,
            )

            n.add(
                "Link",
                nodes + " refining",
                bus0=nodes + " primary",
                bus1=nodes,
                bus2="co2 atmosphere",
                location=location,
                carrier=carrier + " refining",
                p_nom=1e6,
                efficiency=1
                - (
                    cf_industry["oil_refining_emissions"]
                    / costs.at[carrier, "CO2 intensity"]
                ),
                efficiency2=cf_industry["oil_refining_emissions"],
            )

            suffix = " primary"

        n.add(
            "Generator",
            nodes + suffix,
            bus=nodes + suffix,
            p_nom=np.inf,
            carrier=carrier + suffix,
            marginal_cost=costs.at[carrier, "fuel"],
        )


def add_eu_bus(n: pypsa.Network, x: float = -5.5, y: float = 46) -> None:
    """
    Add EU bus to the network.

    This cosmetic bus serves as a reference point for the location of
    the EU buses in the plots and summaries.
    """
    n.add("Bus", "EU", location="EU", x=x, y=y, carrier="none")
    n.add("Carrier", "none")


def add_co2_tracking(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    sequestration_potential_file: str | None = None,
    co2_price: float = 0.0,
    co2_liquefaction: bool = False,
) -> None:
    """
    Add CO2 tracking components to the network including atmospheric CO2,
    CO2 storage, and sequestration infrastructure.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Cost assumptions for different technologies, must include
        'CO2 storage tank' with 'capital_cost' column
    options : dict
        Configuration options containing at least:
        - regional_co2_sequestration_potential : dict
            Dict with keys ``enable`` (bool), ``max_size`` (float),
            ``years_of_storage`` (float).
        - co2_sequestration_cost: float
        - co2_vent: bool
    spatial : SimpleNamespace
        Configuration options containing at least:
        - co2.df: DataFrame with CO2 network nodes, locations, vents (optional)
    sequestration_potential_file : str, optional
        Path to CSV file containing regional CO2 sequestration potentials.
        Required if ``options["regional_co2_sequestration_potential"]["enable"]`` is True.
    co2_price : float, optional
        CO2 price that needs to be paid for emitting into the atmosphere and which is
        gained by removing from the atmosphere.
    co2_liquefaction : bool, optional
        Whether to consider the liquefaction step with investment costs and electricity demand for compressors.

    Returns
    -------
    None
        Modifies the network object in-place by adding CO2-related components.

    Notes
    -----
    Adds several components to track CO2:
    - Atmospheric CO2 store
    - CO2 storage tanks
    - CO2 sequestration infrastructure
    - Optional CO2 venting facilities
    """
    # minus sign because opposite to how fossil fuels used:
    # CH4 burning puts CH4 down, atmosphere up
    n.add("Carrier", "co2", co2_emissions=-1.0)

    # this tracks CO2 in the atmosphere
    n.add("Bus", "co2 atmosphere", location="EU", carrier="co2", unit="t_co2")

    # can also be negative
    n.add(
        "Store",
        "co2 atmosphere",
        e_nom=np.inf,
        e_min_pu=-1,
        carrier="co2",
        bus="co2 atmosphere",
        marginal_cost=-co2_price,
    )

    # add CO2 tanks
    n.add(
        "Bus",
        spatial.co2.nodes,
        location=spatial.co2.locations,
        carrier="co2 stored",
        unit="t_co2",
    )

    n.add(
        "Store",
        spatial.co2.nodes,
        e_nom_extendable=True,
        capital_cost=costs.at["CO2 storage tank", "capital_cost"],
        carrier="co2 stored",
        e_cyclic=True,
        bus=spatial.co2.nodes,
    )
    n.add("Carrier", "co2 stored")

    # this tracks CO2 sequestered, e.g. underground
    sequestration_buses = pd.Index(spatial.co2.nodes).str.replace(
        " stored", " sequestered"
    )
    n.add(
        "Bus",
        sequestration_buses,
        location=spatial.co2.locations,
        carrier="co2 sequestered",
        unit="t_co2",
    )
    if co2_liquefaction:
        n.add("Carrier", "co2 dense")
        n.add(
            "Bus",
            spatial.co2.dense,
            x=n.buses.loc[spatial.co2.locations, "x"].values,
            y=n.buses.loc[spatial.co2.locations, "y"].values,
            location=spatial.co2.locations,
            carrier="co2 dense",
            unit="t_co2",
        )
        n.add("Carrier", "co2 compression")
        n.add(
            "Link",
            spatial.co2.dense,
            bus0=spatial.co2.nodes,
            bus1=spatial.co2.dense,
            bus2=spatial.nodes,
            capital_cost=costs.at["CO2 dense phase compression", "capital_cost"],
            efficiency=1.0,
            efficiency2=-costs.at["CO2 dense phase compression", "electricity-input"],
            p_nom_extendable=True,
            carrier="co2 compression",
            unit="t_co2",
        )
        n.add("Carrier", "co2 expansion")
        n.add(
            "Link",
            spatial.co2.nodes,
            suffix=" expansion",
            bus0=spatial.co2.dense,
            bus1=spatial.co2.nodes,
            efficiency=1.0,
            p_nom=1e7,
            carrier="co2 expansion",
            unit="t_co2",
        )
        n.add(
            "Link",
            sequestration_buses,
            bus0=spatial.co2.dense,
            bus1=sequestration_buses,
            carrier="co2 sequestered",
            marginal_cost=options["co2_sequestration_cost"],
            efficiency=1.0,
            p_nom=np.inf,
            p_nom_extendable=False,
        )

    else:
        n.add(
            "Link",
            sequestration_buses,
            bus0=spatial.co2.nodes,
            bus1=sequestration_buses,
            carrier="co2 sequestered",
            marginal_cost=options["co2_sequestration_cost"],
            efficiency=1.0,
            p_nom=np.inf,
            p_nom_extendable=False,
        )

    if options["regional_co2_sequestration_potential"]["enable"]:
        if sequestration_potential_file is None:
            raise ValueError(
                "sequestration_potential_file must be provided when "
                "regional_co2_sequestration_potential is enabled"
            )
        upper_limit = (
            options["regional_co2_sequestration_potential"]["max_size"] * 1e3
        )  # Mt
        annualiser = options["regional_co2_sequestration_potential"]["years_of_storage"]
        df = pd.read_csv(sequestration_potential_file, index_col=0)
        if df.shape == (1, 1):
            # if only one value, manually convert to a Series
            e_nom_max = pd.Series(df.iloc[0, 0], index=df.index)
        else:
            e_nom_max = df.squeeze()

        e_nom_max = (
            e_nom_max.reindex(spatial.co2.locations)
            .fillna(0.0)
            .clip(upper=upper_limit)
            .mul(1e6)
            / annualiser
        )  # t
        e_nom_max = e_nom_max.rename(index=lambda x: x + " co2 sequestered")
    else:
        e_nom_max = np.inf

    n.add(
        "Store",
        sequestration_buses,
        e_nom_extendable=True,
        e_nom_max=e_nom_max,
        marginal_cost=-0.1,
        bus=sequestration_buses,
        lifetime=np.inf,  # re-added each horizon, see add_brownfield
        carrier="co2 sequestered",
    )

    n.add("Carrier", "co2 sequestered")

    if options["co2_vent"]:
        n.add(
            "Link",
            spatial.co2.vents,
            bus0=spatial.co2.nodes,
            bus1="co2 atmosphere",
            carrier="co2 vent",
            efficiency=1.0,
            p_nom=np.inf,
        )


def add_co2_network(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pipeline_candidates: pd.DataFrame,
    co2_network_cost_factor: float = 1.0,
    co2_liquefaction: bool = False,
) -> None:
    """
    Add CO2 transport network to the PyPSA network.

    Creates a CO2 pipeline network with both onshore and submarine pipeline segments,
    considering different costs for each type. The network allows bidirectional flow
    and is extendable.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Cost assumptions for different technologies. Must contain entries for
        'CO2 pipeline' and 'CO2 submarine pipeline' with 'capital_cost' and 'lifetime'
        columns
    pipeline_candidates : pd.DataFrame
        Candidate pipeline corridors from `read_transport_corridors`
    co2_network_cost_factor : float, optional
        Factor to scale the capital costs of the CO2 network, default 1.0
    co2_liquefaction : bool, optional
        Whether to consider the liquefaction step for CO2 transport in dense phase or not. If True, compressor investment costs and electricity demand for compression are considered.

    Returns
    -------
    None
        Modifies the network object in-place by adding CO2 pipeline links

    Notes
    -----
    The function creates bidirectional CO2 pipeline links between nodes, with costs
    depending on the underwater fraction of the pipeline. The network topology is
    given by the candidate pipeline corridors.
    """
    logger.info("Adding CO2 network.")
    co2_links = pipeline_candidates.add_prefix("CO2 pipeline ", axis=0)

    cost_onshore = (
        (1 - co2_links.underwater_fraction)
        * costs.at["CO2 pipeline", "capital_cost"]
        * co2_links.length
    )
    cost_submarine = (
        co2_links.underwater_fraction
        * costs.at["CO2 submarine pipeline", "capital_cost"]
        * co2_links.length
    )
    capital_cost = cost_onshore + cost_submarine
    capital_cost *= co2_network_cost_factor

    if co2_liquefaction:
        suffix = " co2 dense"
    else:
        suffix = " co2 stored"

    n.add(
        "Link",
        co2_links.index,
        bus0=co2_links.bus0.values + suffix,
        bus1=co2_links.bus1.values + suffix,
        p_min_pu=-1,
        p_nom_extendable=True,
        length=co2_links.length.values,
        capital_cost=capital_cost.values,
        carrier="CO2 pipeline",
        lifetime=costs.at["CO2 pipeline", "lifetime"],
    )


def add_allam_gas(
    n: pypsa.Network,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
) -> None:
    """
    Add Allam cycle gas power plants to the network as Link components.

    Allam cycle plants are modeled as links with four buses:
    - Input: natural gas
    - Output: electricity
    - Output: CO2 for storage/usage (98% of emissions)
    - Output: CO2 to atmosphere (2% of emissions)

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Costs and parameters for different technologies. Must contain 'allam' and 'gas'
        entries with columns for 'fixed', 'VOM', 'efficiency', 'lifetime', and
        'CO2 intensity' parameters
    spatial : SimpleNamespace
        Container for spatial data with attributes:
        - gas.df: DataFrame with gas network nodes
        - co2.df: DataFrame with CO2 network nodes
        Both DataFrames must have a 'nodes' column

    Returns
    -------
    None
        Modifies the network object in-place by adding Allam cycle plants as Links

    Notes
    -----
    The Allam cycle is a novel natural gas power plant design with integrated
    carbon capture. It captures approximately 98% of CO2 emissions, with 2%
    going to the atmosphere.
    """
    logger.info("Adding Allam cycle gas power plants.")

    nodes = spatial.nodes

    n.add(
        "Link",
        nodes,
        suffix=" allam gas",
        bus0=spatial.gas.df.loc[nodes, "nodes"].values,
        bus1=nodes,
        bus2=spatial.co2.df.loc[nodes, "nodes"].values,
        bus3="co2 atmosphere",
        carrier="allam gas",
        p_nom_extendable=True,
        capital_cost=costs.at["allam", "capital_cost"]
        * costs.at["allam", "efficiency"],
        marginal_cost=costs.at["allam", "VOM"] * costs.at["allam", "efficiency"],
        efficiency=costs.at["allam", "efficiency"],
        efficiency2=0.98 * costs.at["gas", "CO2 intensity"],
        efficiency3=0.02 * costs.at["gas", "CO2 intensity"],
        lifetime=costs.at["allam", "lifetime"],
    )


def add_biomass_to_methanol(
    n: pypsa.Network, costs: pd.DataFrame, spatial: SimpleNamespace
) -> None:
    n.add(
        "Link",
        spatial.biomass.nodes,
        suffix=" biomass-to-methanol",
        bus0=spatial.biomass.nodes,
        bus1=spatial.methanol.nodes,
        bus2="co2 atmosphere",
        carrier="biomass-to-methanol",
        lifetime=costs.at["biomass-to-methanol", "lifetime"],
        efficiency=costs.at["biomass-to-methanol", "efficiency"],
        efficiency2=-costs.at["solid biomass", "CO2 intensity"]
        + costs.at["biomass-to-methanol", "CO2 stored"],
        p_nom_extendable=True,
        capital_cost=costs.at["biomass-to-methanol", "capital_cost"]
        * costs.at["biomass-to-methanol", "efficiency"],
        marginal_cost=costs.loc["biomass-to-methanol", "VOM"]
        * costs.at["biomass-to-methanol", "efficiency"],
    )


def capture_efficiency_loss(
    costs: pd.DataFrame, co2_intensity: float, capture: str, c_v: float
) -> float:
    """
    Electricity lost per unit of fuel for post-combustion carbon capture.

    Includes electricity for capture and compression, and the electricity lost
    by extracting steam for solvent regeneration from the turbine. The energy
    inputs of the capture technology are given per tonne of CO2 captured.

    Parameters
    ----------
    costs : pd.DataFrame
        Technology cost assumptions.
    co2_intensity : float
        CO2 in the flue gas per unit of fuel (tCO2/MWh_fuel).
    capture : str
        Name of the carbon capture technology in `costs`.
    c_v : float
        Electricity lost per unit of heat extracted from the steam turbine
        (MWh_el/MWh_th), the Cv value of extraction plants.

    Returns
    -------
    float
        Reduction of the electrical efficiency (MWh_el/MWh_fuel).
    """
    co2_captured = co2_intensity * costs.at[capture, "capture_rate"]
    return co2_captured * (
        costs.at[capture, "electricity-input"]
        + costs.at[capture, "compression-electricity-input"]
        + costs.at[capture, "heat-input"] * c_v
    )


def add_biomass_to_methanol_cc(
    n: pypsa.Network, costs: pd.DataFrame, spatial: SimpleNamespace
) -> None:
    n.add(
        "Link",
        spatial.biomass.nodes,
        suffix=" biomass-to-methanol CC",
        bus0=spatial.biomass.nodes,
        bus1=spatial.methanol.nodes,
        bus2="co2 atmosphere",
        bus3=spatial.co2.nodes,
        carrier="biomass-to-methanol CC",
        lifetime=costs.at["biomass-to-methanol", "lifetime"],
        efficiency=costs.at["biomass-to-methanol", "efficiency"],
        efficiency2=-costs.at["solid biomass", "CO2 intensity"]
        + costs.at["biomass-to-methanol", "CO2 stored"]
        * (1 - costs.at["biomass-to-methanol", "capture rate"]),
        efficiency3=costs.at["biomass-to-methanol", "CO2 stored"]
        * costs.at["biomass-to-methanol", "capture rate"],
        p_nom_extendable=True,
        capital_cost=costs.at["biomass-to-methanol", "capital_cost"]
        * costs.at["biomass-to-methanol", "efficiency"]
        + costs.at["biomass CHP capture", "capital_cost"]
        * costs.at["biomass-to-methanol", "CO2 stored"],
        marginal_cost=costs.loc["biomass-to-methanol", "VOM"]
        * costs.at["biomass-to-methanol", "efficiency"],
    )


def add_methanol_to_power(
    n: pypsa.Network,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    types: dict | None = None,
) -> None:
    if types is None:
        types = {}

    nodes = spatial.nodes

    if types["allam"]:
        logger.info("Adding Allam cycle methanol power plants.")

        n.add(
            "Link",
            nodes,
            suffix=" allam methanol",
            bus0=spatial.methanol.nodes,
            bus1=nodes,
            bus2=spatial.co2.df.loc[nodes, "nodes"].values,
            bus3="co2 atmosphere",
            carrier="allam methanol",
            p_nom_extendable=True,
            capital_cost=costs.at["allam", "capital_cost"]
            * costs.at["allam", "efficiency"],
            marginal_cost=costs.at["allam", "VOM"] * costs.at["allam", "efficiency"],
            efficiency=costs.at["allam", "efficiency"],
            efficiency2=0.98 * costs.at["methanolisation", "carbondioxide-input"],
            efficiency3=0.02 * costs.at["methanolisation", "carbondioxide-input"],
            lifetime=25,
        )

    if types["ccgt"]:
        logger.info("Adding methanol CCGT power plants.")

        # efficiency * EUR/MW * (annuity + FOM)
        capital_cost = costs.at["CCGT", "efficiency"] * costs.at["CCGT", "capital_cost"]

        n.add(
            "Link",
            nodes,
            suffix=" CCGT methanol",
            bus0=spatial.methanol.nodes,
            bus1=nodes,
            bus2="co2 atmosphere",
            carrier="CCGT methanol",
            p_nom_extendable=True,
            capital_cost=capital_cost,
            marginal_cost=costs.at["CCGT", "VOM"]
            * costs.at["CCGT", "efficiency"],  # NB: VOM is per MWel
            efficiency=costs.at["CCGT", "efficiency"],
            efficiency2=costs.at["methanolisation", "carbondioxide-input"],
            lifetime=costs.at["CCGT", "lifetime"],
        )

    if types["ccgt_cc"]:
        logger.info(
            "Adding methanol CCGT power plants with post-combustion carbon capture."
        )

        # efficiency * EUR/MW * (annuity + FOM)
        capital_cost = costs.at["CCGT", "efficiency"] * costs.at["CCGT", "capital_cost"]

        capital_cost_cc = (
            capital_cost
            + costs.at["cement capture", "capital_cost"]
            * options["cc_capital_cost_factor"]["gas"]
            * costs.at["methanolisation", "carbondioxide-input"]
        )
        efficiency_cc = costs.at["CCGT", "efficiency"] - capture_efficiency_loss(
            costs,
            costs.at["methanolisation", "carbondioxide-input"],
            "cement capture",
            costs.at["CCGT", "c_v"],
        )

        n.add(
            "Link",
            nodes,
            suffix=" CCGT methanol CC",
            bus0=spatial.methanol.nodes,
            bus1=nodes,
            bus2=spatial.co2.df.loc[nodes, "nodes"].values,
            bus3="co2 atmosphere",
            carrier="CCGT methanol CC",
            p_nom_extendable=True,
            capital_cost=capital_cost_cc,
            marginal_cost=costs.at["CCGT", "VOM"]
            * costs.at["CCGT", "efficiency"],  # NB: VOM is per MWel
            efficiency=efficiency_cc,
            efficiency2=costs.at["cement capture", "capture_rate"]
            * costs.at["methanolisation", "carbondioxide-input"],
            efficiency3=(1 - costs.at["cement capture", "capture_rate"])
            * costs.at["methanolisation", "carbondioxide-input"],
            lifetime=costs.at["CCGT", "lifetime"],
        )

    if types["ocgt"]:
        logger.info("Adding methanol OCGT power plants.")

        n.add(
            "Link",
            nodes,
            suffix=" OCGT methanol",
            bus0=spatial.methanol.nodes,
            bus1=nodes,
            bus2="co2 atmosphere",
            carrier="OCGT methanol",
            p_nom_extendable=True,
            capital_cost=costs.at["OCGT", "capital_cost"]
            * costs.at["OCGT", "efficiency"],
            marginal_cost=costs.at["OCGT", "VOM"] * costs.at["OCGT", "efficiency"],
            efficiency=costs.at["OCGT", "efficiency"],
            efficiency2=costs.at["methanolisation", "carbondioxide-input"],
            lifetime=costs.at["OCGT", "lifetime"],
        )


def add_methanol_reforming(
    n: pypsa.Network, costs: pd.DataFrame, spatial: SimpleNamespace
) -> None:
    logger.info("Adding methanol steam reforming.")

    tech = "Methanol steam reforming"

    capital_cost = costs.at[tech, "capital_cost"] / costs.at[tech, "methanol-input"]

    n.add(
        "Link",
        spatial.h2.locations,
        suffix=f" {tech}",
        bus0=spatial.methanol.nodes,
        bus1=spatial.h2.nodes,
        bus2="co2 atmosphere",
        p_nom_extendable=True,
        capital_cost=capital_cost,
        efficiency=1 / costs.at[tech, "methanol-input"],
        efficiency2=costs.at["methanolisation", "carbondioxide-input"],
        carrier=tech,
        lifetime=costs.at[tech, "lifetime"],
    )


def add_methanol_reforming_cc(
    n: pypsa.Network, costs: pd.DataFrame, spatial: SimpleNamespace, options: dict
) -> None:
    logger.info("Adding methanol steam reforming with carbon capture.")

    tech = "Methanol steam reforming"

    # TODO: heat release and electricity demand for process and carbon capture
    # but the energy demands for carbon capture have not yet been added for other CC processes
    # 10.1016/j.rser.2020.110171: 0.129 kWh_e/kWh_H2, -0.09 kWh_heat/kWh_H2

    capital_cost = costs.at[tech, "capital_cost"] / costs.at[tech, "methanol-input"]

    capital_cost_cc = (
        capital_cost
        + costs.at["cement capture", "capital_cost"]
        * options["cc_capital_cost_factor"]["gas"]
        * costs.at["methanolisation", "carbondioxide-input"]
    )
    electricity_cc = (
        costs.at["cement capture", "electricity-input"]
        + costs.at["cement capture", "compression-electricity-input"]
    ) * costs.at["methanolisation", "carbondioxide-input"]

    n.add(
        "Link",
        spatial.h2.locations,
        suffix=f" {tech} CC",
        bus0=spatial.methanol.nodes,
        bus1=spatial.h2.nodes,
        bus2="co2 atmosphere",
        bus3=spatial.co2.nodes,
        bus4=spatial.h2.locations,
        p_nom_extendable=True,
        capital_cost=capital_cost_cc,
        efficiency=1 / costs.at[tech, "methanol-input"],
        efficiency2=(1 - costs.at["cement capture", "capture_rate"])
        * costs.at["methanolisation", "carbondioxide-input"],
        efficiency3=costs.at["cement capture", "capture_rate"]
        * costs.at["methanolisation", "carbondioxide-input"],
        efficiency4=-electricity_cc,
        carrier=f"{tech} CC",
        lifetime=costs.at[tech, "lifetime"],
    )


def add_meoh_to_oa(n, costs, spatial, cf_industry):
    logger.info("Adding MeOH-to-Olefins/Aromatics for High Value Chemicals.")
    tech = "methanol-to-olefins/aromatics"

    naphtha_per_t_hvc = cf_industry["MWh_naphtha_per_tHVC"]

    # carbon of the methanol that does not end up in the naphtha equivalent
    process_emissions = (
        costs.at["methanol", "CO2 intensity"]
        - naphtha_per_t_hvc
        / costs.at[tech, "methanol-input"]
        * costs.at["oil", "CO2 intensity"]
    )
    n.add("Carrier", "methanol-to-olefins/aromatics")

    n.add(
        "Link",
        spatial.nodes,
        suffix=f" {tech}",
        bus0=spatial.methanol.nodes,
        bus1=spatial.oil.naphtha,
        bus2=spatial.nodes,
        bus3=spatial.co2.process_emissions,
        efficiency=1
        / costs.at[tech, "methanol-input"]
        * naphtha_per_t_hvc,  # MtO costs are per t HVC, naphtha is in MWh
        efficiency2=-costs.at[tech, "electricity-input"]
        / costs.at[tech, "methanol-input"],
        efficiency3=process_emissions,
        carrier=tech,
        p_nom_extendable=True,
        capital_cost=costs.at[tech, "capital_cost"] / costs.at[tech, "methanol-input"],
        marginal_cost=costs.at[tech, "VOM"] / costs.at[tech, "methanol-input"],
        lifetime=costs.at[tech, "lifetime"],
    )


def add_dac(n: pypsa.Network, costs: pd.DataFrame, spatial: SimpleNamespace) -> None:
    heat_carriers = ["urban central heat", "services urban decentral heat"]
    heat_buses = n.buses.index[n.buses.carrier.isin(heat_carriers)]
    locations = n.buses.location[heat_buses]

    electricity_input = (
        costs.at["direct air capture", "electricity-input"]
        + costs.at["direct air capture", "compression-electricity-input"]
    )  # MWh_el / tCO2
    heat_input = (
        costs.at["direct air capture", "heat-input"]
        - costs.at["direct air capture", "compression-heat-output"]
    )  # MWh_th / tCO2

    n.add(
        "Link",
        heat_buses.str.replace(" heat", " DAC"),
        bus0=locations.values,
        bus1=heat_buses,
        bus2="co2 atmosphere",
        bus3=spatial.co2.df.loc[locations, "nodes"].values,
        carrier="DAC",
        capital_cost=costs.at["direct air capture", "capital_cost"] / electricity_input,
        efficiency=-heat_input / electricity_input,
        efficiency2=-1 / electricity_input,
        efficiency3=1 / electricity_input,
        p_nom_extendable=True,
        lifetime=costs.at["direct air capture", "lifetime"],
    )


def add_rock_weathering(
    n: pypsa.Network,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    land_file: str,
) -> None:
    """
    Add enhanced rock weathering as carbon dioxide removal option.

    One link per node removes CO2 from the atmosphere and consumes the
    electricity for grinding and spreading the rock. The removal is permanent,
    so no storage is tracked. The annual potential of the eligible cropland
    limits the capacity of the link at a constant removal rate.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Costs and parameters with an "Enhanced Weathering" entry
    spatial : SimpleNamespace
        Spatial configuration containing the nodes
    options : dict
        Sector options with the ``rock_weathering`` settings
    land_file : str
        Path to the usable land per node (km2)
    """
    logger.info("Adding enhanced rock weathering.")

    config = options["rock_weathering"]
    land = pd.read_csv(land_file, index_col=0)["area"].reindex(spatial.nodes)
    potential = land * config["co2_removal_per_sqkm"]

    n.add("Carrier", "rock weathering")

    n.add(
        "Link",
        spatial.nodes,
        suffix=" rock weathering",
        bus0="co2 atmosphere",
        bus1=spatial.nodes,
        carrier="rock weathering",
        efficiency=-costs.at["Enhanced Weathering", "electricity-input"],
        marginal_cost=costs.at["Enhanced Weathering", "VOM"],
        p_nom_extendable=True,
        p_nom_max=potential / 8760,
    )


def add_biochar(
    n: pypsa.Network,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    land_file: str,
) -> None:
    """
    Add biochar from the pyrolysis of solid biomass as carbon dioxide removal option.

    One link per node removes CO2 from the atmosphere, consumes solid biomass
    and electricity, and can feed heat into district heating. Only the carbon
    that stays in the biochar counts as removal, the rest of the biomass
    carbon returns to the atmosphere. The removal is permanent, so no storage
    is tracked. The biochar that the eligible cropland can take up per year
    limits the capacity of the link at a constant removal rate.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Costs and parameters with a "biochar pyrolysis" entry
    spatial : SimpleNamespace
        Spatial configuration containing the nodes and the biomass buses
    options : dict
        Sector options with the ``biochar`` settings
    land_file : str
        Path to the usable land per node (km2)
    """
    logger.info("Adding biochar.")

    config = options["biochar"]
    land = pd.read_csv(land_file, index_col=0)["area"].reindex(spatial.nodes)

    tech = "biochar pyrolysis"
    co2_per_tonne_biochar = 1 / (
        costs.at[tech, "biomass-input"] * costs.at[tech, "biochar-output"]
    )
    biochar_per_year = (
        land * config["application_per_sqkm"] / config["application_years"]
    )
    potential = biochar_per_year * co2_per_tonne_biochar

    urban_central = spatial.nodes + " urban central heat"
    urban_central = urban_central.where(urban_central.isin(n.buses.index), "")

    n.add("Carrier", "biochar")

    n.add(
        "Link",
        spatial.nodes,
        suffix=" biochar",
        bus0="co2 atmosphere",
        bus1=spatial.biomass.df.loc[spatial.nodes, "nodes"].values,
        bus2=spatial.nodes,
        bus3=urban_central,
        carrier="biochar",
        efficiency=-costs.at[tech, "biomass-input"],
        efficiency2=-costs.at[tech, "electricity-input"],
        efficiency3=costs.at[tech, "heat-output"] * config["use_waste_heat"],
        capital_cost=costs.at[tech, "capital_cost"],
        marginal_cost=costs.at[tech, "VOM"],
        p_nom_extendable=True,
        p_nom_max=potential / 8760,
        lifetime=costs.at[tech, "lifetime"],
    )


def add_afforestation(
    n: pypsa.Network,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    potentials_file: str,
    nyears: float = 1,
) -> None:
    """
    Add afforestation as carbon dioxide removal option.

    One generator per node removes CO2 from the atmosphere at the mean
    sequestration rate of a new forest over its rotation. Only the share
    credited under the EU Carbon Removals and Carbon Farming regulation counts
    as removal. The investment per hectare is annualised over the rotation age,
    which is also the lifetime. The seasonal cycle of the growth is ignored,
    because only the annual sum enters the carbon budget. With myopic
    foresight, a forest that reaches its rotation age frees its land again.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Costs and parameters with an "afforestation restorative" entry (investment per hectare)
    spatial : SimpleNamespace
        Spatial configuration containing the nodes
    options : dict
        Sector options with the ``afforestation`` settings
    potentials_file : str
        Path to the potential (tCO2/a), sequestration rate (tCO2/ha/a) and
        rotation age (a) per node
    nyears : float
        Number of years modelled, to scale the annualised investment
    """
    logger.info("Adding afforestation.")

    df = pd.read_csv(potentials_file, index_col=0).reindex(spatial.nodes)
    credited = options["afforestation"]["credited_share"]

    tech = "afforestation restorative"
    annuity = pypsa.costs.annuity(costs.at[tech, "discount rate"], df["rotation_age"])
    cost_per_hectare = (
        costs.at[tech, "investment"] * (annuity + costs.at[tech, "FOM"] / 100) * nyears
    )

    n.add("Carrier", "afforestation")

    n.add(
        "Generator",
        spatial.nodes,
        suffix=" afforestation",
        bus="co2 atmosphere",
        carrier="afforestation",
        sign=-1,
        p_nom_extendable=True,
        p_nom_max=df["potential"] * credited / 8760,
        capital_cost=cost_per_hectare / (df["rate"] * credited) * 8760,
        lifetime=df["rotation_age"],
    )


def add_perennials(
    n: pypsa.Network,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    biomass_potentials_file: str,
) -> None:
    """
    Add perennial grass on freed cropland as carbon dioxide removal option.

    The phase-out of unsustainable bioliquids frees the cropland of their
    feedstock. Perennial grass on this land raises the soil carbon, which is
    credited as removal. One link per node removes CO2 from the atmosphere,
    consumes electricity and yields biogas from refining the harvested grass
    in the harvest months. The removal is permanent, so no storage is tracked.
    The freed cropland limits the capacity of the link.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Costs and parameters with a "perennials refining" entry (per tonne of dry matter)
    spatial : SimpleNamespace
        Spatial configuration containing the nodes and the biogas buses
    options : dict
        Sector options with the ``perennials`` settings
    biomass_potentials_file : str
        Path to the biomass potentials with the bioliquids phased out per node (MWh/a)
    """
    logger.info("Adding perennials.")

    config = options["perennials"]
    phased_out = pd.read_csv(biomass_potentials_file, index_col=0)[
        "bioliquids phased out"
    ].reindex(spatial.nodes)
    cropland = phased_out * config["hectares_per_mwh"]
    potential = cropland * config["co2_removal_per_hectare"]

    names = spatial.nodes + " perennials"
    harvest = n.snapshots.month.isin(config["harvest_months"])
    p_max_pu = pd.DataFrame(1.0, n.snapshots, names).mul(harvest, axis=0)
    harvest_hours = 8760 * len(config["harvest_months"]) / 12

    tech = "perennials refining"
    grass_per_co2 = config["yield_per_hectare"] / config["co2_removal_per_hectare"]

    n.add("Carrier", "perennials")

    n.add(
        "Link",
        names,
        bus0="co2 atmosphere",
        bus1=spatial.nodes,
        bus2=spatial.gas.df.loc[spatial.nodes, "biogas"].values,
        carrier="perennials",
        efficiency=-costs.at[tech, "electricity-input"] * grass_per_co2,
        efficiency2=costs.at[tech, "biogas-output"] * grass_per_co2,
        capital_cost=costs.at[tech, "capital_cost"] * grass_per_co2,
        marginal_cost=costs.at[tech, "VOM"] * grass_per_co2,
        p_nom_extendable=True,
        p_nom_max=potential.values / harvest_hours,
        p_max_pu=p_max_pu,
        lifetime=costs.at[tech, "lifetime"],
    )


def cycling_shift(
    df: pd.DataFrame | pd.Series, steps: int = 1
) -> pd.DataFrame | pd.Series:
    """
    Cyclic shift on index of pd.Series|pd.DataFrame by number of steps.
    """
    new_index = np.roll(df.index, steps)
    return df.reindex(index=new_index).set_axis(df.index)


def add_generation(
    n: pypsa.Network,
    costs: pd.DataFrame,
    conventionals: dict[str, str],
    spatial: SimpleNamespace,
    options: dict,
    cf_industry: dict,
) -> None:
    """
    Add conventional electricity generation to the network.

    Creates links between carrier buses and demand nodes for conventional generators,
    including their efficiency, costs, and CO2 emissions.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing cost and technical parameters for different technologies
    conventionals : Dict[str, str]
        Dictionary mapping generator types to their energy carriers
        e.g., {'OCGT': 'gas', 'CCGT': 'gas', 'coal': 'coal'}
    spatial : SimpleNamespace
        Namespace containing spatial information for different carriers,
        including nodes and locations
    options : dict
        Configuration dictionary containing settings for the model
    cf_industry : dict
        Dictionary of industrial conversion factors, needed for carrier buses

    Returns
    -------
    None
        Modifies the network object in-place by adding generation components

    Notes
    -----
    - Costs (VOM and fixed) are given per MWel and automatically adjusted by efficiency
    - CO2 emissions are tracked through a link to the 'co2 atmosphere' bus
    - Generator lifetimes are considered in the capital cost calculation
    """
    logger.info("Adding electricity generation")

    nodes = spatial.nodes

    for generator, carrier in conventionals.items():
        carrier_nodes = vars(spatial)[carrier].nodes

        add_carrier_buses(
            n=n,
            carrier=carrier,
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )

        n.add(
            "Link",
            nodes + " " + generator,
            bus0=carrier_nodes,
            bus1=nodes,
            bus2="co2 atmosphere",
            marginal_cost=costs.at[generator, "efficiency"]
            * costs.at[generator, "VOM"],  # NB: VOM is per MWel
            capital_cost=costs.at[generator, "efficiency"]
            * costs.at[generator, "capital_cost"],  # NB: fixed cost is per MWel
            p_nom_extendable=True,
            carrier=generator,
            efficiency=costs.at[generator, "efficiency"],
            efficiency2=costs.at[carrier, "CO2 intensity"],
            lifetime=costs.at[generator, "lifetime"],
        )


def add_ammonia(
    n: pypsa.Network,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    cf_industry: dict,
) -> None:
    """
    Add ammonia synthesis, cracking, and storage infrastructure to the network.

    Creates the necessary components for an ammonia economy including Haber-Bosch
    synthesis plants, ammonia crackers, and storage facilities. Links are created
    between electricity, hydrogen, and ammonia buses.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Technology cost assumptions with MultiIndex columns containing
        'fixed', 'VOM', 'efficiency', 'lifetime', etc.
    spatial : Namespace
        Configuration object containing ammonia-specific spatial information
        with attributes:
        - nodes: list of ammonia bus nodes
        - locations: list of geographical locations
    cf_industry : dict
        Industry-specific conversion factors including
        'MWh_NH3_per_MWh_H2_cracker' for ammonia cracking efficiency

    Returns
    -------
    None
        Modifies the network object in-place by adding ammonia-related components

    Notes
    -----
    The function adds several components:
    - NH3 carrier
    - Ammonia buses at specified locations
    - Haber-Bosch synthesis plants linking electricity, hydrogen, and ammonia
    - Ammonia crackers for converting back to hydrogen
    - Ammonia storage facilities
    """
    logger.info("Adding ammonia carrier with synthesis, cracking and storage")

    nodes = spatial.nodes

    n.add("Carrier", "NH3")

    n.add(
        "Bus", spatial.ammonia.nodes, location=spatial.ammonia.locations, carrier="NH3"
    )

    n.add(
        "Link",
        nodes,
        suffix=" Haber-Bosch",
        bus0=nodes,
        bus1=spatial.ammonia.nodes,
        bus2=nodes + " H2",
        p_nom_extendable=True,
        carrier="Haber-Bosch",
        efficiency=1 / costs.at["Haber-Bosch", "electricity-input"],
        efficiency2=-costs.at["Haber-Bosch", "hydrogen-input"]
        / costs.at["Haber-Bosch", "electricity-input"],
        capital_cost=costs.at["Haber-Bosch", "capital_cost"]
        / costs.at["Haber-Bosch", "electricity-input"],
        marginal_cost=costs.at["Haber-Bosch", "VOM"]
        / costs.at["Haber-Bosch", "electricity-input"],
        lifetime=costs.at["Haber-Bosch", "lifetime"],
    )

    n.add(
        "Link",
        nodes,
        suffix=" ammonia cracker",
        bus0=spatial.ammonia.nodes,
        bus1=nodes + " H2",
        p_nom_extendable=True,
        carrier="ammonia cracker",
        efficiency=1 / cf_industry["MWh_NH3_per_MWh_H2_cracker"],
        capital_cost=costs.at["Ammonia cracker", "capital_cost"]
        / cf_industry["MWh_NH3_per_MWh_H2_cracker"],  # given per MW_H2
        lifetime=costs.at["Ammonia cracker", "lifetime"],
    )

    # Ammonia Storage
    n.add(
        "Store",
        spatial.ammonia.nodes,
        suffix=" ammonia store",
        bus=spatial.ammonia.nodes,
        e_nom_extendable=True,
        e_cyclic=True,
        carrier="ammonia store",
        capital_cost=costs.at[
            "NH3 (l) storage tank incl. liquefaction", "capital_cost"
        ],
        lifetime=costs.at["NH3 (l) storage tank incl. liquefaction", "lifetime"],
    )


def insert_electricity_distribution_grid(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    solar_rooftop_potentials_fn: str,
    solar_dc_ac_ratio: float,
) -> None:
    """
    Insert electricity distribution grid components into the network.

    Adds low voltage buses, distribution grid links, rooftop solar potential,
    and home battery storage systems to the network. Also adjusts the connection
    points of various loads and distributed energy resources to the low voltage grid.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    costs : pd.DataFrame
        Technology cost assumptions with technologies as index and cost parameters
        as columns, including 'fixed' costs, 'lifetime', and component-specific
        parameters like 'efficiency'
    options : dict
        Configuration options containing at least:
        - transmission_efficiency: dict with distribution grid parameters
        - marginal_cost_storage: float for storage operation costs
    solar_rooftop_potentials_fn : str
        Path to the rooftop solar potentials; empty if there are none
    solar_dc_ac_ratio : float
        DC/AC ratio of the utility-scale solar availability time series

    Returns
    -------
    None
        Modifies the network object in-place by adding components

    Notes
    -----
    Components added to the network:
    - Low voltage buses for each node
    - Distribution grid links connecting high to low voltage
    - Rooftop solar potential based on population density
    - Home battery storage systems with separate charger/discharger links

    The function also adjusts the connection points of loads like:
    - Regular electricity demand
    - Electric vehicles (BEV chargers and V2G)
    - Heat pumps
    - Resistive heaters
    - Micro-CHP units
    """
    nodes = n.buses.query("carrier == 'AC'").index

    n.add(
        "Bus",
        nodes + " low voltage",
        location=nodes,
        carrier="low voltage",
        unit="MWh_el",
    )

    n.add(
        "Link",
        nodes + " electricity distribution grid",
        bus0=nodes,
        bus1=nodes + " low voltage",
        p_nom_extendable=True,
        p_min_pu=-1,
        carrier="electricity distribution grid",
        efficiency=1,
        lifetime=costs.at["electricity distribution grid", "lifetime"],
        capital_cost=costs.at["electricity distribution grid", "capital_cost"],
    )

    # deduct distribution losses from electricity demand as these are included in total load
    # https://nbviewer.org/github/Open-Power-System-Data/datapackage_timeseries/blob/2020-10-06/main.ipynb
    if (
        efficiency := options["transmission_efficiency"]
        .get("electricity distribution grid", {})
        .get("efficiency_static")
    ) and "electricity distribution grid" in options["transmission_efficiency"][
        "enable"
    ]:
        logger.info(
            f"Deducting distribution losses from electricity demand: {np.around(100 * (1 - efficiency), decimals=2)}%"
        )
        n.loads_t.p_set.loc[:, n.loads.carrier == "electricity"] *= efficiency

    # this catches regular electricity load and "industry electricity" and
    # "agriculture machinery electric" and "agriculture electricity"
    loads = n.loads.index[n.loads.carrier.str.contains("electric")]
    n.loads.loc[loads, "bus"] += " low voltage"

    # segmented mode: only connect selected segments to low voltage
    if options["transport_segmentation_enable"]:
        lv_charging_segments = options["transport_segmentation"]["low_voltage_charging"]
        segment_pattern = "|".join(lv_charging_segments)

        bevs = n.links.index[
            n.links.carrier.str.contains(f"BEV charger ({segment_pattern})")
        ]
        v2gs = n.links.index[n.links.carrier.str.contains(f"V2G ({segment_pattern})")]
    else:
        bevs = n.links.index[n.links.carrier == "BEV charger"]
        v2gs = n.links.index[n.links.carrier == "V2G"]

    n.links.loc[bevs, "bus0"] += " low voltage"
    n.links.loc[v2gs, "bus1"] += " low voltage"

    industry = n.links.carrier.str.contains("industry (?:heat pump|electric boiler)")
    n.links.loc[industry, "bus0"] += " low voltage"

    hps = n.links.index[n.links.carrier.str.contains("heat pump") & ~industry]
    n.links.loc[hps, "bus1"] += " low voltage"

    rh = n.links.index[n.links.carrier.str.contains("resistive heater")]
    n.links.loc[rh, "bus0"] += " low voltage"

    mchp = n.links.index[n.links.carrier.str.contains("micro gas")]
    n.links.loc[mchp, "bus1"] += " low voltage"

    # set existing solar to cost of utility cost rather the 50-50 rooftop-utility
    solar = n.generators.index[n.generators.carrier == "solar"]
    n.generators.loc[solar, "capital_cost"] = costs.at["solar-utility", "capital_cost"]

    fn = solar_rooftop_potentials_fn
    if len(fn) > 0:
        potential = pd.read_csv(fn, index_col=["bus", "bin"]).squeeze(axis=1)
        potential.index = potential.index.map(flatten) + " solar"

        dc_ac_scaling = options["solar_rooftop_dc_ac_ratio"] / solar_dc_ac_ratio
        p_max_pu = dc_ac_scaling * n.generators_t.p_max_pu[solar]

        n.add(
            "Generator",
            solar,
            suffix=" rooftop",
            bus=n.generators.loc[solar, "bus"] + " low voltage",
            carrier="solar rooftop",
            p_nom_extendable=True,
            p_nom_max=potential.loc[solar],
            marginal_cost=n.generators.loc[solar, "marginal_cost"],
            capital_cost=costs.at["solar-rooftop", "capital_cost"],
            efficiency=n.generators.loc[solar, "efficiency"],
            p_max_pu=p_max_pu.clip(upper=1),
            lifetime=costs.at["solar-rooftop", "lifetime"],
        )

    n.add("Carrier", "home battery")

    n.add(
        "Bus",
        nodes + " home battery",
        location=nodes,
        carrier="home battery",
        unit="MWh_el",
    )

    n.add(
        "Store",
        nodes + " home battery",
        bus=nodes + " home battery",
        location=nodes,
        e_cyclic=True,
        e_nom_extendable=True,
        carrier="home battery",
        capital_cost=costs.at["home battery storage", "capital_cost"],
        lifetime=costs.at["battery storage", "lifetime"],
    )

    n.add(
        "Link",
        nodes + " home battery charger",
        bus0=nodes + " low voltage",
        bus1=nodes + " home battery",
        carrier="home battery charger",
        efficiency=costs.at["battery inverter", "efficiency"] ** 0.5,
        capital_cost=costs.at["home battery inverter", "capital_cost"],
        p_nom_extendable=True,
        lifetime=costs.at["battery inverter", "lifetime"],
    )

    n.add(
        "Link",
        nodes + " home battery discharger",
        bus0=nodes + " home battery",
        bus1=nodes + " low voltage",
        carrier="home battery discharger",
        efficiency=costs.at["battery inverter", "efficiency"] ** 0.5,
        marginal_cost=costs.at["home battery storage", "marginal_cost"],
        p_nom_extendable=True,
        lifetime=costs.at["battery inverter", "lifetime"],
    )


def insert_gas_distribution_costs(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
) -> None:
    """
    Insert gas distribution grid costs into gas-consuming components.

    Adds distribution grid costs to decentralized gas boilers and micro-CHP units
    by increasing their capital costs. The additional cost is calculated as a factor
    of electricity distribution grid costs.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    costs : pd.DataFrame
        Technology cost assumptions with technologies as index and cost parameters
        as columns, must include 'electricity distribution grid' with 'fixed' costs
    options : dict
        Configuration options containing at least:
        - gas_distribution_grid_cost_factor: float
          Factor to multiply electricity distribution grid costs by

    Returns
    -------
    None
        Modifies the network object in-place by updating capital costs of gas
        components

    Notes
    -----
    The function adds distribution grid costs to:
    - Decentralized gas boilers (excluding urban central heating)
    - Micro-CHP units

    The additional cost is calculated by multiplying the electricity distribution
    grid fixed cost by the gas distribution grid cost factor.
    """
    f_costs = options["gas_distribution_grid_cost_factor"]

    logger.info(
        f"Inserting gas distribution grid with investment cost factor of {f_costs}"
    )

    capital_cost = costs.at["electricity distribution grid", "capital_cost"] * f_costs

    # Add costs to decentralized gas boilers
    gas_b = n.links.index[
        n.links.carrier.str.contains("gas boiler")
        & (~n.links.carrier.str.contains("urban central"))
    ]
    n.links.loc[gas_b, "capital_cost"] += capital_cost

    # Add costs to micro CHPs
    mchp = n.links.index[n.links.carrier.str.contains("micro gas")]
    n.links.loc[mchp, "capital_cost"] += capital_cost


def add_electricity_grid_connection(n: pypsa.Network, costs: pd.DataFrame) -> None:
    carriers = ["onwind", "solar", "solar-hsat"]

    gens = n.generators.index[n.generators.carrier.isin(carriers)]

    name = next(
        c
        for c in ["distribution grid reinforcement", "electricity grid connection"]
        if c in costs.index
    )
    n.generators.loc[gens, "capital_cost"] += costs.at[name, "capital_cost"]


def add_h2_gas_infrastructure(
    n: pypsa.Network,
    costs: pd.DataFrame,
    h2_cavern_file: str,
    cavern_types: list[str],
    clustered_gas_network_file: str,
    gas_input_nodes: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    pipeline_candidates: pd.DataFrame,
) -> None:
    """
    Add hydrogen and gas infrastructure to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Technology cost assumptions
    h2_cavern_file : str
        Path to CSV file containing hydrogen cavern storage potentials
    cavern_types : list
        List of underground storage types to consider
    clustered_gas_network_file : str, optional
        Path to CSV file containing gas network data
    gas_input_nodes : pd.DataFrame
        DataFrame containing gas input node information (LNG, pipeline, etc.)
    spatial : object, optional
        Object containing spatial information about nodes and their locations
    options : dict, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - hydrogen_fuel_cell : bool
        - hydrogen_turbine : bool
        - electrolysis : bool
        - hydrogen_underground_storage : bool
        - gas_network : bool
        - H2_retrofit : bool
        - H2_network : bool
        - methanation : bool
        - coal_cc : bool
        - ccgt_cc : bool
        - SMR_cc : bool
        - SMR : bool
        - min_part_load_methanation : float
        - cc_fraction : float
    pipeline_candidates : pd.DataFrame
        Candidate pipeline corridors from `read_transport_corridors`, extended
        by the corridors of the existing gas pipelines

    Returns
    -------
    None
        The function modifies the network object in-place by adding various
        storage and grid components.

    Notes
    -----
    This function adds multiple types of storage and grid infrastructure:
    - Hydrogen infrastructure (electrolysis, fuel cells, storage)
    - Gas network infrastructure
    - Carbon capture and conversion facilities (if enabled in options)
    """
    # Set defaults
    options = options or {}

    logger.info("Add hydrogen storage")

    nodes = spatial.nodes

    n.add("Carrier", "H2")

    n.add("Bus", nodes + " H2", location=nodes, carrier="H2", unit="MWh_LHV")

    if options["electrolysis"]:
        logger.info("Adding hydrogen electrolysis for power-to-gas conversion.")
        n.add(
            "Link",
            nodes + " H2 Electrolysis",
            bus1=nodes + " H2",
            bus0=nodes,
            p_nom_extendable=True,
            carrier="H2 Electrolysis",
            efficiency=costs.at["electrolysis", "efficiency"],
            capital_cost=costs.at["electrolysis", "capital_cost"],
            p_min_pu=options["min_part_load_electrolysis"],
            lifetime=costs.at["electrolysis", "lifetime"],
        )

    if options["hydrogen_fuel_cell"]:
        logger.info("Adding hydrogen fuel cell for re-electrification.")

        n.add(
            "Link",
            nodes + " H2 Fuel Cell",
            bus0=nodes + " H2",
            bus1=nodes,
            p_nom_extendable=True,
            carrier="H2 Fuel Cell",
            efficiency=costs.at["fuel cell", "efficiency"],
            capital_cost=costs.at["fuel cell", "capital_cost"]
            * costs.at["fuel cell", "efficiency"],  # NB: fixed cost is per MWel
            lifetime=costs.at["fuel cell", "lifetime"],
        )

    if options["hydrogen_turbine"]:
        logger.info(
            "Adding hydrogen turbine for re-electrification. Assuming OCGT technology costs."
        )
        # TODO: perhaps replace with hydrogen-specific technology assumptions.

        n.add(
            "Link",
            nodes + " H2 turbine",
            bus0=nodes + " H2",
            bus1=nodes,
            p_nom_extendable=True,
            carrier="H2 turbine",
            efficiency=costs.at["OCGT", "efficiency"],
            capital_cost=costs.at["OCGT", "capital_cost"]
            * costs.at["OCGT", "efficiency"],  # NB: fixed cost is per MWel
            marginal_cost=costs.at["OCGT", "VOM"]
            * costs.at["OCGT", "efficiency"],  # NB: VOM is per MWel
            lifetime=costs.at["OCGT", "lifetime"],
        )

    h2_caverns = (
        pd.read_csv(h2_cavern_file, index_col=0)
        if options["hydrogen_underground_storage"]
        else pd.DataFrame()
    )

    if not h2_caverns.empty and set(cavern_types).intersection(h2_caverns.columns):
        h2_caverns = h2_caverns[cavern_types].sum(axis=1)

        # only use sites with at least 2 TWh potential
        h2_caverns = h2_caverns[h2_caverns > 2]

        # convert TWh to MWh
        h2_caverns = h2_caverns * 1e6

        # clip at 1000 TWh for one location
        h2_caverns.clip(upper=1e9, inplace=True)

        logger.info("Add hydrogen underground storage")

        h2_capital_cost = costs.at["hydrogen storage underground", "capital_cost"]

        n.add(
            "Store",
            h2_caverns.index + " H2 Store",
            bus=h2_caverns.index + " H2",
            e_nom_extendable=True,
            e_nom_max=h2_caverns.values,
            e_cyclic=True,
            carrier="H2 Store",
            capital_cost=h2_capital_cost,
            lifetime=costs.at["hydrogen storage underground", "lifetime"],
        )

    # hydrogen stored overground (where not already underground)
    tech = "hydrogen storage tank type 1 including compressor"
    nodes_overground = h2_caverns.index.symmetric_difference(nodes)

    n.add(
        "Store",
        nodes_overground + " H2 Store",
        bus=nodes_overground + " H2",
        e_nom_extendable=True,
        e_cyclic=True,
        carrier="H2 Store",
        capital_cost=costs.at[tech, "capital_cost"],
        lifetime=costs.at[tech, "lifetime"],
    )

    if options["H2_retrofit"]:
        gas_pipes = pd.read_csv(clustered_gas_network_file, index_col=0)

    if options["gas_network"]:
        logger.info(
            "Add natural gas infrastructure, incl. LNG terminals, production, storage and entry-points."
        )

        add_carrier_buses(
            n=n,
            carrier="gas",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=None,
        )

        gas_pipes = pd.read_csv(clustered_gas_network_file, index_col=0)

        # pipelines can end in offshore regions of buses without onshore region
        junctions = pd.Index(gas_pipes[["bus0", "bus1"]].stack()).unique()
        junctions = junctions.difference(nodes)
        n.add(
            "Bus", junctions + " gas", location=junctions, carrier="gas", unit="MWh_LHV"
        )

        if options["H2_retrofit"]:
            gas_pipes["p_nom_max"] = gas_pipes.p_nom
            gas_pipes["p_nom_min"] = 0.0
            # 0.1 EUR/MWkm/a to prefer decommissioning to address degeneracy
            gas_pipes["capital_cost"] = 0.1 * gas_pipes.length
            gas_pipes["p_nom_extendable"] = True
        else:
            gas_pipes["p_nom_max"] = np.inf
            gas_pipes["p_nom_min"] = gas_pipes.p_nom
            gas_pipes["capital_cost"] = (
                gas_pipes.length * costs.at["CH4 (g) pipeline", "capital_cost"]
            )
            gas_pipes["p_nom_extendable"] = False

        n.add(
            "Link",
            gas_pipes.index,
            bus0=gas_pipes.bus0 + " gas",
            bus1=gas_pipes.bus1 + " gas",
            p_min_pu=gas_pipes.p_min_pu,
            p_nom=gas_pipes.p_nom,
            p_nom_extendable=gas_pipes.p_nom_extendable,
            p_nom_max=gas_pipes.p_nom_max,
            p_nom_min=gas_pipes.p_nom_min,
            length=gas_pipes.length,
            capital_cost=gas_pipes.capital_cost,
            tags=gas_pipes.name,
            carrier="gas pipeline",
            lifetime=np.inf,
        )

        # remove fossil generators where there is neither
        # production, LNG terminal, nor entry-point beyond system scope

        unique = gas_input_nodes.index.unique()
        gas_i = n.generators.carrier == "gas"
        internal_i = ~n.generators.bus.map(n.buses.location).isin(unique)

        remove_i = n.generators[gas_i & internal_i].index
        n.generators.drop(remove_i, inplace=True)

        input_types = ["lng", "pipeline", "production"]
        p_nom = gas_input_nodes[input_types].sum(axis=1).rename(lambda x: x + " gas")
        n.generators.loc[gas_i, "p_nom_extendable"] = False
        n.generators.loc[gas_i, "p_nom"] = p_nom

        # add existing gas storage capacity
        gas_i = n.stores.carrier == "gas"
        e_nom = (
            gas_input_nodes["storage"]
            .rename(lambda x: x + " gas Store")
            .reindex(n.stores.index)
            .fillna(0.0)
            * 1e3
        )  # MWh_LHV
        e_nom.clip(
            upper=e_nom.quantile(0.98), inplace=True
        )  # limit extremely large storage
        n.stores.loc[gas_i, "e_nom_min"] = e_nom

        # add candidates for new gas pipelines to achieve full connectivity

        G = nx.Graph()

        gas_buses = n.buses.loc[n.buses.carrier == "gas", "location"]
        G.add_nodes_from(np.unique(gas_buses.values))

        sel = gas_pipes.p_nom > 1500
        attrs = ["bus0", "bus1", "length"]
        G.add_weighted_edges_from(gas_pipes.loc[sel, attrs].values)

        # find all complement edges
        complement_edges = pd.DataFrame(complement(G).edges, columns=["bus0", "bus1"])

        # check if network is already fully connected and only add new pipelines if not
        if len(complement_edges) > 0:
            complement_edges["length"] = complement_edges.apply(
                haversine, axis=1, args=(n,)
            )

            # apply k_edge_augmentation weighted by length of complement edges
            k_edge = options["gas_network_connectivity_upgrade"]
            if augmentation := list(
                k_edge_augmentation(G, k_edge, avail=complement_edges.values)
            ):
                new_gas_pipes = pd.DataFrame(augmentation, columns=["bus0", "bus1"])
                new_gas_pipes["length"] = new_gas_pipes.apply(
                    haversine, axis=1, args=(n,)
                )

                new_gas_pipes.index = new_gas_pipes.apply(
                    lambda x: f"gas pipeline new {x.bus0} <-> {x.bus1}", axis=1
                )

                n.add(
                    "Link",
                    new_gas_pipes.index,
                    bus0=new_gas_pipes.bus0 + " gas",
                    bus1=new_gas_pipes.bus1 + " gas",
                    p_min_pu=-1,  # new gas pipes are bidirectional
                    p_nom_extendable=True,
                    length=new_gas_pipes.length,
                    capital_cost=new_gas_pipes.length
                    * costs.at["CH4 (g) pipeline", "capital_cost"],
                    carrier="gas pipeline new",
                    lifetime=costs.at["CH4 (g) pipeline", "lifetime"],
                )

    if options["H2_retrofit"]:
        logger.info("Add retrofitting options of existing CH4 pipes to H2 pipes.")

        fr = "gas pipeline"
        to = "H2 pipeline retrofitted"
        h2_pipes = gas_pipes.rename(index=lambda x: x.replace(fr, to))
        junctions = pd.Index(h2_pipes[["bus0", "bus1"]].stack()).unique()
        junctions = junctions.difference(nodes)
        n.add(
            "Bus", junctions + " H2", location=junctions, carrier="H2", unit="MWh_LHV"
        )

        n.add(
            "Link",
            h2_pipes.index,
            bus0=h2_pipes.bus0 + " H2",
            bus1=h2_pipes.bus1 + " H2",
            p_min_pu=-1.0,  # allow that all H2 retrofit pipelines can be used in both directions
            p_nom_max=h2_pipes.p_nom * options["H2_retrofit_capacity_per_CH4"],
            p_nom_extendable=True,
            length=h2_pipes.length,
            capital_cost=costs.at["H2 (g) pipeline repurposed", "capital_cost"]
            * h2_pipes.length,
            tags=h2_pipes.name,
            carrier="H2 pipeline retrofitted",
            lifetime=costs.at["H2 (g) pipeline repurposed", "lifetime"],
        )

    if options["H2_network"]:
        logger.info("Add options for new hydrogen pipelines.")

        gas_corridors = create_network_topology(
            n, "", carriers=["gas pipeline"], include_lines=False
        )
        h2_pipes = pipeline_candidates.combine_first(gas_corridors)
        h2_pipes = h2_pipes.add_prefix("H2 pipeline ", axis=0)
        h2_buses_loc = n.buses.query("carrier == 'H2'").location  # noqa: F841
        h2_pipes = h2_pipes.query("bus0 in @h2_buses_loc and bus1 in @h2_buses_loc")

        # TODO Add efficiency losses
        n.add(
            "Link",
            h2_pipes.index,
            bus0=h2_pipes.bus0.values + " H2",
            bus1=h2_pipes.bus1.values + " H2",
            p_min_pu=-1,
            p_nom_extendable=True,
            length=h2_pipes.length.values,
            capital_cost=costs.at["H2 (g) pipeline", "capital_cost"]
            * h2_pipes.length.values,
            carrier="H2 pipeline",
            lifetime=costs.at["H2 (g) pipeline", "lifetime"],
        )

    if options["methanation"]:
        n.add(
            "Link",
            spatial.nodes,
            suffix=" Sabatier",
            bus0=nodes + " H2",
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            p_nom_extendable=True,
            carrier="Sabatier",
            p_min_pu=options["min_part_load_methanation"],
            efficiency=costs.at["methanation", "efficiency"],
            efficiency2=-costs.at["methanation", "efficiency"]
            * costs.at["gas", "CO2 intensity"],
            capital_cost=costs.at["methanation", "capital_cost"]
            * costs.at["methanation", "efficiency"],  # costs given per kW_gas
            lifetime=costs.at["methanation", "lifetime"],
        )

    if options["coal_cc"]:
        efficiency_cc = costs.at["coal", "efficiency"] - capture_efficiency_loss(
            costs,
            costs.at["coal", "CO2 intensity"],
            "cement capture",
            costs.at["central coal CHP", "c_v"],
        )
        n.add(
            "Link",
            spatial.nodes,
            suffix=" coal CC",
            bus0=spatial.coal.nodes,
            bus1=spatial.nodes,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            marginal_cost=costs.at["coal", "efficiency"]
            * costs.at["coal", "VOM"],  # NB: VOM is per MWel
            capital_cost=costs.at["coal", "efficiency"]
            * costs.at["coal", "capital_cost"]
            + costs.at["cement capture", "capital_cost"]
            * options["cc_capital_cost_factor"]["coal"]
            * costs.at["coal", "CO2 intensity"],  # NB: fixed cost is per MWel
            p_nom_extendable=True,
            carrier="coal CC",
            efficiency=efficiency_cc,
            efficiency2=costs.at["coal", "CO2 intensity"]
            * (1 - costs.at["cement capture", "capture_rate"]),
            efficiency3=costs.at["coal", "CO2 intensity"]
            * costs.at["cement capture", "capture_rate"],
            lifetime=costs.at["coal", "lifetime"],
        )

    if options["ccgt_cc"]:
        co2_intensity = costs.at["gas", "CO2 intensity"]
        n.add(
            "Link",
            spatial.nodes,
            suffix=" CCGT CC",
            bus0=spatial.gas.df.loc[spatial.nodes, "nodes"].values,
            bus1=spatial.nodes,
            bus2="co2 atmosphere",
            bus3=spatial.co2.df.loc[spatial.nodes, "nodes"].values,
            carrier="CCGT CC",
            p_nom_extendable=True,
            capital_cost=costs.at["CCGT", "efficiency"]
            * costs.at["CCGT", "capital_cost"]
            + costs.at["cement capture", "capital_cost"]
            * options["cc_capital_cost_factor"]["gas"]
            * co2_intensity,  # NB: fixed cost is per MWel
            marginal_cost=costs.at["CCGT", "efficiency"]
            * costs.at["CCGT", "VOM"],  # NB: VOM is per MWel
            efficiency=costs.at["CCGT", "efficiency"]
            - capture_efficiency_loss(
                costs, co2_intensity, "cement capture", costs.at["CCGT", "c_v"]
            ),
            efficiency2=co2_intensity
            * (1 - costs.at["cement capture", "capture_rate"]),
            efficiency3=co2_intensity * costs.at["cement capture", "capture_rate"],
            lifetime=costs.at["CCGT", "lifetime"],
        )

    if options["SMR_cc"]:
        n.add(
            "Link",
            spatial.nodes,
            suffix=" SMR CC",
            bus0=spatial.gas.nodes,
            bus1=nodes + " H2",
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            p_nom_extendable=True,
            carrier="SMR CC",
            efficiency=costs.at["SMR CC", "efficiency"],
            efficiency2=costs.at["gas", "CO2 intensity"] * (1 - options["cc_fraction"]),
            efficiency3=costs.at["gas", "CO2 intensity"] * options["cc_fraction"],
            capital_cost=costs.at["SMR CC", "capital_cost"],
            lifetime=costs.at["SMR CC", "lifetime"],
        )

    if options["SMR"]:
        n.add(
            "Link",
            nodes + " SMR",
            bus0=spatial.gas.nodes,
            bus1=nodes + " H2",
            bus2="co2 atmosphere",
            p_nom_extendable=True,
            carrier="SMR",
            efficiency=costs.at["SMR", "efficiency"],
            efficiency2=costs.at["gas", "CO2 intensity"],
            capital_cost=costs.at["SMR", "capital_cost"],
            lifetime=costs.at["SMR", "lifetime"],
        )


def check_land_transport_shares(shares: pd.DataFrame) -> None:
    # Sums up the shares per transport type (columns) across engine types (rows)
    col_sums = shares.sum()
    bad_cols = col_sums[col_sums != 1]
    if not bad_cols.empty:
        logger.warning(f"Some land transport shares do not sum to 1:\n{bad_cols}")


def get_temp_efficency(
    car_efficiency: float,
    temperature: pd.DataFrame | pd.Series,
    deadband_lw: float,
    deadband_up: float,
    degree_factor_lw: float,
    degree_factor_up: float,
) -> pd.DataFrame | pd.Series:
    """
    Correct temperature depending on heating and cooling for respective car
    type.
    """
    # temperature correction for EVs
    dd = transport_degree_factor(
        temperature,
        deadband_lw,
        deadband_up,
        degree_factor_lw,
        degree_factor_up,
    )

    temp_eff = 1 / (1 + dd)

    return car_efficiency * temp_eff


def add_EVs_segmentation(
    n: pypsa.Network,
    avail_profile: pd.DataFrame,
    dsm_profile: pd.DataFrame,
    p_set: pd.Series,
    electric_share: pd.Series,
    number_cars: pd.Series,
    temperature: pd.DataFrame,
    car_efficiency: float,
    transport_type: str,
    spatial: SimpleNamespace,
    options: dict,
) -> None:
    """
    Add electric vehicle (EV) infrastructure for segmented transport types to the network.

    Creates EV batteries, chargers, and optional vehicle-to-grid (V2G) components
    with temperature-dependent efficiency and demand-side management capabilities.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    avail_profile : pd.DataFrame
        Availability profile for EV charging with snapshots as index and nodes as columns
    dsm_profile : pd.DataFrame
        Demand-side management profile defining minimum state of charge
        with snapshots as index and nodes as columns
    p_set : pd.Series
        Base power demand profile for EVs
    electric_share : pd.Series
        Share of electric vehicles per node
    number_cars : pd.Series
        Number of cars per node
    temperature : pd.DataFrame
        Ambient temperature per node and timestamp
    spatial : SimpleNamespace
        Spatial configuration containing at least:
        - nodes: list or Index of node names
    options : dict
        Configuration options containing at least:
        - transport_electric_efficiency: float
        - transport_heating_deadband_lower: float
        - transport_heating_deadband_upper: float
        - EV_lower_degree_factor: float
        - EV_upper_degree_factor: float
        - bev_charge_rate: float
        - bev_charge_efficiency: float
        - bev_dsm: bool
        - bev_energy: float
        - bev_dsm_availability: float
        - v2g: bool

    Returns
    -------
    None
        Modifies the network object in-place by adding EV components

    Notes
    -----
    Components added to the network:
    - EV battery buses for each node
    - EV loads with temperature-corrected efficiency
    - BEV chargers with availability profiles
    - Optional EV battery storage if DSM is enabled
    - Optional V2G links if V2G is enabled

    The function accounts for temperature effects on efficiency and implements
    a rolling average smoothing for the power profile.
    """
    # Add EV battery carrier and buses
    n.add("Carrier", "EV battery")

    n.add(
        "Bus",
        spatial.nodes,
        suffix=f" EV battery {transport_type}",
        location=spatial.nodes,
        carrier="EV battery",
        unit="MWh_el",
    )

    # Calculate temperature-corrected efficiency
    efficiency = get_temp_efficency(
        car_efficiency,
        temperature,
        options["transport_heating_deadband_lower"],
        options["transport_heating_deadband_upper"],
        options["EV_lower_degree_factor"],
        options["EV_upper_degree_factor"],
    )

    if options["bev_dem_smoothing"]:
        # Apply rolling average smoothing to power profile
        p_shifted = (p_set + cycling_shift(p_set, 1) + cycling_shift(p_set, 2)) / 3
        cyclic_eff = p_set.div(p_shifted)
        efficiency *= cyclic_eff

    # Calculate load profile
    profile = electric_share * p_set.div(efficiency)

    # Add EV load
    n.add(
        "Load",
        spatial.nodes,
        suffix=f" land transport EV {transport_type}",
        bus=spatial.nodes + f" EV battery {transport_type}",
        carrier=f"land transport EV {transport_type}",
        p_set=profile.loc[n.snapshots],
    )

    # Add BEV chargers
    p_nom = (
        number_cars
        * options["transport_segmentation"]["bev_charge_rate"][transport_type]
        * electric_share
    )
    n.add(
        "Link",
        spatial.nodes,
        suffix=f" BEV charger {transport_type}",
        bus0=spatial.nodes,
        bus1=spatial.nodes + f" EV battery {transport_type}",
        p_nom=p_nom,
        carrier=f"BEV charger {transport_type}",
        p_max_pu=avail_profile.loc[n.snapshots, spatial.nodes],
        lifetime=1,
        efficiency=options["bev_charge_efficiency"],
    )

    # Add demand-side management components if enabled
    if options["transport_segmentation"]["bev_dsm"][transport_type]:
        e_nom = (
            number_cars
            * options["transport_segmentation"]["bev_energy"][transport_type]
            * options["transport_segmentation"]["bev_dsm_availability"][transport_type]
            * electric_share
        )

        n.add(
            "Store",
            spatial.nodes,
            suffix=f" EV battery {transport_type}",
            bus=spatial.nodes + f" EV battery {transport_type}",
            carrier=f"EV battery {transport_type}",
            e_cyclic=True,
            e_nom=e_nom,
            e_max_pu=1,
            e_min_pu=dsm_profile.loc[n.snapshots, spatial.nodes],
        )

        # Add vehicle-to-grid if enabled
        if options["transport_segmentation"]["v2g"][transport_type]:
            n.add(
                "Link",
                spatial.nodes,
                suffix=f" V2G {transport_type}",
                bus1=spatial.nodes,
                bus0=spatial.nodes + f" EV battery {transport_type}",
                p_nom=p_nom
                * options["transport_segmentation"]["bev_dsm_availability"][
                    transport_type
                ],
                carrier=f"V2G {transport_type}",
                p_max_pu=avail_profile.loc[n.snapshots, spatial.nodes],
                lifetime=1,
                efficiency=options["bev_charge_efficiency"],
            )


def add_EVs(
    n: pypsa.Network,
    avail_profile: pd.DataFrame,
    dsm_profile: pd.DataFrame,
    p_set: pd.Series,
    electric_share: pd.Series,
    number_cars: pd.Series,
    temperature: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
) -> None:
    """
    Add electric vehicle (EV) infrastructure for segmented transport types to the network.

    Creates EV batteries, chargers, and optional vehicle-to-grid (V2G) components
    with temperature-dependent efficiency and demand-side management capabilities.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    avail_profile : pd.DataFrame
        Availability profile for EV charging with snapshots as index and nodes as columns
    dsm_profile : pd.DataFrame
        Demand-side management profile defining minimum state of charge
        with snapshots as index and nodes as columns
    p_set : pd.Series
        Base power demand profile for EVs
    electric_share : pd.Series
        Share of electric vehicles per node
    number_cars : pd.Series
        Whole-fleet number of cars per node (summed across all vehicle segments)
    temperature : pd.DataFrame
        Ambient temperature per node and timestamp
    spatial : SimpleNamespace
        Spatial configuration containing at least:
        - nodes: list or Index of node names
    options : dict
        Configuration options containing at least:
        - transport_electric_efficiency: float
        - transport_heating_deadband_lower: float
        - transport_heating_deadband_upper: float
        - EV_lower_degree_factor: float
        - EV_upper_degree_factor: float
        - bev_dem_smoothing: bool
        - bev_charge_rate: float
        - bev_charge_efficiency: float
        - bev_dsm: bool
        - bev_energy: float
        - bev_dsm_availability: float
        - v2g: bool

    Returns
    -------
    None
        Modifies the network object in-place by adding EV components

    Notes
    -----
    Components added to the network:
    - EV battery buses for each node
    - EV loads with temperature-corrected efficiency
    - BEV chargers with availability profiles
    - Optional EV battery storage if DSM is enabled
    - Optional V2G links if V2G is enabled

    The function accounts for temperature effects on efficiency and, if
    `bev_dem_smoothing` is enabled, applies a rolling average smoothing for
    the power profile.
    """
    # Add EV battery carrier and buses
    n.add("Carrier", "EV battery")

    n.add(
        "Bus",
        spatial.nodes,
        suffix=" EV battery",
        location=spatial.nodes,
        carrier="EV battery",
        unit="MWh_el",
    )

    car_efficiency = options["transport_electric_efficiency"]

    # Calculate temperature-corrected efficiency
    efficiency = get_temp_efficency(
        car_efficiency,
        temperature,
        options["transport_heating_deadband_lower"],
        options["transport_heating_deadband_upper"],
        options["EV_lower_degree_factor"],
        options["EV_upper_degree_factor"],
    )

    if options["bev_dem_smoothing"]:
        # Apply rolling average smoothing to power profile
        p_shifted = (p_set + cycling_shift(p_set, 1) + cycling_shift(p_set, 2)) / 3
        cyclic_eff = p_set.div(p_shifted)
        efficiency *= cyclic_eff

    # Calculate load profile
    profile = electric_share * p_set.div(efficiency)

    # Add EV load
    n.add(
        "Load",
        spatial.nodes,
        suffix=" land transport EV",
        bus=spatial.nodes + " EV battery",
        carrier="land transport EV",
        p_set=profile.loc[n.snapshots],
    )

    # Add BEV chargers
    p_nom = number_cars * options["bev_charge_rate"] * electric_share
    n.add(
        "Link",
        spatial.nodes,
        suffix=" BEV charger",
        bus0=spatial.nodes,
        bus1=spatial.nodes + " EV battery",
        p_nom=p_nom,
        carrier="BEV charger",
        p_max_pu=avail_profile.loc[n.snapshots, spatial.nodes],
        lifetime=1,
        efficiency=options["bev_charge_efficiency"],
    )

    # Add demand-side management components if enabled
    if options["bev_dsm"]:
        e_nom = (
            number_cars
            * options["bev_energy"]
            * options["bev_dsm_availability"]
            * electric_share
        )

        n.add(
            "Store",
            spatial.nodes,
            suffix=" EV battery",
            bus=spatial.nodes + " EV battery",
            carrier="EV battery",
            e_cyclic=True,
            e_nom=e_nom,
            e_max_pu=1,
            e_min_pu=dsm_profile.loc[n.snapshots, spatial.nodes],
        )

        # Add vehicle-to-grid if enabled
        if options["v2g"]:
            n.add(
                "Link",
                spatial.nodes,
                suffix=" V2G",
                bus1=spatial.nodes,
                bus0=spatial.nodes + " EV battery",
                p_nom=p_nom * options["bev_dsm_availability"],
                carrier="V2G",
                p_max_pu=avail_profile.loc[n.snapshots, spatial.nodes],
                lifetime=1,
                efficiency=options["bev_charge_efficiency"],
            )


def add_fuel_cell_cars(
    n: pypsa.Network,
    p_set: pd.Series,
    fuel_cell_share: float,
    temperature: pd.Series,
    options: dict,
    spatial: SimpleNamespace,
) -> None:
    """
    Add hydrogen fuel cell vehicles to the network as hydrogen loads.

    Creates temperature-dependent hydrogen demand profiles for fuel cell vehicles
    based on transport energy demand, fuel cell share, and temperature-dependent
    efficiency factors.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    p_set : pd.Series
        Base transport energy demand profile
    fuel_cell_share : float
        Share of transport demand met by fuel cell vehicles (between 0 and 1)
    temperature : pd.Series
        Temperature time series used for efficiency correction
    options : dict
        Configuration options containing at least:
        - transport_fuel_cell_efficiency: float
          Base efficiency of fuel cell vehicles
        - transport_heating_deadband_lower: float
          Lower temperature threshold for efficiency correction
        - transport_heating_deadband_upper: float
          Upper temperature threshold for efficiency correction
        - ICE_lower_degree_factor: float
          Efficiency correction factor for low temperatures
        - ICE_upper_degree_factor: float
          Efficiency correction factor for high temperatures
    spatial : SimpleNamespace
        Spatial configuration containing at least:
        - nodes: list of network nodes
        - h2.nodes: list of hydrogen bus locations

    Returns
    -------
    None
        Modifies the network object in-place by adding fuel cell vehicle loads

    Notes
    -----
    The hydrogen demand is calculated by:
    1. Applying temperature-dependent efficiency corrections
    2. Converting transport energy demand to hydrogen demand
    3. Scaling by the fuel cell vehicle share
    """
    car_efficiency = options["transport_fuel_cell_efficiency"]

    # Calculate temperature-corrected efficiency
    efficiency = get_temp_efficency(
        car_efficiency,
        temperature,
        options["transport_heating_deadband_lower"],
        options["transport_heating_deadband_upper"],
        options["ICE_lower_degree_factor"],
        options["ICE_upper_degree_factor"],
    )

    # Calculate hydrogen demand profile
    profile = fuel_cell_share * p_set.div(efficiency)

    # Add hydrogen load for fuel cell vehicles
    n.add(
        "Load",
        spatial.nodes,
        suffix=" land transport fuel cell",
        bus=spatial.h2.nodes,
        carrier="land transport fuel cell",
        p_set=profile.loc[n.snapshots],
    )


def add_ice_cars(
    n: pypsa.Network,
    costs: pd.DataFrame,
    p_set: pd.DataFrame,
    ice_share: pd.DataFrame,
    temperature: pd.DataFrame,
    cf_industry: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
) -> None:
    """
    Add internal combustion engine (ICE) vehicles to the network.

    Creates the necessary infrastructure for representing ICE vehicles in the
    transport sector, including oil buses, temperature-dependent efficiency,
    and CO2 emissions. Can model demand either regionally or aggregated at EU level.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    costs : pd.DataFrame
        Technology cost assumptions with technologies as index and cost parameters
        as columns, must include 'oil' with 'CO2 intensity'
    p_set : pd.DataFrame
        Transport demand time series
    ice_share : pd.DataFrame
        Share of internal combustion engines in transport demand
    temperature : pd.DataFrame
        Hourly temperature time series per node
    cf_industry : pd.DataFrame
        Industrial capacity factors for oil demand
    spatial : SimpleNamespace
        Spatial resolution configuration containing at least:
        - oil.land_transport: names for transport nodes
        - oil.demand_locations: locations of demand
        - oil.nodes: names of oil supply nodes
    options : dict
        Configuration options containing at least:
        - transport_ice_efficiency: float for baseline ICE efficiency
        - transport_heating_deadband_lower: float for lower temperature threshold
        - transport_heating_deadband_upper: float for upper temperature threshold
        - ICE_lower_degree_factor: float for low temperature efficiency impact
        - ICE_upper_degree_factor: float for high temperature efficiency impact
        - regional_oil_demand: bool for regional vs EU-wide demand modeling

    Returns
    -------
    None
        Modifies the network object in-place by adding ICE-related components

    Notes
    -----
    The function adds:
    - Oil carrier buses
    - Temperature-dependent transport oil demand
    - Links from oil supply to transport with CO2 emissions
    """
    add_carrier_buses(
        n=n,
        carrier="oil",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
    )

    car_efficiency = options["transport_ice_efficiency"]

    # Calculate temperature-corrected efficiency
    efficiency = get_temp_efficency(
        car_efficiency,
        temperature,
        options["transport_heating_deadband_lower"],
        options["transport_heating_deadband_upper"],
        options["ICE_lower_degree_factor"],
        options["ICE_upper_degree_factor"],
    )

    # Calculate oil demand profile
    profile = ice_share * p_set.div(efficiency).rename(
        columns=lambda x: x + " land transport oil"
    )

    if not options["regional_oil_demand"]:
        profile = profile.sum(axis=1).to_frame(name="EU land transport oil")

    # Add transport oil buses
    n.add(
        "Bus",
        spatial.oil.land_transport,
        location=spatial.oil.demand_locations,
        carrier="land transport oil",
        unit="land transport",
    )

    # Add transport oil demand
    n.add(
        "Load",
        spatial.oil.land_transport,
        bus=spatial.oil.land_transport,
        carrier="land transport oil",
        p_set=profile.loc[n.snapshots],
    )

    # Add oil supply links with CO2 emissions
    n.add(
        "Link",
        spatial.oil.land_transport,
        bus0=spatial.oil.nodes,
        bus1=spatial.oil.land_transport,
        bus2="co2 atmosphere",
        carrier="land transport oil",
        efficiency2=costs.at["oil", "CO2 intensity"],
        p_nom=np.inf,
    )


car_keys = {
    "fuel_cell": {
        "bus": ["FCV Bus city", "FCV Coach"],
        "hgv": [
            "FCV Truck Semi-Trailer max 50 tons",
            "FCV Truck Solo max 26 tons",
            "FCV Truck Trailer max 56 tons",
        ],
    },
    "ice": {
        "bus": ["Diesel Bus city", "Diesel Coach"],
        "hgv": [
            "Diesel Truck Semi-Trailer max 50 tons",
            "Diesel Truck Solo max 26 tons",
            "Diesel Truck Trailer max 56 tons",
        ],
    },
    "electric": {
        "bus": ["BEV Bus city", "BEV Coach"],
        "hgv": [
            "BEV Truck Semi-Trailer max 50 tons",
            "BEV Truck Solo max 26 tons",
            "BEV Truck Trailer max 56 tons",
        ],
    },
}


def get_car_efficiencies(options, costs):
    car_efficiencies = pd.DataFrame()
    # engine_types = ["fuel_cell", "electric", "ice"]
    engine_types = ["electric"]
    for engine in engine_types:
        car_efficiencies.loc[engine, "pc"] = options["transport_segmentation"][
            f"transport_{engine}_efficiency"
        ]["pc"]
        car_efficiencies.loc[engine, "ptw"] = options["transport_segmentation"][
            f"transport_{engine}_efficiency"
        ]["ptw"]
        car_efficiencies.loc[engine, "lcv"] = options["transport_segmentation"][
            f"transport_{engine}_efficiency"
        ]["lcv"]
        # from technology data
        bus_efficiency = costs.loc[car_keys[engine]["bus"], "efficiency"].mean()
        hgv_efficiency = costs.loc[car_keys[engine]["hgv"], "efficiency"].mean()
        # convert kWh/km in MWh per 100 km
        bus_efficiency = (1 / (1e2 * bus_efficiency)) * 1e3
        hgv_efficiency = (1 / (1e2 * hgv_efficiency)) * 1e3
        car_efficiencies.loc[engine, "bus"] = bus_efficiency
        car_efficiencies.loc[engine, "hgv"] = hgv_efficiency

    return car_efficiencies


def add_land_transport(
    n: pypsa.Network,
    costs: pd.DataFrame,
    transport_demand_file: str,
    transport_data_file: str,
    avail_profile_file: str,
    dsm_profile_file: str,
    temp_air_total_file: str,
    cf_industry: dict,
    options: dict,
    spatial: SimpleNamespace,
    current_horizon: int,
    nodes: pd.Index,
) -> None:
    """
    Add land transport demand and infrastructure to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Cost assumptions for different technologies
    transport_demand_file : str
        Path to CSV file containing transport demand in driven km [100 km]
    transport_data_file : str
        Path to CSV file containing number of cars per region
    avail_profile_file : str
        Path to CSV file containing availability profiles
    dsm_profile_file : str
        Path to CSV file containing demand-side management profiles
    temp_air_total_file : str
        Path to netCDF file containing air temperature data
    options : dict
        Dictionary containing configuration options, specifically:
        - land_transport_fuel_cell_share
        - land_transport_electric_share
        - land_transport_ice_share
    spatial : SimpleNamespace
        Configuration options containing at least spatial information on nodes, h2 and oil
    current_horizon : int
        Year for which to get the transport shares
    nodes : list-like
        List of spatial nodes to consider

    Returns
    -------
    None
        Modifies the network object in-place by adding transport-related
        components and their properties.

    Notes
    -----
    The function adds different types of land transport (electric vehicles,
    fuel cell vehicles, and internal combustion engines) to the network
    based on specified shares and profiles.
    """
    if logger:
        logger.info("Add land transport")

    # read in transport demand in units driven km [100 km]
    transport = pd.read_csv(
        transport_demand_file, index_col=0, parse_dates=True, header=[0, 1]
    ).reindex(columns=nodes, level=1)
    car_cols = [
        "Number Passenger cars",
        "Number Powered two-wheelers",
        "Number Motor coaches, buses and trolley buses",
        "Number Light commercial vehicles",
        "Number Heavy goods vehicles",
    ]
    number_cars = pd.read_csv(transport_data_file, index_col=0)[car_cols]
    avail_profile = pd.read_csv(
        avail_profile_file, index_col=0, parse_dates=True, header=[0, 1]
    ).reindex(columns=nodes, level=1)
    dsm_profile = pd.read_csv(
        dsm_profile_file, index_col=0, parse_dates=True, header=[0, 1]
    ).reindex(columns=nodes, level=1)

    # exogenous share of passenger car type
    engine_types = ["fuel_cell", "electric", "ice"]
    transport_types = transport.columns.get_level_values(0).unique()

    shares = pd.DataFrame()
    if options["transport_segmentation_enable"]:
        car_efficiencies = get_car_efficiencies(options, costs)
    for engine in engine_types:
        for transport_type in transport_types:
            if options["transport_segmentation_enable"]:
                # introduce transport types to config
                share_source = options["transport_segmentation"][
                    f"land_transport_{engine}_share"
                ][transport_type]
            else:
                share_source = options[f"land_transport_{engine}_share"]
            shares.loc[engine, transport_type] = get(share_source, current_horizon)
            if logger:
                logger.info(
                    f"{engine} share: {shares.loc[engine, transport_type] * 100}%"
                )

    check_land_transport_shares(shares)

    # temperature for correction factor for heating/cooling
    temperature = xr.open_dataarray(temp_air_total_file).to_pandas()

    # respective columns for transport types (segmented mode only)
    car_cols = {
        "pc": "Number Passenger cars",
        "ptw": "Number Powered two-wheelers",
        "bus": "Number Motor coaches, buses and trolley buses",
        "lcv": "Number Light commercial vehicles",
        "hgv": "Number Heavy goods vehicles",
    }

    for transport_type in transport_types:
        p_set = transport[transport_type][nodes]

        if shares.loc["electric", transport_type] > 0:
            if options["transport_segmentation_enable"]:
                add_EVs_segmentation(
                    n,
                    avail_profile[transport_type][nodes],
                    dsm_profile[transport_type][nodes],
                    p_set,
                    shares.loc["electric", transport_type],
                    number_cars[car_cols[transport_type]],
                    temperature,
                    car_efficiencies.loc["electric", transport_type],
                    transport_type=transport_type,
                    spatial=spatial,
                    options=options,
                )
            else:
                add_EVs(
                    n,
                    avail_profile[transport_type][nodes],
                    dsm_profile[transport_type][nodes],
                    p_set,
                    shares.loc["electric", transport_type],
                    number_cars.sum(axis=1),
                    temperature,
                    spatial=spatial,
                    options=options,
                )

        # segmented mode: ICE/fuel-cell demand is still only resolved against
        # the "pc" share - per-segment ICE/FC disaggregation deferred to follow-up.
        fc_ice_key = (
            "pc" if options["transport_segmentation_enable"] else transport_type
        )

        if shares.loc["fuel_cell", fc_ice_key] > 0:  # TEMP: pc in segmented mode
            add_fuel_cell_cars(
                n=n,
                p_set=p_set,
                fuel_cell_share=shares.loc["fuel_cell", fc_ice_key],
                temperature=temperature,
                options=options,
                spatial=spatial,
            )

        if shares.loc["ice", fc_ice_key] > 0:  # TEMP: pc in segmented mode
            add_ice_cars(
                n,
                costs,
                p_set,
                shares.loc["ice", fc_ice_key],
                temperature,
                cf_industry,
                spatial,
                options,
            )


def build_heat_demand(
    n, hourly_heat_demand_file, pop_weighted_energy_totals, heating_efficiencies
):
    """
    Build heat demand time series and adjust electricity load to account for electric heating.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    hourly_heat_demand_file : str
        Path to netCDF file containing hourly heat demand data
    pop_weighted_energy_totals : pd.DataFrame
        Population-weighted energy totals containing columns for total and
        electricity consumption for different sectors and uses
    heating_efficiencies : dict
        Dictionary mapping sector and use combinations to their heating efficiencies

    Returns
    -------
    pd.DataFrame
        Heat demand time series with hierarchical columns for different sectors
        and uses (residential/services, water/space)

    Notes
    -----
    The function:
    - Constructs heat demand profiles for different sectors and uses
    - Adjusts the electricity load profiles by subtracting electric heating
    - Modifies the network object in-place by updating n.loads_t.p_set
    """
    heat_demand_shape = (
        xr.open_dataset(hourly_heat_demand_file).to_dataframe().unstack(level=1)
    )

    sectors = [sector.value for sector in HeatSector]
    uses = ["water", "space"]

    heat_demand = {}
    electric_heat_supply = {}
    for sector, use in product(sectors, uses):
        name = f"{sector} {use}"

        # efficiency for final energy to thermal energy service
        eff = pop_weighted_energy_totals.index.str[:2].map(
            heating_efficiencies[f"total {sector} {use} efficiency"]
        )

        heat_demand[name] = (
            heat_demand_shape[name] / heat_demand_shape[name].sum()
        ).multiply(pop_weighted_energy_totals[f"total {sector} {use}"] * eff) * 1e6
        electric_heat_supply[name] = (
            heat_demand_shape[name] / heat_demand_shape[name].sum()
        ).multiply(pop_weighted_energy_totals[f"electricity {sector} {use}"]) * 1e6

    heat_demand = pd.concat(heat_demand, axis=1)
    electric_heat_supply = pd.concat(electric_heat_supply, axis=1)

    # subtract from electricity load since heat demand already in heat_demand
    electric_nodes = n.loads.index[n.loads.carrier == "electricity"]
    n.loads_t.p_set[electric_nodes] = (
        n.loads_t.p_set[electric_nodes]
        - electric_heat_supply.T.groupby(level=1).sum().T[electric_nodes]
    )

    return heat_demand


def add_heat(
    n: pypsa.Network,
    costs: pd.DataFrame,
    cop_profiles_file: str,
    direct_heat_source_utilisation_profile_file: str,
    hourly_heat_demand_total_file: str,
    ptes_e_max_pu_file: str,
    ptes_direct_utilisation_profile: str,
    ates_e_nom_max: str,
    ates_capex_as_fraction_of_geothermal_heat_source: float,
    ates_recovery_factor: float,
    enable_ates: bool,
    ates_marginal_cost_charger: float,
    district_heat_share_file: str,
    solar_thermal_total_file: str,
    retro_cost_file: str,
    floor_area_file: str,
    heat_source_profile_files: dict[str, str],
    heat_dsm_profile_file: str,
    pop_weighted_energy_totals: pd.DataFrame,
    heating_efficiencies: pd.DataFrame,
    pop_layout: pd.DataFrame,
    spatial: object,
    options: dict,
    current_horizon: int,
) -> None:
    """
    Add heat sector to the network including heat demand, heat pumps, storage, and conversion technologies.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network object
    costs : pd.DataFrame
        DataFrame containing cost information for different technologies
    cop_profiles_file : str
        Path to NetCDF file containing coefficient of performance (COP) values for heat pumps
    direct_heat_source_utilisation_profile_file : str
        Path to NetCDF file containing direct heat source utilisation profiles
    hourly_heat_demand_total_file : str
        Path to CSV file containing hourly heat demand data
    ptes_e_max_pu_file : str
        Path to CSV file containing pit thermal energy storage max energy per unit profiles.
    ptes_direct_utilisation_profile : str
        Path to file containing pit thermal energy storage direct utilisation profiles.
    ates_e_nom_max : str
        Path to file containing aquifer thermal energy storage nominal max energy.
    ates_capex_as_fraction_of_geothermal_heat_source : float
        ATES capital cost as fraction of geothermal heat source cost.
    ates_recovery_factor : float
        ATES recovery factor.
    enable_ates : bool
        Whether to enable aquifer thermal energy storage.
    ates_marginal_cost_charger : float
        Marginal cost for ATES charger.
    district_heat_share_file : str
        Path to CSV file containing district heating share information
    solar_thermal_total_file : str
        Path to NetCDF file containing solar thermal generation data
    retro_cost_file : str
        Path to CSV file containing retrofitting costs
    floor_area_file : str
        Path to CSV file containing floor area data
    heat_source_profile_files : dict[str, str]
        Dictionary mapping heat source names to their data file paths
    heat_dsm_profile_file : str
        Path to CSV file containing demand-side management profiles for heat
    pop_weighted_energy_totals : pd.DataFrame
        Population-weighted energy totals by region
    heating_efficiencies : pd.DataFrame
        Heating system efficiencies
    pop_layout : pd.DataFrame
        Population layout data with columns for fraction and country
    spatial : object
        Object containing spatial data with attributes for different carriers (gas, co2, etc.)
    options : dict
        Dictionary containing configuration options for heat sector components
    current_horizon : int
        Year for which to get the heat sector components and costs

    Returns
    -------
    None
        Modifies the network object in-place by adding heat sector components

    Notes
    -----
    The function adds various heat sector components to the network including:
    - Heat demand for different sectors (residential, services)
    - Heat pumps with different heat sources
    - Thermal energy storage if enabled
    - Gas boilers if enabled
    - Solar thermal if enabled
    - Combined heat and power (CHP) plants if enabled
    - Building retrofitting options if enabled
    """
    logger.info("Add heat sector")

    enable_ptes = options["district_heating"]["ptes"]["enable"]

    sectors = [sector.value for sector in HeatSector]

    heat_demand = build_heat_demand(
        n,
        hourly_heat_demand_total_file,
        pop_weighted_energy_totals,
        heating_efficiencies,
    )

    cop = xr.open_dataarray(cop_profiles_file)
    direct_heat_profile = xr.open_dataarray(direct_heat_source_utilisation_profile_file)
    district_heat_info = pd.read_csv(district_heat_share_file, index_col=0)
    dist_fraction = district_heat_info["district fraction of node"]
    urban_fraction = district_heat_info["urban fraction"]

    # NB: must add costs of central heating afterwards (EUR 400 / kWpeak, 50a, 1% FOM from Fraunhofer ISE)

    # exogenously reduce space heat demand
    if options["reduce_space_heat_exogenously"]:
        dE = get(options["reduce_space_heat_exogenously_factor"], current_horizon)
        logger.info(f"Assumed space heat reduction of {dE:.2%}")
        for sector in sectors:
            heat_demand[sector + " space"] = (1 - dE) * heat_demand[sector + " space"]

    if options["solar_thermal"]:
        solar_thermal = (
            xr.open_dataarray(solar_thermal_total_file)
            .to_pandas()
            .reindex(index=n.snapshots)
        )
        # 1e3 converts from W/m^2 to MW/(1000m^2) = kW/m^2
        solar_thermal = options["solar_cf_correction"] * solar_thermal / 1e3

    for heat_system in (
        HeatSystem
    ):  # this loops through all heat systems defined in _entities.HeatSystem
        overdim_factor = options["overdimension_heat_generators"][
            heat_system.central_or_decentral
        ]
        if heat_system == HeatSystem.URBAN_CENTRAL:
            nodes = dist_fraction.index[dist_fraction > 0]
        else:
            nodes = spatial.nodes

        n.add("Carrier", f"{heat_system} heat")

        n.add(
            "Bus",
            nodes + f" {heat_system.value} heat",
            location=nodes,
            carrier=f"{heat_system.value} heat",
            unit="MWh_th",
        )

        # if heat_system == HeatSystem.URBAN_CENTRAL and options["central_heat_vent"]:
        if options["heat_vent"][heat_system.system_type.value]:
            n.add(
                "Generator",
                nodes + f" {heat_system} heat vent",
                bus=nodes + f" {heat_system} heat",
                location=nodes,
                carrier=f"{heat_system} heat vent",
                p_nom=np.inf,
                p_max_pu=0,
                p_min_pu=-1,
                unit="MWh_th",
                marginal_cost=-options["marginal_cost_heat_vent"],
            )

        ## Add heat load
        factor = heat_system.heat_demand_weighting(
            urban_fraction=urban_fraction[nodes], dist_fraction=dist_fraction[nodes]
        )
        if heat_system != HeatSystem.URBAN_CENTRAL:
            heat_load = (
                heat_demand[
                    [
                        heat_system.sector.value + " water",
                        heat_system.sector.value + " space",
                    ]
                ]
                .T.groupby(level=1)
                .sum()
                .T[nodes]
                .multiply(factor)
            )

        else:
            heat_load = (
                heat_demand.T.groupby(level=1)
                .sum()
                .T[nodes]
                .multiply(
                    factor * (1 + options["district_heating"]["district_heating_loss"])
                )
            )

        n.add(
            "Load",
            nodes,
            suffix=f" {heat_system} heat",
            bus=nodes + f" {heat_system} heat",
            carrier=f"{heat_system} heat",
            p_set=heat_load.loc[n.snapshots],
        )

        if options["residential_heat"]["dsm"]["enable"] and heat_system in [
            HeatSystem.RESIDENTIAL_RURAL,
            HeatSystem.RESIDENTIAL_URBAN_DECENTRAL,
            HeatSystem.URBAN_CENTRAL,
        ]:
            factor = heat_system.heat_demand_weighting(
                urban_fraction=urban_fraction[nodes], dist_fraction=dist_fraction[nodes]
            )

            heat_dsm_profile = pd.read_csv(
                heat_dsm_profile_file,
                header=1,
                index_col=0,
                parse_dates=True,
            )[nodes].reindex(n.snapshots)

            e_nom = (
                heat_demand[["residential space"]]
                .T.groupby(level=1)
                .sum()
                .T[nodes]
                .multiply(factor)
            )

            heat_dsm_restriction_value = get(
                options["residential_heat"]["dsm"]["restriction_value"], current_horizon
            )
            heat_dsm_profile = heat_dsm_profile * heat_dsm_restriction_value
            e_nom = e_nom.max()

            # Allow to overshoot or undercool the target temperatures / heat demand in dsm
            e_min_pu, e_max_pu = 0, 0
            if "overheat" in options["residential_heat"]["dsm"]["direction"]:
                e_max_pu = heat_dsm_profile
            if "undercool" in options["residential_heat"]["dsm"]["direction"]:
                e_min_pu = (-1) * heat_dsm_profile

            # Thermal (standing) losses of buildings assumed to be the same as decentralized water tanks
            n.add(
                "Store",
                nodes,
                suffix=f" {heat_system} heat dsm",
                bus=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} heat dsm",
                standing_loss=costs.at[
                    "decentral water tank storage", "standing_losses"
                ]
                / 100,  # convert %/hour into unit/hour
                e_cyclic=True,
                e_nom=e_nom,
                e_max_pu=e_max_pu,
                e_min_pu=e_min_pu,
            )

            logger.info(f"Adding DSM in {heat_system} heating.")

        if options["ttes"]:
            n.add("Carrier", f"{heat_system} water tanks")

            n.add(
                "Bus",
                nodes + f" {heat_system} water tanks",
                location=nodes,
                carrier=f"{heat_system} water tanks",
                unit="MWh_th",
            )

            energy_to_power_ratio_water_tanks = costs.at[
                heat_system.central_or_decentral + " water tank storage",
                "energy to power ratio",
            ]

            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} water tanks charger",
                bus0=nodes + f" {heat_system} heat",
                bus1=nodes + f" {heat_system} water tanks",
                efficiency=costs.at[
                    heat_system.central_or_decentral + " water tank charger",
                    "efficiency",
                ],
                carrier=f"{heat_system} water tanks charger",
                p_nom_extendable=True,
                marginal_cost=costs.at["water tank charger", "marginal_cost"],
                lifetime=costs.at[
                    heat_system.central_or_decentral + " water tank storage", "lifetime"
                ],
            )

            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} water tanks discharger",
                bus0=nodes + f" {heat_system} water tanks",
                bus1=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} water tanks discharger",
                efficiency=costs.at[
                    heat_system.central_or_decentral + " water tank discharger",
                    "efficiency",
                ],
                p_nom_extendable=True,
                lifetime=costs.at[
                    heat_system.central_or_decentral + " water tank storage", "lifetime"
                ],
            )

            n.links.loc[
                nodes + f" {heat_system} water tanks charger", "energy to power ratio"
            ] = energy_to_power_ratio_water_tanks

            n.add(
                "Store",
                nodes,
                suffix=f" {heat_system} water tanks",
                bus=nodes + f" {heat_system} water tanks",
                e_cyclic=True,
                e_nom_extendable=True,
                carrier=f"{heat_system} water tanks",
                standing_loss=costs.at[
                    heat_system.central_or_decentral + " water tank storage",
                    "standing_losses",
                ]
                / 100,  # convert %/hour into unit/hour
                capital_cost=costs.at[
                    heat_system.central_or_decentral + " water tank storage",
                    "capital_cost",
                ],
                lifetime=costs.at[
                    heat_system.central_or_decentral + " water tank storage", "lifetime"
                ],
            )

        if enable_ptes and heat_system == HeatSystem.URBAN_CENTRAL:
            n.add("Carrier", f"{heat_system} water pits")

            n.add(
                "Bus",
                nodes + f" {heat_system} water pits",
                location=nodes,
                carrier=f"{heat_system} water pits",
                unit="MWh_th",
            )

            energy_to_power_ratio_water_pit = costs.at[
                "central water pit storage", "energy to power ratio"
            ]

            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} water pits charger",
                bus0=nodes + f" {heat_system} heat",
                bus1=nodes + f" {heat_system} water pits",
                efficiency=costs.at[
                    "central water pit charger",
                    "efficiency",
                ],
                carrier=f"{heat_system} water pits charger",
                p_nom_extendable=True,
                lifetime=costs.at["central water pit storage", "lifetime"],
                marginal_cost=costs.at["central water pit charger", "marginal_cost"],
            )

            if options["district_heating"]["ptes"]["supplemental_heating"]["enable"]:
                ptes_supplemental_heating_required = (
                    xr.open_dataarray(ptes_direct_utilisation_profile)
                    .sel(name=nodes)
                    .to_pandas()
                    .reindex(index=n.snapshots)
                )
            else:
                ptes_supplemental_heating_required = 1

            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} water pits discharger",
                bus0=nodes + f" {heat_system} water pits",
                bus1=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} water pits discharger",
                efficiency=costs.at[
                    "central water pit discharger",
                    "efficiency",
                ]
                * ptes_supplemental_heating_required,
                p_nom_extendable=True,
                lifetime=costs.at["central water pit storage", "lifetime"],
            )
            n.links.loc[
                nodes + f" {heat_system} water pits charger",
                "energy to power ratio",
            ] = energy_to_power_ratio_water_pit

            if options["district_heating"]["ptes"]["dynamic_capacity"]:
                # Load pre-calculated e_max_pu profiles
                e_max_pu_data = xr.open_dataarray(ptes_e_max_pu_file)
                e_max_pu = (
                    e_max_pu_data.sel(name=nodes).to_pandas().reindex(index=n.snapshots)
                )
            else:
                e_max_pu = 1

            n.add(
                "Store",
                nodes,
                suffix=f" {heat_system} water pits",
                bus=nodes + f" {heat_system} water pits",
                e_cyclic=True,
                e_nom_extendable=True,
                e_max_pu=e_max_pu,
                carrier=f"{heat_system} water pits",
                standing_loss=costs.at["central water pit storage", "standing_losses"]
                / 100,  # convert %/hour into unit/hour
                capital_cost=costs.at["central water pit storage", "capital_cost"],
                lifetime=costs.at["central water pit storage", "lifetime"],
            )

        if enable_ates and heat_system == HeatSystem.URBAN_CENTRAL:
            n.add("Carrier", f"{heat_system} aquifer thermal energy storage")

            n.add(
                "Bus",
                nodes + f" {heat_system} aquifer thermal energy storage",
                location=nodes,
                carrier=f"{heat_system} aquifer thermal energy storage",
                unit="MWh_th",
            )

            n.add(
                "Link",
                nodes + f" {heat_system} aquifer thermal energy storage charger",
                bus0=nodes + f" {heat_system} heat",
                bus1=nodes + f" {heat_system} aquifer thermal energy storage",
                efficiency=1.0,
                carrier=f"{heat_system} aquifer thermal energy storage charger",
                p_nom_extendable=True,
                lifetime=costs.at["central geothermal heat source", "lifetime"],
                marginal_cost=ates_marginal_cost_charger,
                capital_cost=costs.at["central geothermal heat source", "capital_cost"]
                * ates_capex_as_fraction_of_geothermal_heat_source
                / 2,
            )

            n.add(
                "Link",
                nodes + f" {heat_system} aquifer thermal energy storage discharger",
                bus1=nodes + f" {heat_system} heat",
                bus0=nodes + f" {heat_system} aquifer thermal energy storage",
                efficiency=1.0,
                carrier=f"{heat_system} aquifer thermal energy storage discharger",
                p_nom_extendable=True,
                lifetime=costs.at["central geothermal heat source", "lifetime"],
                capital_cost=costs.at["central geothermal heat source", "capital_cost"]
                * ates_capex_as_fraction_of_geothermal_heat_source
                / 2,
            )

            ates_e_nom_max = pd.read_csv(ates_e_nom_max, index_col=0)["ates_potential"]
            n.add(
                "Store",
                nodes,
                suffix=f" {heat_system} aquifer thermal energy storage",
                bus=nodes + f" {heat_system} aquifer thermal energy storage",
                e_cyclic=True,
                e_nom_extendable=True,
                e_nom_max=ates_e_nom_max[nodes],
                carrier=f"{heat_system} aquifer thermal energy storage",
                standing_loss=1 - ates_recovery_factor ** (1 / 8760),
                lifetime=costs.at["central geothermal heat source", "lifetime"],
            )

        ## Add heat pumps
        for heat_source in options["heat_pump_sources"][heat_system.system_type.value]:
            costs_name_heat_pump = heat_system.heat_pump_costs_name(heat_source)

            cop_heat_pump = (
                cop.sel(
                    heat_system=heat_system.system_type.value,
                    heat_source=heat_source,
                    name=nodes,
                )
                .to_pandas()
                .reindex(index=n.snapshots)
                if options["time_dep_hp_cop"]
                else pd.Series(
                    costs.at[costs_name_heat_pump, "efficiency"], index=nodes
                )
            )

            if heat_source in options["district_heating"]["limited_heat_sources"]:
                # get potential
                p_max_source = pd.read_csv(
                    heat_source_profile_files[heat_source],
                    index_col=0,
                    parse_dates=True,
                )
                # static potentials are indexed by node, profiles by snapshot
                if p_max_source.index.isin(nodes).any():
                    p_max_source = p_max_source.iloc[:, 0]
                p_max_source = p_max_source[nodes]

                # if only dimension is nodes, convert series to dataframe with columns as nodes and index as snapshots
                if p_max_source.ndim == 1:
                    p_max_source = pd.DataFrame(
                        [p_max_source] * len(n.snapshots),
                        index=n.snapshots,
                        columns=nodes,
                    )

                # add resource
                heat_carrier = f"{heat_system} {heat_source} heat"
                n.add("Carrier", heat_carrier)
                n.add(
                    "Bus",
                    nodes,
                    location=nodes,
                    suffix=f" {heat_carrier}",
                    carrier=heat_carrier,
                )

                # TODO: implement better handling of zero-cost heat sources
                try:
                    capital_cost = (
                        costs.at[
                            heat_system.heat_source_costs_name(heat_source),
                            "capital_cost",
                        ]
                        * overdim_factor
                    )
                    lifetime = costs.at[
                        heat_system.heat_source_costs_name(heat_source), "lifetime"
                    ]
                except KeyError:
                    logger.warning(
                        f"Heat source {heat_source} not found in cost data. Assuming zero cost and infinite lifetime."
                    )
                    capital_cost = 0.0
                    lifetime = np.inf

                n.add(
                    "Generator",
                    nodes,
                    suffix=f" {heat_carrier}",
                    bus=nodes + f" {heat_carrier}",
                    carrier=heat_carrier,
                    p_nom_extendable=True,
                    capital_cost=capital_cost,
                    lifetime=lifetime,
                    p_nom_max=p_max_source.max(),
                    p_max_pu=p_max_source / p_max_source.max(),
                )
                # add heat pump converting source heat + electricity to urban central heat
                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} {heat_source} heat pump",
                    bus0=nodes + f" {heat_system} heat",
                    bus1=nodes,
                    bus2=nodes + f" {heat_carrier}",
                    carrier=f"{heat_system} {heat_source} heat pump",
                    efficiency=(1 / cop_heat_pump.clip(lower=0.001)),
                    efficiency2=(1 - (1 / cop_heat_pump.clip(lower=0.001))),
                    capital_cost=costs.at[costs_name_heat_pump, "capital_cost"]
                    * overdim_factor,
                    p_nom_extendable=True,
                    p_min_pu=(-cop_heat_pump / cop_heat_pump.clip(lower=0.001)),
                    p_max_pu=0,
                    lifetime=costs.at[costs_name_heat_pump, "lifetime"],
                )

                if (
                    heat_source
                    in options["district_heating"]["direct_utilisation_heat_sources"]
                ):
                    # 1 if source temperature exceeds forward temperature, 0 otherwise:
                    efficiency_direct_utilisation = (
                        direct_heat_profile.sel(
                            heat_source=heat_source,
                            name=nodes,
                        )
                        .to_pandas()
                        .reindex(index=n.snapshots)
                    )
                    # add link for direct usage of heat source when source temperature exceeds forward temperature
                    n.add(
                        "Link",
                        nodes,
                        suffix=f" {heat_system} {heat_source} heat direct utilisation",
                        bus0=nodes + f" {heat_carrier}",
                        bus1=nodes + f" {heat_system} heat",
                        efficiency=efficiency_direct_utilisation,
                        carrier=f"{heat_system} {heat_source} heat direct utilisation",
                        p_nom=np.inf,
                    )

            if (
                not options["district_heating"]["ptes"]["supplemental_heating"][
                    "enable"
                ]
                and options["district_heating"]["ptes"]["supplemental_heating"][
                    "booster_heat_pump"
                ]
            ):
                raise ValueError(
                    "'booster_heat_pump' is true, but 'enable' is false in 'supplemental_heating'."
                )

            if (
                enable_ptes
                and heat_source
                in options["district_heating"]["temperature_limited_stores"]
                and options["district_heating"]["ptes"]["supplemental_heating"][
                    "enable"
                ]
                and options["district_heating"]["ptes"]["supplemental_heating"][
                    "booster_heat_pump"
                ]
            ):
                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} {heat_source} heat pump",
                    bus0=nodes + f" {heat_system} heat",
                    bus1=nodes,
                    bus2=nodes + f" {heat_system} water pits",
                    carrier=f"{heat_system} {heat_source} heat pump",
                    efficiency=(1 / (cop_heat_pump - 1).clip(lower=0.001)),
                    efficiency2=(1 - 1 / cop_heat_pump.clip(lower=0.001)),
                    capital_cost=costs.at[costs_name_heat_pump, "capital_cost"]
                    * overdim_factor,
                    p_nom_extendable=True,
                    p_min_pu=(-cop_heat_pump / cop_heat_pump.clip(lower=0.001)),
                    p_max_pu=0,
                    lifetime=costs.at[costs_name_heat_pump, "lifetime"],
                )

            else:
                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} {heat_source} heat pump",
                    bus0=nodes + f" {heat_system} heat",
                    bus1=nodes,
                    carrier=f"{heat_system} {heat_source} heat pump",
                    efficiency=(1 / cop_heat_pump.clip(lower=0.001)),
                    capital_cost=costs.at[costs_name_heat_pump, "capital_cost"]
                    * overdim_factor,
                    p_min_pu=(-cop_heat_pump / cop_heat_pump.clip(lower=0.001)),
                    p_max_pu=0,
                    p_nom_extendable=True,
                    lifetime=costs.at[costs_name_heat_pump, "lifetime"],
                )

        if options["resistive_heaters"]:
            key = f"{heat_system.central_or_decentral} resistive heater"

            n.add(
                "Link",
                nodes + f" {heat_system} resistive heater",
                bus0=nodes,
                bus1=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} resistive heater",
                efficiency=costs.at[key, "efficiency"],
                capital_cost=costs.at[key, "efficiency"]
                * costs.at[key, "capital_cost"]
                * overdim_factor,
                p_nom_extendable=True,
                lifetime=costs.at[key, "lifetime"],
            )

        if options["boilers"]:
            key = f"{heat_system.central_or_decentral} gas boiler"

            n.add(
                "Link",
                nodes + f" {heat_system} gas boiler",
                p_nom_extendable=True,
                bus0=spatial.gas.df.loc[nodes, "nodes"].values,
                bus1=nodes + f" {heat_system} heat",
                bus2="co2 atmosphere",
                carrier=f"{heat_system} gas boiler",
                efficiency=costs.at[key, "efficiency"],
                efficiency2=costs.at["gas", "CO2 intensity"],
                capital_cost=costs.at[key, "efficiency"]
                * costs.at[key, "capital_cost"]
                * overdim_factor,
                lifetime=costs.at[key, "lifetime"],
            )

        if options["solar_thermal"]:
            n.add("Carrier", f"{heat_system} solar thermal")

            n.add(
                "Generator",
                nodes,
                suffix=f" {heat_system} solar thermal collector",
                bus=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} solar thermal",
                p_nom_extendable=True,
                capital_cost=costs.at[
                    heat_system.central_or_decentral + " solar thermal", "capital_cost"
                ]
                * overdim_factor,
                p_max_pu=solar_thermal[nodes],
                lifetime=costs.at[
                    heat_system.central_or_decentral + " solar thermal", "lifetime"
                ],
            )

        if options["chp"]["enable"] and heat_system == HeatSystem.URBAN_CENTRAL:
            # add non-biomass CHP; biomass CHP is added in biomass section
            for fuel in options["chp"]["fuel"]:
                if fuel == "solid biomass":
                    # Solid biomass CHP is added in add_biomass
                    continue
                fuel_nodes = getattr(spatial, fuel).df
                n.add(
                    "Link",
                    nodes + f" urban central {fuel} CHP",
                    bus0=fuel_nodes.loc[nodes, "nodes"].values,
                    bus1=nodes,
                    bus2=nodes + " urban central heat",
                    bus3="co2 atmosphere",
                    carrier=f"urban central {fuel} CHP",
                    p_nom_extendable=True,
                    capital_cost=costs.at["central gas CHP", "capital_cost"]
                    * costs.at["central gas CHP", "efficiency"],
                    marginal_cost=costs.at["central gas CHP", "VOM"]
                    * costs.at["central gas CHP", "efficiency"],  # NB: VOM is per MWel
                    efficiency=costs.at["central gas CHP", "efficiency"],
                    efficiency2=costs.at["central gas CHP", "efficiency"]
                    / costs.at["central gas CHP", "c_b"],
                    efficiency3=costs.at[fuel, "CO2 intensity"],
                    lifetime=costs.at["central gas CHP", "lifetime"],
                )

                if fuel not in options["chp"]["fuel_cc"]:
                    continue

                n.add(
                    "Link",
                    nodes + f" urban central {fuel} CHP CC",
                    bus0=fuel_nodes.loc[nodes, "nodes"].values,
                    bus1=nodes,
                    bus2=nodes + " urban central heat",
                    bus3="co2 atmosphere",
                    bus4=spatial.co2.df.loc[nodes, "nodes"].values,
                    carrier=f"urban central {fuel} CHP CC",
                    p_nom_extendable=True,
                    capital_cost=costs.at["central gas CHP", "capital_cost"]
                    * costs.at["central gas CHP", "efficiency"]
                    + costs.at["biomass CHP capture", "capital_cost"]
                    * costs.at[fuel, "CO2 intensity"],
                    marginal_cost=costs.at["central gas CHP", "VOM"]
                    * costs.at["central gas CHP", "efficiency"],  # NB: VOM is per MWel
                    efficiency=costs.at["central gas CHP", "efficiency"]
                    - costs.at[fuel, "CO2 intensity"]
                    * (
                        costs.at["biomass CHP capture", "electricity-input"]
                        + costs.at[
                            "biomass CHP capture", "compression-electricity-input"
                        ]
                    ),
                    efficiency2=costs.at["central gas CHP", "efficiency"]
                    / costs.at["central gas CHP", "c_b"]
                    + costs.at[fuel, "CO2 intensity"]
                    * (
                        costs.at["biomass CHP capture", "heat-output"]
                        + costs.at["biomass CHP capture", "compression-heat-output"]
                        - costs.at["biomass CHP capture", "heat-input"]
                    ),
                    efficiency3=costs.at[fuel, "CO2 intensity"]
                    * (1 - costs.at["biomass CHP capture", "capture_rate"]),
                    efficiency4=costs.at[fuel, "CO2 intensity"]
                    * costs.at["biomass CHP capture", "capture_rate"],
                    lifetime=costs.at["central gas CHP", "lifetime"],
                )

        if (
            options["chp"]["enable"]
            and options["chp"]["micro_chp"]
            and heat_system.value != "urban central"
        ):
            n.add(
                "Link",
                nodes + f" {heat_system} micro gas CHP",
                p_nom_extendable=True,
                bus0=spatial.gas.df.loc[nodes, "nodes"].values,
                bus1=nodes,
                bus2=nodes + f" {heat_system} heat",
                bus3="co2 atmosphere",
                carrier=heat_system.value + " micro gas CHP",
                efficiency=costs.at["micro CHP", "efficiency"],
                efficiency2=costs.at["micro CHP", "efficiency-heat"],
                efficiency3=costs.at["gas", "CO2 intensity"],
                capital_cost=costs.at["micro CHP", "capital_cost"],
                lifetime=costs.at["micro CHP", "lifetime"],
            )

    if options["retrofitting"]["retro_endogen"]:
        logger.info("Add retrofitting endogenously")

        # retrofitting data 'retro_data' with 'costs' [EUR/m^2] and heat
        # demand 'dE' [per unit of original heat demand] for each country and
        # different retrofitting strengths [additional insulation thickness in m]
        retro_data = pd.read_csv(
            retro_cost_file,
            index_col=[0, 1],
            skipinitialspace=True,
            header=[0, 1],
        )
        # heated floor area [10^6 * m^2] per country
        floor_area_file = pd.read_csv(floor_area_file, index_col=[0, 1])

        n.add("Carrier", "retrofitting")

        # share of space heat demand 'w_space' of total heat demand
        w_space = {}
        for sector in sectors:
            w_space[sector] = heat_demand[sector + " space"] / (
                heat_demand[sector + " space"] + heat_demand[sector + " water"]
            )
        w_space["tot"] = (
            heat_demand["services space"] + heat_demand["residential space"]
        ) / heat_demand.T.groupby(level=[1]).sum().T

        for name in n.loads[
            n.loads.carrier.isin([str(x) + " heat" for x in HeatSystem])
        ].index:
            node = n.buses.loc[name, "location"]
            ct = pop_layout.loc[node, "ct"]

            # weighting 'f' depending on the size of the population at the node
            if "urban central" in name:
                f = dist_fraction[node]
            elif "urban decentral" in name:
                f = urban_fraction[node] - dist_fraction[node]
            else:
                f = 1 - urban_fraction[node]
            if f == 0:
                continue
            # get sector name ("residential"/"services"/or both "tot" for urban central)
            if "services" in name:
                sec = "services"
            elif "residential" in name:
                sec = "residential"
            elif "urban central" in name:
                sec = "tot"
            else:
                raise ValueError(f"Unknown sector in {name}")

            # get floor aread at node and region (urban/rural) in m^2
            floor_area_node = (
                pop_layout.loc[node].fraction * floor_area_file.loc[ct, "value"] * 10**6
            ).loc[sec] * f
            # total heat demand at node [MWh]
            demand = n.loads_t.p_set[name]

            # space heat demand at node [MWh]
            space_heat_demand = demand * w_space[sec][node]
            # normed time profile of space heat demand 'space_pu' (values between 0-1),
            # p_max_pu/p_min_pu of retrofitting generators
            space_pu = (
                (space_heat_demand / space_heat_demand.max())
                .to_frame(name=node)
                .fillna(0)
            )

            # minimum heat demand 'dE' after retrofitting in units of original heat demand (values between 0-1)
            dE = retro_data.loc[(ct, sec), ("dE")]
            # get additional energy savings 'dE_diff' between the different retrofitting strengths/generators at one node
            dE_diff = abs(dE.diff()).fillna(1 - dE.iloc[0])
            # convert costs Euro/m^2 -> Euro/MWh
            capital_cost = (
                retro_data.loc[(ct, sec), ("cost")]
                * floor_area_node
                / ((1 - dE) * space_heat_demand.max())
            )
            if space_heat_demand.max() == 0:
                capital_cost = capital_cost.apply(lambda b: 0 if b == np.inf else b)

            # number of possible retrofitting measures 'strengths' (set in list at config.yaml 'l_strength')
            # given in additional insulation thickness [m]
            # for each measure, a retrofitting generator is added at the node
            strengths = retro_data.columns.levels[1]

            # check that ambitious retrofitting has higher costs per MWh than moderate retrofitting
            if (capital_cost.diff() < 0).sum():
                logger.warning(f"Costs are not linear for {ct} {sec}")
                s = capital_cost[(capital_cost.diff() < 0)].index
                strengths = strengths.drop(s)

            # reindex normed time profile of space heat demand back to hourly resolution
            space_pu = space_pu.reindex(index=heat_demand.index).ffill()

            # add for each retrofitting strength a generator with heat generation profile following the profile of the heat demand
            for strength in strengths:
                node_name = " ".join(name.split(" ")[2::])
                n.add(
                    "Generator",
                    [node],
                    suffix=" retrofitting " + strength + " " + node_name,
                    bus=name,
                    carrier="retrofitting",
                    p_nom_extendable=True,
                    p_nom_max=dE_diff[strength]
                    * space_heat_demand.max(),  # maximum energy savings for this renovation strength
                    p_max_pu=space_pu,
                    p_min_pu=space_pu,
                    country=ct,
                    capital_cost=capital_cost[strength]
                    * options["retrofitting"]["cost_factor"],
                )


def add_methanol(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    cf_industry: dict,
) -> None:
    """
    Add methanol-related components to the network.

    Adds methanol infrastructure including production, conversion, and power
    generation facilities based on specified options. Components can include
    biomass-to-methanol plants (with and without carbon capture), methanol
    power plants, and methanol reforming facilities.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    costs : pd.DataFrame
        Technology cost assumptions with technologies as index and cost parameters
        as columns
    options : dict
        Configuration options containing at least:
        - methanol: dict with boolean flags for different methanol technologies
        - biomass: bool indicating if biomass technologies are enabled
    spatial : SimpleNamespace
        Spatial resolution and location-specific parameters for component placement
    cf_industry : dict
        Industry configuration, used for methanol-to-olefins/aromatics

    Returns
    -------
    None
        Modifies the network object in-place by adding methanol-related components

    Notes
    -----
    The function checks the following methanol options:
    - biomass_to_methanol: Enables biomass to methanol conversion
    - biomass_to_methanol_cc: Enables biomass to methanol with carbon capture
    - methanol_to_power: Enables methanol power plants
    - methanol_reforming: Enables methanol reforming
    - methanol_reforming_cc: Enables methanol reforming with carbon capture
    """
    methanol_options = options["methanol"]
    if not any(
        v if isinstance(v, bool) else any(v.values()) for v in methanol_options.values()
    ):
        return

    logger.info("Add methanol")
    add_carrier_buses(
        n=n,
        carrier="methanol",
        costs=costs,
        spatial=spatial,
        options=options,
    )

    if options["biomass"]:
        if methanol_options["biomass_to_methanol"]:
            add_biomass_to_methanol(n=n, costs=costs, spatial=spatial)

        if methanol_options["biomass_to_methanol_cc"]:
            add_biomass_to_methanol_cc(n=n, costs=costs, spatial=spatial)

    if methanol_options["methanol_to_power"]:
        add_methanol_to_power(
            n=n,
            costs=costs,
            spatial=spatial,
            options=options,
            types=methanol_options["methanol_to_power"],
        )

    if methanol_options["methanol_reforming"]:
        add_methanol_reforming(n=n, costs=costs, spatial=spatial)

    if methanol_options["methanol_reforming_cc"]:
        add_methanol_reforming_cc(n=n, costs=costs, spatial=spatial, options=options)

    if methanol_options["meoh_to_oa"]:
        add_meoh_to_oa(n=n, costs=costs, spatial=spatial, cf_industry=cf_industry)


def add_biomass_transport(
    n: pypsa.Network,
    transport_corridors: pd.DataFrame,
    transport_costs_file: str,
    bus_suffix: str = " solid biomass",
    carrier: str = "solid biomass transport",
    prefix: str = "biomass transport ",
) -> None:
    """
    Add links for the road transport of solid biomass or waste between regions.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    transport_corridors : pd.DataFrame
        Candidate corridors from `read_transport_corridors`.
    transport_costs_file : str
        Path to CSV file containing biomass transport costs per country.
    bus_suffix : str
        Suffix of the buses to connect.
    carrier : str
        Carrier of the transport links.
    prefix : str
        Prefix of the transport link names.
    """
    transport_costs = pd.read_csv(transport_costs_file, index_col=0).squeeze()
    reverse = transport_corridors.rename(columns={"bus0": "bus1", "bus1": "bus0"})
    reverse.index = reverse.bus0 + " -> " + reverse.bus1
    transport = pd.concat([transport_corridors, reverse]).add_prefix(prefix, axis=0)

    bus0_costs = transport.bus0.apply(lambda x: transport_costs[x[:2]])
    bus1_costs = transport.bus1.apply(lambda x: transport_costs[x[:2]])
    costs_per_km = pd.concat([bus0_costs, bus1_costs], axis=1).mean(axis=1)

    n.add(
        "Link",
        transport.index,
        bus0=transport.bus0 + bus_suffix,
        bus1=transport.bus1 + bus_suffix,
        p_nom_extendable=False,
        p_nom=5e4,
        length=transport.length.values,
        marginal_cost=costs_per_km * transport.length.values,
        carrier=carrier,
    )


def add_biomass(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    cf_industry: dict,
    biomass_potentials_file: str,
    biomass_transport_costs_file: str | None = None,
    transport_corridors: pd.DataFrame | None = None,
    nyears: float = 1,
) -> None:
    """
    Add biomass-related components to the PyPSA network.

    This function adds various biomass-related components including biogas,
    solid biomass, biomass transport, and different
    biomass conversion technologies (CHP, boilers, BtL, BioSNG, etc.).

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing technology cost assumptions
    options : dict
        Dictionary of configuration options including keys like:
        - gas_network : bool
        - biomass_transport : bool
        - biomass_spatial : bool
        - biomass_to_liquid : bool
        - etc.
    spatial : object
        Object containing spatial information about different carriers (gas, biomass, etc.)
    cf_industry : dict
        Dictionary containing industrial sector configuration
    biomass_potentials_file : str
        Path to CSV file containing biomass potentials data
    biomass_transport_costs_file : str, optional
        Path to CSV file containing biomass transport costs data.
        Required if biomass_transport or biomass_spatial options are True.
    transport_corridors : pd.DataFrame, optional
        Candidate corridors from `read_transport_corridors`, used in both
        directions. Required if the biomass_transport option is True.
    nyears : float
        Number of years for which to scale the biomass potentials.

    Returns
    -------
    None
        The function modifies the network object in-place by adding
        biomass-related components.

    Notes
    -----
    The function adds various types of biomass-related components depending
    on the options provided, including:
    - Biogas and solid biomass generators
    - Biomass transport infrastructure
    - Biomass conversion technologies (CHP, boilers, BtL, BioSNG)
    - Carbon capture options for different processes
    """
    logger.info("Add biomass")

    biomass_potentials = pd.read_csv(biomass_potentials_file, index_col=0) * nyears

    # need to aggregate potentials if gas not nodally resolved
    if options["gas_network"]:
        biogas_potentials_spatial = biomass_potentials["biogas"].rename(
            index=lambda x: x + " biogas"
        )
        unsustainable_biogas_potentials_spatial = biomass_potentials[
            "unsustainable biogas"
        ].rename(index=lambda x: x + " biogas")
    else:
        biogas_potentials_spatial = biomass_potentials["biogas"].sum()
        unsustainable_biogas_potentials_spatial = biomass_potentials[
            "unsustainable biogas"
        ].sum()

    if options["biomass_spatial"]:
        solid_biomass_potentials_spatial = biomass_potentials["solid biomass"].rename(
            index=lambda x: x + " solid biomass"
        )
        unsustainable_solid_biomass_potentials_spatial = biomass_potentials[
            "unsustainable solid biomass"
        ].rename(index=lambda x: x + " unsustainable solid biomass")
        unsustainable_liquid_biofuel_potentials_spatial = biomass_potentials[
            "unsustainable bioliquids"
        ].rename(index=lambda x: x + " unsustainable bioliquids")

    else:
        solid_biomass_potentials_spatial = biomass_potentials["solid biomass"].sum()
        unsustainable_solid_biomass_potentials_spatial = biomass_potentials[
            "unsustainable solid biomass"
        ].sum()
        unsustainable_liquid_biofuel_potentials_spatial = biomass_potentials[
            "unsustainable bioliquids"
        ].sum()

    n.add("Carrier", "biogas")
    n.add("Carrier", "solid biomass")

    n.add(
        "Bus",
        spatial.gas.biogas,
        location=spatial.gas.locations,
        carrier="biogas",
        unit="MWh_LHV",
    )

    n.add(
        "Bus",
        spatial.biomass.nodes,
        location=spatial.biomass.locations,
        carrier="solid biomass",
        unit="MWh_LHV",
    )

    n.add(
        "Generator",
        spatial.gas.biogas,
        bus=spatial.gas.biogas,
        carrier="biogas",
        p_nom=biogas_potentials_spatial,
        marginal_cost=costs.at["biogas", "fuel"],
        e_sum_min=0,
        e_sum_max=biogas_potentials_spatial,
    )

    n.add(
        "Generator",
        spatial.biomass.nodes,
        bus=spatial.biomass.nodes,
        carrier="solid biomass",
        p_nom=solid_biomass_potentials_spatial,
        marginal_cost=costs.at["solid biomass", "fuel"],
        e_sum_min=0,
        e_sum_max=solid_biomass_potentials_spatial,
    )

    if options["solid_biomass_import"]["enable"]:
        biomass_import_price = options["solid_biomass_import"]["price"]
        # convert TWh in MWh
        biomass_import_max_amount = (
            options["solid_biomass_import"]["max_amount"] * 1e6 * nyears
        )
        biomass_import_upstream_emissions = options["solid_biomass_import"][
            "upstream_emissions_factor"
        ]

        logger.info(
            "Adding biomass import with cost %.2f EUR/MWh, a limit of %.2f TWh, and embedded emissions of %.2f%%",
            biomass_import_price,
            options["solid_biomass_import"]["max_amount"],
            biomass_import_upstream_emissions * 100,
        )

        n.add("Carrier", "solid biomass import")

        n.add(
            "Bus",
            ["EU solid biomass import"],
            location="EU",
            carrier="solid biomass import",
        )

        n.add(
            "Store",
            ["solid biomass import"],
            bus=["EU solid biomass import"],
            carrier="solid biomass import",
            e_nom=biomass_import_max_amount,
            marginal_cost=biomass_import_price,
            e_initial=biomass_import_max_amount,
        )

        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" solid biomass import",
            bus0=["EU solid biomass import"],
            bus1=spatial.biomass.nodes,
            bus2="co2 atmosphere",
            carrier="solid biomass import",
            efficiency=1.0,
            efficiency2=biomass_import_upstream_emissions
            * costs.at["solid biomass", "CO2 intensity"],
            p_nom=np.inf,
        )

    if biomass_potentials.filter(like="unsustainable").sum().sum() > 0:
        n.add(
            "Generator",
            spatial.gas.biogas,
            suffix=" unsustainable",
            bus=spatial.gas.biogas,
            carrier="unsustainable biogas",
            p_nom=unsustainable_biogas_potentials_spatial,
            p_nom_extendable=False,
            marginal_cost=costs.at["biogas", "fuel"],
            e_sum_min=unsustainable_biogas_potentials_spatial,
            e_sum_max=unsustainable_biogas_potentials_spatial,
        )

        n.add(
            "Generator",
            spatial.biomass.nodes_unsustainable,
            bus=spatial.biomass.nodes,
            carrier="unsustainable solid biomass",
            p_nom=unsustainable_solid_biomass_potentials_spatial,
            p_nom_extendable=False,
            marginal_cost=costs.at["fuelwood", "fuel"],
            e_sum_min=unsustainable_solid_biomass_potentials_spatial,
            e_sum_max=unsustainable_solid_biomass_potentials_spatial,
        )

        n.add(
            "Bus",
            spatial.biomass.bioliquids,
            location=spatial.biomass.locations,
            carrier="unsustainable bioliquids",
            unit="MWh_LHV",
        )

        n.add(
            "Generator",
            spatial.biomass.bioliquids,
            bus=spatial.biomass.bioliquids,
            carrier="unsustainable bioliquids",
            p_nom=unsustainable_liquid_biofuel_potentials_spatial,
            p_nom_extendable=False,
            marginal_cost=costs.at["biodiesel crops", "fuel"],
            e_sum_min=unsustainable_liquid_biofuel_potentials_spatial,
            e_sum_max=unsustainable_liquid_biofuel_potentials_spatial,
        )

        add_carrier_buses(
            n,
            carrier="oil",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )

        upstream_emissions = 0.0
        if options["unsustainable_biomass_upstream_emissions"]:
            emissions = biomass_potentials[
                "unsustainable bioliquids upstream emissions"
            ]
            if options["biomass_spatial"]:
                emissions = emissions.rename(
                    index=lambda x: x + " unsustainable bioliquids"
                )
            else:
                emissions = emissions.sum()
            upstream_emissions = (
                emissions / unsustainable_liquid_biofuel_potentials_spatial
            )
            if isinstance(upstream_emissions, pd.Series):
                upstream_emissions = upstream_emissions.fillna(0)

        n.add(
            "Link",
            spatial.biomass.bioliquids,
            bus0=spatial.biomass.bioliquids,
            bus1=spatial.oil.nodes,
            bus2="co2 atmosphere",
            carrier="unsustainable bioliquids",
            efficiency=1,
            efficiency2=-costs.at["oil", "CO2 intensity"] + upstream_emissions,
            p_nom=unsustainable_liquid_biofuel_potentials_spatial,
            marginal_cost=costs.at["BtL", "VOM"],
        )

    if options["biogas_upgrading"]:
        n.add(
            "Link",
            spatial.gas.biogas_to_gas,
            bus0=spatial.gas.biogas,
            bus1=spatial.gas.nodes,
            bus2="co2 atmosphere",
            carrier="biogas to gas",
            capital_cost=costs.at["biogas", "capital_cost"]
            + costs.at["biogas upgrading", "capital_cost"],
            marginal_cost=costs.at["biogas", "efficiency"]
            * costs.at["biogas upgrading", "VOM"],  # NB: VOM is per MWh output
            efficiency=costs.at["biogas", "efficiency"],
            efficiency2=-costs.at["gas", "CO2 intensity"],
            p_nom_extendable=True,
            lifetime=costs.at["biogas", "lifetime"],
        )

    if options["biogas_upgrading_cc"]:
        # Assuming for costs that the CO2 from upgrading is pure, such as in amine scrubbing. I.e., with and without CC is
        # equivalent. Adding biomass CHP capture because biogas is often small-scale and decentral so further
        # from e.g. CO2 grid or buyers. This is a proxy for the added cost for e.g. a raw biogas pipeline to a central upgrading facility
        n.add(
            "Link",
            spatial.gas.biogas_to_gas_cc,
            bus0=spatial.gas.biogas,
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            bus3="co2 atmosphere",
            carrier="biogas to gas CC",
            capital_cost=costs.at["biogas CC", "capital_cost"]
            + costs.at["biogas upgrading", "capital_cost"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["biogas CC", "CO2 stored"],
            marginal_cost=costs.at["biogas CC", "VOM"]
            * costs.at["biogas CC", "efficiency"]
            + costs.at["biogas upgrading", "VOM"]
            * costs.at["biogas", "efficiency"],  # NB: VOM is per MWh output
            efficiency=costs.at["biogas CC", "efficiency"],
            efficiency2=costs.at["biogas CC", "CO2 stored"]
            * costs.at["biogas CC", "capture rate"],
            efficiency3=-costs.at["gas", "CO2 intensity"]
            - costs.at["biogas CC", "CO2 stored"]
            * costs.at["biogas CC", "capture rate"],
            p_nom_extendable=True,
            lifetime=costs.at["biogas CC", "lifetime"],
        )

    if options["biomass_transport"]:
        add_biomass_transport(n, transport_corridors, biomass_transport_costs_file)

    elif options["biomass_spatial"]:
        # add artificial biomass generators at nodes which include transport costs
        transport_costs = pd.read_csv(biomass_transport_costs_file, index_col=0)
        transport_costs = transport_costs.squeeze()
        bus_transport_costs = spatial.biomass.nodes.to_series().apply(
            lambda x: transport_costs[x[:2]]
        )
        average_distance = 200  # km #TODO: validate this assumption

        n.add(
            "Generator",
            spatial.biomass.nodes,
            suffix=" transported",
            bus=spatial.biomass.nodes,
            carrier="solid biomass",
            p_nom=10000,
            marginal_cost=costs.at["solid biomass", "fuel"]
            + bus_transport_costs * average_distance,
        )
        n.add(
            "GlobalConstraint",
            "biomass limit",
            carrier_attribute="solid biomass",
            sense="<=",
            constant=biomass_potentials["solid biomass"].sum(),
            type="operational_limit",
        )
        if biomass_potentials["unsustainable solid biomass"].sum() > 0:
            n.add(
                "Generator",
                spatial.biomass.nodes_unsustainable,
                suffix=" transported",
                bus=spatial.biomass.nodes,
                carrier="unsustainable solid biomass",
                p_nom=10000,
                marginal_cost=costs.at["fuelwood", "fuel"]
                + bus_transport_costs.rename(
                    dict(
                        zip(
                            spatial.biomass.nodes,
                            spatial.biomass.nodes_unsustainable,
                            strict=True,
                        )
                    )
                )
                * average_distance,
            )
            # Set e_sum_min to 0 to allow for the faux biomass transport
            n.generators.loc[
                n.generators.carrier == "unsustainable solid biomass", "e_sum_min"
            ] = 0

            n.add(
                "GlobalConstraint",
                "unsustainable biomass limit",
                carrier_attribute="unsustainable solid biomass",
                sense="==",
                constant=biomass_potentials["unsustainable solid biomass"].sum(),
                type="operational_limit",
            )

    # AC buses with district heating
    urban_central = n.buses.index[n.buses.carrier == "urban central heat"]
    if (
        not urban_central.empty
        and options["chp"]["enable"]
        and ("solid biomass" in options["chp"]["fuel"])
    ):
        urban_central = urban_central.str[: -len(" urban central heat")]

        key = "central solid biomass CHP"

        n.add(
            "Link",
            urban_central + " urban central solid biomass CHP",
            bus0=spatial.biomass.df.loc[urban_central, "nodes"].values,
            bus1=urban_central,
            bus2=urban_central + " urban central heat",
            carrier="urban central solid biomass CHP",
            p_nom_extendable=True,
            capital_cost=costs.at[key, "capital_cost"] * costs.at[key, "efficiency"],
            marginal_cost=costs.at[key, "VOM"]
            * costs.at[key, "efficiency"],  # NB: VOM is per MWel
            efficiency=costs.at[key, "efficiency"],
            efficiency2=costs.at[key, "efficiency-heat"],
            lifetime=costs.at[key, "lifetime"],
        )

        if "solid biomass" in options["chp"]["fuel_cc"]:
            n.add(
                "Link",
                urban_central + " urban central solid biomass CHP CC",
                bus0=spatial.biomass.df.loc[urban_central, "nodes"].values,
                bus1=urban_central,
                bus2=urban_central + " urban central heat",
                bus3="co2 atmosphere",
                bus4=spatial.co2.df.loc[urban_central, "nodes"].values,
                carrier="urban central solid biomass CHP CC",
                p_nom_extendable=True,
                capital_cost=costs.at[key + " CC", "capital_cost"]
                * costs.at[key + " CC", "efficiency"]
                + costs.at["biomass CHP capture", "capital_cost"]
                * costs.at["solid biomass", "CO2 intensity"],
                marginal_cost=costs.at[key + " CC", "efficiency"]
                * costs.at[key + " CC", "VOM"],  # NB: VOM is per MWel
                efficiency=costs.at[key + " CC", "efficiency"]
                - costs.at["solid biomass", "CO2 intensity"]
                * (
                    costs.at["biomass CHP capture", "electricity-input"]
                    + costs.at["biomass CHP capture", "compression-electricity-input"]
                ),
                efficiency2=costs.at[key + " CC", "efficiency-heat"],
                efficiency3=-costs.at["solid biomass", "CO2 intensity"]
                * costs.at["biomass CHP capture", "capture_rate"],
                efficiency4=costs.at["solid biomass", "CO2 intensity"]
                * costs.at["biomass CHP capture", "capture_rate"],
                lifetime=costs.at[key + " CC", "lifetime"],
            )

    if options["biomass_boiler"]:
        # TODO: Add surcharge for pellets
        nodes = spatial.nodes
        for name in [
            "residential rural",
            "services rural",
            "residential urban decentral",
            "services urban decentral",
        ]:
            n.add(
                "Link",
                nodes + f" {name} biomass boiler",
                p_nom_extendable=True,
                bus0=spatial.biomass.df.loc[nodes, "nodes"].values,
                bus1=nodes + f" {name} heat",
                carrier=name + " biomass boiler",
                efficiency=costs.at["biomass boiler", "efficiency"],
                capital_cost=costs.at["biomass boiler", "efficiency"]
                * costs.at["biomass boiler", "capital_cost"]
                * options["overdimension_heat_generators"][
                    HeatSystem(name).central_or_decentral
                ],
                marginal_cost=costs.at["biomass boiler", "pelletizing cost"],
                lifetime=costs.at["biomass boiler", "lifetime"],
            )

    # Solid biomass to liquid fuel
    if options["biomass_to_liquid"]:
        add_carrier_buses(
            n,
            carrier="oil",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )
        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" biomass to liquid",
            bus0=spatial.biomass.nodes,
            bus1=spatial.oil.nodes,
            bus2="co2 atmosphere",
            carrier="biomass to liquid",
            lifetime=costs.at["BtL", "lifetime"],
            efficiency=costs.at["BtL", "efficiency"],
            efficiency2=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BtL", "CO2 stored"],
            p_nom_extendable=True,
            capital_cost=costs.at["BtL", "capital_cost"]
            * costs.at["BtL", "efficiency"],
            marginal_cost=costs.at["BtL", "VOM"] * costs.at["BtL", "efficiency"],
        )

    # Solid biomass to liquid fuel with carbon capture
    if options["biomass_to_liquid_cc"]:
        # Assuming that acid gas removal (incl. CO2) from syngas i performed with Rectisol
        # process (Methanol) and that electricity demand for this is included in the base process
        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" biomass to liquid CC",
            bus0=spatial.biomass.nodes,
            bus1=spatial.oil.nodes,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            carrier="biomass to liquid CC",
            lifetime=costs.at["BtL", "lifetime"],
            efficiency=costs.at["BtL", "efficiency"],
            efficiency2=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BtL", "CO2 stored"] * (1 - costs.at["BtL", "capture rate"]),
            efficiency3=costs.at["BtL", "CO2 stored"] * costs.at["BtL", "capture rate"],
            p_nom_extendable=True,
            capital_cost=costs.at["BtL", "capital_cost"] * costs.at["BtL", "efficiency"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["BtL", "CO2 stored"],
            marginal_cost=costs.at["BtL", "VOM"] * costs.at["BtL", "efficiency"],
        )

    # Electrobiofuels (BtL with hydrogen addition to make more use of biogenic carbon).
    # Combination of efuels and biomass to liquid, both based on Fischer-Tropsch.
    # Experimental version - use with caution
    if options["electrobiofuels"]:
        add_carrier_buses(
            n,
            carrier="oil",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )
        efuel_scale_factor = costs.at["BtL", "C stored"]
        name = (
            pd.Index(spatial.biomass.nodes)
            + " "
            + pd.Index(spatial.h2.nodes.str.replace(" H2", ""))
        )
        n.add(
            "Link",
            name,
            suffix=" electrobiofuels",
            bus0=spatial.biomass.nodes,
            bus1=spatial.oil.nodes,
            bus2=spatial.h2.nodes,
            bus3="co2 atmosphere",
            carrier="electrobiofuels",
            lifetime=costs.at["electrobiofuels", "lifetime"],
            efficiency=costs.at["electrobiofuels", "efficiency-biomass"],
            efficiency2=-costs.at["electrobiofuels", "efficiency-biomass"]
            / costs.at["electrobiofuels", "efficiency-hydrogen"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BtL", "CO2 stored"]
            * (1 - costs.at["Fischer-Tropsch", "capture rate"]),
            p_nom_extendable=True,
            capital_cost=costs.at["BtL", "capital_cost"] * costs.at["BtL", "efficiency"]
            + efuel_scale_factor
            * costs.at["Fischer-Tropsch", "capital_cost"]
            * costs.at["Fischer-Tropsch", "efficiency"],
            marginal_cost=costs.at["BtL", "VOM"] * costs.at["BtL", "efficiency"]
            + efuel_scale_factor
            * costs.at["Fischer-Tropsch", "VOM"]
            * costs.at["Fischer-Tropsch", "efficiency"],
        )

    # BioSNG from solid biomass
    if options["biosng"]:
        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" solid biomass to gas",
            bus0=spatial.biomass.nodes,
            bus1=spatial.gas.nodes,
            bus3="co2 atmosphere",
            carrier="BioSNG",
            lifetime=costs.at["BioSNG", "lifetime"],
            efficiency=costs.at["BioSNG", "efficiency"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BioSNG", "CO2 stored"],
            p_nom_extendable=True,
            capital_cost=costs.at["BioSNG", "capital_cost"]
            * costs.at["BioSNG", "efficiency"],
            marginal_cost=costs.at["BioSNG", "VOM"] * costs.at["BioSNG", "efficiency"],
        )

    # BioSNG from solid biomass with carbon capture
    if options["biosng_cc"]:
        # Assuming that acid gas removal (incl. CO2) from syngas i performed with Rectisol
        # process (Methanol) and that electricity demand for this is included in the base process
        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" solid biomass to gas CC",
            bus0=spatial.biomass.nodes,
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            bus3="co2 atmosphere",
            carrier="BioSNG CC",
            lifetime=costs.at["BioSNG", "lifetime"],
            efficiency=costs.at["BioSNG", "efficiency"],
            efficiency2=costs.at["BioSNG", "CO2 stored"]
            * costs.at["BioSNG", "capture rate"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BioSNG", "CO2 stored"]
            * (1 - costs.at["BioSNG", "capture rate"]),
            p_nom_extendable=True,
            capital_cost=costs.at["BioSNG", "capital_cost"]
            * costs.at["BioSNG", "efficiency"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["BioSNG", "CO2 stored"],
            marginal_cost=costs.at["BioSNG", "VOM"] * costs.at["BioSNG", "efficiency"],
        )

    if options["bioH2"]:
        name = (
            pd.Index(spatial.biomass.nodes)
            + " "
            + pd.Index(spatial.h2.nodes.str.replace(" H2", ""))
        )
        n.add(
            "Link",
            name,
            suffix=" solid biomass to hydrogen CC",
            bus0=spatial.biomass.nodes,
            bus1=spatial.h2.nodes,
            bus2=spatial.co2.nodes,
            bus3="co2 atmosphere",
            carrier="solid biomass to hydrogen",
            efficiency=costs.at["solid biomass to hydrogen", "efficiency"],
            efficiency2=costs.at["solid biomass", "CO2 intensity"]
            * options["cc_fraction"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            * options["cc_fraction"],
            p_nom_extendable=True,
            capital_cost=costs.at["solid biomass to hydrogen", "capital_cost"]
            * costs.at["solid biomass to hydrogen", "efficiency"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["solid biomass", "CO2 intensity"],
            marginal_cost=0.0,
            lifetime=25,  # TODO: add value to technology-data
        )


def add_industry_heat(
    n: pypsa.Network,
    nodes: pd.Index,
    demand: pd.DataFrame,
    costs: pd.DataFrame,
    options: dict,
    cf_industry: dict,
    spatial: SimpleNamespace,
) -> None:
    """
    Add industry process heat demand above 100 °C and its supply options.

    Each temperature band has one bus per node with a constant load. Steam
    at 100-200 °C comes from boilers or heat pumps, higher temperatures from
    direct firing. Solid biomass and gas are also offered with carbon capture,
    which takes its heat from the plant and its electricity from the grid.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    nodes : pd.Index
        Nodes of the network
    demand : pd.DataFrame
        Heat demand (MW) with nodes as index and temperature bands as columns
    costs : pd.DataFrame
        Technology cost assumptions
    options : dict
        Sector options with `industry_heat` and `cc_capital_cost_factor`
    cf_industry : dict
        Industry options with `solid_biomass_for_industry_cc` and
        `gas_for_industry_cc`
    spatial : SimpleNamespace
        Spatial resolution of the carriers
    """
    logger.info("Add endogenous industry process heat supply")

    cf = options["industry_heat"]
    capture = "biomass CHP capture"
    # input bus, technology for steam, technology for higher temperatures
    supply = {
        "solid biomass": (
            spatial.biomass.nodes,
            "solid biomass boiler steam",
            "direct firing solid fuels",
        ),
        "gas": (spatial.gas.nodes, "gas boiler steam", "direct firing gas"),
        "hydrogen": (nodes + " H2", "gas boiler steam", "direct firing gas"),
        "heat pump": (nodes, "industrial heat pump high temperature", None),
        "electric boiler": (nodes, "electric boiler steam", None),
    }
    with_cc = {
        "solid biomass": cf_industry["solid_biomass_for_industry_cc"],
        "gas": cf_industry["gas_for_industry_cc"],
    }

    for band, techs in cf["technologies"].items():
        carrier = f"{band} industry"
        bus = nodes + " " + carrier
        p_set = demand.loc[nodes, band].values

        n.add("Bus", bus, location=nodes, carrier=carrier, unit="MWh_th")
        n.add("Load", bus, bus=bus, carrier=carrier, p_set=p_set)

        for tech in techs:
            bus0, steam, firing = supply[tech]
            key = steam if band == "heat100-200" else firing
            name = f"{carrier} {tech}"
            # TODO: placeholder until costs of hydrogen firing are available
            cost_factor = 10 if tech == "hydrogen" else 1
            link = dict(
                bus0=bus0,
                bus1=bus,
                efficiency=costs.at[key, "efficiency"],
                capital_cost=cost_factor
                * costs.at[key, "capital_cost"]
                * costs.at[key, "efficiency"],
                marginal_cost=cost_factor
                * costs.at[key, "VOM"]
                * costs.at[key, "efficiency"],
                lifetime=costs.at[key, "lifetime"],
                p_nom_extendable=True,
                p_min_pu=cf["min_part_load"],
            )
            if key == "direct firing solid fuels":
                link["marginal_cost"] += costs.at["biomass boiler", "pelletizing cost"]
            if tech == "gas":
                link |= dict(
                    bus2="co2 atmosphere", efficiency2=costs.at["gas", "CO2 intensity"]
                )
            n.add("Link", nodes, suffix=f" {name}", carrier=name, **link)

            if not with_cc.get(tech, False):
                continue

            co2 = costs.at[tech, "CO2 intensity"]
            captured = co2 * costs.at[capture, "capture_rate"]
            electricity = (
                costs.at[capture, "electricity-input"]
                + costs.at[capture, "compression-electricity-input"]
            )
            link |= dict(
                bus2="co2 atmosphere",
                bus3=spatial.co2.nodes,
                bus4=nodes,
                efficiency=link["efficiency"]
                - captured * costs.at[capture, "heat-input"],
                efficiency2=link.get("efficiency2", 0.0) - captured,
                efficiency3=captured,
                efficiency4=-captured * electricity,
                capital_cost=link["capital_cost"]
                + costs.at[capture, "capital_cost"]
                * co2
                * options["cc_capital_cost_factor"][tech.removeprefix("solid ")],
            )
            n.add("Link", nodes, suffix=f" {name} CC", carrier=f"{name} CC", **link)


def plastic_waste_co2_per_naphtha(
    industrial_demand: pd.DataFrame,
    costs: pd.DataFrame,
    cf_industry: dict,
    current_horizon: int,
) -> float:
    """
    Return the CO2 from plastic waste per naphtha for industry in tCO2/MWh.

    Carbon in naphtha that is neither a process emission of the steam cracker
    nor sequestered is released when the plastic waste is incinerated.
    """
    process_co2_per_naphtha = (
        industrial_demand["process emission from feedstock"].sum()
        / industrial_demand["naphtha"].sum()
    )
    non_sequestered = 1 - get(
        cf_industry["HVC_environment_sequestration_fraction"],
        current_horizon,
    )
    return non_sequestered * (
        costs.at["oil", "CO2 intensity"] - process_co2_per_naphtha
    )


def add_waste(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    cf_industry: dict,
    spatial: SimpleNamespace,
    pop_layout: pd.DataFrame,
    current_horizon: int,
    industrial_demand_file: str,
    biomass_potentials_file: str,
    biomass_transport_costs_file: str | None = None,
    transport_corridors: pd.DataFrame | None = None,
    nyears: float = 1,
) -> None:
    """
    Add plastic waste, municipal solid waste and waste-to-energy plants.

    Plastic waste is the share of the high-value chemicals (HVC) produced in
    the year that is not sequestered. It is distributed by population and must
    be incinerated, in waste CHP plants or without energy recovery. Municipal
    solid waste is biogenic. It enters the same bus with a CO2 credit that
    cancels its emissions when it is incinerated.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing technology cost assumptions
    options : dict
        Dictionary of sector configuration options including the keys
        `waste_spatial`, `municipal_solid_waste`, `biomass_transport`,
        `HVC_demand_factor` and `cc_fraction`.
    cf_industry : dict
        Dictionary of industry configuration options including the keys
        `waste_to_energy`, `waste_to_energy_cc` and
        `HVC_environment_sequestration_fraction`.
    spatial : SimpleNamespace
        Object containing spatial information about different carriers
    pop_layout : pd.DataFrame
        DataFrame containing population layout information
    current_horizon : int
        Planning horizon
    industrial_demand_file : str
        Path to CSV file containing the industrial demand per node
    biomass_potentials_file : str
        Path to CSV file containing the municipal solid waste potentials
    biomass_transport_costs_file : str, optional
        Path to CSV file containing biomass transport costs data.
        Required if the `waste_spatial` and `biomass_transport` options are True.
    transport_corridors : pd.DataFrame, optional
        Candidate corridors from `read_transport_corridors`.
        Required if the `waste_spatial` and `biomass_transport` options are True.
    nyears : float
        Number of years for which to scale the potentials.
    """
    nodes = spatial.nodes
    co2_intensity = costs.at["oil", "CO2 intensity"]

    # industrial demand in TWh/a and MtCO2/a
    industrial_demand = pd.read_csv(industrial_demand_file, index_col=0).loc[nodes]
    naphtha = options["HVC_demand_factor"] * industrial_demand["naphtha"].sum()
    co2_per_naphtha = plastic_waste_co2_per_naphtha(
        industrial_demand, costs, cf_industry, current_horizon
    )

    # potentials in MWh
    potentials = pd.DataFrame(index=nodes)
    potentials["HVC"] = (naphtha * 1e6 * nyears * co2_per_naphtha / co2_intensity) * (
        pop_layout.total / pop_layout.total.sum()
    )
    biomass_potentials = pd.read_csv(biomass_potentials_file, index_col=0) * nyears
    potentials["MSW"] = biomass_potentials["municipal solid waste"]
    if not options["waste_spatial"]:
        potentials = potentials.sum().to_frame("EU").T

    n.add("Carrier", "non-sequestered HVC")

    n.add(
        "Bus",
        spatial.waste.nodes,
        location=spatial.waste.locations,
        carrier="non-sequestered HVC",
        unit="MWh_LHV",
    )

    n.add(
        "Generator",
        spatial.waste.nodes,
        bus=spatial.waste.nodes,
        carrier="non-sequestered HVC",
        p_nom=potentials["HVC"].values,
        e_sum_min=potentials["HVC"].values,
        e_sum_max=potentials["HVC"].values,
    )

    n.add(
        "Link",
        spatial.waste.locations,
        suffix=" HVC to air",
        bus0=spatial.waste.nodes,
        bus1="co2 atmosphere",
        carrier="HVC to air",
        p_nom=np.inf,
        efficiency=co2_intensity,
    )

    if options["municipal_solid_waste"]:
        n.add("Carrier", "municipal solid waste")

        n.add(
            "Bus",
            spatial.waste.msw,
            location=spatial.waste.locations,
            carrier="municipal solid waste",
        )

        n.add(
            "Generator",
            spatial.waste.msw,
            bus=spatial.waste.msw,
            carrier="municipal solid waste",
            p_nom=potentials["MSW"].values,
            e_sum_min=potentials["MSW"].values,
            e_sum_max=potentials["MSW"].values,
        )

        # municipal solid waste is CO2 neutral: the credit cancels the
        # emissions of its incineration together with the plastic waste
        n.add(
            "Link",
            spatial.waste.msw,
            bus0=spatial.waste.msw,
            bus1=spatial.waste.nodes,
            bus2="co2 atmosphere",
            carrier="municipal solid waste",
            p_nom=np.inf,
            efficiency=1.0,
            efficiency2=-co2_intensity,
        )

    urban_central = spatial.nodes + " urban central heat"
    urban_central = urban_central.where(urban_central.isin(n.buses.index), "")

    if cf_industry["waste_to_energy"]:
        n.add(
            "Link",
            spatial.nodes + " waste CHP",
            bus0=spatial.waste.nodes,
            bus1=spatial.nodes,
            bus2=urban_central,
            bus3="co2 atmosphere",
            carrier="waste CHP",
            p_nom_extendable=True,
            capital_cost=costs.at["waste CHP", "capital_cost"]
            * costs.at["waste CHP", "efficiency"],
            marginal_cost=costs.at["waste CHP", "VOM"],
            efficiency=costs.at["waste CHP", "efficiency"],
            efficiency2=costs.at["waste CHP", "efficiency-heat"],
            efficiency3=co2_intensity,
            lifetime=costs.at["waste CHP", "lifetime"],
        )

    if cf_industry["waste_to_energy_cc"]:
        n.add(
            "Link",
            spatial.nodes + " waste CHP CC",
            bus0=spatial.waste.nodes,
            bus1=spatial.nodes,
            bus2=urban_central,
            bus3="co2 atmosphere",
            bus4=spatial.co2.nodes,
            carrier="waste CHP CC",
            p_nom_extendable=True,
            capital_cost=costs.at["waste CHP CC", "capital_cost"]
            * costs.at["waste CHP CC", "efficiency"]
            + costs.at["biomass CHP capture", "capital_cost"] * co2_intensity,
            marginal_cost=costs.at["waste CHP CC", "VOM"],
            efficiency=costs.at["waste CHP CC", "efficiency"],
            efficiency2=costs.at["waste CHP CC", "efficiency-heat"],
            efficiency3=co2_intensity * (1 - options["cc_fraction"]),
            efficiency4=co2_intensity * options["cc_fraction"],
            lifetime=costs.at["waste CHP CC", "lifetime"],
        )

    if options["waste_spatial"] and options["biomass_transport"]:
        add_biomass_transport(
            n,
            transport_corridors,
            biomass_transport_costs_file,
            bus_suffix=" non-sequestered HVC",
            carrier="waste transport",
            prefix="waste transport ",
        )


def cement_kiln_parameters(
    costs: pd.DataFrame, sector_ratios_file: str, nodes: pd.Index
) -> dict:
    """
    Return the link parameters of cement kilns per node.

    Fuel, electricity and process emissions per tonne of cement are taken from
    the exogenous sector ratios, so that endogenous cement production is
    consistent with the exogenous demand. The costs cover the kiln and the
    grinding of clinker to cement.

    Parameters
    ----------
    costs : pd.DataFrame
        Technology cost assumptions
    sector_ratios_file : str
        Path to CSV file with industry sector ratios per country
    nodes : pd.Index
        Nodes for which to return the parameters

    Returns
    -------
    dict
        Parameters of links from heat (bus0) to cement (bus1) that consume
        electricity (bus2) and release process emissions (bus3)
    """
    ratios = pd.read_csv(sector_ratios_file, header=[0, 1], index_col=0)
    ratios = ratios.xs("Cement", level=1, axis=1)[nodes.str[:2]].T
    fuels = ["coal", "coke", "biomass", "methane", "hydrogen", "naphtha"]
    heat_input = ratios[fuels].sum(axis=1).values

    kiln, finishing = "cement dry clinker", "cement finishing"
    clinker_input = costs.at[finishing, "clinker-input"]
    capital_cost = (
        costs.at[kiln, "capital_cost"] * clinker_input
        + costs.at[finishing, "capital_cost"]
    )
    marginal_cost = costs.at[kiln, "VOM"] * clinker_input + costs.at[finishing, "VOM"]

    return dict(
        capital_cost=capital_cost / heat_input,
        marginal_cost=marginal_cost / heat_input,
        efficiency=1 / heat_input,
        efficiency2=-ratios["elec"].values / heat_input,
        efficiency3=ratios["process emission"].values / heat_input,
        lifetime=costs.at[kiln, "lifetime"],
    )


def add_industry(
    n: pypsa.Network,
    costs: pd.DataFrame,
    industrial_demand_file: str,
    industrial_electricity_profiles_file: str,
    options: dict,
    spatial: SimpleNamespace,
    cf_industry: dict,
    current_horizon: int,
    sector_ratios_file: str | None = None,
    industrial_production_file: str | None = None,
) -> None:
    """
    Add industry and their corresponding carrier buses to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Costs data including carbon capture, fuel costs, etc.
    industrial_demand_file : str
        Path to CSV file containing industrial demand data
    industrial_electricity_profiles_file : str
        Path to CSV file containing the hourly industrial electricity demand in MW.
        Only used if `industry: temporal_electricity_industry_load` is enabled.
    options : dict
        Dictionary of configuration options including:
        - biomass_spatial
        - biomass_transport
        - gas_network
        - methanol configuration
        - regional_oil_demand
        - shipping shares (hydrogen, methanol, oil)
        - and others
    spatial : object
        Object containing spatial configuration for different carriers
        (biomass, gas, oil, methanol, etc.)
    cf_industry : dict
        Industry-specific configuration parameters
    current_horizon : int
        Year for which investment costs should be considered
    sector_ratios_file : str, optional
        Path to CSV file with industry sector ratios, for endogenous cement
    industrial_production_file : str, optional
        Path to CSV file with industrial production per node, for endogenous sectors

    Returns
    -------
    None
        The function modifies the network object in-place by adding
        industry-related components.

    Notes
    -----
    This function adds multiple components to the network including:
    - Industrial demand for various carriers
    - Shipping and aviation infrastructure
    - Carbon capture facilities
    - Heat systems
    - Process emission handling
    """
    logger.info("Add industrial demand")

    # Ensure the gas carrier bus exists before adding any gas-for-industry links.
    add_carrier_buses(
        n=n,
        carrier="gas",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=None,
    )

    # add oil buses for shipping, aviation and naptha for industry
    add_carrier_buses(
        n,
        carrier="oil",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
    )
    add_carrier_buses(
        n,
        carrier="methanol",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
    )

    nodes = spatial.nodes
    nhours = n.snapshot_weightings.generators.sum()
    nyears = nhours / 8760

    # 1e6 to convert TWh to MWh
    industrial_demand = pd.read_csv(industrial_demand_file, index_col=0) * 1e6 * nyears

    if not options["biomass"]:
        raise ValueError(
            "Industry demand includes solid biomass, but `sector.biomass` is disabled. "
            "Enable `sector: {biomass: true}` in config."
        )

    if options["industry_heat"]["enable"]:
        add_industry_heat(
            n, nodes, industrial_demand / nhours, costs, options, cf_industry, spatial
        )

    n.add(
        "Bus",
        spatial.biomass.industry,
        location=spatial.biomass.industry.locations,
        carrier="solid biomass for industry",
        unit="MWh_LHV",
    )

    p_set = (
        industrial_demand.loc[
            spatial.biomass.industry.locations, "solid biomass"
        ].rename(index=lambda x: x + " solid biomass for industry")
        / nhours
    )

    n.add(
        "Load",
        spatial.biomass.industry,
        bus=spatial.biomass.industry,
        carrier="solid biomass for industry",
        p_set=p_set,
    )

    n.add(
        "Link",
        spatial.biomass.industry,
        bus0=spatial.biomass.nodes,
        bus1=spatial.biomass.industry,
        carrier="solid biomass for industry",
        p_nom=np.inf,
        efficiency=1.0,
    )

    if cf_industry["solid_biomass_for_industry_cc"]:
        ele_for_cc = costs.at["solid biomass", "CO2 intensity"] * (
            costs.at["cement capture", "electricity-input"]
            + costs.at["cement capture", "compression-electricity-input"]
        )

        n.add(
            "Link",
            spatial.biomass.industry_cc,
            bus0=spatial.biomass.nodes,
            bus1=spatial.biomass.industry,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            bus4=spatial.biomass.industry.locations,
            carrier="solid biomass for industry CC",
            p_nom_extendable=True,
            capital_cost=costs.at["cement capture", "capital_cost"]
            * costs.at["solid biomass", "CO2 intensity"]
            * options["cc_capital_cost_factor"]["biomass"],
            efficiency=0.9,  # TODO: make config option
            efficiency2=-costs.at["solid biomass", "CO2 intensity"]
            * costs.at["cement capture", "capture_rate"],
            efficiency3=costs.at["solid biomass", "CO2 intensity"]
            * costs.at["cement capture", "capture_rate"],
            efficiency4=-ele_for_cc,
            lifetime=costs.at["cement capture", "lifetime"],
        )

    n.add(
        "Bus",
        spatial.gas.industry,
        location=spatial.gas.industry.locations,
        carrier="gas for industry",
        unit="MWh_LHV",
    )

    gas_demand = industrial_demand.loc[nodes, "methane"] / nhours

    spatial_gas_demand = gas_demand.rename(index=lambda x: x + " gas for industry")

    n.add(
        "Load",
        spatial.gas.industry,
        bus=spatial.gas.industry,
        carrier="gas for industry",
        p_set=spatial_gas_demand,
    )

    n.add(
        "Link",
        spatial.gas.industry,
        bus0=spatial.gas.nodes,
        bus1=spatial.gas.industry,
        bus2="co2 atmosphere",
        carrier="gas for industry",
        p_nom=np.inf,
        efficiency=1.0,
        efficiency2=costs.at["gas", "CO2 intensity"],
    )

    if cf_industry["gas_for_industry_cc"]:
        ele_for_cc = costs.at["gas", "CO2 intensity"] * (
            costs.at["cement capture", "electricity-input"]
            + costs.at["cement capture", "compression-electricity-input"]
        )
        n.add(
            "Link",
            spatial.gas.industry_cc,
            bus0=spatial.gas.nodes,
            bus1=spatial.gas.industry,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            bus4=spatial.gas.industry.locations,
            carrier="gas for industry CC",
            p_nom_extendable=True,
            capital_cost=costs.at["cement capture", "capital_cost"]
            * options["cc_capital_cost_factor"]["gas"]
            * costs.at["gas", "CO2 intensity"],
            efficiency=0.9,
            efficiency2=costs.at["gas", "CO2 intensity"]
            * (1 - costs.at["cement capture", "capture_rate"]),
            efficiency3=costs.at["gas", "CO2 intensity"]
            * costs.at["cement capture", "capture_rate"],
            efficiency4=-ele_for_cc,
            lifetime=costs.at["cement capture", "lifetime"],
        )

    n.add(
        "Load",
        nodes,
        suffix=" H2 for industry",
        bus=nodes + " H2",
        carrier="H2 for industry",
        p_set=industrial_demand.loc[nodes, "hydrogen"] / nhours,
    )

    # methanol for industry

    n.add(
        "Bus",
        spatial.methanol.industry,
        carrier="industry methanol",
        location=spatial.methanol.demand_locations,
        unit="MWh_LHV",
    )

    p_set_methanol = (
        industrial_demand["methanol"].rename(lambda x: x + " industry methanol")
        / nhours
    )

    if not options["methanol"]["regional_methanol_demand"]:
        p_set_methanol = p_set_methanol.sum()

    n.add(
        "Load",
        spatial.methanol.industry,
        bus=spatial.methanol.industry,
        carrier="industry methanol",
        p_set=p_set_methanol,
    )

    n.add(
        "Link",
        spatial.methanol.industry,
        bus0=spatial.methanol.nodes,
        bus1=spatial.methanol.industry,
        bus2="co2 atmosphere",
        carrier="industry methanol",
        p_nom=np.inf,
        efficiency2=costs.at["methanolisation", "carbondioxide-input"],
    )

    n.add(
        "Link",
        spatial.h2.locations + " methanolisation",
        bus0=spatial.h2.nodes,
        bus1=spatial.methanol.nodes,
        bus2=nodes,
        bus3=spatial.co2.nodes,
        carrier="methanolisation",
        p_nom_extendable=True,
        p_min_pu=options["min_part_load_methanolisation"],
        capital_cost=costs.at["methanolisation", "capital_cost"]
        / costs.at["methanolisation", "hydrogen-input"],  # EUR/MW_H2/a
        marginal_cost=costs.at["methanolisation", "VOM"]
        / costs.at["methanolisation", "hydrogen-input"],
        lifetime=costs.at["methanolisation", "lifetime"],
        efficiency=1 / costs.at["methanolisation", "hydrogen-input"],
        efficiency2=-costs.at["methanolisation", "electricity-input"]
        / costs.at["methanolisation", "hydrogen-input"],
        efficiency3=-costs.at["methanolisation", "carbondioxide-input"]
        / costs.at["methanolisation", "hydrogen-input"],
    )

    if options["oil_boilers"]:
        nodes = spatial.nodes

        for heat_system in HeatSystem:
            if not heat_system == HeatSystem.URBAN_CENTRAL:
                n.add(
                    "Link",
                    nodes + f" {heat_system} oil boiler",
                    p_nom_extendable=True,
                    bus0=spatial.oil.nodes,
                    bus1=nodes + f" {heat_system} heat",
                    bus2="co2 atmosphere",
                    carrier=f"{heat_system} oil boiler",
                    efficiency=costs.at["decentral oil boiler", "efficiency"],
                    efficiency2=costs.at["oil", "CO2 intensity"],
                    capital_cost=costs.at["decentral oil boiler", "efficiency"]
                    * costs.at["decentral oil boiler", "capital_cost"]
                    * options["overdimension_heat_generators"][
                        heat_system.central_or_decentral
                    ],
                    lifetime=costs.at["decentral oil boiler", "lifetime"],
                )

    n.add(
        "Link",
        nodes + " Fischer-Tropsch",
        bus0=nodes + " H2",
        bus1=spatial.oil.nodes,
        bus2=spatial.co2.nodes,
        carrier="Fischer-Tropsch",
        efficiency=costs.at["Fischer-Tropsch", "efficiency"],
        capital_cost=costs.at["Fischer-Tropsch", "capital_cost"]
        * costs.at["Fischer-Tropsch", "efficiency"],  # EUR/MW_H2/a
        marginal_cost=costs.at["Fischer-Tropsch", "efficiency"]
        * costs.at["Fischer-Tropsch", "VOM"],
        efficiency2=-costs.at["oil", "CO2 intensity"]
        * costs.at["Fischer-Tropsch", "efficiency"],
        p_nom_extendable=True,
        p_min_pu=options["min_part_load_fischer_tropsch"],
        lifetime=costs.at["Fischer-Tropsch", "lifetime"],
    )

    # naphtha
    demand_factor = options["HVC_demand_factor"]
    if demand_factor != 1:
        logger.warning(f"Changing HVC demand by {demand_factor * 100 - 100:+.2f}%.")

    p_set_naphtha = (
        demand_factor
        * industrial_demand.loc[nodes, "naphtha"].rename(
            lambda x: x + " naphtha for industry"
        )
        / nhours
    )

    if not options["regional_oil_demand"]:
        p_set_naphtha = p_set_naphtha.sum()

    n.add(
        "Bus",
        spatial.oil.naphtha,
        location=spatial.oil.demand_locations,
        carrier="naphtha for industry",
        unit="MWh_LHV",
    )

    n.add(
        "Load",
        spatial.oil.naphtha,
        bus=spatial.oil.naphtha,
        carrier="naphtha for industry",
        p_set=p_set_naphtha,
    )
    # some CO2 from naphtha are process emissions from steam cracker
    # rest of CO2 released to atmosphere either in waste-to-energy or decay
    process_co2_per_naphtha = (
        industrial_demand.loc[nodes, "process emission from feedstock"].sum()
        / industrial_demand.loc[nodes, "naphtha"].sum()
    )
    # without waste-to-energy or cement kilns, plastic waste is incinerated
    # without energy recovery
    waste_emissions = {}
    if not (
        cf_industry["waste_to_energy"]
        or cf_industry["waste_to_energy_cc"]
        or "cement" in options["endogenous_sectors"]
    ):
        waste_emissions = {
            "bus3": "co2 atmosphere",
            "efficiency3": plastic_waste_co2_per_naphtha(
                industrial_demand.loc[nodes], costs, cf_industry, current_horizon
            ),
        }

    # link to supply the naphtha for industry load
    n.add(
        "Link",
        spatial.oil.naphtha,
        bus0=spatial.oil.nodes,
        bus1=spatial.oil.naphtha,
        bus2=spatial.co2.process_emissions,
        carrier="naphtha for industry",
        p_nom=np.inf,
        efficiency2=process_co2_per_naphtha,
        **waste_emissions,
    )

    # TODO simplify bus expression
    n.add(
        "Load",
        nodes,
        suffix=" low-temperature heat for industry",
        bus=[
            (
                node + " urban central heat"
                if node + " urban central heat" in n.buses.index
                else node + " services urban decentral heat"
            )
            for node in nodes
        ],
        carrier="low-temperature heat for industry",
        p_set=industrial_demand.loc[nodes, "low-temperature heat"] / nhours,
    )

    # remove today's industrial electricity demand by scaling down total electricity demand
    for ct in n.buses.country.dropna().unique():
        # TODO map onto n.bus.country

        loads_i = n.loads.index[
            (n.loads.index.str[:2] == ct) & (n.loads.carrier == "electricity")
        ]
        if n.loads_t.p_set[loads_i].empty:
            continue
        factor = (
            1
            - industrial_demand.loc[loads_i, "current electricity"].sum()
            / n.loads_t.p_set[loads_i].sum().sum()
        )
        n.loads_t.p_set[loads_i] *= factor

    if cf_industry["temporal_electricity_industry_load"]:
        p_set = pd.read_csv(
            industrial_electricity_profiles_file, index_col=0, parse_dates=True
        )[nodes]
    else:
        p_set = industrial_demand.loc[nodes, "electricity"] / nhours

    n.add(
        "Load",
        nodes,
        suffix=" industry electricity",
        bus=nodes,
        carrier="industry electricity",
        p_set=p_set,
    )

    n.add(
        "Bus",
        spatial.co2.process_emissions,
        location=spatial.co2.locations,
        carrier="process emissions",
        unit="t_co2",
    )

    if options["co2_spatial"] or options["co2_network"]:
        p_set = (
            -industrial_demand.loc[nodes, "process emission"].rename(
                index=lambda x: x + " process emissions"
            )
            / nhours
        )
    else:
        p_set = -industrial_demand.loc[nodes, "process emission"].sum() / nhours

    n.add(
        "Load",
        spatial.co2.process_emissions,
        bus=spatial.co2.process_emissions,
        carrier="process emissions",
        p_set=p_set,
    )

    n.add(
        "Link",
        spatial.co2.process_emissions,
        bus0=spatial.co2.process_emissions,
        bus1="co2 atmosphere",
        carrier="process emissions",
        p_nom=np.inf,
        efficiency=1.0,
    )

    if cf_industry["process_emissions_cc"]:
        # assume enough local waste heat for CC
        if options["co2_spatial"]:
            bus3 = spatial.co2.locations
            efficiency3 = (
                costs.at["cement capture", "electricity-input"]
                + costs.at["cement capture", "compression-electricity-input"]
            )
        else:
            bus3 = ""
            efficiency3 = 1.0

        n.add(
            "Link",
            spatial.co2.locations,
            suffix=" process emissions CC",
            bus0=spatial.co2.process_emissions,
            bus1="co2 atmosphere",
            bus2=spatial.co2.nodes,
            bus3=bus3,
            carrier="process emissions CC",
            p_nom_extendable=True,
            capital_cost=costs.at["cement capture", "capital_cost"]
            * options["cc_capital_cost_factor"]["cement"],
            efficiency=1 - costs.at["cement capture", "capture_rate"],
            efficiency2=costs.at["cement capture", "capture_rate"],
            efficiency3=-efficiency3,
            lifetime=costs.at["cement capture", "lifetime"],
        )

    if options["ammonia"]:
        if options["ammonia"] == "regional":
            p_set = (
                industrial_demand.loc[spatial.ammonia.locations, "ammonia"].rename(
                    index=lambda x: x + " NH3"
                )
                / nhours
            )
        else:
            p_set = industrial_demand["ammonia"].sum() / nhours

        n.add(
            "Load",
            spatial.ammonia.nodes,
            bus=spatial.ammonia.nodes,
            carrier="NH3",
            p_set=p_set,
        )

    if industrial_demand[["coke", "coal"]].sum().sum() > 0:
        add_carrier_buses(
            n,
            carrier="coal",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )

        mwh_coal_per_mwh_coke = 1.366  # from eurostat energy balance
        p_set = (
            industrial_demand["coal"]
            + mwh_coal_per_mwh_coke * industrial_demand["coke"]
        ) / nhours

        p_set.rename(lambda x: x + " coal for industry", inplace=True)

        if not options["regional_coal_demand"]:
            p_set = p_set.sum()

        n.add(
            "Bus",
            spatial.coal.industry,
            location=spatial.coal.demand_locations,
            carrier="coal for industry",
            unit="MWh_LHV",
        )

        n.add(
            "Load",
            spatial.coal.industry,
            bus=spatial.coal.industry,
            carrier="coal for industry",
            p_set=p_set,
        )

        n.add(
            "Link",
            spatial.coal.industry,
            bus0=spatial.coal.nodes,
            bus1=spatial.coal.industry,
            bus2="co2 atmosphere",
            carrier="coal for industry",
            p_nom=np.inf,
            efficiency2=costs.at["coal", "CO2 intensity"],
        )

    if "steel" in options["endogenous_sectors"]:
        # add steel load
        logger.info("Adding steel production technologies.")
        n.add("Carrier", "steel")
        n.add("Carrier", "hbi")

        # material demand per node [Mt/a]
        nodal_production = pd.read_csv(industrial_production_file, index_col=0) / 1e3
        steel_carriers = ["Integrated steelworks", "DRI + Electric arc"]
        steel = nodal_production[steel_carriers].sum(axis=1)
        steel.index = steel.index + " steel"

        n.add(
            "Bus",
            spatial.steel.nodes,
            location=spatial.steel.location,
            carrier="steel",
            unit="t",
        )

        n.add(
            "Bus",
            spatial.hbi.nodes,
            location=spatial.hbi.location,
            carrier="hbi",
            unit="t",
        )

        p_set = steel * 1e6 * nyears / nhours
        n.add(
            "Load",
            spatial.steel.nodes,
            bus=spatial.steel.nodes,
            carrier="steel",
            p_set=p_set,
        )
        # structure allows switching from gas to H2
        n.add("Carrier", "DRI reduction agent")
        n.add(
            "Bus",
            spatial.nodes,
            suffix=" DRI reduction",
            location=spatial.nodes,
            carrier="DRI reduction agent",
            unit="MWh",
        )
        # H2 reduction agent
        n.add("Carrier", "H2 DRI")
        hydrogen_input = costs.at[
            "hydrogen direct iron reduction furnace", "hydrogen-input"
        ]
        n.add(
            "Link",
            spatial.nodes,
            suffix=" H2 DRI reduction",
            carrier="H2 DRI",
            p_nom=np.inf,
            bus0=spatial.h2.nodes,
            bus1=spatial.nodes + " DRI reduction",
            efficiency=1 / hydrogen_input,
        )
        # gas reduction agent
        # bus to decide whether to capture emissions or not
        n.add("Carrier", "steel emission")
        n.add(
            "Bus",
            spatial.nodes,
            suffix=" gas DRI emission",
            location=spatial.nodes,
            carrier="steel emission",
            unit="t",
        )
        n.add("Carrier", "gas DRI")
        gas_input = costs.at["natural gas direct iron reduction furnace", "gas-input"]
        n.add(
            "Link",
            spatial.nodes,
            suffix=" gas DRI reduction",
            carrier="gas DRI",
            p_nom=np.inf,
            bus0=spatial.gas.nodes,
            bus1=spatial.nodes + " DRI reduction",
            bus2=spatial.nodes + " gas DRI emission",
            efficiency=1 / gas_input,
            efficiency2=costs.at["gas", "CO2 intensity"],
        )

        # DRI
        electricity_input = costs.at[
            "hydrogen direct iron reduction furnace", "electricity-input"
        ]
        marginal_cost = (
            costs.at["iron ore DRI-ready", "commodity"]
            * costs.at["hydrogen direct iron reduction furnace", "ore-input"]
            / electricity_input
        )
        n.add("Carrier", "DRI")
        n.add(
            "Link",
            spatial.nodes,
            suffix=" DRI",
            carrier="DRI",
            capital_cost=costs.at[
                "hydrogen direct iron reduction furnace", "capital_cost"
            ]
            / electricity_input,
            marginal_cost=marginal_cost,
            p_nom=0,
            p_nom_extendable=True,
            bus0=spatial.nodes,
            bus1=spatial.hbi.nodes,
            bus2=spatial.nodes + " DRI reduction",
            efficiency=1 / electricity_input,
            efficiency2=-1 / electricity_input,
            lifetime=costs.at["hydrogen direct iron reduction furnace", "lifetime"],
        )

        # HBI to steel via electric arc furnace
        electricity_input = costs.at["electric arc furnace", "electricity-input"]
        n.add("Carrier", "EAF")

        n.add(
            "Link",
            spatial.nodes,
            suffix=" EAF",
            carrier="EAF",
            capital_cost=costs.at["electric arc furnace", "capital_cost"]
            / electricity_input,
            p_nom=0,
            p_nom_extendable=True,
            bus0=spatial.nodes,
            bus1=spatial.steel.nodes,
            bus2=spatial.hbi.nodes,
            efficiency=1 / electricity_input,
            efficiency2=-costs.at["electric arc furnace", "hbi-input"]
            / electricity_input,
            lifetime=costs.at["electric arc furnace", "lifetime"],
        )

        # BOF
        add_carrier_buses(
            n,
            carrier="coal",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )
        coal_input = costs.at["blast furnace-basic oxygen furnace", "coal-input"]
        marginal_cost = (
            costs.at["iron ore DRI-ready", "commodity"]
            * costs.at["blast furnace-basic oxygen furnace", "ore-input"]
            / coal_input
        )
        n.add("Carrier", "BOF")
        n.add(
            "Bus",
            spatial.nodes,
            suffix=" BOF emission",
            location=spatial.nodes,
            carrier="steel emission",
            unit="t",
        )
        n.add(
            "Link",
            spatial.nodes,
            suffix=" BOF",
            carrier="BOF",
            capital_cost=costs.at["blast furnace-basic oxygen furnace", "capital_cost"]
            / coal_input,
            p_nom=0,
            p_nom_extendable=True,
            marginal_cost=marginal_cost,
            bus0="EU coal",
            bus1=spatial.steel.nodes,
            bus2=spatial.nodes + " BOF emission",
            efficiency=1 / coal_input,
            efficiency2=costs.at["coal", "CO2 intensity"],
            lifetime=costs.at["blast furnace-basic oxygen furnace", "lifetime"],
        )
        # either capture or emit co2
        n.add(
            "Link",
            spatial.nodes,
            suffix=" gas DRI emission",
            carrier="steel emission",
            bus0=spatial.nodes + " gas DRI emission",
            bus1="co2 atmosphere",
            efficiency=1,
            p_nom=np.inf,
        )
        n.add(
            "Link",
            spatial.nodes,
            suffix=" BOF emission",
            carrier="steel emission",
            bus0=spatial.nodes + " BOF emission",
            bus1="co2 atmosphere",
            efficiency=1,
            p_nom=np.inf,
        )

        if cf_industry["process_emissions_cc"]:
            # Assumption: enough waste heat to recover sorbent
            capture_rate = costs.at["steel carbon capture retrofit", "capture_rate"]
            electricity_input = costs.at[
                "steel carbon capture retrofit", "electricity-input"
            ]  # MWh/t_CO2
            n.add("Carrier", "steel emission CC")
            n.add(
                "Link",
                spatial.nodes,
                suffix=" gas DRI emission CC",
                carrier="steel emission CC",
                capital_cost=costs.at["steel carbon capture retrofit", "capital_cost"],
                bus0=spatial.nodes + " gas DRI emission",
                bus1=spatial.co2.nodes,
                bus2=spatial.nodes,
                bus3="co2 atmosphere",
                efficiency=capture_rate,
                efficiency2=-electricity_input,
                efficiency3=1 - capture_rate,
                p_nom=0,
                p_nom_extendable=True,
                lifetime=costs.at["steel carbon capture retrofit", "lifetime"],
            )
            n.add(
                "Link",
                spatial.nodes,
                suffix=" BOF emission CC",
                carrier="steel emission CC",
                capital_cost=costs.at["steel carbon capture retrofit", "capital_cost"],
                bus0=spatial.nodes + " BOF emission",
                bus1=spatial.co2.nodes,
                bus2=spatial.nodes,
                bus3="co2 atmosphere",
                efficiency=capture_rate,
                efficiency2=-electricity_input,
                efficiency3=1 - capture_rate,
                p_nom=0,
                p_nom_extendable=True,
                lifetime=costs.at["steel carbon capture retrofit", "lifetime"],
            )

    if "cement" in options["endogenous_sectors"]:
        # add cement processes
        logger.info("Adding cement production capacities.")
        n.add("Carrier", "cement")
        n.add("Carrier", "cement emission")
        n.add("Carrier", "cement heat")

        # material demand per node [Mt/a]
        nodal_production = pd.read_csv(industrial_production_file, index_col=0) / 1e3
        cement = nodal_production["Cement"]
        cement.index = cement.index + " cement"

        n.add(
            "Bus",
            spatial.cement.heat,
            location=spatial.cement.location,
            carrier="cement heat",
            unit="MWh",
        )

        n.add(
            "Bus",
            spatial.cement.nodes,
            location=spatial.cement.location,
            carrier="cement",
            unit="t",
        )

        n.add(
            "Bus",
            spatial.cement.nodes,
            suffix=" emission",
            location=spatial.cement.location,
            carrier="cement emission",
            unit="t",
        )

        p_set = cement * 1e6 * nyears / nhours
        n.add(
            "Load",
            cement.index,
            bus=spatial.cement.nodes,
            carrier="cement",
            p_set=p_set,
        )
        # add heat links
        n.add("Carrier", "cement heat biomass")
        n.add("Carrier", "cement heat waste")
        n.add("Carrier", "cement heat gas")

        n.add(
            "Link",
            spatial.cement.heat,
            suffix=" biomass",
            bus0=spatial.biomass.nodes,
            bus1=spatial.cement.heat,
            bus2=spatial.cement.nodes + " emission",
            bus3="co2 atmosphere",
            carrier="cement heat biomass",
            p_nom=np.inf,
            efficiency=1,
            efficiency2=costs.at["solid biomass", "CO2 intensity"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"],
        )
        n.add(
            "Link",
            spatial.cement.heat,
            suffix=" waste",
            bus0=spatial.waste.nodes,
            bus1=spatial.cement.heat,
            bus2=spatial.cement.nodes + " emission",
            carrier="cement heat waste",
            p_nom=np.inf,
            efficiency=1,
            efficiency2=costs.at["oil", "CO2 intensity"],
        )
        n.add(
            "Link",
            spatial.cement.nodes,
            suffix=" heat gas",
            bus0=spatial.gas.nodes,
            bus1=spatial.cement.heat,
            bus2=spatial.cement.nodes + " emission",
            carrier="cement heat gas",
            p_nom=np.inf,
            efficiency=1,
            efficiency2=costs.at["gas", "CO2 intensity"],
        )

        # cement production with the specific demands of the exogenous case
        n.add("Carrier", "cement kiln")
        n.add(
            "Link",
            spatial.cement.nodes,
            suffix=" kiln",
            bus0=spatial.cement.heat,
            bus1=spatial.cement.nodes,
            bus2=spatial.nodes,
            bus3=spatial.cement.nodes + " emission",
            carrier="cement kiln",
            p_nom_extendable=True,
            **cement_kiln_parameters(costs, sector_ratios_file, nodes),
        )

        if cf_industry["process_emissions_cc"]:
            capture_rate = costs.at["cement carbon capture retrofit", "capture_rate"]
            electricity_input = costs.at[
                "cement carbon capture retrofit", "electricity-input"
            ]

            # add post combustion retrofit
            n.add("Carrier", "cement emission CC")
            n.add(
                "Link",
                spatial.cement.nodes,
                suffix=" CC",
                bus0=spatial.cement.nodes + " emission",
                bus1=spatial.co2.nodes,
                bus2=spatial.nodes,
                bus3="co2 atmosphere",
                carrier="cement emission CC",
                p_nom_extendable=True,
                capital_cost=costs.at["cement carbon capture retrofit", "capital_cost"],
                efficiency=capture_rate,
                efficiency2=-electricity_input,
                efficiency3=1 - capture_rate,
                lifetime=costs.at["cement carbon capture retrofit", "lifetime"],
            )
        n.add(
            "Link",
            spatial.cement.nodes,
            suffix=" emission",
            bus0=spatial.cement.nodes + " emission",
            bus1="co2 atmosphere",
            carrier="cement emission",
            p_nom=np.inf,
            efficiency=1,
        )


def add_aviation(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_weighted_energy_totals: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
) -> None:
    logger.info("Add aviation")

    nodes = spatial.nodes
    nhours = n.snapshot_weightings.generators.sum()

    demand_factor = options["aviation_demand_factor"]
    if demand_factor != 1:
        logger.warning(
            f"Changing aviation demand by {demand_factor * 100 - 100:+.2f}%."
        )

    all_aviation = ["total international aviation", "total domestic aviation"]

    p_set = (
        demand_factor
        * pop_weighted_energy_totals.loc[nodes, all_aviation].sum(axis=1)
        * 1e6
        / nhours
    ).rename(lambda x: x + " kerosene for aviation")

    if not options["regional_oil_demand"]:
        p_set = p_set.sum()

    n.add(
        "Bus",
        spatial.oil.kerosene,
        location=spatial.oil.demand_locations,
        carrier="kerosene for aviation",
        unit="MWh_LHV",
    )

    n.add(
        "Load",
        spatial.oil.kerosene,
        bus=spatial.oil.kerosene,
        carrier="kerosene for aviation",
        p_set=p_set,
    )

    n.add(
        "Link",
        spatial.oil.kerosene,
        bus0=spatial.oil.nodes,
        bus1=spatial.oil.kerosene,
        bus2="co2 atmosphere",
        carrier="kerosene for aviation",
        p_nom=np.inf,
        efficiency2=costs.at["oil", "CO2 intensity"],
    )

    if options["methanol"]["methanol_to_kerosene"]:
        tech = "methanol-to-kerosene"

        logger.info(f"Adding {tech}.")

        capital_cost = costs.at[tech, "capital_cost"] / costs.at[tech, "methanol-input"]

        n.add(
            "Link",
            spatial.h2.locations,
            suffix=f" {tech}",
            carrier=tech,
            capital_cost=capital_cost,
            marginal_cost=costs.at[tech, "VOM"] / costs.at[tech, "methanol-input"],
            bus0=spatial.methanol.nodes,
            bus1=spatial.oil.kerosene,
            bus2=spatial.h2.nodes,
            bus3="co2 atmosphere",
            efficiency=1 / costs.at[tech, "methanol-input"],
            efficiency2=-costs.at[tech, "hydrogen-input"]
            / costs.at[tech, "methanol-input"],
            efficiency3=costs.at["oil", "CO2 intensity"]
            / costs.at[tech, "methanol-input"],
            p_nom_extendable=True,
            lifetime=costs.at[tech, "lifetime"],
        )


def add_shipping(
    n: pypsa.Network,
    costs: pd.DataFrame,
    shipping_demand_file: str,
    pop_weighted_energy_totals: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    current_horizon: int,
) -> None:
    """
    Add shipping demand supplied by hydrogen, methanol, oil and LNG.

    Each fuel covers an exogenous share of the demand. The fuels listed in
    `shipping_endogenous` instead compete for the demand that the shares of
    the other fuels leave uncovered. This demand is in oil-equivalent energy
    and each competing fuel supplies a constant output over the year.
    """
    logger.info("Add shipping")

    nodes = spatial.nodes
    nhours = n.snapshot_weightings.generators.sum()
    nyears = nhours / 8760

    endogenous = options["shipping_endogenous"]
    share = {
        fuel: 0 if fuel in endogenous else get(shares, current_horizon)
        for fuel, shares in {
            "hydrogen": options["shipping_hydrogen_share"],
            "methanol": options["shipping_methanol_share"],
            "oil": options["shipping_oil_share"],
            "lng": options["shipping_lng_share"],
        }.items()
    }

    total_share = sum(share.values())
    if endogenous and total_share >= 1:
        logger.info("Exogenous shipping shares leave no demand to optimise.")
        endogenous = []
    elif not endogenous and total_share != 1:
        logger.warning(
            f"Total shipping shares sum up to {total_share:.2%}, corresponding to increased or decreased demand assumptions."
        )

    domestic_navigation = pop_weighted_energy_totals.loc[
        nodes, ["total domestic navigation"]
    ].squeeze()
    international_navigation = (
        pd.read_csv(shipping_demand_file, index_col=0).squeeze(axis=1) * nyears
    )
    all_navigation = domestic_navigation + international_navigation
    p_set = all_navigation * 1e6 / nhours

    # fuel demand per oil-equivalent demand
    oil_efficiency = options["shipping_oil_efficiency"]
    # hydrogen input per liquefied hydrogen
    h2_input = costs.at["H2 liquefaction", "hydrogen-input"]
    fuel_demand = {
        "hydrogen": oil_efficiency * h2_input / costs.at["fuel cell", "efficiency"],
        "methanol": oil_efficiency / options["shipping_methanol_efficiency"],
        "oil": 1.0,
        "lng": oil_efficiency / options["shipping_lng_efficiency"],
    }

    # unburnt methane with 50 MJ/kg counts as CO2 equivalent
    slip = options["shipping_lng_methane_slip"]
    lng_co2_intensity = (1 - slip) * costs.at["gas", "CO2 intensity"]
    lng_co2_intensity += slip * 3.6 / 50 * options["shipping_methane_gwp100"]

    # links for hydrogen and LNG include the liquefaction
    supply = {
        "hydrogen": dict(
            bus0=nodes + " H2",
            bus2=nodes,
            carrier="shipping hydrogen",
            efficiency2=-costs.at["H2 liquefaction", "electricity-input"] / h2_input,
            capital_cost=costs.at["H2 liquefaction", "capital_cost"] / h2_input,
        ),
        "methanol": dict(
            bus0=spatial.methanol.nodes,
            bus2="co2 atmosphere",
            carrier="shipping methanol",
            efficiency2=costs.at["methanolisation", "carbondioxide-input"],
        ),
        "oil": dict(
            bus0=spatial.oil.nodes,
            bus2="co2 atmosphere",
            carrier="shipping oil",
            efficiency2=costs.at["oil", "CO2 intensity"],
        ),
        "lng": dict(
            bus0=spatial.gas.df.loc[nodes, "nodes"].values,
            bus2="co2 atmosphere",
            bus3=nodes,
            carrier="shipping LNG",
            efficiency2=lng_co2_intensity,
            efficiency3=-costs.at["CH4 liquefaction", "electricity-input"],
            capital_cost=costs.at["CH4 liquefaction", "capital_cost"],
        ),
    }

    # demand buses and their locations for fuels with exogenous shares
    demand = {
        "hydrogen": (nodes + " shipping hydrogen", nodes),
        "methanol": (spatial.methanol.shipping, spatial.methanol.demand_locations),
        "oil": (spatial.oil.shipping, spatial.oil.demand_locations),
        "lng": (nodes + " shipping LNG", nodes),
    }

    if endogenous:
        n.add(
            "Bus",
            nodes + " shipping",
            location=nodes,
            carrier="shipping",
            unit="MWh_LHV",
        )

        n.add(
            "Load",
            nodes + " shipping",
            bus=nodes + " shipping",
            carrier="shipping",
            p_set=(1 - total_share) * p_set.rename(lambda x: x + " shipping"),
        )

    for fuel, link in supply.items():
        carrier = link["carrier"]

        if fuel in endogenous:
            n.add(
                "Link",
                nodes + " " + carrier,
                bus1=nodes + " shipping",
                p_nom_extendable=True,
                p_min_pu=1,
                efficiency=1 / fuel_demand[fuel],
                **link,
            )

        elif share[fuel]:
            buses, locations = demand[fuel]

            p_set_fuel = share[fuel] * fuel_demand[fuel] * p_set
            p_set_fuel = p_set_fuel.rename(lambda x: f"{x} {carrier}")
            if len(buses) < len(nodes):
                p_set_fuel = p_set_fuel.sum()

            n.add(
                "Bus",
                buses,
                location=locations,
                carrier=carrier,
                unit="MWh_LHV",
            )

            n.add(
                "Load",
                buses,
                bus=buses,
                carrier=carrier,
                p_set=p_set_fuel,
            )

            if "capital_cost" in link:
                capacity = dict(p_nom_extendable=True)
            else:
                capacity = dict(p_nom=np.inf)

            n.add(
                "Link",
                buses,
                bus1=buses,
                **capacity,
                **link,
            )


def add_waste_heat(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    cf_industry: dict,
) -> None:
    """
    Add industrial waste heat utilization capabilities to district heating systems.

    Modifies the network by adding waste heat outputs from various industrial processes
    to urban central heating systems. The amount of waste heat that can be utilized
    is controlled by efficiency parameters and option flags.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing technology cost and efficiency parameters,
        particularly for methanolisation process
    options : dict
        Configuration dictionary containing boolean flags for different waste heat sources:
        - use_fischer_tropsch_waste_heat
        - use_methanation_waste_heat
        - use_haber_bosch_waste_heat
        - use_methanolisation_waste_heat
        - use_electrolysis_waste_heat
        - use_fuel_cell_waste_heat
    cf_industry : dict
        Dictionary containing conversion factors for industrial processes, including:
        - MWh_H2_per_tNH3_electrolysis
        - MWh_elec_per_tNH3_electrolysis
        - MWh_NH3_per_tNH3

    Returns
    -------
    None
        Modifies the network object in-place by adding waste heat connections

    Notes
    -----
    - Waste heat is only added to buses with carrier "urban central heat"
    - Default efficiency values (like 0.95 for Fischer-Tropsch) might need
      to be moved to configuration
    - The modification adds additional output buses (bus2, bus3, or bus4) to
      existing links representing industrial processes
    """
    logger.info("Add possibility to use industrial waste heat in district heating")

    # AC buses with district heating
    urban_central = n.buses.index[n.buses.carrier == "urban central heat"]
    if not urban_central.empty:
        urban_central = urban_central.str[: -len(" urban central heat")]

        link_carriers = n.links.carrier.unique()

        # Fischer-Tropsch waste heat
        if (
            options["use_fischer_tropsch_waste_heat"]
            and "Fischer-Tropsch" in link_carriers
        ):
            n.links.loc[urban_central + " Fischer-Tropsch", "bus3"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " Fischer-Tropsch", "efficiency3"] = (
                0.95 - n.links.loc[urban_central + " Fischer-Tropsch", "efficiency"]
            ) * options["use_fischer_tropsch_waste_heat"]

        # Sabatier process waste heat
        if options["use_methanation_waste_heat"] and "Sabatier" in link_carriers:
            n.links.loc[urban_central + " Sabatier", "bus3"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " Sabatier", "efficiency3"] = (
                0.95 - n.links.loc[urban_central + " Sabatier", "efficiency"]
            ) * options["use_methanation_waste_heat"]

        # Haber-Bosch process waste heat
        if options["use_haber_bosch_waste_heat"] and "Haber-Bosch" in link_carriers:
            n.links.loc[urban_central + " Haber-Bosch", "bus3"] = (
                urban_central + " urban central heat"
            )
            total_energy_input = (
                cf_industry["MWh_H2_per_tNH3_electrolysis"]
                + cf_industry["MWh_elec_per_tNH3_electrolysis"]
            ) / cf_industry["MWh_NH3_per_tNH3"]
            electricity_input = (
                cf_industry["MWh_elec_per_tNH3_electrolysis"]
                / cf_industry["MWh_NH3_per_tNH3"]
            )
            n.links.loc[urban_central + " Haber-Bosch", "efficiency3"] = (
                0.15 * total_energy_input / electricity_input
            ) * options["use_haber_bosch_waste_heat"]

        # Methanolisation waste heat
        if (
            options["use_methanolisation_waste_heat"]
            and "methanolisation" in link_carriers
        ):
            n.links.loc[urban_central + " methanolisation", "bus4"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " methanolisation", "efficiency4"] = (
                costs.at["methanolisation", "heat-output"]
                / costs.at["methanolisation", "hydrogen-input"]
            ) * options["use_methanolisation_waste_heat"]

        # Electrolysis waste heat
        if (
            options["use_electrolysis_waste_heat"]
            and "H2 Electrolysis" in link_carriers
        ):
            n.links.loc[urban_central + " H2 Electrolysis", "bus2"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " H2 Electrolysis", "efficiency2"] = (
                0.84 - n.links.loc[urban_central + " H2 Electrolysis", "efficiency"]
            ) * options["use_electrolysis_waste_heat"]

        # Fuel cell waste heat
        if options["use_fuel_cell_waste_heat"] and "H2 Fuel Cell" in link_carriers:
            n.links.loc[urban_central + " H2 Fuel Cell", "bus2"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " H2 Fuel Cell", "efficiency2"] = (
                0.95 - n.links.loc[urban_central + " H2 Fuel Cell", "efficiency"]
            ) * options["use_fuel_cell_waste_heat"]


def add_agriculture(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_weighted_energy_totals: pd.DataFrame,
    current_horizon: int,
    options: dict,
    spatial: SimpleNamespace,
) -> None:
    """
    Add agriculture, forestry and fishing sector loads to the network.

    Creates electrical loads, heat loads, and machinery-related components (both electric
    and oil-based) for the agricultural sector, distributed according to population weights.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing cost parameters, must include 'oil' index with 'CO2 intensity'
    pop_weighted_energy_totals : pd.DataFrame
        Energy totals weighted by population, must include columns:
        ['total agriculture electricity', 'total agriculture heat',
         'total agriculture machinery']
    current_horizon : int
        Year for which to get time-dependent parameters
    options : dict
        Configuration dictionary containing:
        - agriculture_machinery_electric_share: float or dict
        - agriculture_machinery_oil_share: float or dict
        - agriculture_machinery_fuel_efficiency: float
        - agriculture_machinery_electric_efficiency: float
        - regional_oil_demand: bool
    spatial : SimpleNamespace
        Namespace containing spatial definitions, must include:
        - oil.agriculture_machinery
        - oil.demand_locations
        - oil.nodes

    Returns
    -------
    None
        Modifies the network object in-place by adding loads and components

    Notes
    -----
    The function adds three types of loads:
    1. Agricultural electricity consumption
    2. Agricultural heat demand
    3. Agricultural machinery energy demand (split between electricity and oil)
    """
    logger.info("Add agriculture, forestry and fishing sector.")

    nodes = spatial.nodes
    nhours = n.snapshot_weightings.generators.sum()

    # electricity
    n.add(
        "Load",
        nodes,
        suffix=" agriculture electricity",
        bus=nodes,
        carrier="agriculture electricity",
        p_set=pop_weighted_energy_totals.loc[nodes, "total agriculture electricity"]
        * 1e6
        / nhours,
    )

    # heat
    n.add(
        "Load",
        nodes,
        suffix=" agriculture heat",
        bus=nodes + " services rural heat",
        carrier="agriculture heat",
        p_set=pop_weighted_energy_totals.loc[nodes, "total agriculture heat"]
        * 1e6
        / nhours,
    )

    # machinery

    electric_share = get(
        options["agriculture_machinery_electric_share"], current_horizon
    )
    oil_share = get(options["agriculture_machinery_oil_share"], current_horizon)

    total_share = electric_share + oil_share
    if total_share != 1:
        logger.warning(
            f"Total agriculture machinery shares sum up to {total_share:.2%}, corresponding to increased or decreased demand assumptions."
        )

    machinery_nodal_energy = (
        pop_weighted_energy_totals.loc[nodes, "total agriculture machinery"] * 1e6
    )

    if electric_share > 0:
        efficiency_gain = (
            options["agriculture_machinery_fuel_efficiency"]
            / options["agriculture_machinery_electric_efficiency"]
        )

        n.add(
            "Load",
            nodes,
            suffix=" agriculture machinery electric",
            bus=nodes,
            carrier="agriculture machinery electric",
            p_set=electric_share / efficiency_gain * machinery_nodal_energy / nhours,
        )

    if oil_share > 0:
        p_set = (
            oil_share
            * machinery_nodal_energy.rename(lambda x: x + " agriculture machinery oil")
            / nhours
        )

        if not options["regional_oil_demand"]:
            p_set = p_set.sum()

        n.add(
            "Bus",
            spatial.oil.agriculture_machinery,
            location=spatial.oil.demand_locations,
            carrier="agriculture machinery oil",
            unit="MWh_LHV",
        )

        n.add(
            "Load",
            spatial.oil.agriculture_machinery,
            bus=spatial.oil.agriculture_machinery,
            carrier="agriculture machinery oil",
            p_set=p_set,
        )

        n.add(
            "Link",
            spatial.oil.agriculture_machinery,
            bus0=spatial.oil.nodes,
            bus1=spatial.oil.agriculture_machinery,
            bus2="co2 atmosphere",
            carrier="agriculture machinery oil",
            p_nom=np.inf,
            efficiency2=costs.at["oil", "CO2 intensity"],
        )


def decentral(n: pypsa.Network) -> None:
    """
    Removes the electricity transmission system.
    """
    n.lines.drop(n.lines.index, inplace=True)
    n.links.drop(n.links.index[n.links.carrier.isin(["DC", "B2B"])], inplace=True)


def remove_h2_network(n: pypsa.Network) -> None:
    n.links.drop(
        n.links.index[n.links.carrier.str.contains("H2 pipeline")], inplace=True
    )

    if "EU H2 Store" in n.stores.index:
        n.stores.drop("EU H2 Store", inplace=True)


def _sum_keep_na(s: pd.Series) -> float:
    """
    Sum keeping all-NaN groups as NaN instead of collapsing them to 0.

    """
    return s.sum(min_count=1)


aggregate_dict = {
    "p_nom": pd.Series.sum,
    "s_nom": pd.Series.sum,
    "v_nom": "max",
    "v_mag_pu_max": "min",
    "v_mag_pu_min": "max",
    "p_nom_max": pd.Series.sum,
    "s_nom_max": pd.Series.sum,
    "p_nom_min": pd.Series.sum,
    "s_nom_min": pd.Series.sum,
    "v_ang_min": "max",
    "v_ang_max": "min",
    "terrain_factor": "mean",
    "num_parallel": "sum",
    "p_set": _sum_keep_na,
    "e_initial": "sum",
    "e_nom": pd.Series.sum,
    "e_nom_max": pd.Series.sum,
    "e_nom_min": pd.Series.sum,
    "state_of_charge_initial": "sum",
    "state_of_charge_set": _sum_keep_na,
    "inflow": "sum",
    "p_max_pu": "first",
    "x": "mean",
    "y": "mean",
}


def cluster_heat_buses(n: pypsa.Network) -> None:
    """
    Cluster residential and service heat buses to one representative bus.

    This can be done to save memory and speed up optimisation
    """

    def define_clustering(attributes: pd.Index, aggregate_dict: dict) -> dict:
        """
        Define how attributes should be clustered.
        Input:
            attributes    : pd.Index()
            aggregate_dict: dictionary (key: name of attribute, value
                                        clustering method)

        Returns:
            agg           : clustering dictionary
        """
        keys = attributes.intersection(aggregate_dict.keys())
        agg = dict(
            zip(
                attributes.difference(keys),
                ["first"] * len(df.columns.difference(keys)),
            )
        )
        for key in keys:
            agg[key] = aggregate_dict[key]
        return agg

    logger.info("Cluster residential and service heat buses.")
    components = ["Bus", "Carrier", "Generator", "Link", "Load", "Store"]

    for c in n.components[components]:
        if c.static.empty:
            continue
        df = c.static
        cols = df.columns[
            df.columns.str.contains("bus")
            | (df.columns == "carrier")
            | (df.columns == "nice_name")
        ]

        # rename columns and index
        df[cols] = df[cols].apply(
            lambda x: x.str.replace("residential ", "").str.replace("services ", ""),
            axis=1,
        )
        df = df.rename(
            index=lambda x: x.replace("residential ", "").replace("services ", "")
        )

        # cluster heat nodes
        # static dataframe
        agg = define_clustering(df.columns, aggregate_dict)
        df = df.groupby(level=0).agg(agg)
        # time-varying data
        pnl = c.dynamic
        agg = define_clustering(pd.Index(pnl.keys()), aggregate_dict)
        for k in pnl:

            def renamer(s: str) -> str:
                return s.replace("residential ", "").replace("services ", "")

            pnl[k] = pnl[k].T.groupby(renamer).agg(agg[k]).T

        # remove unclustered assets of service/residential
        to_drop = c.static.index.difference(df.index)
        n.remove(c.name, to_drop)
        # add clustered assets
        to_add = df.index.difference(c.static.index)
        n.add(c.name, df.loc[to_add].index, **df.loc[to_add])


def set_temporal_aggregation(n, temporal, snapshot_weightings):
    """
    Aggregate time-varying data according to `clustering.temporal` config.
    """
    resolution = get_temporal_resolution(temporal)
    if resolution is None:
        logger.info("No temporal aggregation. Using native resolution.")
        return n
    method, value = resolution
    if method == "representative":
        logger.info("Use every %s snapshot as representative", value)
        n.set_snapshots(n.snapshots[::value])
        n.snapshot_weightings *= value
        return n
    else:
        # Averaging and segmentation use the precomputed snapshot weightings
        snapshot_weightings = pd.read_csv(
            snapshot_weightings, index_col=0, parse_dates=True
        )

        # Define a series used for aggregation, mapping each hour in
        # n.snapshots to the closest previous timestep in
        # snapshot_weightings.index
        aggregation_map = (
            pd.Series(
                snapshot_weightings.index.get_indexer(n.snapshots), index=n.snapshots
            )
            .replace(-1, np.nan)
            .ffill()
            .astype(int)
            .map(lambda i: snapshot_weightings.index[i])
        )

        m = n.copy(snapshots=[])
        m.set_snapshots(snapshot_weightings.index)
        m.snapshot_weightings = snapshot_weightings

        # Aggregation all time-varying data.
        for c in n.components:
            pnl = getattr(m, c.list_name + "_t")
            for k, df in c.dynamic.items():
                if not df.empty:
                    if c.list_name == "stores" and k == "e_max_pu":
                        pnl[k] = df.groupby(aggregation_map).min()
                    elif c.list_name == "stores" and k == "e_min_pu":
                        pnl[k] = df.groupby(aggregation_map).max()
                    else:
                        pnl[k] = df.groupby(aggregation_map).mean()

        return m


def lossy_bidirectional_links(
    n: pypsa.Network, carrier: str, efficiencies: dict | None = None
) -> None:
    """Split bidirectional links into two unidirectional links to include transmission losses."""
    efficiencies = efficiencies or {}

    carrier_i = n.links.query("carrier == @carrier").index

    if all((v == 1.0) for v in efficiencies.values()) or carrier_i.empty:
        return

    efficiency_static = efficiencies.get("efficiency_static", 1)
    efficiency_per_1000km = efficiencies.get("efficiency_per_1000km", 1)
    compression_per_1000km = efficiencies.get("compression_per_1000km", 0)

    logger.info(
        f"Specified losses for {carrier} transmission "
        f"(static: {efficiency_static}, per 1000km: {efficiency_per_1000km}, compression per 1000km: {compression_per_1000km}). "
        "Splitting bidirectional links."
    )

    n.links.loc[carrier_i, "p_min_pu"] = 0
    n.links.loc[carrier_i, "efficiency"] = (
        efficiency_static
        * efficiency_per_1000km ** (n.links.loc[carrier_i, "length"] / 1e3)
    )
    rev_links = (
        n.links.loc[carrier_i].copy().rename({"bus0": "bus1", "bus1": "bus0"}, axis=1)
    )
    rev_links["length_original"] = rev_links["length"]
    rev_links["capital_cost"] = 0
    rev_links["length"] = 0
    rev_links["reversed"] = True
    rev_links.index = rev_links.index.map(lambda x: x + "-reversed")

    n.links["reversed"] = n.links.get("reversed", False)
    n.links = pd.concat([n.links, rev_links], sort=False)
    n.links["length_original"] = n.links["length_original"].fillna(n.links.length)

    # do compression losses after concatenation to take electricity consumption at bus0 in either direction
    carrier_i = n.links.query("carrier == @carrier").index
    if compression_per_1000km > 0:
        n.links.loc[carrier_i, "bus2"] = n.links.loc[carrier_i, "bus0"].map(
            n.buses.location
        )  # electricity
        n.links.loc[carrier_i, "efficiency2"] = (
            -compression_per_1000km * n.links.loc[carrier_i, "length_original"] / 1e3
        )


def add_enhanced_geothermal(
    n,
    costs,
    costs_config,
    egs_potentials,
    egs_overlap,
    egs_config,
    spatial,
    egs_capacity_factors=None,
):
    """
    Add Enhanced Geothermal System (EGS) potential to the network model.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    egs_potentials : str
        Path to CSV file containing EGS potential data.
    egs_overlap : str
        Path to CSV file defining overlap between gridded geothermal potential
        estimation and bus regions.
    costs : pd.DataFrame
        Technology cost assumptions including fields for lifetime, FOM, investment,
        and efficiency parameters.
    egs_config : dict
        Configuration for enhanced geothermal systems with keys:
        - var_cf : bool
            Whether to use time-varying capacity factors
        - flexible : bool
            Whether to add flexible operation using geothermal reservoir
        - max_hours : float
            Maximum hours of storage if flexible
        - max_boost : float
            Maximum power boost factor if flexible
    costs_config : dict
        General cost configuration containing:
        - fill_values : dict
            With key 'discount rate' for financial calculations
    spatial : SimpleNamespace
        Configuration options containing at least:
            - geothermal_heat.df: DataFrame with geothermal_heat network nodes
    egs_capacity_factors : str, optional
        Path to CSV file with time-varying capacity factors.
        Required if egs_config['var_cf'] is True.

    Returns
    -------
    None
        Modifies the network object in-place by adding EGS components.

    Notes
    -----
    Implements EGS with 2020 CAPEX from Aghahosseini et al 2021.
    The function adds various components to the network:
    - Geothermal heat generators and buses
    - Organic Rankine Cycle links for electricity generation
    - District heating links if urban central heat exists
    - Optional storage units for flexible operation
    """
    if len(spatial.geothermal_heat.nodes) > 1:
        logger.warning(
            "'add_enhanced_geothermal' not implemented for multiple geothermal nodes."
        )
    logger.info(
        "[EGS] implemented with 2020 CAPEX from Aghahosseini et al 2021: 'From hot rock to...'."
    )
    logger.info(
        "[EGS] Recommended usage scales CAPEX to future cost expectations using config 'adjustments'."
    )
    logger.info("[EGS] During this the relevant carriers are:")
    logger.info("[EGS] drilling part -> 'geothermal heat'")
    logger.info(
        "[EGS] electricity generation part -> 'geothermal organic rankine cycle'"
    )
    logger.info("[EGS] district heat distribution part -> 'geothermal district heat'")

    # matrix defining the overlap between gridded geothermal potential estimation, and bus regions
    overlap = pd.read_csv(egs_overlap, index_col=0)
    overlap.columns = overlap.columns.astype(int)
    egs_potentials = pd.read_csv(egs_potentials, index_col=0)

    Nyears = n.snapshot_weightings.generators.sum() / 8760
    dr = costs_config["fill_values"]["discount rate"]
    lt = costs.at["geothermal", "lifetime"]
    FOM = costs.at["geothermal", "FOM"] / 100

    egs_annuity = pypsa.costs.annuity(dr, lt)

    # under egs optimism, the expected cost reductions also cover costs for ORC
    # hence, the ORC costs are no longer taken from technology-data
    orc_capex = costs.at["organic rankine cycle", "investment"]

    # cost for ORC is subtracted, as it is already included in the geothermal cost.
    # The orc cost are attributed to a separate link representing the ORC.
    # also capital_cost conversion Euro/kW -> Euro/MW

    egs_potentials["capital_cost"] = (
        (egs_annuity + FOM / (1.0 + FOM))
        * (egs_potentials["CAPEX"] * 1e3 - orc_capex)
        * Nyears
    )

    assert (egs_potentials["capital_cost"] > 0).all(), (
        "Error in EGS cost, negative values found."
    )

    orc_annuity = pypsa.costs.annuity(dr, costs.at["organic rankine cycle", "lifetime"])
    orc_capital_cost = (orc_annuity + FOM / (1 + FOM)) * orc_capex * Nyears

    efficiency_orc = costs.at["organic rankine cycle", "electricity-input"]
    efficiency_dh = costs.at["geothermal", "district heat-input"]

    # p_nom_max conversion GW -> MW
    egs_potentials["p_nom_max"] = egs_potentials["p_nom_max"] * 1000.0

    # not using add_carrier_buses, as we are not interested in a Store
    n.add("Carrier", "geothermal heat")

    n.add(
        "Bus",
        spatial.geothermal_heat.nodes,
        carrier="geothermal heat",
        unit="MWh_th",
    )

    n.add(
        "Generator",
        spatial.geothermal_heat.nodes,
        bus=spatial.geothermal_heat.nodes,
        carrier="geothermal heat",
        p_nom=np.inf,
    )

    if egs_config["var_cf"]:
        efficiency = pd.read_csv(egs_capacity_factors, parse_dates=True, index_col=0)
        logger.info("Adding Enhanced Geothermal with time-varying capacity factors.")
    else:
        efficiency = 1.0

    # if urban central heat exists, adds geothermal as CHP
    as_chp = "urban central heat" in n.loads.carrier.unique()

    if as_chp:
        logger.info("Adding EGS as Combined Heat and Power.")

    else:
        logger.info("Adding EGS for Electricity Only.")

    for bus, bus_overlap in overlap.iterrows():
        if not bus_overlap.sum():
            continue

        overlap = bus_overlap.loc[bus_overlap > 0.0]
        bus_egs = egs_potentials.loc[overlap.index]

        if not len(bus_egs):
            continue

        bus_egs["p_nom_max"] = bus_egs["p_nom_max"].multiply(bus_overlap)
        bus_egs = bus_egs.loc[bus_egs.p_nom_max > 0.0]

        appendix = " " + pd.Index(np.arange(len(bus_egs)).astype(str))

        # add surface bus
        n.add(
            "Bus",
            pd.Index([f"{bus} geothermal heat surface"]),
            location=bus,
            unit="MWh_th",
            carrier="geothermal heat",
        )

        bus_egs.index = np.arange(len(bus_egs)).astype(str)
        well_name = f"{bus} enhanced geothermal" + appendix

        if egs_config["var_cf"]:
            bus_eta = pd.concat(
                (efficiency[bus].rename(idx) for idx in well_name),
                axis=1,
            ).loc[n.snapshots]
        else:
            bus_eta = efficiency

        p_nom_max = bus_egs["p_nom_max"]
        capital_cost = bus_egs["capital_cost"]
        bus1 = pd.Series(f"{bus} geothermal heat surface", well_name)

        # adding geothermal wells as multiple generators to represent supply curve
        n.add(
            "Link",
            well_name,
            bus0=spatial.geothermal_heat.nodes,
            bus1=bus1,
            carrier="geothermal heat",
            p_nom_extendable=True,
            p_nom_max=p_nom_max.set_axis(well_name) / efficiency_orc,
            capital_cost=capital_cost.set_axis(well_name) * efficiency_orc,
            efficiency=bus_eta,
            lifetime=costs.at["geothermal", "lifetime"],
        )

        # adding Organic Rankine Cycle as a single link
        n.add(
            "Link",
            bus + " geothermal organic rankine cycle",
            bus0=f"{bus} geothermal heat surface",
            bus1=bus,
            p_nom_extendable=True,
            carrier="geothermal organic rankine cycle",
            capital_cost=orc_capital_cost * efficiency_orc,
            efficiency=efficiency_orc,
            lifetime=costs.at["organic rankine cycle", "lifetime"],
        )

        if as_chp and bus + " urban central heat" in n.buses.index:
            n.add(
                "Link",
                bus + " geothermal heat district heat",
                bus0=f"{bus} geothermal heat surface",
                bus1=bus + " urban central heat",
                carrier="geothermal district heat",
                capital_cost=orc_capital_cost
                * efficiency_orc
                * costs.at["geothermal", "district heat surcharge"]
                / 100.0,
                efficiency=efficiency_dh,
                p_nom_extendable=True,
                lifetime=costs.at["geothermal", "lifetime"],
            )

        if egs_config["flexible"]:
            # this StorageUnit represents flexible operation using the geothermal reservoir.
            # Hence, it is counter-intuitive to install it at the surface bus,
            # this is however the more lean and computationally efficient solution.

            max_hours = egs_config["max_hours"]
            boost = egs_config["max_boost"]

            n.add(
                "StorageUnit",
                bus + " geothermal reservoir",
                bus=f"{bus} geothermal heat surface",
                carrier="geothermal heat",
                p_nom_extendable=True,
                p_max_pu=boost,
                max_hours=max_hours,
                cyclic_state_of_charge=True,
            )


def add_import_options(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    gas_input_nodes: pd.DataFrame,
) -> None:
    """
    Add green energy import options.

    Parameters
    ----------
    n : pypsa.Network
    costs : pd.DataFrame
    options : dict
        Options from snakemake.params["sector"].
    spatial : SimpleNamespace
        Configuration options containing spatial information on methanol, oil, gas and ammonia nodes
    gas_input_nodes : pd.DataFrame
        Locations of gas input nodes split by LNG and pipeline.
    """

    import_config = options["imports"]
    import_options = import_config["price"]
    logger.info(f"Adding import options:\n{pd.Series(import_options)}")

    if "methanol" in import_options:
        co2_intensity = costs.at["methanolisation", "carbondioxide-input"]

        n.add(
            "Link",
            spatial.methanol.nodes,
            suffix=" import",
            carrier="import methanol",
            bus0="co2 atmosphere",
            bus1=spatial.methanol.nodes,
            efficiency=1 / co2_intensity,
            marginal_cost=import_options["methanol"] / co2_intensity,
            p_nom=1e7,
        )

    if "oil" in import_options:
        co2_intensity = costs.at["oil", "CO2 intensity"]

        n.add(
            "Link",
            spatial.oil.nodes,
            suffix=" import",
            carrier="import oil",
            bus0="co2 atmosphere",
            bus1=spatial.oil.nodes,
            efficiency=1 / co2_intensity,
            marginal_cost=import_options["oil"] / co2_intensity,
            p_nom=1e7,
        )

    if "gas" in import_options:
        co2_intensity = costs.at["gas", "CO2 intensity"]

        p_nom = gas_input_nodes["lng"].dropna()
        p_nom.rename(lambda x: x + " gas", inplace=True)  #
        if len(spatial.gas.nodes) == 1:
            p_nom = p_nom.sum()
            nodes = spatial.gas.nodes
        else:
            nodes = p_nom.index

        n.add(
            "Link",
            nodes,
            suffix=" import",
            carrier="import gas",
            bus0="co2 atmosphere",
            bus1=nodes,
            efficiency=1 / co2_intensity,
            marginal_cost=import_options["gas"] / co2_intensity,
            p_nom=p_nom / co2_intensity,
        )

    if "NH3" in import_options:
        if options["ammonia"]:
            n.add(
                "Generator",
                spatial.ammonia.nodes,
                suffix=" import",
                bus=spatial.ammonia.nodes,
                carrier="import NH3",
                p_nom=1e7,
                marginal_cost=import_options["NH3"],
            )

        else:
            logger.warning(
                "Skipping specified ammonia imports because ammonia carrier is not present."
            )

    if "H2" in import_options:
        p_nom = gas_input_nodes["pipeline"].dropna()
        p_nom.rename(lambda x: x + " H2", inplace=True)

        n.add(
            "Generator",
            p_nom.index,
            suffix=" import",
            bus=p_nom.index,
            carrier="import H2",
            p_nom=p_nom,
            marginal_cost=import_options["H2"],
        )


def main(
    n: pypsa.Network,
    inputs,
    params,
    costs: pd.DataFrame,
    nyears: float,
    current_horizon: int,
) -> None:
    logger.info("Adding sector components")
    foresight = params.foresight

    options = params.sector
    cf_industry = params.industry

    pop_layout = pd.read_csv(inputs.clustered_pop_layout, index_col=0)

    pop_weighted_energy_totals = (
        pd.read_csv(inputs["pop_weighted_energy_totals"], index_col=0) * nyears
    )

    if options["heating"]:
        pop_weighted_heat_totals = (
            pd.read_csv(inputs["pop_weighted_heat_totals"], index_col=0) * nyears
        )
        pop_weighted_energy_totals.update(pop_weighted_heat_totals)

    fn = inputs.gas_input_nodes_simplified
    gas_input_nodes = pd.read_csv(fn, index_col=0) if fn else None

    fn = inputs.heating_efficiencies
    year = int(params["energy_totals_year"])
    heating_efficiencies = pd.read_csv(fn, index_col=[1, 0]).loc[year]

    spatial = define_spatial(pop_layout.index, options)

    corridors = read_transport_corridors(
        inputs.transmission_candidates,
        params.lines["length_factor"],
        options["transport_corridors"],
    )

    if foresight in ["myopic", "perfect"]:
        for carrier in params.existing_capacities["conventional_carriers"]:
            add_carrier_buses(
                n=n,
                carrier=carrier,
                costs=costs,
                spatial=spatial,
                options=options,
                cf_industry=cf_industry,
            )

    add_eu_bus(n)

    emission_prices = params.costs["emission_prices"]
    co2_price = (
        get(emission_prices["co2"], current_horizon)
        if emission_prices["enable"]
        else 0.0
    )
    add_co2_tracking(
        n,
        costs,
        options,
        spatial,
        sequestration_potential_file=inputs["sequestration_potential"],
        co2_price=co2_price,
        co2_liquefaction=options["co2_network_liquefaction"],
    )

    add_generation(
        n=n,
        costs=costs,
        conventionals=options["conventional_generation"],
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
    )

    add_h2_gas_infrastructure(
        n=n,
        costs=costs,
        h2_cavern_file=inputs.h2_cavern,
        cavern_types=options["hydrogen_underground_storage_locations"],
        clustered_gas_network_file=inputs.clustered_gas_network,
        gas_input_nodes=gas_input_nodes,
        spatial=spatial,
        options=options,
        pipeline_candidates=corridors["H2"],
    )

    if options["transport"]:
        add_land_transport(
            n=n,
            costs=costs,
            transport_demand_file=inputs.transport_demand,
            transport_data_file=inputs.transport_data,
            avail_profile_file=inputs.avail_profile,
            dsm_profile_file=inputs.dsm_profile,
            temp_air_total_file=inputs.temp_air_total,
            cf_industry=cf_industry,
            options=options,
            spatial=spatial,
            current_horizon=current_horizon,
            nodes=spatial.nodes,
        )

    if options["heating"]:
        add_heat(
            n=n,
            costs=costs,
            cop_profiles_file=inputs.cop_profiles,
            direct_heat_source_utilisation_profile_file=inputs.direct_heat_source_utilisation_profiles,
            hourly_heat_demand_total_file=inputs.hourly_heat_demand_total,
            ptes_e_max_pu_file=inputs.ptes_e_max_pu_profiles,
            ates_e_nom_max=inputs.ates_potentials,
            ates_capex_as_fraction_of_geothermal_heat_source=options[
                "district_heating"
            ]["ates"]["capex_as_fraction_of_geothermal_heat_source"],
            ates_marginal_cost_charger=options["district_heating"]["ates"][
                "marginal_cost_charger"
            ],
            ates_recovery_factor=options["district_heating"]["ates"]["recovery_factor"],
            enable_ates=options["district_heating"]["ates"]["enable"],
            ptes_direct_utilisation_profile=inputs.ptes_direct_utilisation_profiles,
            district_heat_share_file=inputs.district_heat_share,
            solar_thermal_total_file=inputs.solar_thermal_total,
            retro_cost_file=inputs.retro_cost,
            floor_area_file=inputs.floor_area,
            heat_source_profile_files={
                source: inputs[source]
                for source in options["district_heating"]["limited_heat_sources"]
                if source in inputs.keys()  # noqa: SIM118
            },
            heat_dsm_profile_file=inputs.heat_dsm_profile,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            heating_efficiencies=heating_efficiencies,
            pop_layout=pop_layout,
            spatial=spatial,
            options=options,
            current_horizon=current_horizon,
        )

    if options["biomass"]:
        add_biomass(
            n=n,
            costs=costs,
            options=options,
            spatial=spatial,
            cf_industry=cf_industry,
            biomass_potentials_file=inputs.biomass_potentials,
            biomass_transport_costs_file=inputs.biomass_transport_costs,
            transport_corridors=corridors["biomass"],
            nyears=nyears,
        )

    if (
        cf_industry["waste_to_energy"]
        or cf_industry["waste_to_energy_cc"]
        or "cement" in options["endogenous_sectors"]
    ):
        add_waste(
            n=n,
            costs=costs,
            options=options,
            cf_industry=cf_industry,
            spatial=spatial,
            pop_layout=pop_layout,
            current_horizon=current_horizon,
            industrial_demand_file=inputs.industrial_demand,
            biomass_potentials_file=inputs.biomass_potentials,
            biomass_transport_costs_file=inputs.biomass_transport_costs,
            transport_corridors=corridors["biomass"],
            nyears=nyears,
        )

    if options["ammonia"]:
        add_ammonia(n, costs, spatial, cf_industry)

    if options["methanol"]:
        add_methanol(
            n,
            costs,
            options=options,
            spatial=spatial,
            cf_industry=cf_industry,
        )

    if options["industry"]:
        add_industry(
            n=n,
            costs=costs,
            industrial_demand_file=inputs.industrial_demand,
            industrial_electricity_profiles_file=inputs.industrial_electricity_profiles,
            options=options,
            spatial=spatial,
            cf_industry=cf_industry,
            current_horizon=current_horizon,
            sector_ratios_file=inputs.industry_sector_ratios,
            industrial_production_file=inputs.industrial_production,
        )

    if options["shipping"]:
        add_shipping(
            n=n,
            costs=costs,
            shipping_demand_file=inputs.shipping_demand,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            options=options,
            spatial=spatial,
            current_horizon=current_horizon,
        )

    if options["aviation"]:
        add_aviation(
            n=n,
            costs=costs,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            options=options,
            spatial=spatial,
        )

    if options["heating"]:
        add_waste_heat(n, costs, options, cf_industry)

    if options["agriculture"]:
        add_agriculture(
            n,
            costs,
            pop_weighted_energy_totals,
            current_horizon,
            options,
            spatial,
        )

    if options["dac"]:
        add_dac(n, costs, spatial)

    if options["rock_weathering"]["enable"]:
        add_rock_weathering(
            n,
            costs,
            spatial,
            options,
            inputs.carbon_dioxide_removal_land_rock_weathering,
        )

    if options["biochar"]["enable"]:
        add_biochar(
            n, costs, spatial, options, inputs.carbon_dioxide_removal_land_biochar
        )

    if options["afforestation"]["enable"]:
        add_afforestation(
            n, costs, spatial, options, inputs.afforestation_potentials, nyears
        )

    if options["perennials"]["enable"]:
        add_perennials(n, costs, spatial, options, inputs.biomass_potentials)

    if not options["electricity_transmission_grid"]:
        decentral(n)

    if not options["H2_network"]:
        remove_h2_network(n)

    if options["co2_network"]:
        add_co2_network(
            n,
            costs,
            corridors["CO2"],
            co2_network_cost_factor=options["co2_network_cost_factor"],
            co2_liquefaction=options["co2_network_liquefaction"],
        )

    if options["allam_cycle_gas"]:
        add_allam_gas(n, costs, spatial=spatial)

    if options["electricity_distribution_grid"]:
        insert_electricity_distribution_grid(
            n,
            costs,
            options,
            inputs.solar_rooftop_potentials,
            params.renewable["solar"]["resource"]["dc_ac_ratio"],
        )

    if options["enhanced_geothermal"]["enable"]:
        logger.info("Adding Enhanced Geothermal Systems (EGS).")
        add_enhanced_geothermal(
            n,
            costs=costs,
            costs_config=params.costs,
            egs_potentials=inputs.egs_potentials,
            egs_overlap=inputs.egs_overlap,
            egs_config=options["enhanced_geothermal"],
            spatial=spatial,
            egs_capacity_factors=inputs.egs_capacity_factors,
        )

    if options["imports"]["enable"]:
        add_import_options(n, costs, options, spatial, gas_input_nodes)

    if options["gas_distribution_grid"]:
        insert_gas_distribution_costs(n, costs, options=options)

    if options["electricity_grid_connection"]:
        add_electricity_grid_connection(n, costs)

    for k, v in options["transmission_efficiency"].items():
        if k in options["transmission_efficiency"]["enable"]:
            lossy_bidirectional_links(n, k, v)

    # Workaround: Remove lines with conflicting (and unrealistic) properties
    # cf. https://github.com/PyPSA/pypsa-eur/issues/444
    if params.transmission_losses:
        idx = n.lines.query("num_parallel == 0").index
        logger.info(
            f"Removing {len(idx)} line(s) with properties conflicting with transmission losses functionality."
        )
        n.remove("Line", idx)

    logger.info("Completed sector components")
