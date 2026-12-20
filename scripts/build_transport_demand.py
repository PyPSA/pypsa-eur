# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Build land transport demand and electric vehicle profiles per clustered model
region.

National energy use for road and non-electric rail transport is distributed
to regions by population and converted into a distance-based demand (in units
of 100 km) using the average fuel efficiency of the car fleet, so that the
demand can later be served by drivetrains of different efficiency. The hourly
shape follows weekly traffic counts on German roads, corrected for the extra
fuel that combustion vehicles use for heating and cooling at low and high
ambient temperatures. Weekly passenger car counts also give a plugged-in
availability profile for battery electric vehicles, highest when traffic is
lowest, and a demand-side management profile requires a minimum state of
charge at a fixed hour each day. The regional number of cars and fuel
efficiency are exported alongside.
"""

import logging

import numpy as np
import pandas as pd
import pypsa
import xarray as xr

from scripts._helpers import (
    configure_logging,
    generate_periodic_profiles,
    get_snapshots,
    set_scenario_config,
)

logger = logging.getLogger(__name__)


def build_nodal_transport_data(
    fn: str, pop_layout: pd.DataFrame, year: int
) -> pd.DataFrame:
    # get numbers of car and fuel efficiency per country
    transport_data = pd.read_csv(fn, index_col=[0, 1])
    transport_data = transport_data.xs(year, level="year")

    # break number of cars down to nodal level based on population density
    nodal_transport_data = transport_data.loc[pop_layout.ct].fillna(0.0)
    nodal_transport_data.index = pop_layout.index
    # add nodal transport data for specified segments
    # avoid "efficiency" and "load factor" columns
    car_cols = transport_data.columns[
        ~transport_data.columns.str.contains("efficiency|load factor")
    ]
    nodal_transport_data[car_cols] = nodal_transport_data[car_cols].mul(
        pop_layout["fraction"], axis=0
    )
    # fill missing stats with average data
    stats = [
        "average fuel efficiency",
        "load factor Rail passenger",
        "load factor Rail freight",
        "load factor Heavy goods vehicles",
        "load factor Motor coaches, buses and trolley buses",
    ]
    for stat in stats:
        nodal_transport_data.loc[
            nodal_transport_data[stat] == 0.0,
            stat,
        ] = transport_data[stat].mean()

    return nodal_transport_data


def get_shape(
    traffic_fn: str, snapshots: pd.DatetimeIndex, nodes: pd.Index
) -> pd.DataFrame:
    """
    Returns the normalised annual traffic profile per node from weekly counts.
    """
    # averaged weekly counts from the year 2010-2015
    traffic = pd.read_csv(traffic_fn, skiprows=2, usecols=["count"]).squeeze("columns")

    # create annual profile take account time zone + summer time
    transport_shape = generate_periodic_profiles(
        dt_index=snapshots,
        nodes=nodes,
        weekly_profile=traffic.values,
    )
    transport_shape = transport_shape / transport_shape.sum()

    return transport_shape


def build_transport_demand(
    traffic_fn: str,
    airtemp_fn: str,
    nodes: pd.Index,
    nodal_transport_data: pd.DataFrame,
    snapshots: pd.DatetimeIndex,
    options: dict,
    pop_weighted_energy_totals: pd.DataFrame,
    nyears: float,
) -> pd.DataFrame:
    """
    Returns transport demand per bus in unit km driven [100 km] for the
    default (non-segmented) mode.

    National energy use for road and non-electric rail transport is converted
    into driven distance using the average passenger car fuel efficiency,
    shaped with the combined BASt traffic profile and corrected for the
    heating/cooling demand of combustion vehicles. The result carries a single
    transport type "kfz" as first column level.
    """
    transport_shape = get_shape(traffic_fn, snapshots, nodes)

    # get heating demand for correction to demand time series
    temperature = xr.open_dataarray(airtemp_fn).to_pandas()

    # correction factors for vehicle heating
    dd_ICE = transport_degree_factor(
        temperature,
        options["transport_heating_deadband_lower"],
        options["transport_heating_deadband_upper"],
        options["ICE_lower_degree_factor"],
        options["ICE_upper_degree_factor"],
    )

    # divide out the heating/cooling demand from ICE totals
    ice_correction = (transport_shape * (1 + dd_ICE)).sum() / transport_shape.sum()

    # unit TWh
    energy_totals_transport = (
        pop_weighted_energy_totals["total road"]
        + pop_weighted_energy_totals["total rail"]
        - pop_weighted_energy_totals["electricity rail"]
    )

    # average fuel efficiency in MWh/100 km
    eff = nodal_transport_data["average fuel efficiency"]

    demand = (transport_shape.multiply(energy_totals_transport) * 1e6 * nyears).divide(
        eff * ice_correction
    )

    return pd.concat([demand], keys=["kfz"], axis=1)


def build_transport_demand_segmentation(
    traffic_fn_pc: str,
    traffic_fn_ptw: str,
    traffic_fn_bus: str,
    traffic_fn_lcv: str,
    traffic_fn_hgv: str,
    nodes: pd.Index,
    nodal_transport_data: pd.DataFrame,
    snapshots: pd.DatetimeIndex,
    pop_weighted_energy_totals: pd.DataFrame,
    nyears: float,
) -> pd.DataFrame:
    """
    Returns transport demand per bus in unit km driven [100 km] for the five distinguishable motor vehicle types:
    - "pkw" - pc = passenger cars,
    - "mot" - ptw = powered two-wheelers,  # codespell:ignore mot
    - "bus" = buses/coaches,
    - "lcv" = light commercial vehicles,
    - "hgv" = heavy goods vehicles.
    """
    # get transport shape per vehicle type
    transport_shape_pc = get_shape(traffic_fn_pc, snapshots, nodes)
    transport_shape_ptw = get_shape(traffic_fn_ptw, snapshots, nodes)
    transport_shape_bus = get_shape(traffic_fn_bus, snapshots, nodes)
    transport_shape_lcv = get_shape(traffic_fn_lcv, snapshots, nodes)
    transport_shape_hgv = get_shape(traffic_fn_hgv, snapshots, nodes)

    # non-electrified rail share
    non_elec_rail = 1 - (
        pop_weighted_energy_totals["electricity rail"]
        / pop_weighted_energy_totals["total rail"]
    )

    # total demand of driven vehicle-km [mio km]
    pc = nodal_transport_data["mio km-driven Passenger cars"]
    ptw = nodal_transport_data["mio km-driven Powered two-wheelers"]
    lcv = nodal_transport_data["mio km-driven Light commercial vehicles"]
    bus = nodal_transport_data[
        "mio km-driven Motor coaches, buses and trolley buses"
    ] + non_elec_rail * nodal_transport_data["mio km-driven Rail passenger"] * (
        nodal_transport_data["load factor Rail passenger"]
        / nodal_transport_data["load factor Motor coaches, buses and trolley buses"]
    )
    hgv = nodal_transport_data[
        "mio km-driven Heavy goods vehicles"
    ] + non_elec_rail * nodal_transport_data["mio km-driven Rail freight"] * (
        nodal_transport_data["load factor Rail freight"]
        / nodal_transport_data["load factor Heavy goods vehicles"]
    )

    def get_demand(
        profile: pd.DataFrame, total: pd.Series, nyears: float, seg: str
    ) -> pd.DataFrame:
        """
        Returns from total demand [mio km] and given profile
        demand time-series in unit [100 km].
        """

        demand = profile.multiply(total) * 1e4 * nyears

        return pd.concat([demand], keys=[seg], axis=1)

    demand_pc = get_demand(transport_shape_pc, pc, nyears, seg="pc")
    demand_ptw = get_demand(transport_shape_ptw, ptw, nyears, seg="ptw")
    demand_bus = get_demand(transport_shape_bus, bus, nyears, seg="bus")
    demand_lcv = get_demand(transport_shape_lcv, lcv, nyears, seg="lcv")
    demand_hgv = get_demand(transport_shape_hgv, hgv, nyears, seg="hgv")

    return pd.concat(
        [demand_pc, demand_ptw, demand_lcv, demand_hgv, demand_bus], axis=1
    )


def transport_degree_factor(
    temperature: pd.DataFrame | pd.Series,
    deadband_lower: float = 15,
    deadband_upper: float = 20,
    lower_degree_factor: float = 0.5,
    upper_degree_factor: float = 1.6,
) -> pd.DataFrame | pd.Series:
    """
    Work out how much energy demand in vehicles increases due to heating and
    cooling.

    There is a deadband where there is no increase. Degree factors are %
    increase in demand compared to no heating/cooling fuel consumption.
    Returns per unit increase in demand for each place and time
    """

    dd = temperature.copy()

    dd[(temperature > deadband_lower) & (temperature < deadband_upper)] = 0.0

    dT_lower = deadband_lower - temperature[temperature < deadband_lower]
    dd[temperature < deadband_lower] = lower_degree_factor / 100 * dT_lower

    dT_upper = temperature[temperature > deadband_upper] - deadband_upper
    dd[temperature > deadband_upper] = upper_degree_factor / 100 * dT_upper

    return dd


def bev_availability_profile(
    traffic_fn_pc: str, snapshots: pd.DatetimeIndex, nodes: pd.Index, options: dict
) -> pd.DataFrame:
    """
    Derive plugged-in availability for passenger electric vehicles (default,
    non-segmented mode) from the passenger car traffic-count profile and scalar
    availability bounds.
    """
    # car count in typical week
    traffic = pd.read_csv(traffic_fn_pc, skiprows=2, usecols=["count"]).squeeze(
        "columns"
    )
    avail_max = options["bev_avail_max"]
    avail_mean = options["bev_avail_mean"]

    avail = avail_max - (avail_max - avail_mean) * (traffic - traffic.min()) / (
        traffic.mean() - traffic.min()
    )

    if not avail[avail < 0].empty:
        logger.warning(
            "The BEV availability weekly profile has negative values which can "
            "lead to infeasibility."
        )

    avail_periodic = generate_periodic_profiles(
        dt_index=snapshots,
        nodes=nodes,
        weekly_profile=avail.values,
    )

    return pd.concat([avail_periodic], keys=["kfz"], axis=1)


def bev_availability_profile_segmentation(
    traffic_fn_pc: str,
    traffic_fn_ptw: str,
    traffic_fn_bus: str,
    traffic_fn_lcv: str,
    traffic_fn_hgv: str,
    snapshots: pd.DatetimeIndex,
    nodes: pd.Index,
    options: dict,
) -> pd.DataFrame:
    """
    Derive plugged-in availability for electric vehicles.
    """
    # car count in typical week
    traffic_pc = pd.read_csv(traffic_fn_pc, skiprows=2, usecols=["count"]).squeeze(
        "columns"
    )
    traffic_ptw = pd.read_csv(traffic_fn_ptw, skiprows=2, usecols=["count"]).squeeze(
        "columns"
    )
    traffic_bus = pd.read_csv(traffic_fn_bus, skiprows=2, usecols=["count"]).squeeze(
        "columns"
    )
    traffic_lcv = pd.read_csv(traffic_fn_lcv, skiprows=2, usecols=["count"]).squeeze(
        "columns"
    )
    traffic_hgv = pd.read_csv(traffic_fn_hgv, skiprows=2, usecols=["count"]).squeeze(
        "columns"
    )

    def get_avail(traffic: pd.Series, seg: str) -> pd.DataFrame:
        # maximum share plugged-in availability for respective segment
        avail_max = options["transport_segmentation"]["bev_avail_max"][seg]
        # average share plugged-in availability for respective segment
        avail_mean = options["transport_segmentation"]["bev_avail_mean"][seg]

        # linear scaling, highest when traffic is lowest, decreases if traffic increases
        avail = avail_max - (avail_max - avail_mean) * (traffic - traffic.min()) / (
            traffic.mean() - traffic.min()
        )

        if not avail[avail < 0].empty:
            logger.warning(
                "The BEV availability weekly profile has negative values which can "
                "lead to infeasibility."
            )

        avail_periodic = generate_periodic_profiles(
            dt_index=snapshots,
            nodes=nodes,
            weekly_profile=avail.values,
        )

        return pd.concat([avail_periodic], keys=[seg], axis=1)

    return pd.concat(
        [
            get_avail(traffic_pc, seg="pc"),
            get_avail(traffic_ptw, seg="ptw"),
            get_avail(traffic_bus, seg="bus"),
            get_avail(traffic_lcv, seg="lcv"),
            get_avail(traffic_hgv, seg="hgv"),
        ],
        axis=1,
    )


def bev_dsm_profile(
    snapshots: pd.DatetimeIndex, nodes: pd.Index, options: dict
) -> pd.DataFrame:
    """
    Derive BEV demand-side management (DSM) profile (lumped mode): synthetic weekly spike from scalar restriction
    settings, no file input.
    """
    dsm_week = np.zeros((24 * 7,))

    # assuming that at a certain time ("bev_dsm_restriction_time") EVs have to
    # be charged to a minimum value (defined in bev_dsm_restriction_value)
    dsm_week[(np.arange(0, 7, 1) * 24 + options["bev_dsm_restriction_time"])] = options[
        "bev_dsm_restriction_value"
    ]

    dsm_periodic = generate_periodic_profiles(
        dt_index=snapshots,
        nodes=nodes,
        weekly_profile=dsm_week,
    )

    return pd.concat([dsm_periodic], keys=["kfz"], axis=1)


def bev_dsm_profile_segmentation(
    snapshots: pd.DatetimeIndex, nodes: pd.Index, options: dict
) -> pd.DataFrame:
    """
    Derive BEV demand-side management (DSM) profile per vehicle segment from
    the per-segment restriction settings in `transport_segmentation`.
    """

    def get_dsm(seg: str) -> pd.DataFrame:
        dsm_week = np.zeros((24 * 7,))

        # assuming that at a certain time ("bev_dsm_restriction_time") EVs have to
        # be charged to a minimum value (defined in bev_dsm_restriction_value)
        dsm_week[
            (
                np.arange(0, 7, 1) * 24
                + options["transport_segmentation"]["bev_dsm_restriction_time"][seg]
            )
        ] = options["transport_segmentation"]["bev_dsm_restriction_value"][seg]

        dsm_periodic = generate_periodic_profiles(
            dt_index=snapshots,
            nodes=nodes,
            weekly_profile=dsm_week,
        )

        return pd.concat([dsm_periodic], keys=[seg], axis=1)

    return pd.concat(
        [
            get_dsm(seg="pc"),
            get_dsm(seg="ptw"),
            get_dsm(seg="bus"),
            get_dsm(seg="lcv"),
            get_dsm(seg="hgv"),
        ],
        axis=1,
    )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake("build_transport_demand")
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    pop_layout = pd.read_csv(snakemake.input.clustered_pop_layout, index_col=0)

    nodes = pop_layout.index

    pop_weighted_energy_totals = pd.read_csv(
        snakemake.input.pop_weighted_energy_totals, index_col=0
    )

    options = snakemake.params.sector

    snapshots = get_snapshots(
        snakemake.params.snapshots, snakemake.params.drop_leap_day, tz="UTC"
    )

    n = pypsa.Network(snakemake.input.network)
    nyears = n.snapshot_weightings.generators.sum() / 8760.0

    energy_totals_year = snakemake.params.energy_totals_year
    nodal_transport_data = build_nodal_transport_data(
        snakemake.input.transport_data_raw, pop_layout, energy_totals_year
    )

    if options["transport_segmentation_enable"]:
        transport_demand = build_transport_demand_segmentation(
            traffic_fn_pc=snakemake.input.traffic_data_Pkw,
            traffic_fn_ptw=snakemake.input.traffic_data_Mot,
            traffic_fn_bus=snakemake.input.traffic_data_Bus,
            traffic_fn_lcv=snakemake.input.traffic_data_Lfw,
            traffic_fn_hgv=snakemake.input.traffic_data_Lkw,
            nodes=nodes,
            nodal_transport_data=nodal_transport_data,
            snapshots=snapshots,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            nyears=nyears,
        )
        avail_profile = bev_availability_profile_segmentation(
            traffic_fn_pc=snakemake.input.traffic_data_Pkw,
            traffic_fn_ptw=snakemake.input.traffic_data_Mot,
            traffic_fn_bus=snakemake.input.traffic_data_Bus,
            traffic_fn_lcv=snakemake.input.traffic_data_Lfw,
            traffic_fn_hgv=snakemake.input.traffic_data_Lkw,
            snapshots=snapshots,
            nodes=nodes,
            options=options,
        )
        dsm_profile = bev_dsm_profile_segmentation(snapshots, nodes, options)
    else:
        transport_demand = build_transport_demand(
            traffic_fn=snakemake.input.traffic_data_KFZ,
            airtemp_fn=snakemake.input.temp_air_total,
            nodes=nodes,
            nodal_transport_data=nodal_transport_data,
            snapshots=snapshots,
            options=options,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            nyears=nyears,
        )
        avail_profile = bev_availability_profile(
            snakemake.input.traffic_data_Pkw, snapshots, nodes, options
        )
        dsm_profile = bev_dsm_profile(snapshots, nodes, options)

    nodal_transport_data.to_csv(snakemake.output.transport_data)
    transport_demand.to_csv(snakemake.output.transport_demand)
    avail_profile.to_csv(snakemake.output.avail_profile)
    dsm_profile.to_csv(snakemake.output.dsm_profile)
