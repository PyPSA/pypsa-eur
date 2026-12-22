<!-- SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Electricity Demand and Supply

The rules on this page prepare the electricity demand time series, the existing
power plant fleet and the potentials and availability profiles of wind, solar
and hydro power. Their outputs are attached to the clustered network by
[compose_network][].

## Demand

{{ rules("build_electricity_demand_base", "build_electricity_demand", "cluster_electricity_demand") }}

## Power plants

{{ rules("build_powerplants") }}

## Availability of conventional generators

With `conventional: availability_profile: enable`, the availability (`p_max_pu`) of
conventional generators, nuclear by default, follows the outages reported on the
ENTSO-E Transparency Platform instead of a static annual value. The profiles are
set on generators and on the links of sector-coupled networks alike, by
[compose_network][] after all existing and new plants are added.

`conventional: availability_profile: method` chooses between two ways of turning the
outages into profiles:

| | `typical` (default) | `historical` |
|---|---|---|
| Purpose | Expected seasonal pattern, for any modelled year (e.g. 2030, 2050) | Replay of a past year (e.g. validation of 2022) |
| Outage years | `typical: include`/`exclude`, independent of the snapshots | The years of the modelled snapshots, or `historical: year` replayed onto them (e.g. 2022 outages on 2013 weather); within the outage data |
| Time resolution | Calendar month, averaged over the reference years | Hourly |
| Spatial resolution | Country: every generator of a country gets the same profile | Power plant where its ENTSO-E unit is mapped, else bus, else country |
| Needs | Outage data only | Also the clustered power plant list (`resources/powerplants.csv`) |

`typical` stays national on purpose. Reactors refuel every 12 to 18 months, so the
"typical January" of a single plant over a few years mostly reflects in which year
its outage happened to fall, while the national fleet averages to a stable seasonal
pattern. The pattern also carries over to future fleets, whose plants and clustered
buses differ from the historical ones. `historical` keeps the plant and bus detail,
since the outages of a replayed year happened at specific plants.

Permanent closures are not handled separately. Notices of units missing from a year's
ENTSO-E capacity list are dropped, but a closed unit that stays listed counts as
available if it reports no outage, or as unavailable if it keeps reporting one. In
France, Fessenheim (closed in 2020) raises the monthly availability averaged over
2020-2021 by up to 0.4 percentage points this way; countries where closed units are a
large share of the fleet can be affected more.

The plots `resources/graphs/conventional_availability_profiles_{carrier}.pdf` compare the
monthly country profiles with the static value used when the feature is disabled. The
interactive maps `resources/maps/conventional_availability_profiles_{carrier}.html` show the
mean availability per bus and month, with a month slider. With `typical`, all buses of a
country share its profile.

{{ rules("build_conventional_availability_profiles") }}

## Renewable potentials and profiles

{{ rules("build_ship_raster", "build_natura_raster", "determine_availability_matrix", "determine_availability_matrix_MD_UA", "build_renewable_profiles", "build_solar_rooftop_potentials", "build_country_runoff", "build_hydro_profile") }}
