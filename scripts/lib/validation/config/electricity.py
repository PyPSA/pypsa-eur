# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Electricity configuration.

See docs in https://pypsa-eur.readthedocs.io/en/latest/configuration/#electricity_cf
"""

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from scripts.lib.validation.config._base import ConfigModel


class _OperationalReserveConfig(ConfigModel):
    """Configuration for `electricity.operational_reserve` settings."""

    activate: bool = Field(
        False,
        description="Whether to take operational reserve requirements into account during optimisation.",
    )
    epsilon_load: float = Field(
        0.02,
        description="share of total load.",
    )
    epsilon_vres: float = Field(
        0.02,
        description="share of total renewable supply.",
    )
    contingency: float = Field(
        4000,
        description="Fixed reserve capacity (MW).",
    )


class _MaxHoursConfig(BaseModel):
    """Configuration for `electricity.max_hours` settings."""

    battery: float = Field(
        6,
        description="Maximum state of charge capacity of the battery in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    li_ion: float = Field(
        6,
        description="Maximum state of charge capacity of the lithium-ion storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
        alias="li-ion",
    )
    lfp: float = Field(
        6,
        description="Maximum state of charge capacity of the lithium-ion-LFP storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    vanadium: float = Field(
        10,
        description="Maximum state of charge capacity of the vanadium-redox-flow storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    lair: float = Field(
        12,
        description="Maximum state of charge capacity of the liquid-air storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    pair: float = Field(
        24,
        description="Maximum state of charge capacity of the compressed-air-adiabatic storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    iron_air: float = Field(
        100,
        description="Hours the iron-air storage sustains its full output capacity `p_nom`, i.e. hours of dispatched energy, rather than the state of charge in hours taken by the other storage technologies (cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_). The store is sized by dividing by the discharge efficiency, matching how duration and cost per kWh are quoted for iron-air.",
        alias="iron-air",
    )
    H2: float = Field(
        168,
        description="Maximum state of charge capacity of the hydrogen storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )


class _ExtendableCarriersConfig(BaseModel):
    """Configuration for `electricity.extendable_carriers` settings."""

    Generator: list[str] = Field(
        default_factory=lambda: [
            "solar",
            "solar-hsat",
            "onwind",
            "offwind-ac",
            "offwind-dc",
            "offwind-float",
            "OCGT",
            "CCGT",
        ],
        description="Defines existing or non-existing conventional and renewable power plants to be extendable during the optimization. Conventional generators can only be built/expanded where already existent today. If a listed conventional carrier is not included in the `conventional_carriers` list, the lower limit of the capacity expansion is set to 0.",
    )
    StorageUnit: list[str] = Field(
        default_factory=list,
        description="Adds extendable storage units at every node/bus after clustering without capacity limits and with zero initial capacity. Supported technologies include battery, H2, li-ion, vanadium, lfp, lair, pair, and iron-air.",
    )
    Store: list[str] = Field(
        default_factory=lambda: ["battery", "H2"],
        description="Adds extendable storage units at every node/bus after clustering without capacity limits and with zero initial capacity. Supported technologies include battery, H2, li-ion, vanadium, lfp, lair, pair, and iron-air.",
    )
    Link: list[str] = Field(
        default_factory=list,
        description="Adds extendable links (H2 pipelines only) at every connection where there are lines or HVDC links without capacity limits and with zero initial capacity. Hydrogen pipelines require hydrogen storage to be modelled as `Store`.",
    )


class _TechnologyMappingConfig(BaseModel):
    """Configuration for `electricity.estimate_renewable_capacities.technology_mapping` settings."""

    Offshore: str = Field(
        "offwind-ac",
        description="PyPSA-Eur carrier that is considered for existing offshore wind technology (IRENA, GEM).",
    )
    Onshore: str = Field(
        "onwind",
        description="PyPSA-Eur carrier that is considered for existing onshore wind capacities (IRENA, GEM).",
    )
    PV: str = Field(
        "solar",
        description="PyPSA-Eur carrier that is considered for existing solar PV capacities (IRENA, GEM).",
    )


class _EstimateRenewableCapacitiesConfig(BaseModel):
    """Configuration for `electricity.estimate_renewable_capacities` settings."""

    enable: bool = Field(
        True,
        description="Activate routine to estimate renewable capacities in rule `add_electricity`. This option should not be used in combination with pathway planning `foresight: myopic` or `foresight: perfect` as renewable capacities are added differently in `add_existing_baseyear`.",
    )
    from_powerplantmatching: bool = Field(
        True,
        description="Add renewable capacities from powerplantmatching dataset.",
    )
    from_irenastat: bool = Field(
        False,
        description="Supplement powerplantmatching dataset with heuristics based on country-level renewable capacities from IRENA (IRENASTAT).",
    )
    year: int = Field(
        2024,
        description="Renewable capacities are based on existing capacities reported by IRENA (IRENASTAT) for the specified year.",
    )
    expansion_limit: float | bool = Field(
        False,
        description="Artificially limit maximum IRENA capacities to a factor. For example, an `expansion_limit: 1.1` means 110% of capacities. If false are chosen, the estimated renewable potentials determine by the workflow are used.",
    )
    technology_mapping: _TechnologyMappingConfig = Field(
        default_factory=_TechnologyMappingConfig,
        description="Mapping between PyPSA-Eur and powerplantmatching technology names.",
    )


class _AutarkyConfig(BaseModel):
    """Configuration for `electricity.autarky` settings."""

    enable: bool = Field(
        False,
        description="Require each node to be autarkic by removing all lines and links.",
    )
    by_country: bool = Field(
        False,
        description="Require each country to be autarkic by removing all cross-border lines and links. `electricity: autarky` must be enabled.",
    )


class ElectricityConfig(BaseModel):
    """Configuration for `electricity` settings."""

    voltages: list[float] = Field(
        default_factory=lambda: [220.0, 300.0, 330.0, 380.0, 400.0, 500.0, 750.0],
        description="Voltage levels to consider.",
    )
    base_network: Literal["entsoegridkit", "osm", "tyndp"] = Field(
        "osm",
        description="Specify the underlying base network, i.e. GridKit (based on ENTSO-E web map extract), OpenStreetMap (OSM), or TYNDP.",
    )
    gaslimit_enable: bool = Field(
        False,
        description="Add an overall absolute gas limit configured in `electricity: gaslimit`.",
    )
    gaslimit: float | bool = Field(
        False,
        description="Limit on the fossil gas supply in MWh per year. Without sector coupling, this is the fuel of gas power plants; with sector coupling, the gas from fossil gas generators. Biogas and synthetic gas do not count.",
    )
    operational_reserve: _OperationalReserveConfig = Field(
        default_factory=_OperationalReserveConfig,
        description="Settings for reserve requirements following `GenX <https://genxproject.github.io/GenX.jl/stable/Model_Reference/core/>`_.",
    )
    max_hours: _MaxHoursConfig = Field(
        default_factory=_MaxHoursConfig,
        description="Maximum storage hours configuration.",
    )
    extendable_carriers: _ExtendableCarriersConfig = Field(
        default_factory=_ExtendableCarriersConfig,
        description="Defines which carriers are extendable during optimization.",
    )
    powerplants_filter: str | bool = Field(
        "(DateOut > 2025 or DateOut != DateOut) and (DateIn < 2026 or DateIn != DateIn)",
        description="Filter query for the default powerplant database.",
    )
    fill_missing_decommissioning_years: bool = Field(
        False,
        description="Fill missing decommissioning years (`DateOut`) in the powerplantmatching database with `max(DateIn, DateRetrofit) + lifetime` per fuel type (powerplantmatching heuristic) before `powerplants_filter` is applied. This was the default behaviour before PyPSA-Eur v2026.02 and is needed to reproduce studies that filter on `DateOut`.",
    )
    custom_powerplants: str | bool = Field(
        False,
        description="Whether to add power plants from the custom power plant file(s) listed in `custom_powerplants_fn`. `true` adds all entries, `false` disables custom power plants from file. A string will add the custom entries from the file(s) after filtering them using a `pandas` query; configured filters via `powerplants_filter` are NOT applied to the custom powerplants and might need to be repeated in the query here..",
    )
    custom_powerplants_fn: str | list[str] = Field(
        "data/custom_powerplants.csv",
        description="Path or list of paths to CSV files with custom power plants, used if `custom_powerplants` is enabled. The files must follow the powerplantmatching format, see also `data/custom_powerplants.csv`. Multiple files are combined without overwriting entries. Files cannot be used to remove powerplants from the model. If a query is used for `custom_powerplants`, then the query is executed on the combined files before they are added to the model.",
    )
    everywhere_powerplants: list[str] = Field(
        default_factory=list,
        description="List of conventional power plants to add to every node in the model with zero initial capacity. To be used in combination with `extendable_carriers` to allow for building conventional powerplants irrespective of existing locations.",
    )
    conventional_carriers: list[str] = Field(
        default_factory=lambda: [
            "nuclear",
            "oil",
            "OCGT",
            "CCGT",
            "coal",
            "lignite",
            "geothermal",
            "waste",
            "biomass",
        ],
        description="List of conventional power plants to include in the model from `resources/powerplants.csv`. If an included carrier is also listed in `extendable_carriers`, the capacity is taken as a lower bound. Sector-coupled models ignore OCGT, CCGT, oil, coal, lignite, biomass and waste here, because they add these technologies as links with fuel and emission tracking. With myopic or perfect foresight, they also ignore nuclear, which is added as links from uranium with its build years.",
    )
    renewable_carriers: list[str] = Field(
        default_factory=lambda: [
            "solar",
            "solar-hsat",
            "onwind",
            "offwind-ac",
            "offwind-dc",
            "offwind-float",
            "hydro",
        ],
        description="List of renewable generators to include in the model.",
    )
    estimate_renewable_capacities: _EstimateRenewableCapacitiesConfig = Field(
        default_factory=_EstimateRenewableCapacitiesConfig,
        description="Configuration for estimating renewable capacities.",
    )
    estimate_battery_capacities: bool = Field(
        False,
        description="Enable estimation of existing battery storage capacities.",
    )
    autarky: _AutarkyConfig = Field(
        default_factory=_AutarkyConfig,
        description="Autarky configuration.",
    )
    transmission_limit: str | dict[int, str] = Field(
        "vopt",
        description="Limit on transmission expansion. The first part can be `v` (for setting a limit on line volume) or `c` (for setting a limit on line cost). The second part can be `opt` or a float bigger than one (e.g. 1.25). If `opt` is chosen line expansion is optimised according to its capital cost (where the choice `v` only considers overhead costs for HVDC transmission lines, while `c` uses more accurate costs distinguishing between overhead and underwater sections and including inverter pairs). The setting `v1.25` will limit the total volume of line expansion to 25% of currently installed capacities weighted by individual line lengths. The setting `c1.25` will allow to build a transmission network that costs no more than 25 % more than the current system. Can be given per planning horizon, e.g. `{2030: v1.05, 2040: v1.1}`. With myopic foresight, the limit of each subsequent planning horizon is relative to the transmission capacities of the previous planning horizon. Per-horizon values are not supported for perfect foresight.",
    )

    model_config = ConfigDict(populate_by_name=True)
