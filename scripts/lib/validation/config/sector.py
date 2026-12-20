# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Sector configuration.

See docs in https://pypsa-eur.readthedocs.io/en/latest/configuration/#sector_cf
"""

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from scripts.lib.validation.config._base import ConfigModel

# Vehicle segments used to key per-segment transport options (e.g. `bev_dsm`,
# `land_transport_electric_share`): pc = passenger cars, ptw = powered
# two-wheelers, bus = buses/coaches, lcv = light commercial vehicles,
# hgv = heavy goods vehicles.
_TRANSPORT_SEGMENTS = ["pc", "ptw", "bus", "lcv", "hgv"]


def _segment_share_default(years: dict[int, float]) -> dict[str, dict[int, float]]:
    """Repeat a single year-indexed propulsion mix share dict across all motor vehicle segments."""
    return {segment: dict(years) for segment in _TRANSPORT_SEGMENTS}


class _DistrictHeatingConfig(ConfigModel):
    """Configuration for `sector.district_heating` settings."""

    potential: float | dict[str, float] = Field(
        0.6,
        description="Maximum fraction of urban demand which can be supplied by district heating. If given as dictionary, specify one value per country modeled or provide a default value with key `default` to fill values for all unspecified countries.",
    )
    progress: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0.0,
            2025: 0.1,
            2030: 0.25,
            2035: 0.4,
            2040: 0.55,
            2045: 0.75,
            2050: 1.0,
        },
        description="Increase of today's district heating demand to potential maximum district heating share. Progress = 0 means today's district heating share. Progress = 1 means maximum fraction of urban demand is supplied by district heating.",
    )
    district_heating_loss: float = Field(
        0.15,
        description="Share increase in district heat demand in urban central due to heat losses.",
    )
    supply_temperature_approximation: dict[str, Any] = Field(
        default_factory=lambda: {
            "max_forward_temperature_baseyear": {
                "FR": 110,
                "DK": 75,
                "DE": 109,
                "CZ": 130,
                "FI": 115,
                "PL": 130,
                "SE": 102,
                "IT": 90,
            },
            "min_forward_temperature_baseyear": {"DE": 82},
            "return_temperature_baseyear": {"DE": 58},
            "lower_threshold_ambient_temperature": 0,
            "upper_threshold_ambient_temperature": 10,
            "rolling_window_ambient_temperature": 72,
            "relative_annual_temperature_reduction": 0.01,
        },
        description="Supply temperature approximation settings.",
    )
    ptes: dict[str, Any] = Field(
        default_factory=lambda: {
            "enable": True,
            "dynamic_capacity": False,
            "supplemental_heating": {"enable": False, "booster_heat_pump": False},
            "max_top_temperature": 90,
            "min_bottom_temperature": 35,
        },
        description="Pit thermal energy storage settings. `enable` adds pit thermal energy storage (water pits) to urban central heating, independently of `sector: ttes`. If disabled, all other `ptes` options are ignored.",
    )
    ates: dict[str, Any] = Field(
        default_factory=lambda: {
            "enable": False,
            "suitable_aquifer_types": ["Highly productive porous aquifers"],
            "aquifer_volumetric_heat_capacity": 2600,
            "fraction_of_aquifer_area_available": 0.2,
            "effective_screen_length": 20,
            "capex_as_fraction_of_geothermal_heat_source": 0.75,
            "recovery_factor": 0.6,
            "marginal_cost_charger": 0.035,
            "ignore_missing_regions": False,
        },
        description="Aquifer thermal energy storage settings.",
    )
    heat_source_cooling: float = Field(
        6, description="Cooling of heat source for heat pumps."
    )
    heat_pump_cop_approximation: dict[str, Any] = Field(
        default_factory=lambda: {
            "refrigerant": "ammonia",
            "heat_exchanger_pinch_point_temperature_difference": 5,
            "isentropic_compressor_efficiency": 0.8,
            "heat_loss": 0.0,
            "min_delta_t_lift": 10,
        },
        description="Heat pump COP approximation settings.",
    )
    limited_heat_sources: dict[str, Any] = Field(
        default_factory=lambda: {
            "geothermal": {
                "constant_temperature_celsius": 65,
                "ignore_missing_regions": False,
            },
            "river_water": {"constant_temperature_celsius": False},
        },
        description="Dictionary with names of limited heat sources (not air). Must be `river_water` / `geothermal` or another heat source in `Manz et al. 2024 <https://www.sciencedirect.com/science/article/pii/S0960148124001769>`_.",
    )
    direct_utilisation_heat_sources: list[str] = Field(
        default_factory=lambda: ["geothermal"],
        description="List of heat sources for direct heat utilisation in district heating. Must be in the keys of `heat_utilisation_potentials` (e.g. `geothermal`).",
    )
    temperature_limited_stores: list[str] = Field(
        default_factory=lambda: ["ptes"],
        description="List of names for stores used as limited heat sources.",
    )
    dh_areas: dict[str, Any] = Field(
        default_factory=lambda: {"buffer": 1000, "handle_missing_countries": "fill"},
        description="District heating areas settings.",
    )


class _ResidentialHeatDsmConfig(BaseModel):
    """Configuration for `sector.residential_heat.dsm` settings."""

    enable: bool = Field(
        False,
        description="Enable residential heat demand-side management that allows heating systems to provide flexibility by shifting demand within configurable time periods. Models building thermal mass as energy storage.",
    )
    direction: list[str] = Field(
        default_factory=lambda: ["overheat", "undercool"],
        description="'overheat-undercool' means both pre-heating and delayed heating are allowed. 'overheat' allows only pre-heating where buildings are heated up above target temperature and then allowed to cool down, while 'undercool' allows only delayed heating where buildings can cool below target temperature and then be heated up again.",
    )
    restriction_value: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0.06,
            2025: 0.16,
            2030: 0.27,
            2035: 0.36,
            2040: 0.38,
            2045: 0.39,
            2050: 0.4,
        },
        description="Maximum state of charge (as fraction) for heat flexibility storage representing available thermal buffer capacity in buildings. Set to 0 for no flexibility or to 1.0 to assume that the entire heating demand can contribute to flexibility.",
    )
    restriction_time: list[int] = Field(
        default_factory=lambda: [10, 22],
        description="Checkpoint hours (0-23) at which heat flexibility storage must return to baseline state of charge, i.e. the residence surplus or missing heat be balanced. Time is the local time for each country and bus. Default: [10, 22] creates 12-hour periods with checkpoints at 10am and 10pm.",
    )


class _ResidentialHeatConfig(BaseModel):
    """Configuration for `sector.residential_heat` settings."""

    dsm: _ResidentialHeatDsmConfig = Field(
        default_factory=_ResidentialHeatDsmConfig,
        description="Configuration options for residential heat demand-side management (DSM). See `smartEn DSM study <https://smarten.eu/wp-content/uploads/2022/10/SmartEN-DSF-benefits-2030-Report_DIGITAL-1.pdf>`_ (Appendix A) for methodology.",
    )


class _RetrofittingConfig(BaseModel):
    """Configuration for `sector.retrofitting` settings."""

    retro_endogen: bool = Field(
        False,
        description="Add retrofitting as an endogenous system which co-optimise space heat savings.",
    )
    cost_factor: float = Field(1.0, description="Weight costs for building renovation.")
    interest_rate: float = Field(
        0.04, description="The interest rate for investment in building components."
    )
    annualise_cost: bool = Field(
        True, description="Annualise the investment costs of retrofitting."
    )
    tax_weighting: bool = Field(
        False,
        description="Weight the costs of retrofitting depending on taxes in countries.",
    )
    construction_index: bool = Field(
        True,
        description="Weight the costs of retrofitting depending on labour/material costs per country.",
    )


class _CHPConfig(BaseModel):
    """Configuration for `sector.chp` settings."""

    enable: bool = Field(
        True, description="Add option for using Combined Heat and Power (CHP)."
    )
    fuel: list[str] = Field(
        default_factory=lambda: ["solid biomass", "gas"],
        description='Possible options are all fuels which have an existing bus and their CO2 intensity is given in the technology data. Currently possible are "gas", "oil", "methanol", "lignite", "coal" as well as "solid biomass". For all fuels except solid biomass, the techno-economic data from gas CHP is used.',
    )
    fuel_cc: list[str] = Field(
        default_factory=lambda: ["solid biomass", "gas"],
        description="Fuels for which CHP plants with carbon capture (CC) are added in addition to the CHP plants without carbon capture. Only fuels that are also listed in `fuel` are considered. Set to an empty list to disable CHP with carbon capture.",
    )
    micro_chp: bool = Field(
        False,
        description="Add option for using gas-fired Combined Heat and Power (CHP) for decentral areas.",
    )


class _MethanolConfig(BaseModel):
    """Configuration for `sector.methanol` settings."""

    regional_methanol_demand: bool = Field(
        False,
        description="Spatially resolve methanol demand. Set to true if regional CO2 constraints needed.",
    )
    methanol_reforming: bool = Field(False, description="Add methanol reforming.")
    methanol_reforming_cc: bool = Field(
        False, description="Add methanol reforming with carbon capture."
    )
    methanol_to_kerosene: bool = Field(False, description="Add methanol to kerosene.")
    methanol_to_power: dict[str, bool] = Field(
        default_factory=lambda: {
            "ccgt": False,
            "ccgt_cc": False,
            "ocgt": True,
            "allam": False,
        },
        description="Add different methanol to power technologies.",
    )
    biomass_to_methanol: bool = Field(True, description="Add biomass to methanol.")
    biomass_to_methanol_cc: bool = Field(
        False, description="Add biomass to methanol with carbon capture."
    )
    meoh_to_oa: bool = Field(
        False,
        description="Add methanol-to-olefins/aromatics as a way to meet naphtha demand in industry sector for high value chemicals.",
    )


class _TransmissionEfficiencyConfig(BaseModel):
    """Configuration for `sector.transmission_efficiency` settings."""

    enable: list[str] = Field(
        default_factory=lambda: [
            "DC",
            "H2 pipeline",
            "H2 pipeline retrofitted",
            "gas pipeline",
            "gas pipeline new",
            "electricity distribution grid",
            "CO2 pipeline",
        ],
        description="Switch to select the carriers for which transmission efficiency is to be added. Carriers not listed assume lossless transmission.",
    )
    DC: dict[str, float] = Field(
        default_factory=lambda: {
            "efficiency_static": 0.98,
            "efficiency_per_1000km": 0.977,
        },
        description="DC transmission efficiency.",
    )
    H2_pipeline: dict[str, float] = Field(
        default_factory=lambda: {
            "efficiency_per_1000km": 1,
            "compression_per_1000km": 0.018,
        },
        alias="H2 pipeline",
        description="H2 pipeline transmission efficiency.",
    )
    H2_pipeline_retrofitted: dict[str, float] = Field(
        default_factory=lambda: {
            "efficiency_per_1000km": 1,
            "compression_per_1000km": 0.018,
        },
        alias="H2 pipeline retrofitted",
        description="H2 pipeline retrofitted transmission efficiency.",
    )
    gas_pipeline: dict[str, float] = Field(
        default_factory=lambda: {
            "efficiency_per_1000km": 1,
            "compression_per_1000km": 0.01,
        },
        alias="gas pipeline",
        description="Gas pipeline transmission efficiency.",
    )
    gas_pipeline_new: dict[str, float] = Field(
        default_factory=lambda: {
            "efficiency_per_1000km": 1,
            "compression_per_1000km": 0.01,
        },
        alias="gas pipeline new",
        description="Gas pipeline new transmission efficiency.",
    )
    electricity_distribution_grid: dict[str, float] = Field(
        default_factory=lambda: {"efficiency_static": 0.97},
        alias="electricity distribution grid",
        description="Electricity distribution grid efficiency.",
    )
    CO2_pipeline: dict[str, float] = Field(
        default_factory=lambda: {"efficiency_per_1000km": 1},
        alias="CO2 pipeline",
        description="CO2 pipeline transmission efficiency.",
    )

    model_config = ConfigDict(populate_by_name=True)


class _LimitMaxGrowthConfig(BaseModel):
    """Configuration for `sector.limit_max_growth` settings."""

    enable: bool = Field(
        False, description="Add option to limit the maximum growth of a carrier."
    )
    factor: float = Field(
        1.3,
        description="The maximum growth factor of a carrier (e.g. 1.3 allows  30% larger than max historic growth).",
    )
    max_growth: dict[str, float] = Field(
        default_factory=lambda: {
            "onwind": 16,
            "solar": 28,
            "offwind-ac": 35,
            "offwind-dc": 35,
        },
        description="The historic maximum growth of a carrier.",
    )
    max_relative_growth: dict[str, float] = Field(
        default_factory=lambda: {
            "onwind": 3,
            "solar": 3,
            "offwind-ac": 3,
            "offwind-dc": 3,
        },
        description="The historic maximum relative growth of a carrier.",
    )


class _EnhancedGeothermalConfig(BaseModel):
    """Configuration for `sector.enhanced_geothermal` settings."""

    enable: bool = Field(
        False, description="Add option to include Enhanced Geothermal Systems."
    )
    flexible: bool = Field(
        True, description="Add option for flexible operation (see Ricks et al. 2024)."
    )
    max_hours: int = Field(
        240,
        description="The maximum hours the reservoir can be charged under flexible operation.",
    )
    max_boost: float = Field(
        0.25, description="The maximum boost in power output under flexible operation."
    )
    var_cf: bool = Field(
        True,
        description="Add option for variable capacity factor (see Ricks et al. 2024).",
    )
    sustainability_factor: float = Field(
        0.0025,
        description="Share of sourced heat that is replenished by the earth's core (see details in `build_egs_potentials.py <https://github.com/PyPSA/pypsa-eur/blob/master/scripts/build_egs_potentials.py>`_).",
    )


class _SolidBiomassImportConfig(BaseModel):
    """Configuration for `sector.solid_biomass_import` settings."""

    enable: bool = Field(
        False, description="Add option to include solid biomass imports."
    )
    price: float = Field(
        54, description="Price for importing solid biomass (currency/MWh)."
    )
    max_amount: float = Field(
        1390, description="Maximum solid biomass import potential (TWh)."
    )
    upstream_emissions_factor: float = Field(
        0.1, description="Upstream emissions of solid biomass imports."
    )


class _CorridorConfig(BaseModel):
    """Configuration for the candidate corridors of one carrier."""

    min_degree: int = Field(
        1,
        ge=0,
        description="Minimum number of candidate corridors per region. The candidates start from the Gabriel graph and add the shortest Delaunay edges until each region reaches this degree. Set to 0 to use the full Delaunay graph.",
    )
    max_offshore_distance: float = Field(
        float("inf"),
        gt=0,
        description="Maximum offshore length of a candidate corridor (km). Defaults to unlimited (`.inf`).",
    )


class _TransportCorridorsConfig(BaseModel):
    """Configuration for `sector.transport_corridors` settings."""

    H2: _CorridorConfig = Field(
        default_factory=_CorridorConfig,
        description="Candidate corridors for new hydrogen pipelines.",
    )
    CO2: _CorridorConfig = Field(
        default_factory=_CorridorConfig,
        description="Candidate corridors for new carbon dioxide pipelines.",
    )
    biomass: _CorridorConfig = Field(
        default_factory=_CorridorConfig,
        description="Candidate corridors for solid biomass and municipal solid waste transport.",
    )


class _ImportsConfig(BaseModel):
    """Configuration for `sector.imports` settings."""

    enable: bool = Field(
        False, description="Add option to include renewable energy imports."
    )
    limit: float = Field(
        float("inf"), description="Maximum allowed renewable energy imports (TWh)."
    )
    limit_sense: str = Field("<=", description="Sense of the limit.")
    price: dict[str, float] = Field(
        default_factory=lambda: {
            "H2": 74,
            "NH3": 97,
            "methanol": 121,
            "gas": 122,
            "oil": 125,
        },
        description="Price for importing renewable energy of carrier.",
    )


class _TransportSegmentationConfig(BaseModel):
    """
    Configuration for `sector.transport_segmentation` settings.

    Only used when `sector.transport_segmentation_enable` is enabled. Holds the
    per-vehicle-segment variants of the options that are plain scalars at the
    top level of `sector` (used when `transport_segmentation_enable` is
    disabled). Every dictionary-valued field below must specify exactly the
    five vehicle segments: `pc` (passenger cars), `ptw` (powered
    two-wheelers), `bus` (buses/coaches), `lcv` (light commercial vehicles),
    `hgv` (heavy goods vehicles).
    """

    bev_dsm_restriction_value: dict[str, float] = Field(
        default_factory=lambda: {
            "pc": 0.7,
            "ptw": 0.7,
            "bus": 0.9,
            "lcv": 0.7,
            "hgv": 0.7,
        },
        description="Adds a lower state of charge (SOC) limit for battery electric vehicles (BEV) to manage its own energy demand (DSM), keyed by vehicle segment. Set to 0 for no restriction on BEV DSM.",
    )
    bev_dsm_restriction_time: dict[str, float] = Field(
        default_factory=lambda: {"pc": 7, "ptw": 7, "bus": 5, "lcv": 6, "hgv": 4},
        description="Time at which SOC of BEV has to be `bev_dsm_restriction_value`, keyed by vehicle segment.",
    )
    bev_dsm: dict[str, bool] = Field(
        default_factory=lambda: {
            "pc": True,
            "ptw": False,
            "bus": True,
            "lcv": True,
            "hgv": True,
        },
        description="Add the option for battery electric vehicles (BEV) to participate in demand-side management (DSM), keyed by vehicle segment.",
    )
    bev_dsm_availability: dict[str, float] = Field(
        default_factory=lambda: {
            "pc": 0.45,
            "ptw": 0.45,
            "bus": 0.42,
            "lcv": 0.33,
            "hgv": 0.38,
        },
        description="The share of battery electric vehicles (BEV) that are able to do demand side management (DSM), keyed by vehicle segment.",
    )
    bev_energy: dict[str, float] = Field(
        default_factory=lambda: {
            "pc": 0.078,
            "ptw": 0.0133,
            "bus": 0.9,
            "lcv": 0.078,
            "hgv": 0.817,
        },
        description="The average available net battery capacity of battery electric vehicles (BEV) in MWh, keyed by vehicle segment.",
    )
    bev_charge_rate: dict[str, float] = Field(
        default_factory=lambda: {
            "pc": 0.0266,
            "ptw": 0.0109,
            "bus": 0.2554,
            "lcv": 0.0793,
            "hgv": 0.3527,
        },
        description="The power consumption for one electric vehicle (EV) in MWh. Value derived from 3-phase charger with 11 kW. Keyed by vehicle segment.",
    )
    bev_avail_max: dict[str, float] = Field(
        default_factory=lambda: {
            "pc": 0.9,
            "ptw": 0.9,
            "bus": 0.51,
            "lcv": 0.9,
            "hgv": 0.94,
        },
        description="The maximum share plugged-in availability for electric vehicles, keyed by vehicle segment.",
    )
    bev_avail_mean: dict[str, float] = Field(
        default_factory=lambda: {
            "pc": 0.8,
            "ptw": 0.8,
            "bus": 0.37,
            "lcv": 0.7,
            "hgv": 0.61,
        },
        description="The average share plugged-in availability for electric vehicles, keyed by vehicle segment.",
    )
    v2g: dict[str, bool] = Field(
        default_factory=lambda: {
            "pc": True,
            "ptw": False,
            "bus": True,
            "lcv": True,
            "hgv": True,
        },
        description="Allows feed-in to grid from EV battery, keyed by vehicle segment. Only enabled if BEV demand-side management is enabled for that segment, with the participating share given by `bev_dsm_availability`.",
    )
    land_transport_fuel_cell_share: dict[str, dict[int, float]] = Field(
        default_factory=lambda: _segment_share_default(
            {
                2020: 0,
                2025: 0,
                2030: 0,
                2035: 0,
                2040: 0,
                2045: 0,
                2050: 0,
            }
        ),
        description="The share of vehicles that uses fuel cells in a given year, keyed by vehicle segment, each holding its own year-indexed share.",
    )
    land_transport_electric_share: dict[str, dict[int, float]] = Field(
        default_factory=lambda: _segment_share_default(
            {
                2020: 0,
                2025: 0.05,
                2030: 0.2,
                2035: 0.45,
                2040: 0.7,
                2045: 0.85,
                2050: 1,
            }
        ),
        description="The share of vehicles that uses electric vehicles (EV) in a given year, keyed by vehicle segment, each holding its own year-indexed share.",
    )
    land_transport_ice_share: dict[str, dict[int, float]] = Field(
        default_factory=lambda: _segment_share_default(
            {
                2020: 1,
                2025: 0.95,
                2030: 0.8,
                2035: 0.55,
                2040: 0.3,
                2045: 0.15,
                2050: 0,
            }
        ),
        description="The share of vehicles that uses internal combustion engines (ICE) in a given year. What is not EV or FCEV is oil-fuelled ICE. Keyed by vehicle segment, each holding its own year-indexed share.",
    )
    transport_electric_efficiency: dict[str, float] = Field(
        default_factory=lambda: {
            "pc": 80.0,  # (100km/MWh) = (1/12.5 (kWh/100km)) * 1000
            "ptw": 172.41,  # (100km/MWh) = (1/5.8 (kWh/100km)) * 1000
            "bus": 17.09,  # (100km/MWh) = (1/58.8 (kWh/100km)) * 1000 - overwritten by DTC efficiency
            "lcv": 54.35,  # (100km/MWh) = (1/18.4 (kWh/100km)) * 1000
            "hgv": 10.11,  # (100km/MWh) = (1/98.9 (kWh/100km)) * 1000 - overwritten by DTC efficiency
        },
        description="The conversion efficiencies of electric vehicles in transport, keyed by vehicle segment.",
    )
    low_voltage_charging: list[str] = Field(
        default_factory=lambda: list(_TRANSPORT_SEGMENTS),
        description="List of vehicle segments (e.g. `pc`, `ptw`, `bus`, `lcv`, `hgv`) whose BEV chargers and V2G links connect to the low voltage side of the electricity distribution grid rather than the transmission grid. Only used if `electricity_distribution_grid` is enabled.",
    )

    @model_validator(mode="after")
    def check_segment_keys(self) -> "_TransportSegmentationConfig":
        """Require every per-segment dict/list to use exactly the five known vehicle segments."""
        expected = set(_TRANSPORT_SEGMENTS)
        per_segment_fields = (
            "bev_dsm_restriction_value",
            "bev_dsm_restriction_time",
            "bev_dsm",
            "bev_dsm_availability",
            "bev_energy",
            "bev_charge_rate",
            "bev_avail_max",
            "bev_avail_mean",
            "v2g",
            "land_transport_fuel_cell_share",
            "land_transport_electric_share",
            "land_transport_ice_share",
            "transport_electric_efficiency",
        )
        for name in per_segment_fields:
            keys = set(getattr(self, name).keys())
            if keys != expected:
                raise ValueError(
                    f"sector.transport_segmentation.{name} must have exactly "
                    f"the keys {sorted(expected)}, got {sorted(keys)}."
                )
        if not set(self.low_voltage_charging) <= expected:
            raise ValueError(
                "sector.transport_segmentation.low_voltage_charging may only "
                f"contain {sorted(expected)}, got {sorted(self.low_voltage_charging)}."
            )
        return self


class _LandEligibilityConfig(BaseModel):
    """Land eligibility settings shared by the land-based carbon dioxide removal options."""

    enable: bool = Field(False, description="Add this carbon dioxide removal option.")
    corine: list[int] = Field(
        description="CORINE Land Cover codes of the eligible land.",
    )
    natura: bool = Field(False, description="Exclude Natura 2000 protection areas.")
    excluder_resolution: float = Field(
        250, description="Resolution in meters of the land eligibility analysis."
    )
    max_land_usage: float = Field(
        1.0, ge=0, le=1, description="Maximum share of the eligible land that is used."
    )


class _RockWeatheringConfig(_LandEligibilityConfig):
    """Configuration for `sector.rock_weathering` settings."""

    corine: list[int] = Field(
        default_factory=lambda: [12, 13, 14],
        description="CORINE Land Cover codes of the eligible land (non-irrigated arable land, permanently irrigated land, rice fields).",
    )
    max_land_usage: float = Field(
        0.2, ge=0, le=1, description="Maximum share of the eligible land that is used."
    )
    min_mean_temp: float = Field(
        10,
        description="Annual mean air temperature in degrees Celsius below which land is excluded, because weathering slows down in cold climates.",
    )
    co2_removal_per_sqkm: float = Field(
        309,
        description="CO2 removed per square kilometre of land and year (t/km2/a).",
    )


class _BiocharConfig(_LandEligibilityConfig):
    """Configuration for `sector.biochar` settings."""

    corine: list[int] = Field(
        default_factory=lambda: [12, 13, 14],
        description="CORINE Land Cover codes of the eligible land (non-irrigated arable land, permanently irrigated land, rice fields).",
    )
    max_land_usage: float = Field(
        0.2, ge=0, le=1, description="Maximum share of the eligible land that is used."
    )
    application_per_sqkm: float = Field(
        1500,
        description="Biochar that a square kilometre of land can take up in total (t/km2).",
    )
    application_years: float = Field(
        25,
        description="Years over which the total biochar application is spread.",
    )
    use_waste_heat: float = Field(
        0.25,
        ge=0,
        le=1,
        description="Share of the pyrolysis heat output that is fed into district heating networks.",
    )


class _AfforestationConfig(_LandEligibilityConfig):
    """Configuration for `sector.afforestation` settings."""

    corine: list[int] = Field(
        default_factory=lambda: [29],
        description="CORINE Land Cover codes of the eligible land (transitional woodland-shrub).",
    )
    credited_share: float = Field(
        0.8,
        ge=0,
        le=1,
        description="Share of the gross sequestration credited as net removal under the EU Carbon Removals and Carbon Farming regulation (EU 2024/3012), after the uncertainty deduction and the buffer-pool contribution.",
    )


class _IndustryHeatConfig(BaseModel):
    """Configuration for `sector.industry_heat` settings."""

    enable: bool = Field(
        False,
        description="Optimise the supply of industry process heat above 100 °C per temperature band instead of using exogenous fuel shares. Does not cover the steel sector. Uses today's specific energy consumption and no existing plants, so that the first horizon of a myopic pathway can replace all of today's heat supply.",
    )
    min_part_load: float = Field(
        0.8,
        ge=0,
        le=1,
        description="Minimum part load of newly built industry process heat supply.",
    )
    exclude_sectors: list[str] = Field(
        default_factory=lambda: ["Pulp production"],
        description="Industry sectors in `data/industry_heat_temperature_shares.csv` that keep exogenous fuel shares. Pulp production is excluded by default because it burns its own by-products.",
    )
    technologies: dict[
        Literal["heat100-200", "heat200-500", "heat500+"],
        list[
            Literal["solid biomass", "gas", "hydrogen", "heat pump", "electric boiler"]
        ],
    ] = Field(
        default_factory=lambda: {
            "heat100-200": ["solid biomass", "gas", "heat pump", "electric boiler"],
            "heat200-500": ["solid biomass", "gas", "hydrogen"],
            "heat500+": ["gas", "hydrogen"],
        },
        description="Supply technologies per temperature band in °C. Solid biomass and gas are also added with carbon capture if `industry: solid_biomass_for_industry_cc` and `industry: gas_for_industry_cc` are enabled. Heat pumps and electric boilers only supply `heat100-200`. Heat pumps have a constant coefficient of performance that assumes excess heat as source.",
    )


class _PerennialsConfig(BaseModel):
    """Configuration for `sector.perennials` settings."""

    enable: bool = Field(False, description="Add this carbon dioxide removal option.")
    hectares_per_mwh: float = Field(
        0.06,
        ge=0,
        description="Cropland freed per unit of unsustainable bioliquids phased out (ha/MWh/a).",
    )
    co2_removal_per_hectare: float = Field(
        2,
        description="CO2 removal credited for the soil carbon gain under perennial grass (t/ha/a).",
    )
    yield_per_hectare: float = Field(
        7.5,
        description="Dry matter yield of the perennial grass that is refined to biogas (t/ha/a).",
    )
    harvest_months: list[int] = Field(
        default_factory=lambda: [4, 5, 6, 7, 8, 9, 10],
        description="Months in which the grass is harvested and refined.",
    )


class SectorConfig(BaseModel):
    """Configuration for `sector` settings."""

    enabled: bool = Field(True, description="Master flag to enable sector coupling.")
    transport: bool = Field(True, description="Add transport sector.")
    transport_segmentation_enable: bool = Field(
        False,
        description="Model land transport as five distinct motor-vehicle segments (passenger cars, powered two-wheelers, buses/coaches, light commercial vehicles, heavy goods vehicles) instead of a single lumped fleet. When enabled, the per-segment settings in `transport_segmentation` are used instead of the plain scalar settings below.",
    )
    heating: bool = Field(True, description="Add heating sector.")
    biomass: bool = Field(True, description="Add biomass sector.")
    industry: bool = Field(True, description="Add industry sector.")
    shipping: bool = Field(True, description="Add shipping sector.")
    aviation: bool = Field(True, description="Add aviation sector.")
    agriculture: bool = Field(True, description="Add agriculture sector.")
    fossil_fuels: bool = Field(True, description="Allow imports of fossil fuels.")

    district_heating: _DistrictHeatingConfig = Field(
        default_factory=_DistrictHeatingConfig,
        description="District heating configuration.",
    )

    heat_pump_sources: dict[str, list[str]] = Field(
        default_factory=lambda: {
            "urban central": ["air"],
            "urban decentral": ["air"],
            "rural": ["air", "ground"],
        },
        description="Heat pump sources by area.",
    )

    residential_heat: _ResidentialHeatConfig = Field(
        default_factory=_ResidentialHeatConfig,
        description="Residential heat configuration.",
    )

    cluster_heat_buses: bool = Field(
        True,
        description="Cluster residential and service heat buses in `prepare_sector_network.py <https://github.com/PyPSA/pypsa-eur-sec/blob/master/scripts/prepare_sector_network.py>`_ to one to save memory.",
    )
    heat_demand_cutout: str = Field("default", description="Heat demand cutout.")

    # Transport settings
    bev_dsm_restriction_value: float = Field(
        0.8,
        description="Adds a lower state of charge (SOC) limit for battery electric vehicles (BEV) to manage its own energy demand (DSM). Located in `build_transport_demand.py <https://github.com/PyPSA/pypsa-eur-sec/blob/master/scripts/build_transport_demand.py>`_. Set to 0 for no restriction on BEV DSM. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    bev_dsm_restriction_time: float = Field(
        7,
        description="Time at which SOC of BEV has to be dsm_restriction_value. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    transport_heating_deadband_upper: float = Field(
        20.0,
        description="The maximum temperature in the vehicle. At higher temperatures, the energy required for cooling in the vehicle increases.",
    )
    transport_heating_deadband_lower: float = Field(
        15.0,
        description="The minimum temperature in the vehicle. At lower temperatures, the energy required for heating in the vehicle increases.",
    )
    ICE_lower_degree_factor: float = Field(
        0.375,
        description="Share increase in energy demand in internal combustion engine (ICE) for each degree difference between the cold environment and the minimum temperature.",
    )
    ICE_upper_degree_factor: float = Field(
        1.6,
        description="Share increase in energy demand in internal combustion engine (ICE) for each degree difference between the hot environment and the maximum temperature.",
    )
    EV_lower_degree_factor: float = Field(
        0.98,
        description="Share increase in energy demand in electric vehicles (EV) for each degree difference between the cold environment and the minimum temperature.",
    )
    EV_upper_degree_factor: float = Field(
        0.63,
        description="Share increase in energy demand in electric vehicles (EV) for each degree difference between the hot environment and the maximum temperature.",
    )
    bev_dem_smoothing: bool = Field(
        True,
        description="Apply a rolling average smoothing to the electric vehicle (EV) power profile to correct for cyclical efficiency effects.",
    )
    bev_dsm: bool = Field(
        True,
        description="Add the option for battery electric vehicles (BEV) to participate in demand-side management (DSM). Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    bev_dsm_availability: float = Field(
        0.5,
        description="The share for battery electric vehicles (BEV) that are able to do demand side management (DSM). Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    bev_energy: float = Field(
        0.05,
        description="The average available net battery capacity of battery electric vehicles (BEV) in MWh. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    bev_charge_efficiency: float = Field(
        0.9,
        description="Battery electric vehicles (BEV) charge and discharge efficiency.",
    )
    bev_charge_rate: float = Field(
        0.011,
        description="The power consumption for one electric vehicle (EV) in MWh. Value derived from 3-phase charger with 11 kW. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    bev_avail_max: float = Field(
        0.95,
        description="The maximum share plugged-in availability for passenger electric vehicles. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    bev_avail_mean: float = Field(
        0.8,
        description="The average share plugged-in availability for passenger electric vehicles. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    v2g: bool = Field(
        True,
        description="Allows feed-in to grid from EV battery. This is only enabled if BEV demand-side management is enabled, and the share of vehicles participating is V2G is given by `bev_dsm_availability`. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )

    land_transport_fuel_cell_share: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0,
            2025: 0,
            2030: 0,
            2035: 0,
            2040: 0,
            2045: 0,
            2050: 0,
        },
        description="The share of vehicles that uses fuel cells in a given year. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    land_transport_electric_share: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0,
            2025: 0.05,
            2030: 0.2,
            2035: 0.45,
            2040: 0.7,
            2045: 0.85,
            2050: 1,
        },
        description="The share of vehicles that uses electric vehicles (EV) in a given year. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    land_transport_ice_share: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 1,
            2025: 0.95,
            2030: 0.8,
            2035: 0.55,
            2040: 0.3,
            2045: 0.15,
            2050: 0,
        },
        description="The share of vehicles that uses internal combustion engines (ICE) in a given year. What is not EV or FCEV is oil-fuelled ICE. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )

    transport_electric_efficiency: float = Field(
        53.19,
        description="The conversion efficiencies of electric vehicles in transport. Only used when `transport_segmentation_enable` is disabled; see `transport_segmentation` for the per-segment equivalent.",
    )
    transport_fuel_cell_efficiency: float = Field(
        30.003, description="The H2 conversion efficiencies of fuel cells in transport."
    )
    transport_ice_efficiency: float = Field(
        16.0712,
        description="The oil conversion efficiencies of internal combustion engine (ICE) in transport.",
    )
    transport_segmentation: _TransportSegmentationConfig = Field(
        default_factory=_TransportSegmentationConfig,
        description="Per-vehicle-segment transport configuration, used only when `transport_segmentation_enable` is enabled.",
    )

    agriculture_machinery_electric_share: float = Field(
        0.5, description="The share for agricultural machinery that uses electricity."
    )
    agriculture_machinery_oil_share: float = Field(
        0.5, description="The share for agricultural machinery that uses oil."
    )
    agriculture_machinery_fuel_efficiency: float = Field(
        0.7,
        description="The efficiency of electric-powered machinery in the conversion of electricity to meet agricultural needs.",
    )
    agriculture_machinery_electric_efficiency: float = Field(
        0.3,
        description="The efficiency of oil-powered machinery in the conversion of oil to meet agricultural needs.",
    )

    shipping_endogenous: list[Literal["hydrogen", "methanol", "oil", "lng"]] = Field(
        default_factory=list,
        description="Fuels with an optimised instead of an exogenous share. They compete for the shipping demand that the `shipping_*_share` settings of the other fuels leave uncovered, and each supplies a constant output over the year. Ship costs do not differ by fuel, so the cheapest fuel tends to supply all of this demand.",
    )
    shipping_hydrogen_share: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0,
            2025: 0,
            2030: 0,
            2035: 0,
            2040: 0,
            2045: 0,
            2050: 0,
        },
        description="The share of ships powered by hydrogen in a given year.",
    )
    shipping_methanol_share: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0,
            2025: 0,
            2030: 0.15,
            2035: 0.35,
            2040: 0.55,
            2045: 0.8,
            2050: 1,
        },
        description="The share of ships powered by methanol in a given year.",
    )
    shipping_oil_share: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 1,
            2025: 1,
            2030: 0.85,
            2035: 0.65,
            2040: 0.45,
            2045: 0.2,
            2050: 0,
        },
        description="The share of ships powered by oil in a given year.",
    )
    shipping_lng_share: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0,
            2025: 0,
            2030: 0,
            2035: 0,
            2040: 0,
            2045: 0,
            2050: 0,
        },
        description="The share of ships powered by LNG in a given year. The costs and electricity demand of gas liquefaction are included.",
    )
    shipping_methanol_efficiency: float = Field(
        0.40,
        description="The efficiency of methanol-powered ships in the conversion of methanol to meet shipping needs (propulsion). Equal to oil-powered ships, as methanol engines and diesel engines consume similar amounts of fuel energy according to the `Fourth IMO GHG Study 2020 <https://www.imo.org/en/ourwork/environment/pages/fourth-imo-greenhouse-gas-study-2020.aspx>`_ (Table 19).",
    )
    shipping_oil_efficiency: float = Field(
        0.40,
        description="The efficiency of oil-powered ships in the conversion of oil to meet shipping needs (propulsion). Base value derived from 2011.",
    )
    shipping_lng_efficiency: float = Field(
        0.40,
        description="The efficiency of LNG-powered ships in the conversion of LNG to meet shipping needs (propulsion), including the fuel lost as methane slip. Equal to oil-powered ships for the same reason as `shipping_methanol_efficiency`.",
    )
    shipping_lng_methane_slip: float = Field(
        0.031,
        description="Share of LNG that leaves the ship engine unburnt as methane. It counts as CO2 equivalent towards the CO2 limit. Default for LNG Otto dual-fuel medium-speed engines from FuelEU Maritime (Regulation (EU) 2023/1805, Annex II).",
    )
    shipping_methane_gwp100: float = Field(
        25.0,
        description="100-year global warming potential of methane to convert the methane slip of LNG-powered ships to CO2 equivalent.",
    )

    aviation_demand_factor: float = Field(
        1.0,
        description="The proportion of demand for aviation compared to today's consumption.",
    )
    HVC_demand_factor: float = Field(
        1.0,
        description="The proportion of demand for high-value chemicals compared to today's consumption.",
    )

    time_dep_hp_cop: bool = Field(
        True,
        description="Consider the time dependent coefficient of performance (COP) of the heat pump.",
    )
    heat_pump_sink_T_individual_heating: float = Field(
        55.0,
        description="The temperature heat sink used in heat pumps based on DTU / large area radiators. The value is conservatively high to cover hot water and space heating in poorly-insulated buildings.",
    )

    reduce_space_heat_exogenously: bool = Field(
        True,
        description="Influence on space heating demand by a certain factor (applied before losses in district heating).",
    )
    reduce_space_heat_exogenously_factor: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0.10,
            2025: 0.09,
            2030: 0.09,
            2035: 0.11,
            2040: 0.16,
            2045: 0.21,
            2050: 0.29,
        },
        description="A positive factor can mean renovation or demolition of a building. If the factor is negative, it can mean an increase in floor area, increased thermal comfort, population growth. The default factors are determined by the `Eurocalc Homes and buildings decarbonization scenario <http://tool.european-calculator.eu/app/buildings/building-types-area/?levers=1ddd4444421213bdbbbddd44444ffffff11f411111221111211l212221>`_.",
    )

    retrofitting: _RetrofittingConfig = Field(
        default_factory=_RetrofittingConfig, description="Retrofitting configuration."
    )

    ttes: bool = Field(
        True,
        description="Add tank thermal energy storage (water tanks) in all heat systems. Pit and aquifer thermal energy storage are controlled separately by `district_heating: ptes: enable` and `district_heating: ates: enable`.",
    )
    tes: bool | None = Field(
        None,
        deprecated=True,
        exclude=True,
        description="Deprecated, use `ttes` and `district_heating: ptes: enable`.",
    )
    boilers: bool = Field(
        True, description="Add option for transforming gas into heat using gas boilers."
    )
    resistive_heaters: bool = Field(
        True,
        description="Add option for transforming electricity into heat using resistive heaters (independently from gas boilers).",
    )
    oil_boilers: bool = Field(
        False, description="Add option for transforming oil into heat using boilers."
    )
    biomass_boiler: bool = Field(
        True, description="Add option for transforming biomass into heat using boilers."
    )
    overdimension_heat_generators: dict[str, float] = Field(
        default_factory=lambda: {"decentral": 1.1, "central": 1.0},
        description="Add option for overdimensioning heating systems by a certain factor. This allows them to cover heat demand peaks e.g. 10% higher than those in the data with a setting of 1.1.",
    )

    chp: _CHPConfig = Field(
        default_factory=_CHPConfig, description="CHP configuration."
    )
    solar_thermal: bool = Field(
        True, description="Add option for using solar thermal to generate heat."
    )
    solar_cf_correction: float = Field(
        0.788457,
        description="The correction factor for the value provided by the solar thermal profile calculations.",
    )

    methanation: bool = Field(
        True,
        description="Add option for transforming hydrogen and CO2 into methane using methanation.",
    )
    coal_cc: bool = Field(
        False, description="Add option for coal CHPs with carbon capture."
    )
    ccgt_cc: bool = Field(
        False,
        description="Add option for gas CCGTs with post-combustion carbon capture.",
    )
    dac: bool = Field(True, description="Add option for Direct Air Capture (DAC).")
    rock_weathering: _RockWeatheringConfig = Field(
        default_factory=_RockWeatheringConfig,
        description="Enhanced rock weathering on cropland as carbon dioxide removal option.",
    )
    biochar: _BiocharConfig = Field(
        default_factory=_BiocharConfig,
        description="Biochar from the pyrolysis of solid biomass as carbon dioxide removal option.",
    )
    afforestation: _AfforestationConfig = Field(
        default_factory=_AfforestationConfig,
        description="Afforestation as carbon dioxide removal option.",
    )
    perennials: _PerennialsConfig = Field(
        default_factory=_PerennialsConfig,
        description="Perennial grass on cropland freed by the phase-out of unsustainable bioliquids as carbon dioxide removal option.",
    )
    co2_vent: bool = Field(
        False,
        description="Add option for vent out CO2 from storages to the atmosphere.",
    )
    heat_vent: dict[str, bool] = Field(
        default_factory=lambda: {
            "urban central": True,
            "urban decentral": True,
            "rural": True,
        },
        description="Heat venting by area.",
    )
    marginal_cost_heat_vent: float = Field(
        0.02, description="The marginal cost of heat-venting in all heating systems."
    )

    allam_cycle_gas: bool = Field(
        False,
        description="Add option to include `Allam cycle gas power plants <https://en.wikipedia.org/wiki/Allam_power_cycle>`_.",
    )
    hydrogen_fuel_cell: bool = Field(
        True,
        description="Add option to include hydrogen fuel cell for re-electrification. Assuming OCGT technology costs.",
    )
    hydrogen_turbine: bool = Field(
        True,
        description="Add option to include hydrogen turbine for re-electrification. Assuming OCGT technology costs.",
    )
    electrolysis: bool = Field(
        True,
        description="Add option to include hydrogen electrolysis for power-to-gas conversion.",
    )
    SMR: bool = Field(
        True,
        description="Add option for transforming natural gas into hydrogen and CO2 using Steam Methane Reforming (SMR).",
    )
    SMR_cc: bool = Field(
        True,
        description="Add option for transforming natural gas into hydrogen and CO2 using Steam Methane Reforming (SMR) and Carbon Capture (CC).",
    )

    regional_oil_demand: bool = Field(
        True,
        description="Spatially resolve oil demand. Set to true if regional CO2 constraints needed.",
    )
    regional_coal_demand: bool = Field(False, description="Regional coal demand.")

    regional_co2_sequestration_potential: dict[str, Any] = Field(
        default_factory=lambda: {
            "enable": True,
            "attribute": [
                "conservative estimate GAS Mt",
                "conservative estimate OIL Mt",
                "conservative estimate aquifer Mt",
            ],
            "include_onshore": False,
            "min_size": 3,
            "max_size": 25,
            "years_of_storage": 25,
        },
        description="Add option for regionally-resolved geological carbon dioxide sequestration potentials based on `CO2StoP <https://setis.ec.europa.eu/european-co2-storage-database_en>`_.Note that 'conservative estimate Mt' is not a summary of gas/oil fields and aquifers but contains storage potential for geological reservoirs suitable for CO2 storage excluding those. The more conservative assumption is to only include the three attributes mentioned above.",
    )
    co2_sequestration_potential: dict[int, float] = Field(
        default_factory=lambda: {
            2020: 0,
            2025: 0,
            2030: 40,
            2035: 100,
            2040: 180,
            2045: 250,
            2050: 250,
        },
        description="The potential of sequestering CO2 in Europe per year and investment period.",
    )
    co2_sequestration_cost: float = Field(
        30, description="The cost of sequestering a ton of CO2 (currency/tCO2)."
    )
    co2_spatial: bool = Field(
        True,
        description="Add option to spatially resolve carrier representing stored carbon dioxide. This allows for more detailed modelling of CCUTS, e.g. regarding the capturing of industrial process emissions, usage as feedstock for electrofuels, transport of carbon dioxide, and geological sequestration sites.",
    )
    co2_network: bool = Field(
        True,
        description="Add option for planning a new carbon dioxide transmission network.",
    )
    co2_network_cost_factor: float = Field(
        1,
        description="The cost factor for the capital cost of the carbon dioxide transmission network.",
    )
    co2_network_liquefaction: bool = Field(
        False,
        description="Add option for including compressor stations with investment costs and electricity demand for liquefaction step for carbon dioxide before transport.",
    )
    cc_fraction: float = Field(
        0.9,
        description="The default fraction of CO2 captured with post-combustion capture.",
    )
    cc_capital_cost_factor: dict[str, float] = Field(
        default_factory=lambda: {
            "gas": 2.0,
            "biomass": 1.1,
            "coal": 1.1,
            "waste": 1.2,
            "cement": 1.0,
        },
        description="Size of the carbon capture unit depending on the amount of carbon dioxide in the flue gas. The more CO2, the smaller the capture unit and thus the lower the capital cost factor. Factors are given relative to cement capture. The default values are based on the DEA technology-data report on carbon capture, transport and storage Table 8 / Figure 12 (https://ens.dk/en/analyses-and-statistics/technology-data-carbon-capture-transport-and-storage).",
    )
    hydrogen_underground_storage: bool = Field(
        True,
        description="Add options for storing hydrogen underground. Storage potential depends regionally.",
    )
    hydrogen_underground_storage_locations: list[str] = Field(
        default_factory=lambda: ["onshore", "nearshore"],
        description="The location where hydrogen underground storage can be located. Onshore, nearshore, offshore means it must be located more than 50 km away from the sea, within 50 km of the sea, or within the sea itself respectively.",
    )

    methanol: _MethanolConfig | bool = Field(
        default_factory=_MethanolConfig, description="Methanol configuration."
    )

    ammonia: bool | str = Field(
        True,
        description='Add ammonia as a carrier. It can be either true (copperplated NH3), false (no NH3 carrier) or "regional" (regionalised NH3 without network).',
    )
    min_part_load_electrolysis: float = Field(
        0, description="The minimum unit dispatch (`p_min_pu`) for electrolysis."
    )
    min_part_load_fischer_tropsch: float = Field(
        0.5,
        description="The minimum unit dispatch (`p_min_pu`) for the Fischer-Tropsch process.",
    )
    min_part_load_methanolisation: float = Field(
        0.3,
        description="The minimum unit dispatch (`p_min_pu`) for the methanolisation process.",
    )
    min_part_load_methanation: float = Field(
        0.3, description="Minimum part load methanation."
    )

    use_fischer_tropsch_waste_heat: float = Field(
        0.25,
        description="Add option for using waste heat of Fischer Tropsch in district heating networks.",
    )
    use_haber_bosch_waste_heat: float = Field(
        0.25, description="Use Haber-Bosch waste heat."
    )
    use_methanolisation_waste_heat: float = Field(
        0.25, description="Use methanolisation waste heat."
    )
    use_methanation_waste_heat: float = Field(
        0.25, description="Use methanation waste heat."
    )
    use_fuel_cell_waste_heat: float = Field(
        1,
        description="Add option for using waste heat of fuel cells in district heating networks.",
    )
    use_electrolysis_waste_heat: float = Field(
        0.25,
        description="Add option for using waste heat of electrolysis in district heating networks.",
    )

    electricity_transmission_grid: bool = Field(
        True,
        description="Switch for enabling/disabling the electricity transmission grid.",
    )
    electricity_distribution_grid: bool = Field(
        True,
        description="Add a simplified representation of the exchange capacity between transmission and distribution grid level through a link.",
    )
    solar_rooftop_dc_ac_ratio: float = Field(
        1.075,
        description="Ratio of module (DC) capacity to inverter (AC) capacity of rooftop solar PV. The availability time series of utility-scale solar PV is rescaled from its own ratio to this one. The investment cost is scaled from the ratio of 1.075 assumed in the cost data, see `solar_rooftop_ac_cost_share`.",
        ge=1,
    )
    solar_rooftop_ac_cost_share: float = Field(
        0.23,
        description="Share of the rooftop solar PV investment that scales with inverter (AC) capacity, e.g. inverter and grid connection, at the DC/AC ratio assumed in the cost data. The rest scales with module (DC) capacity. Used to adjust the investment to `solar_rooftop_dc_ac_ratio`.",
        ge=0,
        le=1,
    )
    electricity_grid_connection: bool = Field(
        True,
        description="Add the cost of electricity grid connection for onshore wind and solar.",
    )

    transmission_efficiency: _TransmissionEfficiencyConfig = Field(
        default_factory=_TransmissionEfficiencyConfig,
        description="Transmission efficiency configuration.",
    )

    H2_network: bool = Field(True, description="Add option for new hydrogen pipelines.")
    transport_corridors: _TransportCorridorsConfig = Field(
        default_factory=_TransportCorridorsConfig,
        description="Candidate corridors for new hydrogen and carbon dioxide pipelines and for biomass transport, derived from the Delaunay triangulation of the regions.",
    )
    gas_network: bool = Field(
        True,
        description="Add existing natural gas infrastructure, incl. LNG terminals, production and entry-points. The existing gas network is added with a lossless transport model. A length-weighted `k-edge augmentation algorithm <https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.connectivity.edge_augmentation.k_edge_augmentation.html#networkx.algorithms.connectivity.edge_augmentation.k_edge_augmentation>`_ can be run to add new candidate gas pipelines such that all regions of the model can be connected to the gas network. When activated, all the gas demands are regionally disaggregated as well.",
    )
    H2_retrofit: bool = Field(
        False,
        description="Add option for retrofiting existing pipelines to transport hydrogen.",
    )
    H2_retrofit_capacity_per_CH4: float = Field(
        0.6,
        description="The ratio for H2 capacity per original CH4 capacity of retrofitted pipelines. The `European Hydrogen Backbone (April, 2020) p.15 <https://web.archive.org/web/20230413224820/https://gasforclimate2050.eu/wp-content/uploads/2020/07/2020_European-Hydrogen-Backbone_Report.pdf>`_ 60% of original natural gas capacity could be used in cost-optimal case as H2 capacity.",
    )
    gas_network_connectivity_upgrade: float = Field(
        1,
        description="The number of desired edge connectivity (k) in the length-weighted `k-edge augmentation algorithm <https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.connectivity.edge_augmentation.k_edge_augmentation.html#networkx.algorithms.connectivity.edge_augmentation.k_edge_augmentation>`_ used for the gas network.",
    )
    gas_distribution_grid: bool = Field(
        True, description="Add a gas distribution grid."
    )
    gas_distribution_grid_cost_factor: float = Field(
        1.0,
        description="Multiplier for the investment cost of the gas distribution grid.",
    )

    biomass_spatial: bool = Field(
        True, description="Add option for resolving biomass demand regionally."
    )
    biomass_transport: bool = Field(
        False, description="Add option for transporting solid biomass between nodes."
    )
    unsustainable_biomass_upstream_emissions: bool = Field(
        False,
        description="Add the cultivation emissions of the unsustainable bioliquids to their use: field N2O and soil acidification, and the production of imported nitrogen fertiliser. The factors are in CO2 equivalents, although the emission limit otherwise counts CO2 only.",
    )
    biogas_upgrading: bool = Field(True, description="Biogas upgrading.")
    biogas_upgrading_cc: bool = Field(
        False, description="Add option to capture CO2 from biomass upgrading."
    )

    conventional_generation: dict[str, str] | list = Field(
        default_factory=lambda: {"OCGT": "gas", "CCGT": "gas"},
        description="Add a more detailed description of conventional carriers. Any power generation requires the consumption of fuel from nodes representing that fuel.",
    )

    industry_heat: _IndustryHeatConfig = Field(
        default_factory=_IndustryHeatConfig,
        description="Endogenous supply of industry process heat.",
    )

    biomass_to_liquid: bool = Field(
        True,
        description="Add option for transforming solid biomass into liquid fuel with the same properties as oil.",
    )
    biomass_to_liquid_cc: bool = Field(
        False,
        description="Add option for transforming solid biomass into liquid fuel with the same properties as oil with carbon capture.",
    )
    electrobiofuels: bool = Field(True, description="Electrobiofuels.")
    biosng: bool = Field(
        False,
        description="Add option for transforming solid biomass into synthesis gas with the same properties as natural gas.",
    )
    biosng_cc: bool = Field(
        False,
        description="Add option for transforming solid biomass into synthesis gas with the same properties as natural gas with carbon capture.",
    )
    bioH2: bool = Field(
        False,
        description="Add option for transforming solid biomass into hydrogen with carbon capture.",
    )
    municipal_solid_waste: bool = Field(
        False,
        description="Add municipal solid waste as carbon-neutral fuel for waste-to-energy plants. Only used with `industry: waste_to_energy` or `industry: waste_to_energy_cc`.",
    )
    waste_spatial: bool = Field(
        False,
        description="Model plastic and municipal solid waste for each bus region instead of one European bus. Only used with `industry: waste_to_energy` or `industry: waste_to_energy_cc`. Waste can be transported between regions if `biomass_transport` is enabled.",
    )

    limit_max_growth: _LimitMaxGrowthConfig = Field(
        default_factory=_LimitMaxGrowthConfig,
        description="Limit max growth configuration.",
    )
    enhanced_geothermal: _EnhancedGeothermalConfig = Field(
        default_factory=_EnhancedGeothermalConfig,
        description="Enhanced geothermal configuration.",
    )
    solid_biomass_import: _SolidBiomassImportConfig = Field(
        default_factory=_SolidBiomassImportConfig,
        description="Solid biomass import configuration.",
    )
    imports: _ImportsConfig = Field(
        default_factory=_ImportsConfig, description="Imports configuration."
    )

    endogenous_sectors: list[Literal["steel", "cement"]] = Field(
        default_factory=list,
        description="Energy-intensive industry subsectors that are modelled endogenously. Steel covers primary steel only. Cement is then not part of `industry_heat`.",
    )
    hbi_relocation: bool = Field(
        False,
        description="Allow the relocation of iron ore reduction step.",
    )
