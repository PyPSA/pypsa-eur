# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Conventional generators configuration.

See docs in https://pypsa-eur.readthedocs.io/en/latest/configuration/#conventional_cf
"""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from scripts.lib.validation.config._base import ConfigModel


class _EfficiencyParameters(BaseModel):
    """Parameters of the linear efficiency heuristic for one carrier."""

    efficiency: float = Field(description="Efficiency of a plant built in `year`.")
    slope: float = Field(description="Efficiency gain per later build year.")
    year: int = Field(description="Reference build year of `efficiency`.")
    max: float = Field(description="Upper bound of the estimated efficiency.")


class _EstimateEfficienciesConfig(BaseModel):
    """Configuration for `conventional.estimate_efficiencies` settings."""

    enable: bool = Field(
        False,
        description="Estimate missing plant-level efficiencies from a carrier- and age-dependent linear heuristic. The build year is the year of the last retrofit or, if unknown, of commissioning. Plants without build year or carriers without parameters fall back to the technology cost data.",
    )
    reference_year: int = Field(
        2025,
        description="Year in which the age of power plants is evaluated for degradation.",
    )
    degradation_start: int = Field(
        10,
        description="Age in years after which efficiency degradation starts.",
    )
    degradation_rate: float = Field(
        0.001,
        description="Relative efficiency loss per year of age after `degradation_start`.",
    )
    parameters: dict[str, _EfficiencyParameters] = Field(
        default_factory=lambda: {
            carrier: _EfficiencyParameters(efficiency=e, slope=s, year=y, max=m)
            for carrier, (e, s, y, m) in {
                "lignite": (0.25, 0.003, 1960, 0.42),
                "coal": (0.28, 0.003, 1960, 0.44),
                "CCGT": (0.40, 0.004, 1980, 0.60),
                "OCGT": (0.28, 0.003, 1970, 0.41),
                "oil": (0.28, 0.002, 1960, 0.38),
                "nuclear": (0.33, 0.0, 1960, 0.33),
            }.items()
        },
        description="Per carrier: efficiency `efficiency` of a plant built in `year`, rising by `slope` per later build year up to `max`.",
    )


_Period = Annotated[str, Field(pattern=r"^\d{4}(-(0[1-9]|1[0-2]))?$")]


class _TypicalConfig(ConfigModel):
    """Configuration for `conventional.availability_profile.typical` settings."""

    include: list[_Period] = Field(
        default_factory=list,
        description="Calendar years (`YYYY`) or months (`YYYY-MM`) of outage data to average over, independent of the modelled snapshots. Empty uses 2015 (start of the ENTSO-E Transparency Platform) to 2025 (last complete year of the archived data).",
    )
    exclude: list[_Period] = Field(
        default_factory=list,
        description="Calendar years (`YYYY`) or months (`YYYY-MM`) of outage data to leave out; takes precedence over `include`.",
    )

    @field_validator("include", "exclude", mode="before")
    @classmethod
    def _periods_as_strings(cls, v):
        # unquoted years in YAML arrive as int
        return [str(p) for p in v] if isinstance(v, list) else v


class _HistoricalConfig(ConfigModel):
    """Configuration for `conventional.availability_profile.historical` settings."""

    year: int | None = Field(
        None,
        ge=2015,
        description="Year whose outages are replayed at the same month, day and hour as each snapshot (e.g. 2022 outages on 2013 weather). null uses the years of the snapshots themselves.",
    )


class _AvailabilityProfileConfig(ConfigModel):
    """Configuration for `conventional.availability_profile` settings."""

    enable: bool = Field(
        False,
        description="Derive time-varying availability (`p_max_pu`) of conventional generators and links from outages reported on the ENTSO-E Transparency Platform (unavailability of production and generation units, 15.1.A-D), instead of the static values under `conventional: <carrier>: p_max_pu`. Applies to electricity-only and sector-coupled networks and to all foresight modes.",
    )
    carriers: list[str] = Field(
        default_factory=lambda: ["nuclear"],
        description="Carriers whose availability is derived from outages, e.g. `nuclear`, `CCGT`, `OCGT`, `coal`, `lignite`, `oil` or `biomass`.",
    )
    outage_types: list[Literal["planned", "forced"]] = Field(
        default_factory=lambda: ["planned", "forced"],
        description="Outage types that reduce availability: planned maintenance and/or forced (unplanned) outages.",
    )
    method: Literal["typical", "historical"] = Field(
        "typical",
        description="'typical' averages each country's availability per calendar month over the periods under `typical` and applies it to any modelled year, the same profile for all generators of a country. 'historical' applies the hourly outages of the modelled snapshots themselves (or of `historical: year`), per power plant where it maps to an ENTSO-E unit, per bus with such plants and per country otherwise; the replayed year must lie within the years with outage data. See the documentation of `build_conventional_availability_profiles` for a comparison.",
    )
    typical: _TypicalConfig = Field(
        default_factory=_TypicalConfig,
        description="Settings of `method: typical`.",
    )
    historical: _HistoricalConfig = Field(
        default_factory=_HistoricalConfig,
        description="Settings of `method: historical`.",
    )
    min_coverage: float | None = Field(
        0.5,
        ge=0,
        description="Reporting on the Transparency Platform is incomplete in some countries and years (e.g. Slovak nuclear only from 2021), and an unreported outage reads as availability. Where the carrier has a static `p_max_pu` table (IAEA PRIS energy availability factors for nuclear), a country-year is used only if the output lost to reported outages is at least this share of the loss the table implies, (1 - availability from outages) / (1 - table value). Country-years without any reported outage are never used. null skips the comparison.",
    )
    fallback: Literal["median", "static"] = Field(
        "median",
        description="Availability for countries without usable outage data: 'median' takes the median over the countries with data (per calendar month, or per hour for 'historical'); 'static' keeps the values under `conventional: <carrier>: p_max_pu`.",
    )


class ConventionalConfig(ConfigModel):
    """Configuration for `conventional` settings."""

    model_config = ConfigDict(extra="allow")

    estimate_efficiencies: _EstimateEfficienciesConfig = Field(
        default_factory=_EstimateEfficienciesConfig,
        description="Estimation of missing plant-level efficiencies.",
    )
    unit_commitment: bool = Field(
        False,
        description="Allow the overwrite of ramp_limit_up, ramp_limit_start_up, ramp_limit_shut_down, p_min_pu, min_up_time, min_down_time, and start_up_cost of conventional generators. Refer to the CSV file 'unit_commitment.csv'.",
    )
    dynamic_fuel_price: bool = Field(
        False,
        description="Consider the monthly fluctuating fuel prices for each conventional generator. Refer to the CSV file 'data/validation/monthly_fuel_price.csv'.",
    )
    fuel_price_rolling_window: int = Field(
        6,
        description="Monthly rolling mean window for fossil fuel prices smoothing.",
        ge=1,
    )
    availability_profile: _AvailabilityProfileConfig = Field(
        default_factory=_AvailabilityProfileConfig,
        description="Time-varying availability of conventional generators from reported outages.",
    )
    nuclear: dict[str, str | float] = Field(
        default_factory=lambda: {"p_max_pu": "data/nuclear_p_max_pu.csv"},
        description="For any carrier/technology overwrite attributes as listed below.",
    )
