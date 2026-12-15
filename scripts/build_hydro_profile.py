# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Build hydroelectric inflow time series per country.

Runoff from the weather cutout is aggregated over each country shape with
[atlite](https://atlite.readthedocs.io/en/latest/), smoothed and normalised so
that the annual inflow matches the annual hydro generation reported by the
U.S. Energy Information Administration (EIA). Optionally, the EIA statistics
are corrected for capacity changes relative to 2019, missing years are
approximated by a linear regression of generation on annual runoff, and all
years can be normalised to a single reference year. Years without EIA data
default to the median year. Inflows below a configurable threshold are clipped
to zero.

| Field | Dimensions | Description |
| --- | --- | --- |
| inflow | countries, time | Inflow to the state of charge in MW, e.g. river inflow to hydro reservoirs |

![](../img/inflow-ts.png)

![](../img/inflow-box.png)
"""

import logging

import country_converter as coco
import geopandas as gpd
import pandas as pd
from numpy.polynomial import Polynomial

from scripts._helpers import (
    configure_logging,
    get_snapshots,
    load_cutout,
    set_scenario_config,
)

cc = coco.CountryConverter()


def get_eia_annual_hydro_generation(
    fn: str, countries: list[str], capacities: bool = False
) -> pd.DataFrame:
    # in billion kWh/a = TWh/a or million kW = GW
    unit = "MMKW" if capacities else "BKWH"
    df = pd.read_csv(fn).query(f"PRODUCT == 'hydroelectricity' and UNIT == '{unit}'")
    df["year"] = df.DATE.str[-4:].astype(int)
    df = df.pivot(index="GEOGRAPHY", columns="year", values="DATAVALUE_UNROUNDED")

    former_countries: dict[str, dict] = {
        "Former Czechoslovakia": {
            "countries": ["Czechia", "Slovakia"],
            "start": 1980,
            "end": 1992,
        },
        "Former Serbia and Montenegro": {
            "countries": ["Serbia", "Montenegro", "Kosovo"],
            "start": 1992,
            "end": 2005,
        },
        "Former Yugoslavia": {
            "countries": [
                "Slovenia",
                "Croatia",
                "Bosnia and Herzegovina",
                "Serbia",
                "Kosovo",
                "Montenegro",
                "North Macedonia",
            ],
            "start": 1980,
            "end": 1991,
        },
    }

    for k, v in former_countries.items():
        period = list(range(v["start"], v["end"] + 1))
        ratio = df.loc[v["countries"]].T.dropna().sum()
        ratio /= ratio.sum()
        for country in v["countries"]:
            df.loc[country, period] = df.loc[k, period] * ratio[country]

    baltic_states = ["Latvia", "Estonia", "Lithuania"]
    df.loc[baltic_states] = (
        df.loc[baltic_states].T.fillna(df.loc[baltic_states].mean(axis=1)).T
    )

    df.loc["Germany"] = df.filter(like="Germany", axis=0).sum()
    df = df.loc[~df.index.str.contains("Former")]
    df.drop(["Germany, West", "Germany, East"], inplace=True)

    df.index = cc.convert(df.index, to="iso2")
    df.index.name = "countries"

    # convert to MW of MWh/a
    factor = 1e3 if capacities else 1e6
    df = df.T[countries] * factor

    df.ffill(axis=0, inplace=True)

    return df


def correct_eia_stats_by_capacity(
    eia_stats: pd.DataFrame, fn: str, countries: list[str], baseyear: int = 2019
) -> None:
    cap = get_eia_annual_hydro_generation(fn, countries, capacities=True)
    ratio = cap / cap.loc[baseyear]
    eia_stats_corrected = eia_stats / ratio
    to_keep = ["AL", "AT", "CH", "DE", "GB", "NL", "RS", "XK", "RO", "SK"]
    to_correct = eia_stats_corrected.columns.difference(to_keep)
    eia_stats.loc[:, to_correct] = eia_stats_corrected.loc[:, to_correct]


def approximate_missing_eia_stats(
    eia_stats: pd.DataFrame, runoff_fn: str, countries: list[str]
) -> pd.DataFrame:
    runoff = pd.read_csv(runoff_fn, index_col=0, parse_dates=True)[countries]
    runoff = runoff.groupby(runoff.index.year).sum()

    # fix outliers; exceptional floods in 1977-1979 in ES & PT
    if "ES" in runoff:
        runoff.loc[1978, "ES"] = runoff.loc[1979, "ES"]
    if "PT" in runoff:
        runoff.loc[1978, "PT"] = runoff.loc[1979, "PT"]

    years = eia_stats.index.intersection(runoff.index)
    runoff_eia = runoff.loc[years]

    eia_stats_approximated = {}

    for c in countries:
        X = runoff_eia[c]
        Y = eia_stats.loc[years, c]

        to_predict = runoff.index.difference(eia_stats.index)
        X_pred = runoff.loc[to_predict, c]

        p = Polynomial.fit(X, Y, 1)
        Y_pred = p(X_pred)

        eia_stats_approximated[c] = pd.Series(Y_pred, index=to_predict)

    eia_stats_approximated = pd.DataFrame(eia_stats_approximated)
    return pd.concat([eia_stats, eia_stats_approximated]).sort_index()


logger = logging.getLogger(__name__)

if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake("build_hydro_profile")
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    params_hydro = snakemake.params.hydro

    time = get_snapshots(snakemake.params.snapshots, snakemake.params.drop_leap_day)

    cutout = load_cutout(snakemake.input.cutout)

    years_in_time = pd.DatetimeIndex(time).year.unique()
    cutout_time = pd.DatetimeIndex(cutout.coords["time"].values)

    full_years_available = all(
        pd.Timestamp(f"{year}-01-01") in cutout_time
        and pd.Timestamp(f"{year}-12-31") in cutout_time
        for year in years_in_time
    )

    if full_years_available:
        mask = [pd.Timestamp(t).year in years_in_time for t in cutout_time]
        cutout = cutout.sel(time=cutout_time[mask])
    else:
        cutout = cutout.sel(time=time)

    countries = snakemake.params.countries
    country_shapes = (
        gpd.read_file(snakemake.input.country_shapes)
        .set_index("name")["geometry"]
        .reindex(countries)
    )
    country_shapes.index.name = "countries"

    fn = snakemake.input.eia_electricity
    eia_stats = get_eia_annual_hydro_generation(fn, countries)

    if params_hydro.get("eia_correct_by_capacity"):
        correct_eia_stats_by_capacity(eia_stats, fn, countries)

    if params_hydro.get("eia_approximate_missing"):
        fn = snakemake.input.era5_runoff
        eia_stats = approximate_missing_eia_stats(eia_stats, fn, countries)

    norm_year = params_hydro.get("eia_norm_year")
    missing_years = years_in_time.difference(eia_stats.index)
    if norm_year:
        eia_stats.loc[years_in_time] = eia_stats.loc[norm_year]
    elif missing_years.any():
        for year in missing_years:
            eia_stats.loc[year] = eia_stats.median()

    inflow = cutout.runoff(
        shapes=country_shapes,
        smooth=True,
        lower_threshold_quantile=True,
        normalize_using_yearly=eia_stats,
    )

    if full_years_available:
        inflow = inflow.sel(time=time)

    if "clip_min_inflow" in params_hydro:
        inflow = inflow.where(inflow > params_hydro["clip_min_inflow"], 0)

    inflow.to_netcdf(snakemake.output.profile)
