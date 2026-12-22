# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Retrieves the hourly output per generation unit of one country and year from the ENTSO-E Transparency Platform.

Queries the actual generation output per generation unit (16.1.A). The API
token is read from the environment variable ``ENTSOE_API_TOKEN``. The API
serves one day per request, so the days are queried in parallel with the
job's threads. All conventional production types are kept, so the files do
not depend on the configuration and match the archived ones.

Germany is queried per control area; units published under several areas
are kept once. The output is averaged to hours in UTC, with a row for every
unit and hour of the year, empty where the unit reported nothing.

Outputs
-------
``{country}/{year}.csv``: ``unit_code``, ``time`` (UTC), ``unit_name``,
``plant_type``, ``country`` and ``output`` [MW] per unit and hour.
"""

import logging
import os
import threading
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
from entsoe import EntsoePandasClient
from entsoe.exceptions import NoMatchingDataError

from scripts._helpers import configure_logging, set_scenario_config
from scripts.definitions.conventional_carriers import ENTSOE_PLANT_TYPES
from scripts.retrieve_entsoe_unavailability import with_retries

logger = logging.getLogger(__name__)

# areas of countries that do not publish under their country code
AREAS = {
    "DE": ["DE_TENNET", "DE_AMPRION", "DE_TRANSNET", "DE_50HZ"],
    "DK": ["DK_1", "DK_2"],
}

COLUMNS = ["unit_code", "time", "unit_name", "plant_type", "country", "output"]

KINDS = {"Actual Aggregated", "Actual Consumption"}


def query_day(
    client: EntsoePandasClient, area: str, start: pd.Timestamp
) -> pd.DataFrame:
    """Output per unit of one area and day in long format."""
    end = start + pd.Timedelta("1D")
    try:
        df = with_retries(
            client.query_generation_per_plant,
            area,
            start=start,
            end=end,
            include_eic=True,
        )
    except NoMatchingDataError:
        return pd.DataFrame(columns=COLUMNS[:4] + ["output"])
    return to_long(df, end)


def to_long(df: pd.DataFrame, end: pd.Timestamp) -> pd.DataFrame:
    """
    Convert entsoe-py's wide frame of one day to rows of unit, time and output.

    Column tuples hold the unit name, production type, EIC code and "Actual
    Aggregated" or "Actual Consumption" in varying order. Only generation is kept.
    """
    frames = []
    for col in df.columns:
        kind = next((x for x in col if x in KINDS), "Actual Aggregated")
        if kind != "Actual Aggregated":
            continue
        name, plant_type, *rest = [x for x in col if x not in KINDS]
        s = df[col].dropna()
        frames.append(
            pd.DataFrame(
                {
                    "unit_code": rest[0] if rest else name,
                    "time": s.index.tz_convert("UTC"),
                    "unit_name": name,
                    "plant_type": plant_type,
                    "output": s.to_numpy(dtype=float),
                }
            )
        )
    if not frames:
        return pd.DataFrame(columns=COLUMNS[:4] + ["output"])
    long = pd.concat(frames, ignore_index=True)
    # entsoe-py includes the first value of the next day
    return long[long.time < end]


def hourly_output(
    df: pd.DataFrame, country: str, hours: pd.DatetimeIndex
) -> pd.DataFrame:
    """
    Hourly mean output per unit, with a row for each unit and hour of `hours`.

    The API omits the hours of offline units. They are kept empty, which
    `build_conventional_availability_profiles` reads as zero output.
    """
    if df.empty:
        return pd.DataFrame(columns=COLUMNS)
    df = df.drop_duplicates(["unit_code", "time"])
    df = df.assign(time=pd.to_datetime(df.time, utc=True).dt.floor("h"))
    units = df.groupby("unit_code")[["unit_name", "plant_type"]].first()
    output = df.groupby(["unit_code", "time"]).output.mean()
    grid = pd.MultiIndex.from_product([units.index, hours], names=["unit_code", "time"])
    return (
        output.reindex(grid)
        .reset_index()
        .join(units, on="unit_code")
        .assign(country=country)
        .reindex(columns=COLUMNS)
    )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "retrieve_entsoe_actual_generation",
            configfiles="config/test/config.nuclear-typical.yaml",
            country="FR",
            year="2024",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    country = snakemake.wildcards.country
    year = int(snakemake.wildcards.year)
    days = pd.date_range(f"{year}-01-01", f"{year}-12-31", freq="D", tz="UTC")

    token = os.environ.get("ENTSOE_API_TOKEN")
    assert token, (
        "ENTSOE API token must be provided (environment variable ENTSOE_API_TOKEN)!"
    )
    local = threading.local()

    def query(task: tuple[str, pd.Timestamp]) -> pd.DataFrame:
        # one client per thread, as HTTP sessions are not thread-safe
        if not hasattr(local, "client"):
            local.client = EntsoePandasClient(api_key=token)
        return query_day(local.client, *task)

    types = {t for ts in ENTSOE_PLANT_TYPES.values() for t in ts}
    tasks = [(area, day) for area in AREAS.get(country, [country]) for day in days]
    frames = []
    with ThreadPoolExecutor(max_workers=snakemake.threads) as pool:
        for i, frame in enumerate(pool.map(query, tasks), 1):
            frames.append(frame)
            if i % 30 == 0 or i == len(tasks):
                logger.info(f"{country} {year}: {i}/{len(tasks)} area-days queried.")

    df = pd.concat(frames, ignore_index=True)
    hours = pd.date_range(
        days[0], days[-1] + pd.Timedelta("1D"), freq="h", inclusive="left"
    )
    df = hourly_output(df[df.plant_type.isin(types)], country, hours)
    df.to_csv(snakemake.output[0], index=False)
    logger.info(
        f"{country} {year}: {df.unit_code.nunique()} units, {len(df)} unit-hours."
    )
