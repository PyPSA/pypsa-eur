# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Retrieves outages and installed capacities per unit of one country and year from the ENTSO-E Transparency Platform.

Queries the unavailability of generation units (15.1.A/B) and production units
(15.1.C/D) and the installed capacity per production unit (14.1.B). The API
token is read from the environment variable ``ENTSOE_API_TOKEN``. All
production types are kept, so the files do not depend on the configuration
and match the archived ones.

Outputs
-------
- ``outages``: one row per outage period, clipped to the year, with ``level``
  "generation" or "production".
- ``capacity``: installed capacity per production unit.
"""

import logging
import os
import re
import time
from collections.abc import Callable

import pandas as pd
from bs4 import BeautifulSoup
from entsoe import EntsoePandasClient, EntsoeRawClient
from entsoe.exceptions import NoMatchingDataError
from entsoe.mappings import PSRTYPE_MAPPINGS
from requests.exceptions import HTTPError, RequestException

from scripts._helpers import configure_logging, set_scenario_config

logger = logging.getLogger(__name__)

# bidding zones of countries that report per zone (DE_AT_LU until 2018-09-30)
AREAS = {
    "DE": ["DE_LU", "DE_AT_LU"],
    "DK": ["DK_1", "DK_2"],
}

OUTAGE_COLUMNS = [
    "mrid",
    "revision",
    "docstatus",
    "businesstype",
    "plant_type",
    "biddingzone_domain",
    "production_resource_id",
    "production_resource_name",
    "production_resource_psr_name",
    "nominal_power",
    "avail_qty",
    "start",
    "end",
    "level",
]


def redact(error: Exception) -> str:
    """The error message without the API token, which request URLs carry."""
    return re.sub(r"securityToken=[^&\s]+", "securityToken=***", str(error))


def with_retries(func: Callable, *args, attempts: int = 4, **kwargs):
    """Call an API query, retrying HTTP and connection errors with a linear backoff."""
    for attempt in range(1, attempts + 1):
        try:
            return func(*args, **kwargs)
        except NoMatchingDataError:
            raise
        except (HTTPError, RequestException) as e:
            status = getattr(getattr(e, "response", None), "status_code", None)
            if attempt == attempts:
                raise RuntimeError(
                    f"{func.__name__} failed (HTTP {status}): {redact(e)}"
                ) from None
            wait = 30 * attempt
            logger.warning(
                f"{func.__name__} failed (attempt {attempt}/{attempts}, "
                f"HTTP {status}): {redact(e)}. Retrying in {wait} s."
            )
            time.sleep(wait)


# entsoe-py stops without error after 5000 documents per query
DOCUMENT_CAP = 4800


def query_window(
    query: Callable, area: str, start: pd.Timestamp, end: pd.Timestamp
) -> pd.DataFrame:
    """
    Query outages of one area, splitting windows near the document cap.

    A capped year is split into months, shorter windows in half, recursively.
    The row count is used as trigger since it is never below the document count.
    """
    df = with_retries(query, area, start=start, end=end)
    if len(df) >= DOCUMENT_CAP and end - start > pd.Timedelta("1D"):
        logger.warning(
            f"{area} {start:%Y-%m-%d}..{end:%Y-%m-%d}: {len(df)} outage periods, near "
            "the API's cap of 5000 documents; splitting the window."
        )
        bounds = pd.date_range(start, end, freq="MS")
        if len(bounds) < 3 or bounds[0] != start or bounds[-1] != end:
            bounds = pd.DatetimeIndex([start, start + (end - start) / 2, end])
        parts = []
        for a, b in zip(bounds[:-1], bounds[1:]):
            try:
                parts.append(query_window(query, area, a, b))
            except NoMatchingDataError:
                pass
        return pd.concat(parts) if parts else df.iloc[:0]
    return df


def query_outages(
    client: EntsoePandasClient, area: str, start: pd.Timestamp, end: pd.Timestamp
) -> list[pd.DataFrame]:
    """Outages of generation and production units of one area, tagged by `level`."""
    frames = []
    for level, query in [
        ("generation", client.query_unavailability_of_generation_units),
        ("production", client.query_unavailability_of_production_units),
    ]:
        t = time.time()
        parts = []
        try:
            parts.append(query_window(query, area, start, end))
        except NoMatchingDataError:
            pass
        if not parts:
            logger.info(f"{area} {level}: no outages ({time.time() - t:.0f} s)")
            continue
        df = pd.concat(parts, ignore_index=True)
        logger.info(
            f"{area} {level}: {len(df)} outage periods ({time.time() - t:.0f} s)"
        )
        frames.append(df.assign(level=level))
    return frames


def parse_capacity_per_unit(xml: str) -> pd.DataFrame:
    """
    Parse an installed capacity per unit document (14.1.B).

    The entsoe-py parser fails on current responses, which miss a tag it expects.
    """
    # the raw client decodes the UTF-8 response as Latin-1
    try:
        xml = xml.encode("latin-1").decode("utf-8")
    except (UnicodeEncodeError, UnicodeDecodeError):
        pass
    soup = BeautifulSoup(xml, "html.parser")
    rows = []
    for ts in soup.find_all("timeseries"):
        psr = ts.find("psrtype").text
        rows.append(
            {
                "production_resource_id": ts.find("registeredresource.mrid").text,
                "production_resource_name": ts.find("registeredresource.name").text,
                "plant_type": PSRTYPE_MAPPINGS.get(psr, psr),
                "biddingzone_domain": ts.find("inbiddingzone_domain.mrid").text,
                "installed_capacity": float(ts.find("quantity").text),
                "valid_from": ts.find("timeinterval").find("start").text,
            }
        )
    return pd.DataFrame(
        rows,
        columns=[
            "production_resource_id",
            "production_resource_name",
            "plant_type",
            "biddingzone_domain",
            "installed_capacity",
            "valid_from",
        ],
    )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "retrieve_entsoe_unavailability",
            configfiles="config/test/config.nuclear-typical.yaml",
            country="FR",
            year="2024",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    country = snakemake.wildcards.country
    year = int(snakemake.wildcards.year)
    start = pd.Timestamp(f"{year}-01-01", tz="UTC")
    end = pd.Timestamp(f"{year + 1}-01-01", tz="UTC")

    token = os.environ.get("ENTSOE_API_TOKEN")
    assert token, (
        "ENTSOE API token must be provided (environment variable ENTSOE_API_TOKEN)!"
    )
    client = EntsoePandasClient(api_key=token)
    raw_client = EntsoeRawClient(api_key=token)

    outages, capacity = [], []
    for area in AREAS.get(country, [country]):
        outages += query_outages(client, area, start, end)
        try:
            xml = with_retries(
                raw_client.query_installed_generation_capacity_per_unit,
                area,
                start=start,
                end=end,
            )
            capacity.append(parse_capacity_per_unit(xml))
        except NoMatchingDataError:
            logger.info(f"{area}: no installed capacity per unit")

    if outages:
        df = pd.concat(outages, ignore_index=True)
        for col in ["start", "end"]:
            df[col] = pd.to_datetime(df[col], utc=True)
        df["start"] = df.start.clip(lower=start)
        df["end"] = df.end.clip(upper=end)
        df = df[df.end > df.start].reindex(columns=OUTAGE_COLUMNS)
        df = df.drop_duplicates(["mrid", "revision", "start", "end", "level"])
    else:
        df = pd.DataFrame(columns=OUTAGE_COLUMNS)
    df.to_csv(snakemake.output.outages, index=False)

    cap = (
        pd.concat(capacity, ignore_index=True).drop_duplicates("production_resource_id")
        if capacity
        else parse_capacity_per_unit("")
    )
    cap.to_csv(snakemake.output.capacity, index=False)
    logger.info(
        f"{country} {year}: {len(df)} outage periods, "
        f"{len(cap)} production units with installed capacity."
    )
