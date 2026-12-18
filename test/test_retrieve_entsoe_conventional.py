# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Unit tests for the ENTSO-E retrieval of conventional outages and actual generation.

They pin the conversion of entsoe-py's frames into the archived file format, and that the
API token never ends up in a log or error message.
"""

import pandas as pd
import pytest
from requests.exceptions import HTTPError

from scripts.retrieve_entsoe_actual_generation import COLUMNS, hourly_output, to_long
from scripts.retrieve_entsoe_unavailability import redact, with_retries


def wide_day(columns):
    """A day of 15-min values in Paris time, as entsoe-py returns it (end inclusive)."""
    index = pd.date_range(
        "2024-03-31 01:00", "2024-04-01 02:00", freq="15min", tz="Europe/Paris"
    )
    return pd.DataFrame(
        {col: range(len(index)) for col in columns},
        index=index,
        columns=pd.MultiIndex.from_tuples(columns),
    )


def test_to_long_keeps_generation_of_the_day_in_utc():
    df = wide_day(
        [
            ("PALUEL 1", "Nuclear", "Actual Aggregated", "17W100P100P0298H"),
            ("REVIN 1", "Hydro Pumped Storage", "Actual Aggregated", "17W1"),
            ("REVIN 1", "Hydro Pumped Storage", "Actual Consumption", "17W1"),
        ]
    )
    end = pd.Timestamp("2024-04-01", tz="UTC")
    long = to_long(df, end)

    assert set(long.unit_code) == {"17W100P100P0298H", "17W1"}
    assert len(long) == 2 * 96  # consumption dropped, next day's first value too
    assert str(long.time.dt.tz) == "UTC"
    assert long.time.max() < end


def test_to_long_without_consumption_level():
    # with no consumption, entsoe-py appends the "Actual Aggregated" level last
    df = wide_day([("PALUEL 1", "Nuclear", "17W100P100P0298H", "Actual Aggregated")])
    long = to_long(df, pd.Timestamp("2024-04-01", tz="UTC"))
    assert set(long.unit_code) == {"17W100P100P0298H"}
    assert set(long.plant_type) == {"Nuclear"}


def test_hourly_output_matches_archive_format():
    t = pd.Timestamp("2024-01-01", tz="UTC")
    df = pd.DataFrame(
        {
            "unit_code": ["U"] * 5,
            # quarter hours of one hour; the last row is the same unit from another area
            "time": [t + pd.Timedelta(minutes=15 * i) for i in range(4)] + [t],
            "unit_name": "Unit",
            "plant_type": "Nuclear",
            "output": [100.0, 200.0, 300.0, 400.0, 100.0],
        }
    )
    hours = pd.date_range(t, periods=3, freq="h")
    out = hourly_output(df, "FR", hours)
    assert list(out.columns) == COLUMNS
    assert len(out) == 3  # hours without reports are kept, empty
    assert out.output.iloc[0] == 250.0
    assert out.output.iloc[1:].isna().all()
    assert (out.country == "FR").all() and (out.unit_name == "Unit").all()
    assert list(hourly_output(df.iloc[:0], "FR", hours).columns) == COLUMNS


def test_token_is_redacted_from_errors(monkeypatch):
    url = "https://web-api.tp.entsoe.eu/api?documentType=A73&securityToken=SECRET&x=1"
    assert "SECRET" not in redact(HTTPError(f"400 Client Error for url: {url}"))

    def failing(*args, **kwargs):
        raise HTTPError(f"400 Client Error for url: {url}")

    monkeypatch.setattr("time.sleep", lambda s: None)
    with pytest.raises(RuntimeError) as info:
        with_retries(failing, attempts=2)
    assert "SECRET" not in str(info.value)
    assert info.value.__cause__ is None and info.value.__suppress_context__
