# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Builds time-varying availability profiles of conventional generators from outages reported on the ENTSO-E Transparency Platform.

The outage notices (unavailability of production and generation units,
15.1.A-D) are cleaned in the same way for both methods:

1. keep the configured carriers and outage types;
2. drop cancelled and withdrawn notices and keep the latest revision of each;
3. convert each notice to unavailable MW (nominal minus available power) and
   merge overlapping notices of a unit, capped at its nominal power;
4. per plant (production unit), take the larger of its own unavailable MW and
   the sum over its generation units, as plants report on either level or both;
5. drop notices of units missing from that year's capacity list (14.1.B);
6. cap the loss of each plant and hour by its capacity minus its actual output
   (16.1.A);
7. keep only country-years reported completely enough: with outages, with at
   least ``MIN_VERIFIED_LOSS`` of the loss in hours with output data and, if
   the carrier has a static availability table, a loss between
   ``min_coverage`` and ``MAX_COVERAGE`` times the loss the table implies.

With ``conventional: availability_profile: method: typical``, the lost energy
per country and month is divided by the installed capacity and averaged per
calendar month over the periods under ``typical``. With ``method: historical``, the
hourly availability of the snapshot years, or of ``historical: year``, is
computed per country, per power plant mapped to an ENTSO-E unit (through
powerplantmatching's ``projectID``) and per bus with mapped power plants. Countries without usable data take the median of the
others (``fallback: median``) or keep the static ``p_max_pu``.

Outputs
-------
``conventional_availability_profiles.csv`` with columns ``carrier``,
``country``, ``bus`` and ``unit`` (empty for country rows), ``period``
(month 1-12 for ``typical``, snapshot for ``historical``), ``p_max_pu``,
``planned`` and ``forced`` (availability lost per outage type, ``typical``
only), ``years`` (number of reference years, ``typical`` only) and ``source``
(``outages`` or ``median``).
"""

import logging
from pathlib import Path

import numpy as np
import pandas as pd

from scripts._helpers import configure_logging, get_snapshots, set_scenario_config
from scripts.definitions.conventional_carriers import PPM_FUELTYPES, entsoe_plant_types

logger = logging.getLogger(__name__)

OUTAGE_TYPES = {"Planned maintenance": "planned", "Unplanned outage": "forced"}
VOID_STATUSES = {"Cancelled", "Withdrawn", "A09", "A13"}
# default reference years, covered by the archived data
FIRST_YEAR = 2015
LAST_YEAR = 2025

# minimum share of a country-year's loss in plant-hours with output data
MIN_VERIFIED_LOSS = 0.9
# minimum share of a country-month's capacity with output data
MIN_VERIFIED_CAPACITY = 0.5
# maximum ratio of reported loss to the loss implied by the static table
MAX_COVERAGE = 1.1

COLUMNS = [
    "carrier",
    "country",
    "bus",
    "unit",
    "period",
    "p_max_pu",
    "planned",
    "forced",
    "years",
    "source",
]


def _periods(p: str) -> set[pd.Period]:
    """Year-months of a period given as `YYYY` or `YYYY-MM`."""
    if len(p) == 7:
        return {pd.Period(p, freq="M")}
    return set(pd.period_range(f"{p}-01", f"{p}-12", freq="M"))


def reference_years(periods: dict) -> list[int]:
    """Calendar years to retrieve for `typical`, without excluded years."""
    include = periods.get("include") or [
        str(y) for y in range(FIRST_YEAR, LAST_YEAR + 1)
    ]
    excluded = {str(p) for p in periods.get("exclude", []) if len(str(p)) == 4}
    return sorted({int(str(p)[:4]) for p in include if str(p)[:4] not in excluded})


def reference_months(periods: dict, years: list[int]) -> pd.PeriodIndex:
    """Year-months selected by `typical`, exclude winning over include."""
    include = periods.get("include") or [str(y) for y in years]
    months = set().union(*(_periods(str(p)) for p in include))
    months -= set().union(
        set(), *(_periods(str(p)) for p in periods.get("exclude", []))
    )
    return pd.PeriodIndex(sorted(months), freq="M")


def snapshot_years(snapshots: dict, drop_leap_day: bool = False) -> list[int]:
    """Calendar years covered by the modelled snapshots."""
    return sorted(set(get_snapshots(snapshots, drop_leap_day).year))


def replay_hours(snapshots: pd.DatetimeIndex, year: int | None) -> pd.DatetimeIndex:
    """
    Hour of outage data replayed at each snapshot.

    Without `year`, the snapshots themselves; else the same month, day and time in
    `year`, with 29 February mapped to 28 February in common years.
    """
    if year is None:
        return snapshots
    leap = pd.Timestamp(year=year, month=1, day=1).is_leap_year
    day = snapshots.day.where(
        ~((snapshots.month == 2) & (snapshots.day == 29)) | leap, 28
    )
    return pd.DatetimeIndex(
        pd.to_datetime(
            dict(
                year=year,
                month=snapshots.month,
                day=day,
                hour=snapshots.hour,
                minute=snapshots.minute,
            )
        )
    ).tz_localize(snapshots.tz)


def relabel_periods(
    df: pd.DataFrame, snapshots: pd.DatetimeIndex, replayed: pd.DatetimeIndex
) -> pd.DataFrame:
    """Map rows per replayed hour back to rows per snapshot."""
    pairs = pd.DataFrame(
        {
            "snapshot": snapshots.tz_localize(None),
            "replayed": replayed.tz_localize(None),
        }
    )
    df = df.assign(replayed=pd.to_datetime(df.period))
    return (
        df.merge(pairs, on="replayed")
        .assign(period=lambda d: d.snapshot)
        .drop(columns=["snapshot", "replayed"])
    )


def load_outages(files: dict[str, list[str]]) -> pd.DataFrame:
    """Outage notices of all countries, with a `country` column."""
    frames = []
    for country, paths in files.items():
        for path in paths:
            df = pd.read_csv(path, parse_dates=["start", "end"])
            if not df.empty:
                frames.append(df.assign(country=country))
    if not frames:
        return pd.DataFrame()
    df = pd.concat(frames, ignore_index=True)
    for col in ["start", "end"]:
        df[col] = pd.to_datetime(df[col], utc=True)
    return df


def clean_outages(
    df: pd.DataFrame, carriers: list[str], outage_types: list[str]
) -> pd.DataFrame:
    """Steps 1-3 of the module docstring, one row per notice with unavailable MW."""
    if df.empty:
        return df
    types = entsoe_plant_types(carriers)
    df = df[df.plant_type.isin(types)]
    df = df.assign(carrier=df.plant_type.map(types)).explode("carrier")
    df = df.assign(outage_type=df.businesstype.map(OUTAGE_TYPES))
    df = df[df.outage_type.isin(outage_types)]
    df = df[~df.docstatus.isin(VOID_STATUSES)]

    latest = df.groupby("mrid").revision.transform("max")
    df = df[df.revision == latest]
    # the same outage is sometimes republished under a new mRID
    df = df.drop_duplicates(
        [
            "carrier",
            "level",
            "production_resource_id",
            "production_resource_psr_name",
            "start",
            "end",
            "avail_qty",
            "businesstype",
        ]
    )

    df = df.assign(
        unit=np.where(
            df.level == "generation",
            df.production_resource_id
            + "|"
            + df.production_resource_psr_name.fillna(""),
            df.production_resource_id,
        ),
        unavailable=(df.nominal_power - df.avail_qty).clip(lower=0),
    )
    df["unavailable"] = df.unavailable.clip(upper=df.nominal_power)
    return df[df.unavailable > 0].reset_index(drop=True)


def merge_overlaps(df: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """
    Non-overlapping segments of unavailable MW per plant and `by`.

    Overlapping notices of a unit are summed per segment and capped at the
    unit's nominal power, then combined per plant (`combine_levels`).
    """
    keys = ["unit", *by]
    events = pd.concat(
        [
            df[[*keys, "start", "unavailable"]].rename(columns={"start": "time"}),
            df[[*keys, "end", "unavailable"]]
            .rename(columns={"end": "time"})
            .assign(unavailable=lambda d: -d.unavailable),
        ]
    )
    events = events.groupby([*keys, "time"], as_index=False).unavailable.sum()
    events = events.sort_values([*keys, "time"])
    events["level"] = events.groupby(keys).unavailable.cumsum().round(6)
    events["until"] = events.groupby(keys).time.shift(-1)
    segments = events.dropna(subset=["until"])
    segments = segments[segments.level > 0]

    nominal = df.groupby("unit").nominal_power.max()
    segments = segments.assign(
        unavailable=np.minimum(segments.level, segments.unit.map(nominal))
    )
    segments = segments.rename(columns={"time": "start", "until": "end"})[
        [*keys, "start", "end", "unavailable"]
    ]
    return combine_levels(segments, by)


def combine_levels(segments: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """
    Step 4 of the module docstring for segments of unit keys.

    Unit keys are "<plant>" for production and "<plant>|<generator>" for
    generation units.
    """
    seg = segments.assign(
        plant=segments.unit.str.split("|").str[0],
        level=np.where(
            segments.unit.str.contains("|", regex=False), "generation", "production"
        ),
    )
    keys = ["plant", *by]
    events = pd.concat(
        [
            seg[[*keys, "level", "start", "unavailable"]].rename(
                columns={"start": "time"}
            ),
            seg[[*keys, "level", "end", "unavailable"]]
            .rename(columns={"end": "time"})
            .assign(unavailable=lambda d: -d.unavailable),
        ]
    )
    events = (
        events.pivot_table(
            index=[*keys, "time"], columns="level", values="unavailable", aggfunc="sum"
        )
        .reindex(columns=["generation", "production"])
        .fillna(0)
        .sort_index()
    )
    levels = events.groupby(level=keys).cumsum().round(6)
    out = levels.max(axis=1).rename("unavailable").reset_index()
    out["end"] = out.groupby(keys).time.shift(-1)
    out = out.dropna(subset=["end"])
    out = out[out.unavailable > 0].rename(columns={"time": "start", "plant": "unit"})
    return out[["unit", *by, "start", "end", "unavailable"]]


def monthly_energy(segments: pd.DataFrame, by: list[str]) -> pd.Series:
    """Unavailable MWh per `by` and month, splitting segments at month ends."""
    seg = segments.assign(
        first=segments.start.dt.tz_localize(None).dt.to_period("M"),
        last=(segments.end - pd.Timedelta("1ns"))
        .dt.tz_localize(None)
        .dt.to_period("M"),
    )
    seg = seg.assign(
        month=[
            pd.period_range(first, last, freq="M")
            for first, last in zip(seg["first"], seg["last"])
        ]
    ).explode("month")
    month_start = seg.month.dt.start_time.dt.tz_localize("UTC")
    month_end = (seg.month + 1).dt.start_time.dt.tz_localize("UTC")
    hours = (
        np.minimum(seg.end, month_end) - np.maximum(seg.start, month_start)
    ).dt.total_seconds() / 3600
    return (seg.unavailable * hours).groupby([*[seg[b] for b in by], seg.month]).sum()


def hourly_segments(segments: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """Mean unavailable MW per `keys` and hour from segments."""
    if segments.empty:
        return pd.DataFrame(columns=[*keys, "hour", "lost"])
    start = segments.start.dt.floor("h")
    n = ((segments.end - start).dt.total_seconds() // 3600).astype(int) + 1
    idx = np.repeat(segments.index.values, n.values)
    offset = np.concatenate([np.arange(k) for k in n.values])
    hours = start.loc[idx].values + offset.astype("timedelta64[h]")
    seg = segments.loc[idx]
    hour = pd.DatetimeIndex(hours, tz="UTC")
    lo = np.maximum(seg.start.values, hour.values)
    hi = np.minimum(seg.end.values, (hour + pd.Timedelta("1h")).values)
    frac = np.clip((hi - lo) / np.timedelta64(1, "h"), 0, None)
    out = pd.DataFrame(
        {
            **{k: seg[k].values for k in keys},
            "hour": hour,
            "lost": seg.unavailable.values * frac,
        }
    )
    out = out[out.lost > 0]
    return out.groupby([*keys, "hour"], as_index=False).lost.sum()


def hourly_loss(
    outages: pd.DataFrame,
    by: list[str],
    headroom: pd.Series | None = None,
    unverified: str = "drop",
) -> pd.DataFrame:
    """
    Unavailable MW per plant, `by` and hour.

    With `headroom` (capacity minus actual output per plant and hour), the loss
    is capped by the headroom. Plant-hours without output data are dropped
    (`unverified="drop"`) or kept uncapped (`unverified="keep"`).
    """
    hourly = hourly_segments(merge_overlaps(outages, by), ["unit", *by])
    if headroom is None:
        return hourly
    room = headroom.reindex(
        pd.MultiIndex.from_arrays([hourly.unit, hourly.hour])
    ).to_numpy(dtype=float)
    hourly = hourly.assign(lost=np.fmin(hourly.lost.to_numpy(dtype=float), room))
    if unverified == "drop":
        hourly = hourly[~np.isnan(room)]
    return hourly


def lost_energy(
    outages: pd.DataFrame, by: list[str], headroom: pd.Series | None = None
) -> pd.Series:
    """
    Unavailable MWh per `by` and month.

    With `headroom`, only plant-hours with output data count, capped as in
    `hourly_loss`.
    """
    if headroom is None:
        return monthly_energy(merge_overlaps(outages, by), by)
    hourly = hourly_loss(outages, by, headroom)
    hourly["month"] = hourly.hour.dt.tz_localize(None).dt.to_period("M")
    return hourly.groupby([*by, "month"]).lost.sum()


def verified_loss_share(outages: pd.DataFrame, headroom: pd.Series) -> pd.Series:
    """Share of reported loss in plant-hours with output data per year."""
    hourly = hourly_loss(outages, ["carrier", "country"])
    verified = pd.MultiIndex.from_arrays([hourly.unit, hourly.hour]).isin(
        headroom.index
    )
    year = hourly.hour.dt.year.rename("year")
    total = hourly.groupby(["carrier", "country", year]).lost.sum()
    return (
        hourly[verified].groupby(["carrier", "country", year[verified]]).lost.sum()
        / total
    ).reindex(total.index, fill_value=0)


def plant_headroom(
    generation: pd.DataFrame, outages: pd.DataFrame, units: pd.DataFrame
) -> pd.Series:
    """
    Capacity minus actual output per plant (production unit) and hour.

    Generation units are mapped to plants of the same country by

    1. the generator name in the outage notices,
    2. a name equal to the plant's,
    3. a name starting with the plant's ("Forsmark block 2 G21"),
    4. a name equal to mapped generators of one plant except for the last word.

    The output of unmapped units is left out, which only loosens the bound.
    """
    named = outages[outages.level == "generation"].drop_duplicates(
        ["country", "production_resource_psr_name"]
    )
    by_generator = dict(
        zip(
            zip(named.country, named.production_resource_psr_name),
            named.production_resource_id,
        )
    )
    plants = units.drop_duplicates("production_resource_id")
    by_name = dict(
        zip(
            zip(plants.country, plants.production_resource_name.str.strip()),
            plants.production_resource_id,
        )
    )

    def plant_of(country, name):
        if (country, name) in by_generator:
            return by_generator[(country, name)]
        if (country, name.strip()) in by_name:
            return by_name[(country, name.strip())]
        prefixes = [
            (len(n), pid)
            for (c, n), pid in by_name.items()
            if c == country and name.startswith(n + " ")
        ]
        return max(prefixes)[1] if prefixes else None

    names = generation.drop_duplicates("unit_code")
    mapping = {
        code: plant_of(c, n)
        for code, c, n in zip(names.unit_code, names.country, names.unit_name)
    }
    stem = names.unit_name.str.strip().str.rsplit(" ", n=1).str[0]
    plant = names.unit_code.map(mapping)
    stems = (
        pd.DataFrame({"country": names.country, "stem": stem, "plant": plant})
        .dropna()
        .drop_duplicates()
    )
    stems = stems[~stems.duplicated(["country", "stem"], keep=False)]
    plant_of_stem = dict(zip(zip(stems.country, stems.stem), stems.plant))
    for code, c, s in zip(names.unit_code, names.country, stem):
        if mapping[code] is None and (c, s) in plant_of_stem:
            mapping[code] = plant_of_stem[(c, s)]
    gen = generation.assign(plant=generation.unit_code.map(mapping)).dropna(
        subset=["plant"]
    )
    unmapped = names[names.unit_code.map(mapping).isna()]
    if len(unmapped):
        logger.info(
            f"Output of {len(unmapped)} generation units not mapped to a plant: "
            f"{sorted(unmapped.unit_name)[:20]}"
        )
    output = gen.groupby(["plant", "time"]).output.sum()
    cap = units.drop_duplicates(["production_resource_id", "year"]).set_index(
        ["production_resource_id", "year"]
    )
    years = output.index.get_level_values("time").year
    capacity = cap.installed_capacity.reindex(
        pd.MultiIndex.from_arrays([output.index.get_level_values("plant"), years])
    ).to_numpy()
    headroom = pd.Series(
        np.clip(capacity - output.to_numpy(), 0, None), index=output.index
    )
    headroom.index.names = ["unit", "hour"]
    return headroom.dropna()


def unit_capacity(files: dict[str, list[str]], carriers: list[str]) -> pd.DataFrame:
    """Installed MW per production unit and year from 14.1.B (`<year>_capacity.csv`)."""
    types = entsoe_plant_types(carriers)
    frames = []
    for country, paths in files.items():
        for path in paths:
            cap = pd.read_csv(path)
            cap = cap[cap.plant_type.isin(types)]
            frames.append(
                cap.assign(
                    carrier=cap.plant_type.map(types),
                    country=country,
                    year=int(Path(path).name[:4]),
                ).explode("carrier")
            )
    columns = [
        "carrier",
        "country",
        "production_resource_id",
        "production_resource_name",
        "year",
        "installed_capacity",
    ]
    frames = [f for f in frames if not f.empty]
    return (
        pd.concat(frames, ignore_index=True)[columns]
        if frames
        else pd.DataFrame(columns=columns)
    )


def drop_unlisted(outages: pd.DataFrame, units: pd.DataFrame) -> pd.DataFrame:
    """Drop notices of units missing from that year's capacity list."""
    listed = set(zip(units.production_resource_id, units.year))
    return outages[
        [
            (u, y) in listed
            for u, y in zip(outages.production_resource_id, outages.start.dt.year)
        ]
    ]


def monthly_capacity(units: pd.DataFrame) -> pd.Series:
    """Capacity energy [MWh] per carrier, country and month."""
    rows = []
    for unit in units.itertuples():
        for month in pd.period_range(f"{unit.year}-01", f"{unit.year}-12", freq="M"):
            hours = month.days_in_month * 24
            rows.append(
                (unit.carrier, unit.country, month, unit.installed_capacity * hours)
            )
    df = pd.DataFrame(rows, columns=["carrier", "country", "month", "capacity"])
    return df.groupby(["carrier", "country", "month"]).capacity.sum()


def verified_capacity(units: pd.DataFrame, headroom: pd.Series) -> pd.Series:
    """Capacity energy [MWh] per carrier, country and month in hours with output."""
    hours = headroom.index.to_frame(index=False)
    hours = hours.assign(
        year=hours.hour.dt.year, month=hours.hour.dt.tz_localize(None).dt.to_period("M")
    )
    count = (
        hours.groupby(["unit", "year", "month"]).size().rename("hours").reset_index()
    )
    count = count.merge(
        units.rename(columns={"production_resource_id": "unit"})[
            ["unit", "year", "carrier", "country", "installed_capacity"]
        ],
        on=["unit", "year"],
    )
    count["capacity"] = count.hours * count.installed_capacity
    return count.groupby(["carrier", "country", "month"]).capacity.sum()


def reported_years(
    outages: pd.DataFrame,
    capacity: pd.Series,
    static: dict[str, str],
    min_coverage: float | None,
    headroom: pd.Series | None = None,
) -> tuple[pd.MultiIndex, pd.DataFrame]:
    """
    Country-years reported completely enough to use (step 7 of the module docstring).

    Parameters
    ----------
    outages : pd.DataFrame
        cleaned outage notices
    capacity : pd.Series
        capacity energy per carrier, country and month, in hours with output data
        if `headroom` is given
    static : dict[str, str]
        static availability table per carrier (`conventional: <carrier>: p_max_pu`)
    min_coverage : float or None
        minimum ratio of reported loss to the loss implied by the static table
    headroom : pd.Series, optional
        capacity minus actual output per plant and hour

    Returns
    -------
    pd.MultiIndex
        (carrier, country, year) to use
    pd.DataFrame
        the check per country-year, for logging
    """

    def annual(series):
        out = series.groupby(
            [
                series.index.get_level_values(0),
                series.index.get_level_values(1),
                series.index.get_level_values(-1).year,
            ]
        ).sum()
        out.index.names = ["carrier", "country", "year"]
        return out

    lost = annual(lost_energy(outages, ["carrier", "country"], headroom))
    possible = annual(capacity)
    check = pd.DataFrame(
        {"capacity": possible / 8760, "lost": lost.reindex(possible.index)}
    )
    check = check[check.capacity > 0]
    check["availability"] = 1 - check.lost / possible.reindex(check.index)
    check["static"] = np.nan
    for carrier, fn in static.items():
        table = pd.read_csv(fn, index_col=0)
        table.columns = table.columns.astype(int)
        for c, k, y in check.index:
            if c == carrier and k in table.index and y in table.columns:
                check.loc[(c, k, y), "static"] = table.at[k, y]
    check["coverage"] = (1 - check.availability) / (1 - check.static)
    keep = check.lost > 0
    if min_coverage is not None:
        keep &= check.static.isna() | check.coverage.between(min_coverage, MAX_COVERAGE)
    if headroom is not None:
        check["verified_loss"] = verified_loss_share(outages, headroom).reindex(
            check.index
        )
        keep &= check.verified_loss >= MIN_VERIFIED_LOSS
    check["used"] = keep
    return check.index[keep], check


def in_years(series: pd.Series, years: pd.MultiIndex) -> pd.Series:
    """Rows of a (carrier, country, month) series within the country-years `years`."""
    keys = pd.MultiIndex.from_arrays(
        [
            series.index.get_level_values("carrier"),
            series.index.get_level_values("country"),
            series.index.get_level_values("month").year,
        ]
    )
    return series[keys.isin(years)]


def typical(
    outages: pd.DataFrame,
    capacity: pd.Series,
    months: pd.PeriodIndex,
    headroom: pd.Series | None = None,
    total_capacity: pd.Series | None = None,
) -> pd.DataFrame:
    """
    Availability per carrier, country and calendar month, averaged over `months`.

    `capacity` is the capacity energy per carrier, country and month in hours
    with output data. A month counts only if this is at least
    `MIN_VERIFIED_CAPACITY` of `total_capacity`.
    """
    total = lost_energy(outages, ["carrier", "country"], headroom)
    per_type = lost_energy(outages, ["carrier", "country", "outage_type"]).unstack(
        "outage_type"
    )
    # split the capped loss by type in proportion to the reported loss
    scale = (total / per_type.sum(axis=1).reindex(total.index)).fillna(0)
    per_type = per_type.reindex(total.index).mul(scale, axis=0)

    cap = capacity[capacity.index.get_level_values("month").isin(months)]
    cap = cap[cap > 0]
    if total_capacity is not None:
        share = cap / total_capacity.reindex(cap.index)
        cap = cap[share >= MIN_VERIFIED_CAPACITY]
    lost = pd.DataFrame(
        {
            "p_max_pu": total.reindex(cap.index, fill_value=0),
            **{
                t: per_type.get(t, pd.Series(dtype=float)).reindex(
                    cap.index, fill_value=0
                )
                for t in ["planned", "forced"]
            },
        }
    ).div(cap, axis=0)
    monthly = lost.assign(p_max_pu=1 - lost.p_max_pu).clip(0, 1)
    monthly["period"] = monthly.index.get_level_values("month").month
    profile = monthly.groupby(["carrier", "country", "period"]).mean()
    profile["years"] = monthly.groupby(["carrier", "country", "period"]).size()
    return profile.reset_index().assign(bus="", unit="")


def hourly_capacity(capacity: pd.Series, hours: pd.DatetimeIndex) -> pd.DataFrame:
    """Mean MW per hour, carrier and country from capacity energy per month."""
    months = capacity.index.get_level_values("month")
    mw = capacity / (months.days_in_month * 24).to_numpy()
    mw = mw.unstack(["carrier", "country"])
    return mw.reindex(hours.tz_localize(None).to_period("M")).set_axis(hours)


def historical(
    outages: pd.DataFrame,
    capacity: pd.Series,
    hours: pd.DatetimeIndex,
    headroom: pd.Series | None = None,
    plant_units: pd.DataFrame | None = None,
    powerplants: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """
    Hourly availability per carrier and country, power plant and bus.

    Parameters
    ----------
    outages : pd.DataFrame
        cleaned outage notices
    capacity : pd.Series
        capacity energy per carrier, country and month of the country-years to
        use; other hours stay empty
    hours : pd.DatetimeIndex
        hours to compute
    headroom : pd.Series, optional
        capacity minus actual output per plant and hour; hours without it count
        as reported
    plant_units : pd.DataFrame, optional
        ENTSO-E unit keys of `outages` mapped to indices of `powerplants`
    powerplants : pd.DataFrame, optional
        clustered power plants, for the plant and bus rows
    """
    hours = pd.DatetimeIndex(hours).tz_convert("UTC")
    if powerplants is not None:
        powerplants = powerplants.set_axis(powerplants.index.astype(str))
    lost = hourly_loss(outages, ["carrier", "country"], headroom, unverified="keep")
    lost = lost.pivot_table(
        index="hour", columns=["carrier", "country"], values="lost", aggfunc="sum"
    )
    cap = hourly_capacity(capacity, hours)
    lost = lost.reindex(index=hours, columns=cap.columns).fillna(0)
    national = (1 - lost / cap.where(cap > 0)).clip(0, 1)

    profiles = {
        (carrier, country, "", ""): national[(carrier, country)]
        for carrier, country in national.columns
    }

    if plant_units is not None and not plant_units.empty:
        mapped = plant_units.merge(
            outages[["unit", "carrier", "country"]].drop_duplicates(), on="unit"
        )
        plants = {}
        for (plant, carrier, country), group in mapped.groupby(
            ["plant", "carrier", "country"]
        ):
            if (carrier, country) not in national:
                continue
            notices = outages[
                outages.unit.isin(group.unit) & (outages.carrier == carrier)
            ]
            mw = (
                hourly_loss(notices, ["carrier", "country"], headroom, "keep")
                .groupby("hour")
                .lost.sum()
                .reindex(hours, fill_value=0)
            )
            # combined over reporting levels like the losses
            nominal = (
                notices.groupby(["production_resource_id", "level", "unit"])
                .nominal_power.max()
                .groupby(["production_resource_id", "level"])
                .sum()
                .unstack()
                .max(axis=1)
                .sum()
            )
            plants[(carrier, country, plant)] = (
                (1 - mw / nominal)
                .clip(0, 1)
                .where(national[(carrier, country)].notna())
            )
        for (carrier, country, plant), p in plants.items():
            bus = powerplants.bus.get(plant, "") if powerplants is not None else ""
            profiles[(carrier, country, str(bus), str(plant))] = p
        if powerplants is not None:
            profiles.update(bus_profiles(plants, national, powerplants))

    if not profiles:
        return pd.DataFrame(columns=COLUMNS)
    df = pd.DataFrame(profiles)
    df.columns.names = ["carrier", "country", "bus", "unit"]
    df.index = hours.tz_localize(None).rename("period")
    df = df.stack(df.columns.names, future_stack=True).rename("p_max_pu").dropna()
    return df.reset_index()


def bus_profiles(
    plants: dict[tuple, pd.Series], national: pd.DataFrame, powerplants: pd.DataFrame
) -> dict[tuple, pd.Series]:
    """Capacity-weighted availability per bus with mapped plants (see `historical`)."""
    out = {}
    mapped = pd.DataFrame(
        [(c, k, p) for c, k, p in plants], columns=["carrier", "country", "plant"]
    )
    mapped["bus"] = mapped.plant.map(powerplants.bus)
    for (carrier, country, bus), group in mapped.dropna(subset=["bus"]).groupby(
        ["carrier", "country", "bus"]
    ):
        fueltypes = PPM_FUELTYPES.get(carrier, [])
        at_bus = powerplants[
            (powerplants.bus == bus) & powerplants.Fueltype.isin(fueltypes)
        ]
        if at_bus.empty or (carrier, country) not in national:
            continue
        weighted = sum(
            at_bus.Capacity[i]
            * plants.get((carrier, country, i), national[(carrier, country)])
            for i in at_bus.index
        )
        out[(carrier, country, str(bus), "")] = weighted / at_bus.Capacity.sum()
    return out


def map_units_to_plants(outages: pd.DataFrame, ppl: pd.DataFrame) -> pd.DataFrame:
    """
    Map ENTSO-E units to power plant indices of `ppl` by the ENTSO-E codes in
    powerplantmatching's `projectID`, where a code belongs to exactly one power plant.
    """
    ppl = ppl.set_axis(ppl.index.astype(str))
    codes = (
        ppl.projectID.fillna("")
        .str.extractall(r"'ENTSOE': \{([^}]*)\}")[0]
        .str.findall(r"'([^']+)'")
    )
    code_rows = [(code, idx[0]) for idx, found in codes.items() for code in found]
    plant_of_code = pd.DataFrame(code_rows, columns=["code", "plant"]).drop_duplicates()
    plant_of_code = (
        plant_of_code[~plant_of_code.code.duplicated(keep=False)]
        .set_index("code")
        .plant
    )
    units = outages.drop_duplicates("unit")
    return (
        pd.DataFrame(
            {
                "unit": units.unit,
                "plant": units.production_resource_id.map(plant_of_code),
            }
        )
        .dropna()
        .reset_index(drop=True)
    )


def add_fallback(
    df: pd.DataFrame, countries: list[str], carriers: list[str], fallback: str
) -> pd.DataFrame:
    """Add the median of the countries with data for countries without."""
    df = df.assign(source="outages")
    for carrier in sorted(set(carriers) - set(df.carrier)):
        logger.warning(
            f"No country-year passes the reporting check for {carrier}; its "
            "generators keep their static p_max_pu. Check the reporting check above, "
            "or widen `typical: include`."
        )
    if fallback != "median" or df.empty:
        return df
    national = df[(df.unit.fillna("") == "") & (df.bus.fillna("") == "")]
    median = national.groupby(["carrier", "period"], as_index=False).p_max_pu.median()
    extra = []
    for carrier in carriers:
        have = set(national.loc[national.carrier == carrier, "country"])
        for country in sorted(set(countries) - have):
            extra.append(
                median[median.carrier == carrier].assign(
                    country=country, bus="", unit="", source="median"
                )
            )
    return pd.concat([df, *extra], ignore_index=True) if extra else df


def check_generation_coverage(
    generation: pd.DataFrame, outages: pd.DataFrame, carriers: list[str]
) -> None:
    """Fail if a carrier has outages but no actual output to bound them with."""
    types = entsoe_plant_types(carriers)
    covered = {c for t in generation.plant_type.unique() for c in types.get(t, [])}
    missing = set(outages.carrier.unique()) - covered
    if missing:
        raise ValueError(
            f"No actual generation per unit (16.1.A) for carriers {sorted(missing)} "
            "in the countries and years with outages, so their outages cannot be "
            "checked against the output of the plants."
        )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "build_conventional_availability_profiles",
            configfiles="config/test/config.nuclear-typical.yaml",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    params = snakemake.params.availability_profile
    carriers, method = params["carriers"], params["method"]
    periods, historical_year = params["typical"], params["historical"]["year"]
    if method == "historical" and (periods["include"] or periods["exclude"]):
        logger.warning("`typical` settings are ignored with `method: historical`.")
    if method == "typical" and historical_year is not None:
        logger.warning("`historical` settings are ignored with `method: typical`.")
    countries, years = snakemake.params.countries, snakemake.params.years

    def per_country(kind):
        return {
            c: [f for f in snakemake.input[kind] if f"/{c}/" in f] for c in countries
        }

    outages = clean_outages(
        load_outages(per_country("outages")), carriers, params["outage_types"]
    )
    units = unit_capacity(per_country("capacity"), carriers)
    outages = drop_unlisted(outages, units)
    logger.info(
        f"{len(outages)} outage notices of {outages.unit.nunique()} units in "
        f"{outages.country.nunique()} countries."
    )

    types = entsoe_plant_types(carriers)
    generation = pd.concat(
        [pd.read_csv(f) for f in snakemake.input.generation], ignore_index=True
    )
    generation = generation[
        generation.plant_type.isin(types) & generation.country.isin(countries)
    ]
    generation["time"] = pd.to_datetime(generation.time, utc=True)
    check_generation_coverage(generation, outages, carriers)
    headroom = plant_headroom(generation, outages, units)
    logger.info(
        f"Output data for {headroom.index.get_level_values('unit').nunique()} plants "
        "bounds the reported losses."
    )

    total_capacity = monthly_capacity(units)
    capacity = verified_capacity(units, headroom)
    used, check = reported_years(
        outages, capacity, snakemake.params.static, params["min_coverage"], headroom
    )
    with pd.option_context("display.width", 200, "display.max_rows", None):
        logger.info(f"Reporting check per country-year:\n{check.round(3)}")

    if method == "typical":
        months = reference_months(periods, years)
        df = typical(
            outages, in_years(capacity, used), months, headroom, total_capacity
        )
    else:
        snapshots = get_snapshots(
            snakemake.params.snapshots, snakemake.params.drop_leap_day
        ).tz_localize("UTC")
        replayed = replay_hours(snapshots, historical_year)
        hours = replayed.unique().sort_values()
        ppl = pd.read_csv(snakemake.input.powerplants, index_col=0)
        plant_units = map_units_to_plants(outages, ppl)
        logger.info(
            f"{plant_units.plant.nunique()} power plants mapped to ENTSO-E units."
        )
        df = historical(
            outages,
            in_years(total_capacity, used),
            hours,
            headroom,
            plant_units,
            ppl,
        )
        if historical_year is not None:
            df = relabel_periods(df, snapshots, replayed)

    df = add_fallback(df, countries, carriers, params["fallback"])
    df.reindex(columns=COLUMNS).to_csv(snakemake.output[0], index=False)

    if method == "typical":
        table = df.pivot_table(
            index=["carrier", "country"], columns="period", values="p_max_pu"
        )
        with pd.option_context("display.width", 200, "display.max_rows", None):
            logger.info(f"Monthly availability:\n{table.round(2)}")
