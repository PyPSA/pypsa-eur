# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Tests for `build_conventional_availability_profiles` on synthetic ENTSO-E outage notices.
"""

import numpy as np
import pandas as pd
import pytest

from scripts.add_electricity import (
    attach_conventional_availability_profiles,
    availability_profiles,
)
from scripts.build_conventional_availability_profiles import (
    add_fallback,
    clean_outages,
    drop_unlisted,
    historical,
    lost_energy,
    map_units_to_plants,
    merge_overlaps,
    monthly_capacity,
    monthly_energy,
    plant_headroom,
    reference_months,
    reference_years,
    relabel_periods,
    replay_hours,
    reported_years,
    typical,
    verified_capacity,
    verified_loss_share,
)


def _notice(mrid, start, end, avail=0.0, nominal=500.0, revision=1, **kw):
    return {
        "mrid": mrid,
        "revision": revision,
        "docstatus": kw.get("docstatus"),
        "businesstype": kw.get("businesstype", "Planned maintenance"),
        "plant_type": kw.get("plant_type", "Nuclear"),
        "production_resource_id": kw.get("plant", "P1"),
        "production_resource_psr_name": kw.get("unit", "G1")
        if kw.get("level", "generation") == "generation"
        else None,
        "nominal_power": nominal,
        "avail_qty": avail,
        "start": pd.Timestamp(start, tz="UTC"),
        "end": pd.Timestamp(end, tz="UTC"),
        "level": kw.get("level", "generation"),
        "country": kw.get("country", "XX"),
    }


def _units(mw_by_year, unit="P1"):
    return pd.DataFrame(
        [
            {
                "carrier": "nuclear",
                "country": "XX",
                "production_resource_id": unit,
                "year": y,
                "installed_capacity": mw,
            }
            for y, mw in mw_by_year.items()
        ]
    )


def _capacity(mw_by_year):
    return monthly_capacity(_units(mw_by_year))


def _clean(*notices, outage_types=("planned", "forced")):
    return clean_outages(pd.DataFrame(notices), ["nuclear"], list(outage_types))


def test_latest_revision_and_void_notices():
    df = _clean(
        _notice("a", "2024-01-01", "2024-01-11", revision=1),
        _notice("a", "2024-01-01", "2024-01-03", revision=2),
        _notice("b", "2024-02-01", "2024-02-11", docstatus="Cancelled"),
        _notice("c", "2024-03-01", "2024-03-02", plant_type="Fossil Gas"),
    )
    assert list(df.mrid) == ["a"]
    assert df.end.iloc[0] == pd.Timestamp("2024-01-03", tz="UTC")


def test_outage_types_filter():
    df = _clean(
        _notice("a", "2024-01-01", "2024-01-02"),
        _notice("b", "2024-01-05", "2024-01-06", businesstype="Unplanned outage"),
        outage_types=["planned"],
    )
    assert list(df.outage_type) == ["planned"]


def test_plant_levels_combined_not_dropped_or_doubled():
    # refuelling of the production unit (1000 MW, 10 days), a generator trip inside it
    # (500 MW) and one outside it (500 MW, 1 day)
    df = _clean(
        _notice(
            "a", "2024-01-01", "2024-01-11", nominal=1000, level="production", unit=None
        ),
        _notice("b", "2024-01-03", "2024-01-04", nominal=500, unit="G1"),
        _notice("c", "2024-01-20", "2024-01-21", nominal=500, unit="G2"),
    )
    energy = monthly_energy(
        merge_overlaps(df, ["carrier", "country"]), ["carrier", "country"]
    )
    assert energy.sum() == pytest.approx(1000 * 10 * 24 + 500 * 24)


def test_overlaps_capped_at_nominal():
    # forced outage during planned maintenance: 500 MW down, not 900
    df = _clean(
        _notice("a", "2024-01-01", "2024-01-11", avail=0),
        _notice(
            "b", "2024-01-05", "2024-01-06", avail=100, businesstype="Unplanned outage"
        ),
    )
    seg = merge_overlaps(df, ["carrier", "country"])
    assert seg.unavailable.max() == pytest.approx(500)
    energy = monthly_energy(seg, ["carrier", "country"])
    assert energy.sum() == pytest.approx(500 * 10 * 24)


def test_month_boundary_split():
    df = _clean(_notice("a", "2024-01-31 12:00", "2024-02-01 12:00", avail=250))
    energy = monthly_energy(
        merge_overlaps(df, ["carrier", "country"]), ["carrier", "country"]
    )
    assert energy.loc[("nuclear", "XX", pd.Period("2024-01"))] == pytest.approx(
        250 * 12
    )
    assert energy.loc[("nuclear", "XX", pd.Period("2024-02"))] == pytest.approx(
        250 * 12
    )


def test_typical_averages_years_per_calendar_month():
    # January 2023 fully out, January 2024 half out: mean 0.25 available
    df = _clean(
        _notice("a", "2023-01-01", "2023-02-01", nominal=1000),
        _notice("b", "2024-01-01", "2024-02-01", nominal=1000, avail=500),
    )
    capacity = _capacity({2023: 1000.0, 2024: 1000.0})
    months = reference_months(
        {"include": ["2023", "2024"], "exclude": []}, [2023, 2024]
    )
    profile = typical(df, capacity, months).set_index(["country", "period"])
    assert profile.at[("XX", 1), "p_max_pu"] == pytest.approx(0.25)
    assert profile.at[("XX", 1), "planned"] == pytest.approx(0.75)
    assert profile.at[("XX", 2), "p_max_pu"] == pytest.approx(1.0)
    assert profile.at[("XX", 1), "years"] == 2


def test_typical_periods():
    assert reference_years({"include": [], "exclude": ["2022"]}) == [
        2015,
        2016,
        2017,
        2018,
        2019,
        2020,
        2021,
        2023,
        2024,
        2025,
    ]
    months = reference_months(
        {"include": ["2023", "2024-02"], "exclude": ["2023-07"]}, [2023, 2024]
    )
    assert len(months) == 12
    assert pd.Period("2023-07") not in months
    assert pd.Period("2024-02") in months


def test_median_fallback():
    df = pd.DataFrame(
        {
            "carrier": "nuclear",
            "country": ["AA", "BB", "CC"],
            "bus": "",
            "unit": "",
            "period": 1,
            "p_max_pu": [0.6, 0.8, 0.9],
        }
    )
    out = add_fallback(df, ["AA", "BB", "CC", "PL"], ["nuclear"], "median")
    pl = out[out.country == "PL"]
    assert pl.p_max_pu.item() == pytest.approx(0.8)
    assert pl.source.item() == "median"
    assert np.isclose(
        add_fallback(df, ["PL"], ["nuclear"], "static").p_max_pu, [0.6, 0.8, 0.9]
    ).all()


def test_min_coverage_drops_underreported_years(tmp_path):
    # table says 10% lost in both years; 2023 reports 9.9%, 2024 only 0.4%
    df = _clean(
        _notice("a", "2023-01-01", "2023-02-07 04:48", nominal=10000),
        _notice("b", "2024-01-01", "2024-01-08", nominal=500),
    )
    capacity = _capacity({2023: 10000.0, 2024: 10000.0})
    table = tmp_path / "p_max_pu.csv"
    pd.DataFrame({"country": ["XX"], "2023": [0.9], "2024": [0.9]}).to_csv(
        table, index=False
    )
    used, check = reported_years(df, capacity, {"nuclear": str(table)}, 0.5)
    assert list(used.get_level_values("year")) == [2023]
    assert check.at[("nuclear", "XX", 2024), "coverage"] < 0.1
    used, _ = reported_years(df, capacity, {"nuclear": str(table)}, None)
    assert len(used) == 2


def test_duplicate_notices_count_once():
    # one refuelling published five times under different mRIDs
    df = _clean(*[_notice(m, "2024-04-01", "2024-05-01") for m in "abcde"])
    assert len(df) == 1


def test_notices_of_unlisted_units_dropped():
    # unit no longer in the capacity list, still publishing notices
    df = _clean(_notice("a", "2024-01-01", "2024-02-01", plant="GONE"))
    df = drop_unlisted(df, _units({2024: 1000.0}))
    assert df.empty


def test_output_bounds_reported_loss():
    # 1000 MW off for 10 h, but 600 MW output in hours 5-9: at most 400 MW lost then
    df = _clean(_notice("a", "2024-01-01 00:00", "2024-01-01 10:00", nominal=1000))
    hours = pd.date_range("2024-01-01", periods=10, freq="h", tz="UTC")
    output = [0.0] * 5 + [600.0] * 5
    generation = pd.DataFrame(
        {
            "unit_code": "C1",
            "unit_name": "G1",
            "country": "XX",
            "time": hours,
            "output": output,
        }
    )
    units = _units({2024: 1000.0}).assign(production_resource_name="Plant")
    headroom = plant_headroom(generation, df, units)
    assert lost_energy(df, ["carrier", "country"]).sum() == pytest.approx(10_000)
    assert lost_energy(df, ["carrier", "country"], headroom).sum() == pytest.approx(
        5 * 1000 + 5 * 400
    )


def test_generator_maps_to_plant_by_name_prefix():
    # notices only per plant, output per generator "<plant> G21"
    df = _clean(
        _notice(
            "a", "2024-01-01", "2024-01-02", level="production", plant="P1", unit=None
        )
    )
    generation = pd.DataFrame(
        {
            "unit_code": "C1",
            "unit_name": "Forsmark block 2 G21",
            "country": "XX",
            "time": pd.date_range("2024-01-01", periods=24, freq="h", tz="UTC"),
            "output": 500.0,
        }
    )
    units = _units({2024: 1000.0}).assign(production_resource_name="Forsmark block 2")
    headroom = plant_headroom(generation, df, units)
    assert set(headroom.index.get_level_values("unit")) == {"P1"}
    assert headroom.iloc[0] == pytest.approx(500)


def test_only_hours_with_output_data_count():
    # output for 4 of 10 outage hours only: 40% of the loss is verifiable, so the year
    # fails the check
    df = _clean(_notice("a", "2024-01-01 00:00", "2024-01-01 10:00", nominal=1000))
    generation = pd.DataFrame(
        {
            "unit_code": "C1",
            "unit_name": "G1",
            "country": "XX",
            "time": pd.date_range("2024-01-01", periods=4, freq="h", tz="UTC"),
            "output": 0.0,
        }
    )
    units = _units({2024: 1000.0}).assign(production_resource_name="Plant")
    headroom = plant_headroom(generation, df, units)
    assert lost_energy(df, ["carrier", "country"], headroom).sum() == pytest.approx(
        4000
    )
    assert verified_capacity(units, headroom).sum() == pytest.approx(4000)
    assert verified_loss_share(df, headroom).item() == pytest.approx(0.4)


def test_shared_production_type_counts_for_each_carrier():
    # "Fossil Gas" maps to CCGT and OCGT
    df = clean_outages(
        pd.DataFrame(
            [_notice("a", "2023-01-01", "2023-01-02", plant_type="Fossil Gas")]
        ),
        ["CCGT", "OCGT"],
        ["planned"],
    )
    assert sorted(df.carrier) == ["CCGT", "OCGT"]


def test_historical_hourly_with_plant_and_bus_rows():
    # two 500 MW plants at one bus; P1 out for two hours and mapped to plant "7", P2
    # unmapped
    df = _clean(
        _notice("a", "2023-01-01 00:00", "2023-01-01 02:00", plant="P1"),
    )
    units = pd.concat([_units({2023: 500.0}, "P1"), _units({2023: 500.0}, "P2")])
    capacity = monthly_capacity(units)
    hours = pd.date_range("2023-01-01", periods=4, freq="h", tz="UTC")
    plant_units = pd.DataFrame({"unit": ["P1|G1"], "plant": ["7"]})
    ppl = pd.DataFrame(
        {"bus": ["XX0", "XX0"], "Fueltype": "Nuclear", "Capacity": [500.0, 500.0]},
        index=["7", "8"],
    )
    out = historical(df, capacity, hours, None, plant_units, ppl)
    out["period"] = pd.to_datetime(out.period)
    first = out[out.period == "2023-01-01 00:00"].set_index(["bus", "unit"]).p_max_pu
    # country: 500 of 1000 MW out; plant: fully out; bus: 0.5 * 0 + 0.5 * 0.5
    assert first[("", "")] == pytest.approx(0.5)
    assert first[("XX0", "7")] == pytest.approx(0.0)
    assert first[("XX0", "")] == pytest.approx(0.25)
    later = out[out.period == "2023-01-01 03:00"].p_max_pu
    assert np.allclose(later, 1.0)


def _network(snapshots, weightings=None):
    import pypsa

    n = pypsa.Network()
    n.set_snapshots(snapshots)
    if weightings is not None:
        n.snapshot_weightings.loc[:, :] = weightings
    n.add("Bus", ["FR0", "FR1", "XX0"], country=["FR", "FR", "XX"])
    n.add("Bus", "EU uranium")
    return n


def _monthly(values, **kw):
    return pd.DataFrame(
        {
            "carrier": "nuclear",
            "country": kw.get("country", "FR"),
            "bus": kw.get("bus", ""),
            "unit": kw.get("unit", ""),
            "period": range(1, 13),
            "p_max_pu": values,
        }
    )


def test_attach_to_generators_and_links_by_calendar_month():
    n = _network(pd.date_range("2013-01-01", "2013-12-31 21:00", freq="3h"), 3.0)
    n.add(
        "Generator",
        ["FR0 nuclear", "XX0 nuclear"],
        bus=["FR0", "XX0"],
        carrier="nuclear",
        p_max_pu=0.8,
    )
    # sector-coupled plant: uranium -> electricity
    n.add("Link", "FR1 nuclear-1980", bus0="EU uranium", bus1="FR1", carrier="nuclear")
    attach_conventional_availability_profiles(n, _monthly([0.9] + [0.7] * 10 + [0.85]))
    p = n.get_switchable_as_dense("Generator", "p_max_pu")
    assert np.allclose(p.loc["2013-01-15", "FR0 nuclear"], 0.9)
    assert np.allclose(p.loc["2013-07-15", "FR0 nuclear"], 0.7)
    # no row for XX: static value stays
    assert (p["XX0 nuclear"] == 0.8).all()
    link = n.get_switchable_as_dense("Link", "p_max_pu")["FR1 nuclear-1980"]
    assert np.allclose(link.loc["2013-12-15"], 0.85)


def test_plant_and_bus_rows_win_over_country():
    n = _network(pd.date_range("2013-01-01", periods=24, freq="h"))
    n.add(
        "Generator",
        ["FR0 nuclear 7 Flamanville", "FR1 nuclear"],
        bus=["FR0", "FR1"],
        carrier="nuclear",
    )
    table = pd.concat(
        [
            _monthly([0.5] * 12),
            _monthly([0.2] * 12, bus="FR0", unit="7"),
            _monthly([0.3] * 12, bus="FR1"),
            _monthly([0.4] * 12, bus="FR0", unit="77"),
        ]
    )
    attach_conventional_availability_profiles(n, table)
    p = n.generators_t.p_max_pu
    assert np.allclose(p["FR0 nuclear 7 Flamanville"], 0.2)
    assert np.allclose(p["FR1 nuclear"], 0.3)


def test_profiles_average_over_aggregated_snapshots():
    # hourly values 0, 1, 2, ... averaged over segments of 2 and 4 hours
    hours = pd.date_range("2013-01-01", periods=6, freq="h")
    table = pd.DataFrame(
        {
            "carrier": "nuclear",
            "country": "FR",
            "bus": "",
            "unit": "",
            "period": hours.astype(str),
            "p_max_pu": np.arange(6) / 10,
        }
    )
    n = _network(pd.DatetimeIndex(["2013-01-01 00:00", "2013-01-01 02:00"]))
    n.snapshot_weightings.loc[:, :] = [[2.0] * 3, [4.0] * 3]
    profile = availability_profiles(table, n)[("nuclear", "FR", "", "")]
    assert profile.tolist() == pytest.approx([0.05, 0.35])


def test_profiles_per_investment_period():
    n = _network(pd.date_range("2013-01-01", periods=3, freq="h"))
    n.set_investment_periods([2030, 2040])
    profile = availability_profiles(_monthly([0.9] * 12), n)
    assert profile.index.equals(n.snapshots)
    assert np.allclose(profile, 0.9)


def test_plant_ids_survive_csv_round_trip(tmp_path):
    # powerplantmatching indices are integers, generator names hold them as "7"
    ppl = pd.DataFrame(
        {"projectID": ["{'ENTSOE': {'P1'}}", "{'ENTSOE': {'P2', 'P3'}}"]},
        index=[7, 8],
    )
    df = _clean(
        _notice("a", "2023-01-01", "2023-01-02", plant="P1", level="production")
    )
    plant_units = map_units_to_plants(df, ppl)
    assert plant_units.plant.tolist() == ["7"]

    fn = tmp_path / "profiles.csv"
    _monthly([0.2] * 12, bus="FR0", unit="7").to_csv(fn, index=False)
    n = _network(pd.date_range("2013-01-01", periods=3, freq="h"))
    n.add("Generator", "FR0 nuclear 7 Chooz", bus="FR0", carrier="nuclear")
    attach_conventional_availability_profiles(
        n, pd.read_csv(fn, dtype={"bus": str, "unit": str})
    )
    assert np.allclose(n.generators_t.p_max_pu["FR0 nuclear 7 Chooz"], 0.2)


def test_historical_plant_rows_combine_levels_and_used_years():
    # refuelling of the production unit and a generator trip at another time: fully out
    # during the refuelling, not half
    df = _clean(
        _notice(
            "a",
            "2023-01-01 00:00",
            "2023-01-01 02:00",
            nominal=1000,
            level="production",
        ),
        _notice("b", "2023-01-01 03:00", "2023-01-01 04:00", nominal=1000),
    )
    capacity = _capacity({2023: 1000.0})
    hours = pd.date_range("2023-01-01", periods=5, freq="h", tz="UTC")
    plant_units = pd.DataFrame({"unit": ["P1", "P1|G1"], "plant": ["7", "7"]})
    ppl = pd.DataFrame(
        {"bus": ["XX0"], "Fueltype": "Nuclear", "Capacity": [1000.0]}, index=[7]
    )
    out = historical(df, capacity, hours, None, plant_units, ppl)
    plant = out[out.unit == "7"].set_index("period").p_max_pu
    assert plant.tolist() == pytest.approx([0, 0, 1, 0, 1])

    # unused country-year (no capacity) leaves the plant rows empty too
    out = historical(df, _capacity({2022: 1000.0}), hours, None, plant_units, ppl)
    assert out[out.unit == "7"].empty


def test_sibling_generators_map_to_plant():
    # only G31 in the notices; G32 shares its stem and belongs to the same plant
    df = _clean(
        _notice(
            "a", "2023-01-01", "2023-01-02", plant="R3", unit="Ringhals block 3 G31"
        )
    )
    units = _units({2023: 1000.0}, "R3").assign(production_resource_name="Ringhals 3")
    gen = pd.DataFrame(
        {
            "unit_code": ["c31", "c32"],
            "unit_name": ["Ringhals block 3 G31", "Ringhals block 3 G32"],
            "country": "XX",
            "time": pd.Timestamp("2023-01-01 05:00", tz="UTC"),
            "output": [300.0, 400.0],
        }
    )
    headroom = plant_headroom(gen, df, units)
    assert headroom.item() == pytest.approx(300.0)


def test_replay_hours_maps_snapshots_onto_historical_year():
    snapshots = pd.DatetimeIndex(
        ["2012-02-28 23:00", "2012-02-29 05:00", "2012-03-01 00:00"], tz="UTC"
    )
    assert replay_hours(snapshots, None).equals(snapshots)
    replayed = replay_hours(snapshots, 2022)
    assert list(replayed.strftime("%Y-%m-%d %H:%M")) == [
        "2022-02-28 23:00",
        "2022-02-28 05:00",  # leap day as 28 February in a common year
        "2022-03-01 00:00",
    ]
    assert str(replayed.tz) == "UTC"


def test_relabel_periods_puts_replayed_hours_on_snapshots():
    snapshots = pd.date_range("2013-01-01", periods=3, freq="h", tz="UTC")
    replayed = replay_hours(snapshots, 2022)
    df = pd.DataFrame(
        {
            "carrier": "nuclear",
            "country": "FR",
            "period": replayed.tz_localize(None),
            "p_max_pu": [0.5, 0.6, 0.7],
        }
    )
    out = relabel_periods(df, snapshots, replayed)
    assert list(out.period) == list(snapshots.tz_localize(None))
    assert list(out.p_max_pu) == [0.5, 0.6, 0.7]
