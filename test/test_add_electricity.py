# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""Tests for selected helpers in scripts/add_electricity.py."""

import numpy as np
import pandas as pd
import pypsa
import pytest
import xarray as xr

from scripts.add_electricity import (
    attach_hydro,
    attach_load,
    attach_storageunits,
    attach_stores,
    estimate_efficiency,
    set_generation_limits,
)
from scripts.lib.validation.config.conventional import _EstimateEfficienciesConfig


def test_attach_load(tmp_path):
    """Clustered demand is attached per bus with scaling applied."""

    times = pd.date_range("2000-01-01", periods=2, freq="h")
    buses = ["zone_1", "zone_2"]
    values = np.array([[1.0, 2.0], [3.0, 4.0]])

    data = xr.DataArray(
        values,
        coords={"time": times, "bus": buses},
        dims=["time", "bus"],
        name="electricity demand (MW)",
    )
    load_path = tmp_path / "electricity_demand.nc"
    data.to_netcdf(load_path)

    n = pypsa.Network()
    n.set_snapshots(times)
    n.add("Bus", buses)

    attach_load(n, load_path.as_posix(), scaling=2.0)

    assert sorted(n.loads.index) == buses
    assert sorted(n.loads_t.p_set.columns) == buses
    np.testing.assert_allclose(n.loads_t.p_set[buses].values, 2.0 * values)


def test_attach_storageunits_energy_basis():
    """A dispatched-basis `max_hours` sizes the store to sustain it, at no extra cost."""
    costs = pd.DataFrame(
        {
            "capital_cost": {"iron-air": 157959.0, "battery": 60630.0},
            "marginal_cost": {"iron-air": 0.0, "battery": 0.0},
            "lifetime": {"iron-air": 17.5, "battery": 17.5},
            "efficiency": {
                "iron-air battery charge": 0.74,
                "iron-air battery discharge": 0.63,
                "battery inverter": 0.96,
            },
        }
    )
    max_hours = {"iron-air": 100, "battery": 6}

    n = pypsa.Network()
    n.add("Bus", ["bus_1", "bus_2"])
    attach_storageunits(n, costs, n.buses.index, ["iron-air", "battery"], max_hours)

    su = n.storage_units.set_index("carrier")

    iron_air = su.loc["iron-air"]
    np.testing.assert_allclose(iron_air.max_hours * iron_air.efficiency_dispatch, 100)
    np.testing.assert_allclose(iron_air.capital_cost, 157959.0)

    # Stored-basis carriers must be left alone, despite efficiency_dispatch < 1.
    np.testing.assert_allclose(su.loc["battery"].max_hours, 6)


def test_attach_stores_energy_basis():
    """A dispatched-basis store cost is converted to cost per MWh stored."""
    costs = pd.DataFrame(
        {
            "capital_cost": {
                "iron-air battery": 1000.0,
                "iron-air battery charge": 0.0,
                "iron-air battery discharge": 0.0,
            },
            "marginal_cost": 0.0,
            "lifetime": 17.5,
            "efficiency": {
                "iron-air battery": 1.0,
                "iron-air battery charge": 0.74,
                "iron-air battery discharge": 0.63,
            },
        }
    )

    n = pypsa.Network()
    n.add("Bus", ["bus_1"])
    attach_stores(n, costs, n.buses.index, ["iron-air"])

    np.testing.assert_allclose(n.stores.capital_cost, 630.0)


def test_estimate_efficiency():
    """Efficiency rises with build year (retrofit first), is clipped and degrades with age."""
    ppl = pd.DataFrame(
        {
            "carrier": ["CCGT", "coal", "coal", "biomass", "CCGT"],
            "datein": [2000, 1950, 1970, 2000, np.nan],
            "dateretrofit": [np.nan, np.nan, 2010, np.nan, np.nan],
        }
    )
    config = _EstimateEfficienciesConfig().model_dump()

    eta = estimate_efficiency(ppl, config)

    expected = [
        0.48 * (1 - 0.015),
        0.28 * (1 - 0.065),
        0.43 * (1 - 0.005),
        np.nan,
        np.nan,
    ]
    np.testing.assert_allclose(eta, expected)


@pytest.mark.parametrize(
    "method, expected",
    [
        # AA0 keeps its 4 TWh and gets the 6 TWh missing. BB's 5 TWh missing are
        # split 1:4 by p_nom on top of the listed 2 and 3 TWh.
        ("energy_capacity_totals_by_country", [10000.0, 3000.0, 1750.0]),
        # E_store / p_nom_discharge
        ("estimate_by_large_installations", [10000.0, 2000.0, 2000.0]),
    ],
)
def test_attach_hydro_max_hours(tmp_path, method, expected):
    """
    Reservoir storage follows the country totals, independent of the number of units.
    """
    ppl = pd.DataFrame(
        {
            "carrier": "hydro",
            "bus": ["AA0", "BB0", "BB1"],
            "country": ["AA", "BB", "BB"],
            "p_nom": [1000.0, 1000.0, 4000.0],
            "max_hours": [4000.0, 2000.0, 750.0],
        },
        index=["AA0 hydro", "BB0 hydro", "BB1 hydro"],
    )
    costs = pd.DataFrame(
        {"CO2 intensity": 0.0, "capital_cost": 0.0, "marginal_cost": 0.0},
        index=["hydro"],
    )
    totals = pd.DataFrame(
        {"E_store[TWh]": 10.0, "p_nom_discharge[GW]": [1.0, 5.0]}, index=["AA", "BB"]
    )
    totals.to_csv(tmp_path / "hydro_capacities.csv")
    times = pd.date_range("2013-01-01", periods=2, freq="h")
    xr.DataArray(
        np.zeros((2, 2)),
        coords={"time": times, "countries": ["AA", "BB"]},
        dims=["time", "countries"],
    ).to_netcdf(tmp_path / "profile_hydro.nc")

    n = pypsa.Network()
    n.set_snapshots(times)
    n.add("Bus", ppl.bus.values, country=ppl.country.values)

    attach_hydro(
        n,
        costs,
        ppl,
        tmp_path / "profile_hydro.nc",
        tmp_path / "hydro_capacities.csv",
        ["hydro"],
        hydro_max_hours=method,
        flatten_dispatch=False,
    )

    np.testing.assert_allclose(n.storage_units.max_hours[ppl.index], expected)


def _network(snapshots: pd.DatetimeIndex, weighting: float = 1.0) -> pypsa.Network:
    """Two buses in BE and DE with one existing waste generator each."""
    n = pypsa.Network()
    n.set_snapshots(snapshots)
    n.snapshot_weightings.loc[:, :] = weighting
    n.add("Bus", ["BE0", "DE0"], country=["BE", "DE"])
    n.add("Generator", ["BE0 waste", "DE0 waste"], bus=["BE0", "DE0"], carrier="waste")
    n.generators.p_nom = [10.0, 20.0]
    return n


@pytest.mark.parametrize(
    "snapshots, weighting, hours",
    [
        (pd.date_range("2013-01-01", periods=8760, freq="h"), 1.0, 8760),
        (pd.date_range("2013-03-01", periods=168, freq="h"), 1.0, 168),
        (pd.date_range("2013-01-01", periods=365, freq="24h"), 24.0, 8760),
    ],
    ids=["full year", "partial year", "resampled year"],
)
def test_set_generation_limits_hours(snapshots, weighting, hours):
    """Shares are multiplied by the capacity and the modelled hours."""
    n = _network(snapshots, weighting)
    params = {"waste": {"e_sum_min_pu": 0.5, "e_sum_max_pu": 0.8}}

    set_generation_limits(n, params, {})

    p_nom = np.array([10.0, 20.0])
    np.testing.assert_allclose(n.generators.e_sum_min, 0.5 * p_nom * hours)
    np.testing.assert_allclose(n.generators.e_sum_max, 0.8 * p_nom * hours)


@pytest.mark.parametrize(
    "year, expected_be",
    [(2013, 0.5), (2020, 0.5), (2012, 0.4)],
    ids=["weather year", "missing year gives last column", "earlier year"],
)
def test_set_generation_limits_table(tmp_path, year, expected_be):
    """A country table gives the weather year, else its last column; empty cells give no limit."""
    fn = tmp_path / "waste_availability.csv"
    fn.write_text("country,2012,2013\nBE,0.400,0.500\nDE,0.600,\n")
    n = _network(pd.date_range(f"{year}-03-01", periods=24, freq="h"))
    params = {"waste": {"e_sum_min_pu": "data/waste_availability.csv"}}
    inputs = {"conventional_waste_e_sum_min_pu": fn.as_posix()}

    set_generation_limits(n, params, inputs)

    assert n.generators.at["BE0 waste", "e_sum_min"] == pytest.approx(
        expected_be * 10.0 * 24
    )
    expected_de = 0.6 * 20.0 * 24 if year == 2012 else -np.inf
    assert n.generators.at["DE0 waste", "e_sum_min"] == pytest.approx(expected_de)


def test_set_generation_limits_skips_extendable(caplog):
    """Extendable generators keep their defaults."""
    n = _network(pd.date_range("2013-03-01", periods=24, freq="h"))
    n.generators.loc["DE0 waste", "p_nom_extendable"] = True

    set_generation_limits(n, {"waste": {"e_sum_min_pu": 0.5}}, {})

    assert n.generators.at["BE0 waste", "e_sum_min"] == pytest.approx(0.5 * 10.0 * 24)
    assert n.generators.at["DE0 waste", "e_sum_min"] == -np.inf
    assert "1 extendable waste generators" in caplog.text


@pytest.mark.parametrize(
    "scope, reason",
    [
        ({"sector_enabled": True}, "sector coupling is enabled"),
        ({"foresight": "myopic"}, "foresight is 'myopic'"),
        ({"rolling_horizon": True}, "rolling horizon is enabled"),
    ],
)
def test_set_generation_limits_scope(caplog, scope, reason):
    """Outside electricity-only overnight runs nothing is set and a warning is logged."""
    n = _network(pd.date_range("2013-03-01", periods=24, freq="h"))

    set_generation_limits(n, {"waste": {"e_sum_min_pu": 0.5}}, {}, **scope)

    assert (n.generators.e_sum_min == -np.inf).all()
    assert reason in caplog.text


def test_set_generation_limits_clipped(caplog):
    """The limits are clipped to the available and the must-run energy."""
    n = _network(pd.date_range("2013-03-01", periods=24, freq="h"))
    n.generators.loc["BE0 waste", "p_max_pu"] = 0.6
    n.generators_t.p_min_pu["DE0 waste"] = np.tile([0.6, 0.2], 12)
    n.add("Generator", "BE0 waste committable", bus="BE0", carrier="waste", p_nom=10.0)
    n.generators.loc["BE0 waste committable", "committable"] = True
    n.generators_t.p_min_pu["BE0 waste committable"] = 0.9
    params = {"waste": {"e_sum_min_pu": 0.8, "e_sum_max_pu": 0.1}}

    set_generation_limits(n, params, {})

    e = n.generators
    assert e.at["BE0 waste", "e_sum_min"] == pytest.approx(0.6 * 10.0 * 24)
    assert e.at["DE0 waste", "e_sum_min"] == pytest.approx(0.8 * 20.0 * 24)
    assert e.at["BE0 waste", "e_sum_max"] == pytest.approx(0.1 * 10.0 * 24)
    assert e.at["DE0 waste", "e_sum_max"] == pytest.approx(0.4 * 20.0 * 24)
    assert e.at["BE0 waste committable", "e_sum_max"] == pytest.approx(0.1 * 10.0 * 24)
    assert "Clipped e_sum_min of 1 waste generators" in caplog.text
    assert "Clipped e_sum_max of 1 waste generators" in caplog.text


def test_set_generation_limits_pu_replaces_raw(caplog):
    """`e_sum_min_pu` replaces a raw `e_sum_min` set for the same carrier."""
    n = _network(pd.date_range("2013-03-01", periods=24, freq="h"))
    n.generators.e_sum_min = 5.0
    params = {"waste": {"e_sum_min": 5.0, "e_sum_min_pu": 0.5}}

    set_generation_limits(n, params, {})

    np.testing.assert_allclose(
        n.generators.e_sum_min, [0.5 * 10.0 * 24, 0.5 * 20.0 * 24]
    )
    assert "e_sum_min_pu replaces e_sum_min" in caplog.text
