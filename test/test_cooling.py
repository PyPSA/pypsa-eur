# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""Tests for the space cooling demand and air conditioner components."""

import atlite
import numpy as np
import pandas as pd
import pypsa
import pytest
import scipy.sparse as sp
import xarray as xr

from scripts.build_cooling_profiles import (
    aggregate_cooling_degree_hours,
    apply_thermal_inertia,
    population_weights,
    region_thresholds,
)
from scripts.build_cop_profiles.air_conditioner_eer_approximator import (
    AirConditionerEerApproximator,
)
from scripts.build_energy_totals import fill_missing_cooling
from scripts.prepare_sector_network import add_cooling, distribute_by_degree_hours

NODES = pd.Index(["DE0 0", "IT0 0"])


@pytest.fixture
def snapshots():
    return pd.date_range("2013-07-01", periods=48, freq="h")


def test_apply_thermal_inertia():
    df = pd.DataFrame({"a": [0.0, 10.0, 0.0, 0.0]})
    pd.testing.assert_frame_equal(apply_thermal_inertia(df, 0), df)

    smoothed = apply_thermal_inertia(df, 2.0)
    assert smoothed["a"].iloc[1] < 10.0
    assert smoothed["a"].iloc[2] > 0.0
    assert (smoothed["a"].diff().iloc[2:] < 0).all()


def test_air_conditioner_eer_decreases_with_temperature():
    outdoor = xr.DataArray(np.array([10.0, 25.0, 35.0, 45.0]), dims="time")
    eer = AirConditionerEerApproximator(
        indoor_temperature_celsius=24.0, outdoor_temperature_celsius=outdoor
    ).cop

    assert (eer.diff("time") <= 0).all()
    # capped by the minimum temperature lift at low outdoor temperatures
    assert eer[0] == pytest.approx(0.45 * 283.15 / 20.0)
    # typical rated values of split units around 35 °C outdoor temperature
    assert 2.5 < float(eer[2]) < 4.0


def test_fill_missing_cooling():
    index = pd.MultiIndex.from_tuples(
        [("IT", 2019), ("ES", 2019), ("CH", 2019)], names=["country", "year"]
    )
    df = pd.DataFrame(
        {
            "electricity residential": [60.0, 70.0, 20.0],
            "electricity residential cooling": [3.0, 7.0, np.nan],
            "total residential cooling": [3.0, 7.0, np.nan],
            "electricity services": [100.0, 80.0, 30.0],
            "electricity services cooling": [4.0, 4.0, np.nan],
            "total services cooling": [4.4, 4.4, np.nan],
        },
        index=index,
    )

    fill_missing_cooling(df)

    share = np.mean([3.0 / 60.0, 7.0 / 70.0])
    assert df.loc[("CH", 2019), "electricity residential cooling"] == pytest.approx(
        20.0 * share
    )
    assert df.loc[("CH", 2019), "total services cooling"] == pytest.approx(
        30.0 * np.mean([0.04, 0.05]) * 1.1
    )
    assert df.loc[("IT", 2019), "total residential cooling"] == 3.0


def test_fill_missing_cooling_carries_last_reported_year():
    index = pd.MultiIndex.from_product(
        [["IT", "NO"], [2022, 2023]], names=["country", "year"]
    )
    df = pd.DataFrame(
        {
            "electricity residential": 10.0,
            "electricity residential cooling": [1.0, np.nan, 0.05, np.nan],
            "total residential cooling": [1.0, np.nan, 0.05, np.nan],
            "electricity services": 10.0,
            "electricity services cooling": [2.0, np.nan, np.nan, np.nan],
            "total services cooling": [2.0, np.nan, np.nan, np.nan],
        },
        index=index,
    )

    fill_missing_cooling(df)

    # last reported value is kept, not replaced by the average share
    assert df.loc[("NO", 2023), "electricity residential cooling"] == 0.05
    assert df.loc[("IT", 2023), "electricity services cooling"] == 2.0
    # countries without any data still get the average share
    assert df.loc[("NO", 2023), "electricity services cooling"] == pytest.approx(2.0)


def test_add_cooling(tmp_path, snapshots):
    n = pypsa.Network()
    n.set_snapshots(snapshots)
    n.add("Bus", NODES, carrier="AC")
    n.add(
        "Load",
        NODES,
        bus=NODES,
        carrier="electricity",
        p_set=pd.DataFrame(1000.0, index=snapshots, columns=NODES),
    )

    shape = pd.DataFrame(
        {
            ("residential cooling", "DE0 0"): np.r_[np.zeros(24), np.ones(24)],
            ("residential cooling", "IT0 0"): np.arange(48.0),
            ("services cooling", "DE0 0"): np.zeros(48),
            ("services cooling", "IT0 0"): np.ones(48),
        },
        index=snapshots.copy(),
    )
    shape.columns.names = ["sector use", "node"]
    shape.index.name = "snapshots"
    demand_fn = tmp_path / "cooling_demand.nc"
    shape.stack(future_stack=True).to_xarray().to_netcdf(demand_fn)

    eer_fn = tmp_path / "eer.nc"
    xr.DataArray(
        np.full((48, 2), 4.0),
        coords={"time": snapshots, "name": NODES},
        dims=["time", "name"],
        name="eer",
    ).to_netcdf(eer_fn)

    totals = pd.DataFrame(
        {
            "total residential cooling": [0.001, 0.002],
            "electricity residential cooling": [0.001, 0.002],
            "total services cooling": [0.001, 0.003],
            "electricity services cooling": [0.001, 0.003],
        },
        index=NODES,
    )
    efficiencies = pd.DataFrame(
        {
            "total residential cooling efficiency": [3.0, 4.0],
            "total services cooling efficiency": [3.5, 4.5],
        },
        index=["DE", "IT"],
    )
    costs = pd.DataFrame(
        {"capital_cost": [50000.0], "lifetime": [15.0]},
        index=["decentral air conditioner"],
    )

    add_cooling(n, costs, demand_fn, eer_fn, totals, efficiencies, NODES)

    loads = n.loads_t.p_set
    # annual useful cooling demand in MWh is preserved
    assert loads["IT0 0 residential cooling"].sum() == pytest.approx(0.002 * 4.0 * 1e6)
    assert loads["IT0 0 services cooling"].sum() == pytest.approx(0.003 * 4.5 * 1e6)
    # follows the cooling degree hours
    assert (loads["DE0 0 residential cooling"].iloc[:24] == 0).all()
    # no cooling degree hours, no demand
    assert loads["DE0 0 services cooling"].sum() == 0
    # electricity for space cooling is removed from the electricity load
    removed = 48 * 1000.0 - loads["IT0 0"].sum()
    assert removed == pytest.approx((0.002 + 0.003) * 1e6)

    links = n.links.loc[NODES + " residential air conditioner"]
    assert (links.bus0 == NODES + " residential cooling").all()
    assert (links.bus1 == NODES).all()
    assert (n.links_t.efficiency[links.index] == 0.25).all().all()


def test_add_cooling_optimisation(tmp_path, snapshots):
    """Cooling is met by air conditioners drawing electricity."""
    n = pypsa.Network()
    n.set_snapshots(snapshots[:4])
    node = pd.Index(["IT0 0"])
    n.add("Bus", node, carrier="AC")
    n.add("Generator", node, bus=node, p_nom=1e4, marginal_cost=10.0)
    n.add("Load", node, bus=node, carrier="electricity", p_set=100.0)

    shape = pd.DataFrame(
        {
            ("residential cooling", "IT0 0"): [1.0, 2.0, 3.0, 4.0],
            ("services cooling", "IT0 0"): [1.0, 1.0, 1.0, 1.0],
        },
        index=snapshots[:4].copy(),
    )
    shape.columns.names = ["sector use", "node"]
    shape.index.name = "snapshots"
    demand_fn = tmp_path / "cooling_demand.nc"
    shape.stack(future_stack=True).to_xarray().to_netcdf(demand_fn)

    eer_fn = tmp_path / "eer.nc"
    xr.DataArray(
        np.array([[4.0], [4.0], [2.0], [2.0]]),
        coords={"time": snapshots[:4], "name": node},
        dims=["time", "name"],
    ).to_netcdf(eer_fn)

    totals = pd.DataFrame(
        {
            "total residential cooling": [1e-4],
            "electricity residential cooling": [0.0],
            "total services cooling": [1e-4],
            "electricity services cooling": [0.0],
        },
        index=node,
    )
    efficiencies = pd.DataFrame(
        {
            "total residential cooling efficiency": [1.0],
            "total services cooling efficiency": [1.0],
        },
        index=["IT"],
    )
    costs = pd.DataFrame(
        {"capital_cost": [1.0], "lifetime": [15.0]},
        index=["decentral air conditioner"],
    )

    add_cooling(n, costs, demand_fn, eer_fn, totals, efficiencies, node)
    status, _ = n.optimize(solver_name="highs", include_objective_constant=False)
    assert status == "ok"

    cooling = n.loads_t.p_set[node + " residential cooling"].iloc[:, 0]
    ac = "IT0 0 residential air conditioner"
    np.testing.assert_allclose(-n.links_t.p0[ac], cooling, rtol=1e-6)
    np.testing.assert_allclose(
        n.links_t.p1[ac], cooling / np.array([4.0, 4.0, 2.0, 2.0]), rtol=1e-6
    )


def test_region_thresholds():
    regions = pd.Index(["DE0 0", "IT0 0", "IT0 1", "ES0 0"], name="name")
    default = {"residential": 22.0, "services": 20.0}
    by_country = {"IT": {"residential": 24.0}, "ES": {"services": 23.0}}

    residential = region_thresholds(regions, "residential", default, by_country)
    services = region_thresholds(regions, "services", default, by_country)

    assert residential.tolist() == [22.0, 24.0, 24.0, 22.0]
    assert services.tolist() == [20.0, 20.0, 20.0, 23.0]
    assert residential.index.equals(regions)


class MockCutout:
    """
    Minimal stand-in for an atlite cutout that runs atlite's own conversion
    and aggregation on a small in-memory temperature field.
    """

    def __init__(self, temperature: xr.DataArray) -> None:
        self.data = xr.Dataset({"temperature": temperature})
        grid = [(x, y) for y in temperature.y.values for x in temperature.x.values]
        self.grid = pd.DataFrame(grid, columns=["x", "y"])

    def convert_and_aggregate(self, **kwargs):
        return atlite.convert.convert_and_aggregate(self, **kwargs)

    def cooling_demand(self, **kwargs):
        return atlite.convert.cooling_demand(self, **kwargs)


def test_aggregate_cooling_degree_hours_with_country_thresholds():
    times = pd.date_range("2013-07-01", periods=4, freq="h")
    celsius = np.array([[[20.0, 25.0, 30.0]]] * 4)  # constant in time
    temperature = xr.DataArray(
        celsius + 273.15,
        coords={"time": times, "y": [45.0], "x": [10.0, 11.0, 12.0]},
        dims=["time", "y", "x"],
    )
    regions = pd.Index(["DE0 0", "IT0 0"], name="name")
    # DE0 0 covers the first two cells, IT0 0 the last one, unit population
    matrix = np.array([[1.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    thresholds = pd.Series([22.0, 26.0], index=regions)

    cdh = aggregate_cooling_degree_hours(MockCutout(temperature), matrix, thresholds)

    assert list(cdh.columns) == list(regions)
    np.testing.assert_allclose(cdh["DE0 0"], 3.0)  # 0 + (25 - 22)
    np.testing.assert_allclose(cdh["IT0 0"], 4.0)  # 30 - 26


def test_population_weights_independent_of_region_size():
    # two regions with equal population and temperature, covering 1 and 4 cells
    indicator = sp.csr_matrix([[1, 0, 0, 0, 0], [0, 1, 1, 1, 1]], dtype=float)
    population = np.array([100.0, 25.0, 25.0, 25.0, 25.0])

    degree_hours = population_weights(indicator, population) @ np.full(5, 10.0)
    np.testing.assert_allclose(degree_hours / degree_hours.sum(), [0.5, 0.5])


def test_distribute_by_degree_hours():
    totals = pd.Series({"IT0 0": 6.0, "IT0 1": 4.0, "DE0 0": 2.0, "SE0 0": 1.0})
    degree_hours = pd.Series({"IT0 0": 100.0, "IT0 1": 300.0, "DE0 0": 50.0})

    result = distribute_by_degree_hours(totals, degree_hours)

    # national totals are kept
    assert result[["IT0 0", "IT0 1"]].sum() == pytest.approx(10.0)
    # hotter region gets the larger share
    assert result["IT0 1"] == pytest.approx(7.5)
    assert result["IT0 0"] == pytest.approx(2.5)
    assert result["DE0 0"] == pytest.approx(2.0)
    # no degree hours in the country: population split is kept
    assert result["SE0 0"] == pytest.approx(1.0)


def test_add_cooling_distribute_by_degree_hours(tmp_path, snapshots):
    nodes = pd.Index(["IT0 0", "IT0 1"])
    n = pypsa.Network()
    n.set_snapshots(snapshots)
    n.add("Bus", nodes, carrier="AC")
    n.add(
        "Load",
        nodes,
        bus=nodes,
        carrier="electricity",
        p_set=pd.DataFrame(1000.0, index=snapshots, columns=nodes),
    )

    shape = pd.DataFrame(
        {
            ("residential cooling", "IT0 0"): np.ones(48),
            ("residential cooling", "IT0 1"): 3 * np.ones(48),
            ("services cooling", "IT0 0"): np.ones(48),
            ("services cooling", "IT0 1"): np.ones(48),
        },
        index=snapshots.copy(),
    )
    shape.columns.names = ["sector use", "node"]
    shape.index.name = "snapshots"
    demand_fn = tmp_path / "cooling_demand.nc"
    shape.stack(future_stack=True).to_xarray().to_netcdf(demand_fn)

    eer_fn = tmp_path / "eer.nc"
    xr.DataArray(
        np.full((48, 2), 4.0),
        coords={"time": snapshots.copy(), "name": nodes},
        dims=["time", "name"],
    ).to_netcdf(eer_fn)

    # population splits the national total equally
    totals = pd.DataFrame(
        {
            "total residential cooling": [0.002, 0.002],
            "electricity residential cooling": [0.002, 0.002],
            "total services cooling": [0.001, 0.001],
            "electricity services cooling": [0.001, 0.001],
        },
        index=nodes,
    )
    efficiencies = pd.DataFrame(
        {
            "total residential cooling efficiency": [4.0],
            "total services cooling efficiency": [4.0],
        },
        index=["IT"],
    )
    costs = pd.DataFrame(
        {"capital_cost": [50000.0], "lifetime": [15.0]},
        index=["decentral air conditioner"],
    )

    add_cooling(
        n,
        costs,
        demand_fn,
        eer_fn,
        totals,
        efficiencies,
        nodes,
        distribute_by_cooling_degree_hours=True,
    )

    loads = n.loads_t.p_set
    national = 0.004 * 4.0 * 1e6
    # the hotter region gets three quarters of the national residential demand
    assert loads["IT0 1 residential cooling"].sum() == pytest.approx(0.75 * national)
    assert loads["IT0 0 residential cooling"].sum() == pytest.approx(0.25 * national)
    # equal degree hours keep the equal split for services
    assert loads["IT0 0 services cooling"].sum() == pytest.approx(0.001 * 4.0 * 1e6)
    # electricity removed follows the same split
    removed = 48 * 1000.0 - loads["IT0 1"].sum()
    assert removed == pytest.approx((0.75 * 0.004 + 0.001) * 1e6)
