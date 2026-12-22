# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

from collections.abc import Callable

import pandas as pd
import pypsa
import pytest

from scripts.solve_network import (
    add_battery_constraints,
    add_carbon_budget_constraint,
    add_carbon_constraint,
    add_co2_atmosphere_constraint,
    add_flexible_egs_constraint,
    add_lossy_bidirectional_link_constraints,
    add_pipe_retrofit_constraint,
    add_retrofit_gas_boiler_constraint,
    add_TES_charger_ratio_constraints,
    add_TES_energy_to_power_ratio_constraints,
    emission_stores,
    get_observed_hydro_level,
    prepare_network,
    set_hydro_reservoir_level,
)


@pytest.fixture(scope="function")
def co2_network() -> pypsa.Network:
    n = pypsa.Network()
    n.set_snapshots(pd.date_range("2013-01-01", periods=3, freq="h"))
    n.add("Carrier", "co2", co2_emissions=1.0)
    n.add("Bus", "co2 atmosphere", carrier="co2")
    n.add("Store", "co2 atmosphere", bus="co2 atmosphere", e_nom=1e6, e_min_pu=-1)
    n.add("Bus", "electricity")
    n.add("Load", "load", bus="electricity", p_set=1.0)
    n.add("Generator", "gas", bus="electricity", p_nom=10.0, marginal_cost=1.0)
    return n


@pytest.mark.parametrize("sense", ["<=", ">=", "=="])
def test_add_co2_atmosphere_constraint_honours_sense(
    co2_network: pypsa.Network, sense: str
) -> None:
    co2_network.add(
        "GlobalConstraint",
        "CO2Bound",
        type="co2_atmosphere",
        carrier_attribute="co2_emissions",
        sense=sense,
        constant=100.0,
    )
    co2_network.optimize.create_model()
    add_co2_atmosphere_constraint(co2_network, co2_network.snapshots)

    constraint = co2_network.model.constraints["GlobalConstraint-CO2Bound"]
    expected = {"<=": "<=", ">=": ">=", "==": "="}[sense]
    assert (constraint.sign == expected).all()
    assert (constraint.rhs == 100.0).all()


def test_add_co2_atmosphere_constraint_rejects_unknown_sense(
    co2_network: pypsa.Network,
) -> None:
    co2_network.add(
        "GlobalConstraint",
        "CO2Bound",
        type="co2_atmosphere",
        carrier_attribute="co2_emissions",
        sense="<",
        constant=100.0,
    )
    co2_network.optimize.create_model()
    with pytest.raises(ValueError, match="Unsupported sense"):
        add_co2_atmosphere_constraint(co2_network, co2_network.snapshots)


@pytest.mark.parametrize(
    "attr,value", [("e_initial", 5.0), ("e_initial_per_period", True)]
)
def test_emission_stores_rejects_seeded_level(
    co2_network: pypsa.Network, attr: str, value: float | bool
) -> None:
    co2_network.stores.loc["co2 atmosphere", attr] = value
    with pytest.raises(ValueError, match="non-zero level"):
        emission_stores(co2_network, pd.Index(["co2"]))


def test_emission_stores_selects_accumulating_stores(
    co2_network: pypsa.Network,
) -> None:
    assert list(emission_stores(co2_network, pd.Index(["co2"])).index) == [
        "co2 atmosphere"
    ]
    co2_network.stores.loc["co2 atmosphere", "e_cyclic"] = True
    assert emission_stores(co2_network, pd.Index(["co2"])).empty


@pytest.fixture(scope="function")
def egs_network() -> pypsa.Network:
    n = pypsa.Network()
    n.add("Carrier", "geothermal heat")
    n.add("Bus", ["EU", "A", "B"], carrier="geothermal heat")
    n.add(
        "Link",
        ["A well 0", "A well 1", "B well 0", "A well 0-2025"],
        bus0="EU",
        bus1=["A", "A", "B", "A"],
        carrier="geothermal heat",
        p_nom=[0.0, 0.0, 0.0, 100.0],
        p_nom_extendable=[True, True, True, False],
        p_nom_min=[10.0, 20.0, 5.0, 0.0],
        p_nom_max=[10.0, 20.0, 5.0, 100.0],
    )
    n.add(
        "StorageUnit",
        ["A reservoir", "B reservoir"],
        bus=["A", "B"],
        carrier="geothermal heat",
        p_nom_extendable=True,
        capital_cost=-1.0,
    )
    return n


def test_add_flexible_egs_constraint_bounds_reservoir_by_wells_at_its_bus(
    egs_network: pypsa.Network,
) -> None:
    egs_network.optimize(
        extra_functionality=lambda n, _: add_flexible_egs_constraint(n),
        solver_name="highs",
    )

    p_nom_opt = egs_network.storage_units.p_nom_opt
    assert p_nom_opt.to_dict() == {"A reservoir": 130.0, "B reservoir": 5.0}


@pytest.mark.parametrize(
    "add_constraints",
    [add_TES_energy_to_power_ratio_constraints, add_TES_charger_ratio_constraints],
)
def test_tes_constraints_skip_network_without_stores_and_links(
    add_constraints,
) -> None:
    n = pypsa.Network()
    n.add("Bus", "electricity")
    n.add("Load", "load", bus="electricity", p_set=1.0)
    n.add("Generator", "gas", bus="electricity", p_nom=10.0, marginal_cost=1.0)

    status, _ = n.optimize(
        extra_functionality=lambda n, _: add_constraints(n), solver_name="highs"
    )

    assert status == "ok"


@pytest.fixture(scope="function")
def storage_network() -> pypsa.Network:
    n = pypsa.Network()
    for loc, eff in {"A": 0.9, "B": 0.8}.items():
        tes = f"{loc} urban central water tanks"
        n.add("Bus", [f"{loc} heat", tes, f"{loc} AC", f"{loc} battery"])
        n.add("Store", tes, bus=tes, e_nom_extendable=True, capital_cost=1.0)
        n.add(
            "Link",
            [
                f"{tes} charger",
                f"{tes} discharger",
                f"{loc} battery charger",
                f"{loc} battery discharger",
                f"{loc} DC",
                f"{loc} DC-reversed",
            ],
            bus0=[f"{loc} heat", tes, f"{loc} AC", f"{loc} battery", "A AC", "B AC"],
            bus1=[tes, f"{loc} heat", f"{loc} battery", f"{loc} AC", "B AC", "A AC"],
            efficiency=[1.0, eff, 1.0, eff, 1.0, 1.0],
            p_nom_extendable=True,
            p_nom_min=[2.0, 0.0, 3.0, 0.0, 4.0, 0.0],
            capital_cost=1.0,
            carrier=["", "", "", "", "DC", "DC"],
            reversed=[False] * 5 + [True],
        )
    n.links["energy to power ratio"] = 10.0
    return n


def test_storage_and_bidirectional_constraints_pair_components(
    storage_network: pypsa.Network,
) -> None:
    def extra_functionality(n: pypsa.Network, _) -> None:
        add_TES_energy_to_power_ratio_constraints(n)
        add_TES_charger_ratio_constraints(n)
        add_battery_constraints(n)
        add_lossy_bidirectional_link_constraints(n)

    status, _ = storage_network.optimize(
        extra_functionality=extra_functionality, solver_name="highs"
    )

    assert status == "ok"
    p_nom = storage_network.links.p_nom_opt
    e_nom = storage_network.stores.e_nom_opt
    for loc, eff in {"A": 0.9, "B": 0.8}.items():
        tes = f"{loc} urban central water tanks"
        assert e_nom[tes] == pytest.approx(20.0)
        assert p_nom[f"{tes} discharger"] == pytest.approx(2.0 / eff)
        assert p_nom[f"{loc} battery discharger"] == pytest.approx(3.0 / eff)
        assert p_nom[f"{loc} DC-reversed"] == pytest.approx(4.0)


@pytest.mark.parametrize(
    ("add_constraints", "component", "partner"),
    [
        (
            add_TES_energy_to_power_ratio_constraints,
            "Store",
            "B urban central water tanks",
        ),
        (
            add_TES_charger_ratio_constraints,
            "Link",
            "B urban central water tanks discharger",
        ),
        (add_battery_constraints, "Link", "B battery discharger"),
    ],
)
def test_storage_constraints_reject_unpaired_components(
    storage_network: pypsa.Network,
    add_constraints: Callable[[pypsa.Network], None],
    component: str,
    partner: str,
) -> None:
    storage_network.remove(component, partner)
    storage_network.optimize.create_model()

    with pytest.raises(KeyError):
        add_constraints(storage_network)


@pytest.mark.parametrize("suffix", ["", "-2040"])
def test_add_pipe_retrofit_constraint_pairs_dated_h2_pipes(suffix: str) -> None:
    n = pypsa.Network()
    n.config = {"sector": {"H2_retrofit_capacity_per_CH4": 0.5}}
    n.add("Bus", ["A gas", "B gas", "A H2", "B H2"])
    n.add("Load", "B H2", bus="B H2", p_set=4.0)
    n.add("Generator", "A H2", bus="A H2", p_nom=10.0)
    n.add(
        "Link",
        ["gas pipeline A -> B", f"H2 pipeline retrofitted A -> B{suffix}"],
        bus0=["A gas", "A H2"],
        bus1=["B gas", "B H2"],
        carrier=["gas pipeline", "H2 pipeline retrofitted"],
        p_nom=[10.0, 0.0],
        p_nom_extendable=True,
        capital_cost=[0.0, 1.0],
    )

    status, _ = n.optimize(
        extra_functionality=lambda n, _: add_pipe_retrofit_constraint(n),
        solver_name="highs",
    )

    assert status == "ok"
    assert n.links.p_nom_opt.tolist() == pytest.approx([2.0, 4.0])


@pytest.mark.parametrize(
    ("glc_type", "period", "constant", "expected"),
    [
        ("co2_atmosphere", 2030, 1.0, {2030: 1.0, 2040: 2.0}),
        ("co2_atmosphere", 2040, 1.0, {2030: 2.0, 2040: 1.0}),
        ("Co2Budget", 2030, 10.0, {2030: 1.0, 2040: 2.0}),
    ],
)
def test_carbon_constraints_limit_emissions_per_investment_period(
    glc_type: str, period: int, constant: float, expected: dict
) -> None:
    n = pypsa.Network()
    n.set_snapshots(pd.MultiIndex.from_product([[2030, 2040], range(2)]))
    n.investment_periods = [2030, 2040]
    n.investment_period_weightings.loc[:, "years"] = 10.0
    n.add("Carrier", "co2", co2_emissions=1.0)
    n.add("Bus", ["co2 atmosphere", "gas", "electricity"], carrier=["co2", "gas", "AC"])
    n.add("Store", "co2 atmosphere", bus="co2 atmosphere", e_nom=1e6)
    n.add("Load", "load", bus="electricity", p_set=1.0)
    n.add("Generator", "wind", bus="electricity", p_nom=10.0, marginal_cost=10.0)
    n.add("Generator", "gas", bus="gas", p_nom=10.0, marginal_cost=1.0)
    n.add(
        "Link",
        "OCGT",
        bus0="gas",
        bus1="electricity",
        bus2="co2 atmosphere",
        efficiency2=1.0,
        p_nom=10.0,
    )
    n.add(
        "GlobalConstraint",
        "CO2Limit",
        type=glc_type,
        carrier_attribute="co2_emissions",
        sense="<=",
        constant=constant,
        investment_period=period,
    )

    def extra_functionality(n: pypsa.Network, snapshots: pd.Index) -> None:
        add_carbon_constraint(n, snapshots)
        add_carbon_budget_constraint(n, snapshots)

    status, _ = n.optimize(
        multi_investment_periods=True,
        extra_functionality=extra_functionality,
        solver_name="highs",
    )

    assert status == "ok"
    gas = n.generators_t.p["gas"].groupby(level="period").sum()
    assert gas.to_dict() == pytest.approx(expected)


def test_add_retrofit_gas_boiler_constraint_follows_heat_profile() -> None:
    n = pypsa.Network()
    n.set_snapshots(pd.MultiIndex.from_product([[2030, 2040], range(2)]))
    n.investment_periods = [2030, 2040]
    n.add("Bus", ["A gas", "A H2", "A heat"])
    n.add("Load", "A heat", bus="A heat", p_set=[5.0, 10.0, 5.0, 10.0])
    n.add("Generator", ["gas", "H2"], bus=["A gas", "A H2"], p_nom=20.0)
    n.add("Generator", "heat pump", bus="A heat", p_nom=20.0, marginal_cost=-1.0)
    n.add(
        "Link",
        ["A gas boiler", "A retrofitted H2 boiler"],
        bus0=["A gas", "A H2"],
        bus1="A heat",
        carrier=["gas boiler", "retrofitted H2 boiler"],
        p_nom=[10.0, 0.0],
        p_nom_extendable=[False, True],
        capital_cost=1.0,
        build_year=2020,
        lifetime=15,
    )

    status, _ = n.optimize(
        multi_investment_periods=True,
        extra_functionality=add_retrofit_gas_boiler_constraint,
        solver_name="highs",
    )

    assert status == "ok"
    boilers = n.links_t.p1[["A gas boiler", "A retrofitted H2 boiler"]].sum(axis=1)
    assert (-boilers).tolist() == pytest.approx([5.0, 10.0, 0.0, 0.0])


@pytest.fixture(scope="function")
def hydro_network() -> pypsa.Network:
    """
    Reservoirs with 1000 MWh (NO) and 21 MWh (ES) and a cyclic PHS unit.
    """
    n = pypsa.Network()
    snapshots = pd.date_range("2013-01-01", periods=4, freq="h")
    n.set_snapshots(snapshots)
    buses = ["NO0 0", "ES0 0"]
    n.add("Bus", buses, country=["NO", "ES"])
    n.add(
        "StorageUnit",
        buses,
        suffix=" hydro",
        bus=buses,
        carrier="hydro",
        p_nom=[10.0, 3.0],
        max_hours=[100.0, 7.0],
        cyclic_state_of_charge=True,
    )
    n.add(
        "StorageUnit",
        "NO0 0 PHS",
        bus="NO0 0",
        carrier="PHS",
        p_nom=5.0,
        max_hours=6.0,
        cyclic_state_of_charge=True,
    )
    return n


@pytest.fixture(scope="function")
def hydro_filling_levels(tmp_path) -> str:
    """
    Observed levels of NO on 1 January 2009-2013 (mean 0.7), none for ES.
    """
    fn = tmp_path / "hydro_filling_levels.csv"
    pd.DataFrame(
        {
            "country": "NO",
            "date": [f"{year}-01-01" for year in range(2009, 2014)],
            "fill": [0.5, 0.6, 0.7, 0.8, 0.9],
        }
    ).to_csv(fn, index=False)
    return str(fn)


@pytest.mark.parametrize(
    "day,expected",
    [
        ("2015-01-11", 0.6 - 3 / 7 * 0.2),  # interpolated
        ("2015-01-01", 0.6),  # up to 7 days before the first value
        ("2015-01-22", 0.4),  # up to 7 days after the last value
        ("2014-12-31", float("nan")),  # no extrapolation beyond
    ],
)
def test_get_observed_hydro_level_interpolates(day: str, expected: float) -> None:
    filling_levels = pd.DataFrame(
        {
            "country": "NO",
            "date": pd.to_datetime(["2015-01-08", "2015-01-15"]),
            "fill": [0.6, 0.4],
        }
    )
    level = get_observed_hydro_level(filling_levels, pd.Timestamp(day), exact=True)
    assert level["NO"] == pytest.approx(expected, nan_ok=True)


def test_get_observed_hydro_level_average_and_historical() -> None:
    filling_levels = pd.DataFrame(
        {
            "country": "CH",
            "date": pd.to_datetime([f"{year}-01-01" for year in range(2015, 2020)]),
            "fill": [0.50, 0.51, 0.52, 0.53, 0.54],
        }
    )
    day = pd.Timestamp("2016-01-01")
    assert get_observed_hydro_level(filling_levels, day)["CH"] == pytest.approx(0.52)
    level = get_observed_hydro_level(filling_levels, day, exact=True)
    assert level["CH"] == pytest.approx(0.51)


@pytest.mark.parametrize("investment_periods", [False, True])
def test_set_hydro_reservoir_level_average(
    hydro_network: pypsa.Network, hydro_filling_levels: str, investment_periods: bool
) -> None:
    if investment_periods:
        hydro_network.set_investment_periods([2030, 2040])
    hydro_level = {"initial": "average", "final": "initial", "fallback": 0.4}
    set_hydro_reservoir_level(hydro_network, hydro_level, hydro_filling_levels)

    # NO at the mean level, ES at the fallback, PHS unchanged
    su = hydro_network.storage_units
    assert su.state_of_charge_initial.to_dict() == pytest.approx(
        {"NO0 0 hydro": 700.0, "ES0 0 hydro": 8.4, "NO0 0 PHS": 0.0}
    )
    assert su.cyclic_state_of_charge.to_dict() == {
        "NO0 0 hydro": False,
        "ES0 0 hydro": False,
        "NO0 0 PHS": True,
    }
    soc_set = hydro_network.storage_units_t.state_of_charge_set
    assert soc_set.loc[hydro_network.snapshots[-1]].to_dict() == pytest.approx(
        {"NO0 0 hydro": 700.0, "ES0 0 hydro": 8.4}
    )
    assert soc_set.iloc[:-1].isna().all().all()


def test_set_hydro_reservoir_level_historical_and_by_country(
    hydro_network: pypsa.Network, hydro_filling_levels: str
) -> None:
    hydro_level = {"initial": "historical", "final": {"ES": 0.2}, "fallback": 0.4}
    set_hydro_reservoir_level(hydro_network, hydro_level, hydro_filling_levels)

    # NO at the level of 1 January 2013; only ES has a final level
    su = hydro_network.storage_units
    assert su.state_of_charge_initial["NO0 0 hydro"] == pytest.approx(900.0)
    soc_set = hydro_network.storage_units_t.state_of_charge_set.iloc[-1]
    assert soc_set.dropna().to_dict() == pytest.approx({"ES0 0 hydro": 4.2})

    # no initial level for ES
    hydro_level = {"initial": {"NO": 0.5}, "final": None, "fallback": 0.4}
    with pytest.raises(ValueError, match="ES"):
        set_hydro_reservoir_level(hydro_network, hydro_level, hydro_filling_levels)

    # without inflow, NO cannot fill up from 50 % to 100 %
    hydro_level = {"initial": 0.5, "final": {"NO": 1.0}, "fallback": 0.4}
    with pytest.raises(ValueError, match="NO0 0 hydro"):
        set_hydro_reservoir_level(hydro_network, hydro_level, hydro_filling_levels)


def test_prepare_network_sets_hydro_level_with_rolling_horizon(
    hydro_network: pypsa.Network, hydro_filling_levels: str
) -> None:
    prepare_network(
        hydro_network,
        config={"electricity": {"autarky": {"enable": False}}},
        solve_opts={
            "hydro_reservoir_level": {
                "enable": True,
                "initial": {"default": 0.5},
                "final": "initial",
                "fallback": 0.4,
            }
        },
        foresight="overnight",
        planning_horizons=None,
        co2_sequestration_potential={},
        rolling_horizon=True,
        hydro_filling_levels=hydro_filling_levels,
    )

    # rolling horizon empties all storage units, then hydro reservoirs get their
    # level; the final level is ignored
    su = hydro_network.storage_units
    assert su.state_of_charge_initial.to_dict() == pytest.approx(
        {"NO0 0 hydro": 500.0, "ES0 0 hydro": 10.5, "NO0 0 PHS": 0.0}
    )
    assert hydro_network.storage_units_t.state_of_charge_set.isna().all().all()
