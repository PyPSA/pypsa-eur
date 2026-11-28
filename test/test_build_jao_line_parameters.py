# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Tests matching JAO static grid model lines to the network and applying their parameters.
"""

import json

import numpy as np
import pandas as pd
import pypsa
import pytest

from scripts.add_transmission_projects_and_dlr import attach_jao_line_parameters
from scripts.build_jao_line_parameters import (
    _merge_tie_lines,
    allocate,
    corridors,
    match_lines,
    read_jao_map,
    to_lines,
)
from scripts.cluster_network import clustering_for_n_clusters
from scripts.simplify_network import simplify_network_to_380

# buses on a meridian, 0.1 degree latitude is about 11 km
BUSES = {"A": 50.0, "B": 50.1, "C": 50.3}


@pytest.fixture
def network() -> pypsa.Network:
    n = pypsa.Network()
    for bus, lat in BUSES.items():
        n.add("Bus", bus, x=10.0, y=lat, v_nom=380.0)
    n.add("Bus", "B220", x=10.0, y=50.1, v_nom=220.0)
    n.add("Bus", "C220", x=10.0, y=50.3, v_nom=220.0)
    n.add(
        "Line",
        "AB",
        bus0="A",
        bus1="B",
        length=11.1,
        num_parallel=2,
        v_nom=380.0,
        x=1.0,
    )
    n.add(
        "Line",
        "BC",
        bus0="B",
        bus1="C",
        length=22.2,
        num_parallel=1,
        v_nom=380.0,
        x=2.0,
    )
    n.add(
        "Line",
        "BC220",
        bus0="B220",
        bus1="C220",
        length=22.2,
        num_parallel=1,
        v_nom=220.0,
        x=3.0,
    )
    return n


def jao_line(
    name: str,
    lat0: float,
    lat1: float,
    length: float,
    x: float,
    v_nom: float = 380.0,
    subs: tuple[str, str] = ("Alpha", "Beta"),
) -> dict:
    return dict(
        name=name, eic=name, tso="T", sub0=subs[0], sub1=subs[1], v_nom=v_nom, r=x / 10, x=x, b=1.0,
        length=length, i_nom=1000.0, i_upper=1200.0, rating="fixed", x0=10.0, y0=lat0, x1=10.0, y1=lat1,
    )  # fmt: skip


def run(n: pypsa.Network, jao: list[dict]) -> tuple[pd.DataFrame, pd.DataFrame]:
    corr = corridors(n.lines)
    matched = match_lines(pd.DataFrame(jao), n, corr, max_distance=2.0, tolerance=0.5)
    return matched, to_lines(allocate(matched, corr), n.lines)


def test_parallel_circuits_and_path(network):
    jao = [
        jao_line("ab1", 50.0, 50.1, 11.0, 3.0),
        jao_line("ab2", 50.0, 50.1, 11.0, 3.0),
        jao_line("bc", 50.1, 50.3, 22.0, 6.0),
    ]
    matched, lines = run(network, jao)
    assert (matched.status == "matched").all()
    assert lines.loc["AB", "x"] == pytest.approx(1.5)
    assert lines.loc["AB", "s_nom"] == pytest.approx(np.sqrt(3) * 380 * 2)
    assert lines.loc["BC", "x"] == pytest.approx(6.0)
    assert (lines.jao_circuits == lines.circuits).all()


def test_line_split_over_path_keeps_missing_circuit(network):
    matched, lines = run(network, [jao_line("ac", 50.0, 50.3, 33.0, 9.0)])
    assert matched.path.iloc[0] == ["A|B", "B|C"]
    # one JAO circuit (x=3) in parallel with the second circuit of AB (x=2)
    assert lines.loc["AB", "x"] == pytest.approx(1.2)
    assert lines.loc["AB", "num_parallel"] == 2
    assert lines.loc["BC", "x"] == pytest.approx(6.0)


def test_more_jao_circuits_raise_num_parallel(network):
    jao = [jao_line(f"bc{i}", 50.1, 50.3, 22.0, 6.0) for i in range(2)]
    _, lines = run(network, jao)
    assert lines.loc["BC", "x"] == pytest.approx(3.0)
    assert lines.loc["BC", "num_parallel"] == 2


@pytest.mark.parametrize(
    "line, status",
    [
        (jao_line("far", 51.0, 51.2, 22.0, 6.0), "no bus"),
        (jao_line("long", 50.1, 50.3, 60.0, 6.0), "length"),
    ],
)
def test_unmatched(network, line, status):
    matched, lines = run(network, [line])
    assert matched.status.iloc[0] == status
    assert lines.empty


@pytest.mark.parametrize("osm_name, status", [("Beta", "matched"), (None, "no bus")])
def test_named_bus_found_farther_away(network, osm_name, status):
    network.buses.loc["B", "osm_name"] = osm_name
    line = jao_line("ab", 50.0, 50.13, 11.0, 3.0, subs=("Alpha", "BETA 380"))
    matched, _ = run(network, [line])
    assert matched.status.iloc[0] == status


def test_voltage_level_preferred(network):
    _, lines = run(network, [jao_line("bc", 50.1, 50.3, 22.0, 6.0, v_nom=220.0)])
    assert lines.index.tolist() == ["BC220"]


@pytest.mark.parametrize(
    "lengths, expected_x",
    [
        ((10.0, 30.0), 4.0),  # partial lines up to the border add up
        ((40.0, 40.0), 1.0),  # both TSOs report the full line
    ],
)
def test_merge_tie_lines(lengths, expected_x):
    rows = [
        dict(
            eic="E", tie_line=True, r=0.1, x=x, b=1.0, length=length, i_nom=i, i_upper=i
        )
        for length, x, i in zip(lengths, (1.0, 3.0), (2000.0, 1500.0))
    ]
    merged = _merge_tie_lines(pd.DataFrame(rows))
    assert len(merged) == 1
    assert merged.x.iloc[0] == pytest.approx(expected_x)
    assert merged.i_nom.iloc[0] == 1500.0


def test_read_jao_map(tmp_path):
    label = "<b>NE name: A - B 1</b><br><b>EIC Code:<b> 11T-EIC<br><table></table>"
    calls = [
        {
            "method": "addPolylines",
            "args": [
                [[[{"lng": [10.0, 10.5], "lat": [50.0, 50.5]}]]],
                *[None] * 5,
                [label],
            ],
        }
    ]
    widget = json.dumps({"x": {"calls": calls}})
    html = tmp_path / "map.html"
    html.write_text(
        f'<html><script type="application/json" data-for="w">{widget}</script></html>'
    )
    coords = read_jao_map(str(html))
    assert coords.iloc[0].to_dict() == dict(
        name="A - B 1", eic="11T-EIC", x0=10.0, y0=50.0, x1=10.5, y1=50.5
    )


@pytest.fixture
def typed(network) -> pypsa.Network:
    network.lines["type"] = "Al/St 240/40 4-bundle 380.0"
    network.add("Transformer", "T", bus0="B220", bus1="B", s_nom=1000)
    network.add("Transformer", "T2", bus0="C220", bus1="C", s_nom=1000)
    return network


def attach(n: pypsa.Network, tmp_path, df: pd.DataFrame, attributes: list[str]):
    fn = tmp_path / "jao.csv"
    df.assign(num_parallel=1.0).to_csv(fn)
    attach_jao_line_parameters(n, fn, attributes)


def test_attach_drops_type_and_keeps_type_impedance(typed, tmp_path):
    type_x = typed.line_types.x_per_length["Al/St 240/40 4-bundle 380.0"] * 22.2
    attach(typed, tmp_path, pd.DataFrame({"s_nom": [900.0]}, index=["BC"]), ["s_nom"])
    assert typed.lines.type.to_dict() == {
        "AB": "Al/St 240/40 4-bundle 380.0",
        "BC": "",
        "BC220": "Al/St 240/40 4-bundle 380.0",
    }
    assert typed.lines.loc["BC", ["s_nom", "x"]].tolist() == pytest.approx(
        [900.0, type_x]
    )


def test_simplify_keeps_per_unit_reactance(typed, tmp_path):
    df = pd.DataFrame({"s_nom": [500.0], "x": [7.0]}, index=["BC220"])
    attach(typed, tmp_path, df, ["s_nom", "x"])
    n, _ = simplify_network_to_380(typed, "Al/St 240/40 4-bundle 380.0")
    assert n.lines.loc["BC220", "x"] / 380**2 == pytest.approx(7.0 / 220**2)
    assert n.lines.loc["BC220", "type"] == ""
    assert n.lines.loc["BC", "type"] == "Al/St 240/40 4-bundle 380.0"


def test_clustering_mixed_types_uses_current_type_impedance(network):
    line_type = "Al/St 240/40 4-bundle 380.0"
    network.lines.loc["AB", ["type", "x", "num_parallel"]] = [line_type, 0.0, 1.0]
    network.add("Line", "AB2", bus0="A", bus1="B", length=11.1, x=2.0, v_nom=380.0)
    network.lines["length"] = pypsa.geo.haversine_pts(
        network.buses.loc[network.lines.bus0, ["x", "y"]],
        network.buses.loc[network.lines.bus1, ["x", "y"]],
    )
    type_x = (
        network.line_types.x_per_length[line_type] * network.lines.at["AB", "length"]
    )
    busmap = pd.Series(network.buses.index, network.buses.index)
    lines = clustering_for_n_clusters(network, busmap).n.lines
    ab = lines[(lines.bus0 == "A") & (lines.bus1 == "B")].squeeze()
    assert ab.type == ""
    assert ab.x == pytest.approx(1 / (1 / type_x + 1 / 2.0))
