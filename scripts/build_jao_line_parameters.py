# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Matches lines of the JAO Core static grid model to the base network and derives their impedances and ratings.

The JAO Core static grid model lists the transmission lines of the Core region
with EIC codes, impedances and current ratings, and the map published with each
release gives the coordinates of both line ends. Each line end is snapped to
all base network buses within a maximum distance, and to buses within three
times that distance whose OSM substation name contains the JAO substation name.
Among all candidate bus pairs, the shortest path through the line graph is
chosen, preferring paths on the JAO voltage level and then paths whose length
is closest to the JAO length; paths deviating by more than a tolerance are
rejected. Parallel lines between the same buses form a corridor. The impedance
of each JAO circuit is split over its path in proportion to length, circuits in
a corridor are combined in parallel and their ratings are added. Where JAO has
fewer circuits than the corridor, the remaining circuits keep their estimated
parameters; where it has more, the number of circuits is raised. The static
rating is the fixed current limit, else the lowest seasonal limit, else the
lower bound of the dynamic line rating; the upper bound (fixed, highest
seasonal or highest dynamic limit) is reported separately.

References
----------
- JAO, [Core Static Grid Model](https://www.jao.eu/static-grid-model)
"""

import json
import logging
import re
import unicodedata

import networkx as nx
import numpy as np
import pandas as pd
import pypsa
from pyproj import Transformer
from scipy.spatial import KDTree

from scripts._helpers import configure_logging, set_scenario_config

logger = logging.getLogger(__name__)

COLUMNS = {
    "NE_name": "name",
    "EIC_Code": "eic",
    "TSO": "tso",
    "Voltage_level(kV)": "v_nom",
    "Resistance_R(Ω)": "r",
    "Reactance_X(Ω)": "x",
    "Susceptance_B(μS)": "b",
    "Length_(km)": "length",
}
TO_LAEA = Transformer.from_crs(4326, 3035, always_xy=True)
UMLAUTS = str.maketrans(
    {"ä": "ae", "ö": "oe", "ü": "ue", "ß": "ss"}  # codespell:ignore
)


def _read_sheet(xlsx: str, sheet: str) -> pd.DataFrame:
    df = pd.read_excel(xlsx, sheet_name=sheet, header=1)
    df = df.rename(columns={df.columns[3]: "sub0", df.columns[4]: "sub1"})
    # units are written with different unicode characters across releases
    df.columns = [
        next((k for k in COLUMNS if str(c)[:8] == k[:8]), c) for c in df.columns
    ]
    num = df.apply(pd.to_numeric, errors="coerce")
    periods = num.filter(like="Period").where(lambda d: d > 0)
    fixed = num["Fixed"].where(lambda s: s > 0)
    dlr = num[["DLRmin(A)", "DLRmax(A)"]].where(lambda d: d > 0)

    values = num.rename(columns=COLUMNS)[["v_nom", "r", "x", "b", "length"]]
    lines = df.rename(columns=COLUMNS)[["name", "eic", "tso", "sub0", "sub1"]].join(
        values
    )
    lines["i_nom"] = fixed.fillna(periods.min(axis=1)).fillna(dlr["DLRmin(A)"])
    lines["i_upper"] = fixed.fillna(periods.max(axis=1)).fillna(dlr["DLRmax(A)"])
    lines["rating"] = np.select(
        [dlr.notna().any(axis=1), periods.notna().any(axis=1), fixed.notna()],
        ["dynamic", "seasonal", "fixed"],
        "none",
    )
    lines["tie_line"] = sheet == "Tielines"
    return lines.dropna(subset=["eic"])


def _merge_tie_lines(lines: pd.DataFrame) -> pd.DataFrame:
    """Merge the rows of both TSOs of a tie line: partial lengths up to the border add up, duplicates are dropped."""
    dup = lines.tie_line & lines.eic.duplicated(keep=False)
    merged = []
    for _, group in lines[dup].groupby("eic"):
        first = group.iloc[0].copy()
        if group.length.max() > 1.2 * group.length.min():
            first[["r", "x", "b", "length"]] = group[["r", "x", "b", "length"]].sum()
        first[["i_nom", "i_upper"]] = group[["i_nom", "i_upper"]].min()
        merged.append(first)
    return pd.concat([lines[~dup], pd.DataFrame(merged)], ignore_index=True)


def read_jao_lines(xlsx: str) -> pd.DataFrame:
    """Read internal lines and tie lines of the JAO static grid model."""
    lines = pd.concat(
        [_read_sheet(xlsx, s) for s in ["Lines", "Tielines"]], ignore_index=True
    )
    return _merge_tie_lines(lines)


def read_jao_map(html: str) -> pd.DataFrame:
    """Read EIC code, name and end coordinates of lines from the JAO publication map (an R leaflet widget)."""
    with open(html, encoding="utf-8") as f:
        text = f.read()
    widget = re.search(
        r'<script type="application/json"[^>]*>(.*?)</script>', text, re.S
    )[1]
    call = next(
        c for c in json.loads(widget)["x"]["calls"] if c["method"] == "addPolylines"
    )
    rows = []
    for geometry, label in zip(call["args"][0], call["args"][6]):
        segment = geometry[0][0]
        rows.append(
            {
                "name": re.search(r"NE name: (.*?)</b>", label)[1],
                "eic": re.search(r"EIC Code:<b> ([^<\s]+)", label)[1],
                "x0": segment["lng"][0],
                "y0": segment["lat"][0],
                "x1": segment["lng"][-1],
                "y1": segment["lat"][-1],
            }
        )
    return pd.DataFrame(rows)


def locate(lines: pd.DataFrame, coords: pd.DataFrame) -> pd.DataFrame:
    """Add end coordinates by EIC code and name, falling back to EIC code alone."""
    xy = ["x0", "y0", "x1", "y1"]
    coords = coords.drop_duplicates(["eic", "name"])
    by_name = lines.merge(coords, on=["eic", "name"], how="left")
    by_eic = lines.merge(
        coords.drop_duplicates("eic").drop(columns="name"), on="eic", how="left"
    )
    return by_name.fillna({c: by_eic[c] for c in xy})


def normalize(text: str) -> str:
    text = unicodedata.normalize("NFKD", str(text).lower().translate(UMLAUTS))
    return re.sub(r"[^a-z0-9 ]", " ", text.encode("ascii", "ignore").decode())


def corridor_of(lines: pd.DataFrame) -> pd.Series:
    """Key of the corridor of each line: its buses in sorted order."""
    pair = np.sort(lines[["bus0", "bus1"]].to_numpy(), axis=1)
    return pd.Series(pair[:, 0] + "|" + pair[:, 1], index=lines.index)


def corridors(lines: pd.DataFrame) -> pd.DataFrame:
    """Aggregate parallel AC lines between the same pair of buses."""
    return lines.groupby(corridor_of(lines)).agg(
        bus0=("bus0", "first"),
        bus1=("bus1", "first"),
        v_nom=("v_nom", "first"),
        length=("length", "mean"),
        circuits=("num_parallel", "sum"),
    )


def _match(
    line: pd.Series,
    c0: dict[str, float],
    c1: dict[str, float],
    graph: nx.Graph,
    low_voltage: pd.Series,
    tolerance: float,
) -> dict:
    """Find the path between candidate buses of both line ends that best fits the JAO line."""
    best = None
    for u, d0 in c0.items():
        dist = nx.single_source_dijkstra_path_length(
            graph, u, cutoff=(1 + tolerance) * line.length + 5, weight="length"
        )
        other_level = low_voltage[u] != (line.v_nom < 300)
        for w, d1 in c1.items():
            if w != u and w in dist:
                error = abs(dist[w] - line.length) / line.length
                key = (other_level, round(error, 2), d0 + d1)
                best = min(best or (key, u, w), (key, u, w))
    if best is None:
        status = "no path" if c0 and c1 else "no bus"
        return {"status": status, "path": [], "path_length": np.nan}
    (_, error, _), u, w = best
    path = nx.dijkstra_path(graph, u, w, weight="length")
    return {
        "status": "matched" if error <= tolerance else "length",
        "path": [graph.edges[a, b]["corridor"] for a, b in zip(path[:-1], path[1:])],
        "path_length": nx.path_weight(graph, path, "length"),
    }


def match_lines(
    jao: pd.DataFrame,
    n: pypsa.Network,
    corr: pd.DataFrame,
    max_distance: float,
    tolerance: float,
) -> pd.DataFrame:
    """
    Find the path of corridors for each JAO line, or the reason why there is none.

    Parameters
    ----------
    jao : pd.DataFrame
        JAO lines with end coordinates.
    n : pypsa.Network
        Base network; bus column `osm_name` is used if present.
    corr : pd.DataFrame
        Corridors from :func:`corridors`.
    max_distance : float
        Snapping distance in km.
    tolerance : float
        Maximum relative deviation of path length from JAO length.
    """
    graph = nx.Graph()
    for name, c in corr.iterrows():
        graph.add_edge(c.bus0, c.bus1, length=c.length, corridor=name)
    buses = pd.Index(sorted(graph.nodes))
    tree = KDTree(
        np.column_stack(TO_LAEA.transform(n.buses.x[buses], n.buses.y[buses])) / 1e3
    )
    names = n.buses.reindex(columns=["osm_name"]).osm_name[buses].dropna()
    names = names.map(normalize).astype(str)
    low_voltage = n.buses.v_nom < 300

    def candidates(lon: float, lat: float, sub: str) -> dict[str, float]:
        """Buses near a line end, or up to three times as far if named like the substation."""
        if np.isnan(lon):
            return {}
        point = np.array(TO_LAEA.transform(lon, lat)) / 1e3
        words = [w for w in normalize(sub).split() if len(w) >= 4 and not w.isdigit()]
        named = names.index[names.str.contains(rf"\b{words[0]}")] if words else []
        found = {}
        for i in tree.query_ball_point(point, 3 * max_distance):
            d = np.hypot(*(tree.data[i] - point))
            if d <= max_distance or buses[i] in named:
                found[buses[i]] = d
        return found

    rows = [
        _match(
            line,
            candidates(line.x0, line.y0, line.sub0),
            candidates(line.x1, line.y1, line.sub1),
            graph,
            low_voltage,
            tolerance,
        )
        for _, line in jao.iterrows()
    ]
    return jao.join(pd.DataFrame(rows, index=jao.index))


def allocate(matched: pd.DataFrame, corr: pd.DataFrame) -> pd.DataFrame:
    """
    Combine all JAO circuits matched to each corridor.

    Series impedances are split over the path in proportion to corridor length
    and combined in parallel; susceptances and ratings add up.
    """
    m = matched.query("status == 'matched'").explode("path")
    m["share"] = corr.length.reindex(m.path).to_numpy() / m.path_length
    v_nom = corr.v_nom.reindex(m.path).to_numpy()
    m = m.assign(
        g_x=1 / (m.x * m.share),
        g_r=1 / (m.r * m.share).where(m.r > 0),
        b=m.b * m.share / 1e6,
        s_nom=np.sqrt(3) * v_nom * m.i_nom / 1e3,
        s_nom_upper=np.sqrt(3) * v_nom * m.i_upper / 1e3,
    )
    complete_sum = lambda s: s.sum(min_count=len(s))  # noqa: E731
    agg = m.groupby("path").agg(
        jao_circuits=("eic", "size"),
        g_x=("g_x", "sum"),
        g_r=("g_r", complete_sum),
        b=("b", complete_sum),
        s_nom=("s_nom", complete_sum),
        s_nom_upper=("s_nom_upper", complete_sum),
        eic=("eic", lambda s: ";".join(sorted(set(s)))),
        tso=("tso", lambda s: ";".join(sorted(set(s)))),
        rating=("rating", lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"),
    )
    agg["x"] = 1 / agg.pop("g_x")
    agg["r"] = 1 / agg.pop("g_r")
    agg["circuits"] = corr.circuits.reindex(agg.index)
    return agg


def to_lines(alloc: pd.DataFrame, lines: pd.DataFrame) -> pd.DataFrame:
    """
    Distribute corridor parameters to its lines in proportion to their number of circuits.

    JAO adds circuits but never removes them: if JAO has fewer circuits than a
    corridor, the remaining circuits keep the parameters of the lines.
    """
    corridor = corridor_of(lines)
    lines = lines[corridor.isin(alloc.index)]
    df = alloc.loc[corridor[lines.index]].set_index(lines.index)
    share = lines.num_parallel / df.circuits
    rest = (1 - df.jao_circuits / df.circuits).clip(lower=0)
    df["s_nom_upper"] = df.s_nom_upper * share + lines.s_nom * rest
    for col in ["s_nom", "b"]:
        df[col] = df[col] * share + lines[col] * rest
    for col in ["x", "r"]:
        df[col] = 1 / (share / df[col] + rest / lines[col])
    df["num_parallel"] = lines.num_parallel * np.maximum(
        1, df.jao_circuits / df.circuits
    )
    df.index.name = "Line"
    return df


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake("build_jao_line_parameters")
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    params = snakemake.params.jao
    n = pypsa.Network(snakemake.input.network)
    n.calculate_dependent_values()

    jao = locate(
        read_jao_lines(snakemake.input.xlsx), read_jao_map(snakemake.input.html)
    )
    jao = jao.query("x > 0 and length > 0")

    lines = n.lines.query("v_nom >= 200")
    corr = corridors(lines)
    matched = match_lines(
        jao, n, corr, params["max_distance"], params["length_tolerance"]
    )
    alloc = allocate(matched, corr)
    df = to_lines(alloc, lines)

    status = matched.status.value_counts().to_dict()
    logger.info(f"JAO lines by matching status: {status}")
    differ = np.sign(df.jao_circuits - df.circuits).value_counts().to_dict()
    logger.info(
        f"Matched {len(df)} of {len(lines)} lines; JAO has fewer (-1), equal (0) or more (1) circuits: {differ}."
    )
    df.to_csv(snakemake.output.lines)
    matched.drop(columns="path").assign(path=matched.path.str.join(";")).to_csv(
        snakemake.output.matches
    )
