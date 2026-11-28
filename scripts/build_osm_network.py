# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Builds the topologically connected OpenStreetMap transmission network as tables of buses, lines, links, converters and transformers.

Cleaned OSM substations, lines, HVDC links and converter polygons are turned into
an electrically consistent network. Lines are split where they pass over buses,
merged across junctions that are not substations, and connected to stations
formed by aggregating substations within 500 m; the station location is the pole
of inaccessibility of the merged polygon. Voltages are floored to full kV levels,
transformers are added between voltage levels within a station, DC buses and
converter links are created from converter and switching stations, and assets
under construction are kept or removed by configuration. The output feeds the
base network and the prebuilt OSM network release.

References
----------
- Xiong et al. (2025), [Modelling the high-voltage grid using open data for Europe and beyond](https://doi.org/10.1038/s41597-025-04550-7)
- Garcia-Castellanos and Lombardo (2007), [Poles of inaccessibility: A calculation algorithm for the remotest places on earth](https://doi.org/10.1080/14702540801897809)
"""

import itertools
import logging
import re
import string

import geopandas as gpd
import networkx as nx
import numpy as np
import pandas as pd
import pypsa
from pyproj import Transformer
from shapely import get_point, prepare
from shapely.algorithms.polylabel import polylabel
from shapely.geometry import LineString, MultiLineString, Point, Polygon
from shapely.ops import linemerge, split
from tqdm import tqdm

from scripts._helpers import configure_logging, set_scenario_config

logger = logging.getLogger(__name__)


GEO_CRS = "EPSG:4326"
DISTANCE_CRS = "EPSG:3035"
BUS_TOL = 500  # meters
COORD_PRECISION = 8  # decimals to round coordinates to, avoiding potential errors in voronoi calculations
BUSES_COLUMNS = [
    "station_id",
    "voltage",
    "dc",
    "symbol",
    "under_construction",
    "tags",
    "x",
    "y",
    "country",
    "geometry",
]
LINES_COLUMNS = [
    "bus0",
    "bus1",
    "voltage",
    "circuits",
    "length",
    "underground",
    "under_construction",
    "tags",
    "geometry",
]
LINKS_COLUMNS = [
    "bus0",
    "bus1",
    "voltage",
    "p_nom",
    "length",
    "underground",
    "under_construction",
    "tags",
    "geometry",
]
TRANSFORMERS_COLUMNS = [
    "bus0",
    "bus1",
    "voltage_bus0",
    "voltage_bus1",
    "s_nom",
    "station_id",
    "geometry",
]
CONVERTERS_COLUMNS = [
    "bus0",
    "bus1",
    "voltage",
    "p_nom",
    "geometry",
]


def _merge_identical_lines(lines: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Aggregates lines with identical geometries and voltage levels by merging them into a single line.

    Parameters
    ----------
        - lines (pd.DataFrame): DataFrame containing line information with columns "geometry", "voltage", "line_id", and "circuits".

    Returns
    -------
        - pd.DataFrame: DataFrame with aggregated lines, where lines with identical geometries and voltage levels are merged.
    """
    lines_all = lines.copy()
    lines_to_drop = []

    logger.info("Aggregating lines with identical geometries and voltage levels.")
    for g_name, g_value in tqdm(
        lines_all.groupby(["geometry", "voltage"]),
        desc="Aggregating identical lines",
        unit=" lines",
    ):
        line_ids = list(g_value["line_id"])

        if len(line_ids) > 1:
            # New aggregated line
            lid_old = line_ids[0]
            lid_agg = lid_old.split("-")[0]
            circuits_agg = g_value["circuits"].sum()

            # Update line with aggregated parameters
            lines_all.loc[lines_all["line_id"] == lid_old, "line_id"] = lid_agg
            lines_all.loc[lines_all["line_id"] == lid_agg, "circuits"] = circuits_agg

            # Add other lines to lines to drop
            lines_to_drop += line_ids[1:]

    logger.info(f"In total {len(lines_to_drop)} lines aggregated.")

    # Drop lines
    lines_all = lines_all[~lines_all["line_id"].isin(lines_to_drop)]

    # Update line ids to make them unique again
    # Add voltage suffix to line_id
    lines_all["line_id"] = (
        lines_all["line_id"]
        + "-"
        + lines_all["voltage"].div(1e3).astype(int).astype(str)
    )

    return lines_all


def _add_line_endings(lines):
    """
    Adds virtual buses based on line endings to the set of buses.

    This function creates virtual bus endpoints at the boundaries of the given lines' geometries.
    It ensures that each unique combination of geometry and voltage is represented by a single bus endpoint.

    Parameters
    ----------
        - lines (pd.DataFrame): DataFrame containing line information, including 'voltage' and 'geometry' columns.
        - name (str, optional): Name to assign to the 'contains' column for the virtual buses. Default is "line-end".

    Returns
    -------
        - pd.DataFrame: DataFrame containing the virtual bus endpoints with columns 'bus_id', 'voltage', 'geometry', and 'contains'.
    """

    line_data = lines[["voltage", "geometry", "line_id"]]
    line_geoms = line_data["geometry"].apply(_remove_loops_from_multiline)

    endpoints0 = line_data.assign(
        geometry=get_point(line_geoms.geometry, 0), endpoint=0
    )
    endpoints1 = line_data.assign(
        geometry=get_point(line_geoms.geometry, -1), endpoint=1
    )
    endpoints = pd.concat([endpoints0, endpoints1], ignore_index=True)

    # Clean line_id (remove voltage suffix)
    endpoints["line_id"] = endpoints["line_id"].str.split("-").str[0]
    endpoints["osm_id"] = endpoints["line_id"].str.extract(
        r"((?:way|relation)/\d+)", expand=False
    )
    # Create endpoint names: line_id + endpoint number
    endpoints["endpoint_name"] = (
        endpoints["line_id"] + ":" + endpoints["endpoint"].astype(str)
    )

    # Create deterministic bus ids and tags
    def create_bus_data(group: pd.DataFrame) -> pd.Series:
        endpoint_names = group["endpoint_name"]

        # Extract numeric parts
        numeric_parts = endpoint_names.str.extract(r"/(\d+)", expand=False).astype(int)

        # Find all with minimum numeric value
        min_numeric = numeric_parts.min()
        candidates = endpoint_names[numeric_parts == min_numeric]

        # Among those, sort alphabetically and take first
        bus_id = candidates.sort_values().iloc[0]
        osm_ids = list(set(group["osm_id"].tolist()))

        return pd.Series(
            {
                "bus_id": bus_id,
                "contains": osm_ids,
            }
        )

    # Group by voltage and geometry, and apply create_bus_data to get bus_id and tags
    endpoints = (
        endpoints.groupby(["voltage", "geometry"])
        .apply(create_bus_data, include_groups=False)
        .reset_index()
    )

    # Now add voltage prefix, now bus_ids are persistent and unique
    endpoints["bus_id"] = (
        "virtual_"
        + endpoints["bus_id"]
        + "-"
        + (endpoints["voltage"] / 1000).astype(int).astype(str)
    )

    return endpoints[["bus_id", "voltage", "geometry", "contains"]]


def _split_linestring_by_point(linestring, points):
    """
    Splits a LineString geometry by multiple points.

    Parameters
    ----------
        - linestring (LineString): The LineString geometry to be split.
        - points (list of Point): A list of Point geometries where the LineString should be split.

    Returns
    -------
        - list of LineString: A list of LineString geometries resulting from the split.
    """
    list_linestrings = [linestring]

    for p in points:
        # execute split to all lines and store results
        temp_list = [split(line, p) for line in list_linestrings]
        # nest all geometries
        list_linestrings = [lstring for tval in temp_list for lstring in tval.geoms]

    return list_linestrings


# TODO: Last old function to improve, either vectorise or parallelise
def _alpha_suffix(i: int) -> str:
    """
    Convert a zero-based index to a spreadsheet-style letter suffix (0 -> 'a',
    25 -> 'z', 26 -> 'aa', ...).
    """
    suffix = ""
    i += 1
    while i > 0:
        i, rem = divmod(i - 1, 26)
        suffix = string.ascii_lowercase[rem] + suffix
    return suffix


def split_overpassing_lines(
    lines: gpd.GeoDataFrame,
    buses: gpd.GeoDataFrame,
    distance_crs: str = DISTANCE_CRS,
    tol: float = 1,
) -> gpd.GeoDataFrame:
    """
    Split overpassing lines by splitting them at nodes within a given tolerance,
    to include the buses being overpassed.

    Parameters
    ----------
    lines : GeoDataFrame
        The lines to be split.
    buses : GeoDataFrame
        The buses representing nodes.
    distance_crs : str
        The coordinate reference system (CRS) for distance calculations.
    tol : float
        The tolerance distance in meters for determining if a bus is within a line.

    Returns
    -------
        - lines (GeoDataFrame): The split lines.
    """
    lines = lines.copy()
    logger.info(f"Splitting lines over overpassing nodes (Tolerance {tol} m).")
    lines_to_add = []
    lines_to_split = []

    # TODO: In first draft, skip line splitting for lower voltage levels
    high_voltage_lines = lines.query("voltage >= 220000")
    if high_voltage_lines.empty:
        return lines

    lines_epsgmod = high_voltage_lines.to_crs(distance_crs)
    buses_epsgmod = buses.to_crs(distance_crs)
    buses_sindex = buses_epsgmod.sindex

    # set tqdm options for substation ids
    tqdm_kwargs_substation_ids = {
        "ascii": False,
        "unit": " lines",
        "total": high_voltage_lines.shape[0],
        "desc": "Splitting lines",
    }

    for line_id in tqdm(high_voltage_lines.index, **tqdm_kwargs_substation_ids):
        line_geom = lines_epsgmod.geometry.loc[line_id]

        # Use spatial index for initial filtering
        possible_matches = list(buses_sindex.intersection(line_geom.bounds))
        if not possible_matches:
            continue

        nearby_buses = buses_epsgmod.iloc[possible_matches]
        bus_in_tol_epsg = nearby_buses[nearby_buses.geometry.distance(line_geom) <= tol]

        # Get boundary points
        endpoint0 = line_geom.boundary.geoms[0]
        endpoint1 = line_geom.boundary.geoms[1]

        # Calculate distances
        dist_to_ep0 = bus_in_tol_epsg.geometry.distance(endpoint0)
        dist_to_ep1 = bus_in_tol_epsg.geometry.distance(endpoint1)

        # exclude endings of the lines
        bus_in_tol_epsg = bus_in_tol_epsg[(dist_to_ep0 > tol) | (dist_to_ep1 > tol)]

        if not bus_in_tol_epsg.empty:
            # add index of line to split
            lines_to_split.append(line_id)

            buses_locs = buses.geometry.loc[bus_in_tol_epsg.index]

            # get new line geometries
            new_geometries = _split_linestring_by_point(
                lines.geometry[line_id], buses_locs
            )
            n_geoms = len(new_geometries)

            # create temporary copies of the line
            df_append = gpd.GeoDataFrame([lines.loc[line_id]] * n_geoms)
            # update geometries
            df_append["geometry"] = new_geometries
            # update name of the line if there are multiple line segments
            original_line_id = str(df_append["line_id"].iloc[0])
            # Split to separate base ID from voltage: "way/123456-220" -> ["way/123456", "220"]
            parts = original_line_id.rsplit("-", 1)
            base_id = parts[0]  # e.g., "way/123456"
            voltage = parts[1] if len(parts) > 1 else ""  # e.g., "220"

            df_append["line_id"] = [
                f"{base_id}:{_alpha_suffix(i)}-{voltage}"
                if n_geoms > 1
                else original_line_id
                for i in range(n_geoms)
            ]

            lines_to_add.append(df_append)

    if not lines_to_add:
        return lines

    df_to_add = gpd.GeoDataFrame(pd.concat(lines_to_add, ignore_index=True))
    df_to_add.set_crs(lines.crs, inplace=True)
    df_to_add.set_index(lines.index[-1] + df_to_add.index, inplace=True)

    # remove original lines
    lines.drop(lines_to_split, inplace=True)
    lines = df_to_add if lines.empty else pd.concat([lines, df_to_add])
    lines = gpd.GeoDataFrame(lines.reset_index(drop=True), crs=lines.crs)

    return lines


def _create_merge_mapping(
    lines: gpd.GeoDataFrame,
    buses: gpd.GeoDataFrame,
    buses_polygon: gpd.GeoDataFrame,
    geo_crs: str = GEO_CRS,
) -> gpd.GeoDataFrame:
    """
    Creates a mapping for merging lines with the same electric parameters over virtual buses.

    This function performs the following steps:
        - Filters virtual buses that do not intersect with the given polygon.
        - Spatially joins the filtered virtual buses with lines based on their geometries.
        - Filters the joined data to keep only those with matching voltage levels.
        - Identifies shared buses to remove using networkx.
        - Creates a network graph of lines to be merged using networkx
        - Identifies connected components in the graph and merges lines within each component.
        - Note that only lines that unambiguously can be merged are considered.

    Parameters
    ----------
        - lines (GeoDataFrame): GeoDataFrame containing line data with columns ["line_id", "geometry", "voltage", "circuits"].
        - buses (GeoDataFrame): GeoDataFrame containing bus data with columns ["bus_id", "geometry"].
        - buses_polygon (GeoDataFrame): GeoDataFrame containing the polygon data to filter virtual buses.
        - geo_crs (CRS, optional): Coordinate reference system for the geometries. Defaults to GEO_CRS.

    Returns
    -------
        - GeoDataFrame: A GeoDataFrame containing the merged lines with columns ["line_id", "circuits", "voltage", "geometry", "underground", "contains_lines", "contains_buses"].
    """
    logger.info(
        "Creating mapping for merging lines with same electric parameters over virtual buses."
    )
    lines = lines.copy()
    buses_virtual = buses.copy()

    buses_virtual = buses_virtual[buses_virtual["bus_id"].str.startswith("virtual")]
    # Drop buses_virtual that are inside buses_virtual_polygon
    bool_intersects_buses_virtual_polygon = buses_virtual.intersects(
        buses_polygon.union_all()
    )
    buses_virtual = buses_virtual[~bool_intersects_buses_virtual_polygon]

    # sjoin with lines_filtered in column "connected_lines", that intersect with buses_virtual
    buses_virtual = gpd.sjoin(
        buses_virtual,
        lines[["line_id", "geometry", "voltage", "circuits"]],
        how="left",
        predicate="touches",
    )
    # Filtering, only keep where voltage_left == voltage_right
    buses_virtual = buses_virtual[
        buses_virtual["voltage_left"] == buses_virtual["voltage_right"]
    ]
    # Drop voltage_right and rename voltage_left to voltage
    buses_virtual = buses_virtual.drop(columns=["voltage_right"])
    buses_virtual = buses_virtual.rename(columns={"voltage_left": "voltage"})

    # Group by bus_id, voltage, circuits and count the number of connected lines
    buses_to_remove = (
        buses_virtual.groupby(["bus_id", "voltage"]).size().reset_index(name="count")
    )
    buses_to_remove = buses_to_remove[buses_to_remove["count"] == 2]

    buses_to_remove = buses_virtual[
        buses_virtual["bus_id"].isin(buses_to_remove["bus_id"])
    ]
    buses_to_remove = (
        buses_to_remove.groupby(["bus_id", "circuits", "voltage"])
        .size()
        .reset_index(name="count")
    )
    # Keep only where count == 2
    buses_to_remove = buses_to_remove[buses_to_remove["count"] == 2]
    buses_to_remove = buses_virtual[
        buses_virtual["bus_id"].isin(buses_to_remove["bus_id"])
    ]

    # Group by bus_id, voltage, circuits and count the number of connected lines, add column "lines" which contains the list of lines
    buses_to_remove = (
        buses_to_remove.groupby(["bus_id", "voltage", "circuits"])
        .agg(
            {
                "line_id": list,
            }
        )
        .reset_index()
    )

    unique_lines = pd.Series(itertools.chain(*buses_to_remove["line_id"])).unique()
    lines_to_merge = lines.loc[
        lines["line_id"].isin(unique_lines),
        ["line_id", "voltage", "circuits", "length", "geometry", "underground"],
    ]
    lines_to_merge_dict = [
        (node, row.to_dict())
        for node, row in lines_to_merge.set_index("line_id").iterrows()
    ]

    # Create networkx
    G = nx.Graph()

    # Add nodes from
    # lines_to_merge
    G.add_nodes_from(lines_to_merge_dict)

    edges = [
        (
            row["line_id"][0],  # from node
            row["line_id"][1],  # to node
            {
                "bus_id": row["bus_id"],  # shared bus
            },
        )
        for _, row in buses_to_remove.iterrows()
    ]

    # Add all edges at once
    G.add_edges_from(edges)

    connected_components = list(nx.connected_components(G))

    tqdm_args = {
        "ascii": False,
        "unit": " components",
        "total": len(connected_components),
        "desc": "Merging lines",
    }

    subgraph_data = []

    # Iterate over each connected component
    for component in tqdm(connected_components, **tqdm_args):
        # Create a subgraph for the current component
        subgraph = G.subgraph(component)

        # Extract the first node in the component
        first_node = next(iter(component))  # Get the first node (can be arbitrary)

        # Extract the attributes for the first node
        circuits = G.nodes[first_node].get(
            "circuits", None
        )  # Default to None if not present
        voltage = G.nodes[first_node].get(
            "voltage", None
        )  # Default to None if not present

        # Extract the geometries for all nodes in the subgraph
        geometry = [G.nodes[node].get("geometry", None) for node in subgraph.nodes()]
        geometry = linemerge(geometry)  # Merge the geometries

        # Contains lines
        contains_lines = list(subgraph.nodes())
        number_of_lines = int(len(contains_lines))
        # Find the node with the highest "length" parameter
        node_longest = max(
            subgraph.nodes(), key=lambda node: G.nodes[node].get("length", 0)
        )
        underground = G.nodes[node_longest].get("underground", None)

        # Extract the list of edges (lines) in the subgraph
        contains_buses = []
        for edge in subgraph.edges():
            contains_buses.append(G.edges[edge].get("bus_id", None))

        # Skip closed linestrings (circles)
        if geometry.is_closed:
            continue

        subgraph_data.append(
            {
                "line_id": "merged_"
                + str(node_longest)
                + "+"
                + str(number_of_lines - 1),
                "circuits": circuits,
                "voltage": voltage,
                "geometry": geometry,
                "underground": underground,
                "contains_lines": contains_lines,
                "contains_buses": contains_buses,
            }
        )

    if subgraph_data:
        merged_lines = gpd.GeoDataFrame(subgraph_data, crs=geo_crs)
    else:
        cols = [
            "line_id",
            "circuits",
            "voltage",
            "geometry",
            "underground",
            "contains_lines",
            "contains_buses",
        ]
        merged_lines = gpd.GeoDataFrame(columns=cols, crs=geo_crs)

    return merged_lines


def _merge_lines_over_virtual_buses(
    lines: gpd.GeoDataFrame,
    buses: gpd.GeoDataFrame,
    merged_lines_map: gpd.GeoDataFrame,
    distance_crs: str = DISTANCE_CRS,
) -> tuple[gpd.GeoDataFrame, gpd.GeoDataFrame]:
    """
    Merges lines over virtual buses and updates the lines and buses DataFrames accordingly.

    Parameters
    ----------
        - lines (pd.DataFrame): DataFrame containing line information.
        - buses (pd.DataFrame): DataFrame containing bus information.
        - merged_lines_map (pd.DataFrame): DataFrame mapping virtual buses to the lines they contain.
        - distance_crs (str, optional): Coordinate reference system for calculating distances. Defaults to DISTANCE_CRS.

    Returns
    -------
        - tuple: A tuple containing the updated lines and buses DataFrames.
    """
    lines_merged = lines.copy()
    buses_merged = buses.copy()

    lines_to_remove = merged_lines_map["contains_lines"].explode().unique()
    buses_to_remove = merged_lines_map["contains_buses"].explode().unique()

    logger.info(
        f"Merging {len(lines_to_remove)} lines over virtual buses and dropping {len(buses_to_remove)} virtual buses."
    )

    # Remove lines and buses
    lines_merged = lines_merged[~lines_merged["line_id"].isin(lines_to_remove)]
    lines_merged["contains_lines"] = lines_merged["line_id"].apply(lambda x: [x])
    buses_merged = buses_merged[~buses_merged["bus_id"].isin(buses_to_remove)]
    # Add new lines from merged_lines_map to lines_merged

    ### Update lines to add
    lines_to_add = merged_lines_map.copy().reset_index(drop=True)

    # Update columns
    lines_to_add["under_construction"] = False
    lines_to_add["tag_frequency"] = 50
    lines_to_add["dc"] = False
    lines_to_add["bus0"] = None
    lines_to_add["bus1"] = None
    lines_to_add["length"] = lines_to_add["geometry"].to_crs(distance_crs).length
    lines_to_add["contains"] = lines_to_add["contains_lines"]

    # Reorder
    lines_to_add = lines_to_add[lines_merged.columns]

    # Concatenate
    lines_merged = pd.concat([lines_merged, lines_to_add], ignore_index=True)

    return lines_merged, buses_merged


def _create_station_seeds(
    buses: gpd.GeoDataFrame,
    buses_polygon: gpd.GeoDataFrame,
    country_shapes: gpd.GeoDataFrame,
    tol: float = BUS_TOL,
    distance_crs: str = DISTANCE_CRS,
    geo_crs: str = GEO_CRS,
) -> gpd.GeoDataFrame:
    """
    Creates aggregated station seeds (candidates) based on substation polygons and updates their country information.

    Parameters
    ----------
        - buses (GeoDataFrame): GeoDataFrame containing bus information with columns "bus_id" and "geometry".
        - buses_polygon (GeoDataFrame): GeoDataFrame containing bus polygon information with columns "bus_id" and "geometry".
        - country_shapes (GeoDataFrame): GeoDataFrame containing country shapes with a "name" column.
        - tol (float, optional): Tolerance for buffering geometries. Default is BUS_TOL.
        - distance_crs (CRS, optional): Coordinate reference system for distance calculations. Default is DISTANCE_CRS.
        - geo_crs (CRS, optional): Coordinate reference system for geographic calculations. Default is GEO_CRS.

    Returns
    -------
        GeoDataFrame: Aggregated station seeds with updated country information and renamed virtual buses.
    """
    # Drop all buses that have bus_id starting with "way/" or "relation/" prefix
    # They are present in polygon_buffer anyway
    logger.info("Creating aggregated stations based on substation polygons")
    columns = ["bus_id", "geometry"]
    filtered_buses = buses[
        ~buses["bus_id"].str.startswith("way/")
        & ~buses["bus_id"].str.startswith("relation/")
    ]

    buses_buffer = gpd.GeoDataFrame(
        data=filtered_buses[columns], geometry="geometry"
    ).set_index("bus_id")
    buses_buffer["geometry"] = (
        buses_buffer["geometry"].to_crs(distance_crs).buffer(tol).to_crs(geo_crs)
    )
    buses_buffer["area"] = buses_buffer.to_crs(distance_crs).area

    buses_polygon_buffer = gpd.GeoDataFrame(
        data=buses_polygon[columns], geometry="geometry"
    ).set_index("bus_id")
    buses_polygon_buffer["geometry"] = (
        buses_polygon_buffer["geometry"]
        .to_crs(distance_crs)
        .buffer(tol)
        .to_crs(geo_crs)
    )
    buses_polygon_buffer["area"] = buses_polygon_buffer.to_crs(distance_crs).area

    # Find the pole of inaccessibility (PoI) for each polygon, the interior point most distant from a polygon's boundary
    # Garcia-Castellanos & Lombardo 2007
    # doi.org/10.1080/14702540801897809
    buses_polygon_buffer["poi"] = (
        buses_polygon.set_index("bus_id")["geometry"]
        .to_crs(distance_crs)
        .apply(lambda polygon: polylabel(polygon, tolerance=tol / 2))
        .to_crs(geo_crs)
    )

    buses_all_buffer = pd.concat([buses_buffer, buses_polygon_buffer])

    buses_all_agg = gpd.GeoDataFrame(
        geometry=list(buses_all_buffer.union_all().geoms), crs=geo_crs
    )

    # full spatial join
    buses_all_agg = gpd.sjoin(
        buses_all_agg, buses_all_buffer, how="left", predicate="intersects"
    ).reset_index()
    max_area_idx = buses_all_agg.groupby("index")["area"].idxmax()
    buses_all_agg = buses_all_agg.loc[max_area_idx]
    buses_all_agg = buses_all_agg.drop(columns=["index"])
    buses_all_agg.set_index("bus_id", inplace=True)

    # Fill missing PoI with the PoI of the polygon
    poi_missing = buses_all_agg["poi"].isna()
    buses_all_agg.loc[poi_missing, "poi"] = (
        buses_all_agg.loc[poi_missing, "geometry"]
        .to_crs(distance_crs)
        .apply(lambda polygon: polylabel(polygon, tolerance=tol / 2))
        .to_crs(geo_crs)
    )

    # Update countries based on the PoI location:
    updated_country_mapping = gpd.sjoin_nearest(
        gpd.GeoDataFrame(buses_all_agg["poi"], geometry="poi", crs=geo_crs).to_crs(
            distance_crs
        ),
        country_shapes.to_crs(distance_crs),
        how="left",
    )["name"]
    updated_country_mapping.index.name = "country"

    buses_all_agg["country"] = updated_country_mapping

    # extract substring before - from index
    buses_all_agg["osm_identifier"] = buses_all_agg.index.str.split("-").str[0]
    buses_all_agg.reset_index(inplace=True)
    # count how often each value in osm_identifier occurs in column
    buses_all_agg["id_occurence"] = buses_all_agg.groupby("osm_identifier")[
        "osm_identifier"
    ].transform("count")

    # For each row, if id_occurence =1 set bus_id = osm_identifier
    buses_all_agg.loc[buses_all_agg["id_occurence"] == 1, "bus_id"] = buses_all_agg.loc[
        buses_all_agg["id_occurence"] == 1, "osm_identifier"
    ]
    buses_all_agg.set_index("bus_id", inplace=True)
    # Rename index name to station_id
    buses_all_agg.index.name = "station_id"
    buses_all_agg.drop(columns=["area", "osm_identifier", "id_occurence"], inplace=True)

    buses_all_agg["poi_perimeter"] = (
        buses_all_agg["poi"].to_crs(distance_crs).buffer(tol / 2).to_crs(geo_crs)
    )

    buses_all_agg.reset_index(inplace=True)

    return buses_all_agg


def _merge_buses_to_stations(
    buses: gpd.GeoDataFrame,
    stations: gpd.GeoDataFrame,
    distance_crs: str = DISTANCE_CRS,
    geo_crs: str = GEO_CRS,
) -> gpd.GeoDataFrame:
    """
    Merges buses with the same voltage level within the same station.

    Parameters
    ----------
        - buses (GeoDataFrame): GeoDataFrame containing bus data with geometries.
        - stations (GeoDataFrame): GeoDataFrame containing station data with geometries.
        - distance_crs (CRS, optional): Coordinate reference system for distance calculations. Defaults to DISTANCE_CRS.
        - geo_crs (CRS, optional): Coordinate reference system for geographic coordinates. Defaults to GEO_CRS.

    Returns
    -------
        - GeoDataFrame: Updated GeoDataFrame with merged buses and updated geometries.
    """
    # Merge buses with same voltage and within tolerance
    logger.info("Merging buses of the same substation.")
    # bus types (AC != DC)
    buses_all = buses.copy().reset_index(drop=True)
    stations_all = stations.copy().set_index("station_id")
    stations_all["polygon"] = stations_all["geometry"].copy()

    # Set station ids based on station seeds (polygons)
    buses_all = gpd.sjoin(buses_all, stations_all, how="left", predicate="within")

    # TODO: For now also include DC buses in the merging process. In the future, try to keep original HVDC converter location within substation
    buses_all = buses_all.drop_duplicates(subset=["station_id", "voltage"])

    # Offsetting geometries within same substations for each voltage level
    offset = 15  # meters (radius)
    geo_to_dist = Transformer.from_crs(geo_crs, distance_crs, always_xy=True)
    dist_to_geo = Transformer.from_crs(distance_crs, geo_crs, always_xy=True)

    for g_name, g_value in tqdm(
        buses_all.groupby("station_id"), desc="Updating geometries", unit=" substations"
    ):
        voltages = sorted(
            g_value["voltage"].unique(), reverse=True
        )  # Sort voltags in descending order
        not_virtual = ~g_value.bus_id.str.startswith("virtual_")
        if len(voltages) > 1:
            poi_x, poi_y = geo_to_dist.transform(
                g_value["poi"].values[0].x, g_value["poi"].values[0].y
            )

            for idx, v in enumerate(voltages):
                poi_x_offset = poi_x + offset * np.sin(
                    np.pi / 4 + 2 * np.pi * idx / len(voltages)
                ).round(4)
                poi_y_offset = poi_y + offset * np.cos(
                    np.pi / 4 + 2 * np.pi * idx / len(voltages)
                ).round(4)

                poi_offset = Point(dist_to_geo.transform(poi_x_offset, poi_y_offset))

                # Update bus_name if not virtual (in which case the voltage suffix is already present)
                g_value.loc[
                    (g_value["voltage"] == v) & not_virtual,
                    "bus_id",
                ] = g_name + "-" + str(int(v / 1000))

                # Update geometry
                g_value.loc[g_value["voltage"] == v, "geometry"] = poi_offset

            buses_all.loc[g_value.index, "bus_id"] = g_value["bus_id"]
            buses_all.loc[g_value.index, "geometry"] = g_value["geometry"]
        else:
            v = voltages[0]
            buses_all.loc[g_value.loc[not_virtual].index, "bus_id"] = (
                g_name + "-" + str(int(v / 1000))
            )
            buses_all.loc[g_value.index, "geometry"] = g_value["poi"]

    return buses_all


def _remove_loops_from_multiline(multiline):
    """
    Removes closed loops from a MultiLineString geometry.
    This function iteratively removes closed loops from a MultiLineString geometry
    until no closed loops remain or a maximum of 5 iterations is reached.

    Parameters
    ----------
        - multiline (shapely.geometry.MultiLineString or shapely.geometry.LineString): The input geometry which may contain closed loops.

    Returns
    -------
        - shapely.geometry.MultiLineString or shapely.geometry.LineString: The geometry with closed loops removed.
    """
    elements_initial = (
        list(multiline.geoms)
        if multiline.geom_type == "MultiLineString"
        else [multiline]
    )

    if not any(line.is_closed for line in elements_initial):
        return multiline

    elements = elements_initial
    iteration_count = 0
    while any(line.is_closed for line in elements) and iteration_count < 5:
        elements = [line for line in elements if not line.is_closed]
        geometry_updated = linemerge(elements)

        elements = (
            list(geometry_updated.geoms)
            if geometry_updated.geom_type == "MultiLineString"
            else [geometry_updated]
        )
        iteration_count += 1

        if not any(line.is_closed for line in elements):
            break

    return geometry_updated


def _identify_linestring_between_polygons(
    multiline: LineString | MultiLineString,
    polygon0: Polygon,
    polygon1: Polygon,
    geo_crs: str = GEO_CRS,
    distance_crs: str = DISTANCE_CRS,
) -> LineString | MultiLineString:
    """
    Identifies a LineString from a MultiLineString that touches both given polygons.
    This function takes a MultiLineString and two polygons, and identifies a LineString within the MultiLineString that touches both polygons.
    If no such LineString is found, the original MultiLineString is returned.

    Parameters
    ----------
        - multiline (shapely.geometry.MultiLineString or shapely.geometry.LineString): The input MultiLineString or LineString.
        - polygon0 (shapely.geometry.Polygon): The first polygon.
        - polygon1 (shapely.geometry.Polygon): The second polygon.
        - geo_crs (str or pyproj.CRS, optional): The geographic coordinate reference system. Default is GEO_CRS.
        - distance_crs (str or pyproj.CRS, optional): The distance coordinate reference system. Default is DISTANCE_CRS.

    Returns
    -------
        - shapely.geometry.LineString or shapely.geometry.MultiLineString: The identified LineString that touches both polygons, or the original MultiLineString if no such LineString is found.
    """
    list_lines = (
        list(multiline.geoms)
        if multiline.geom_type == "MultiLineString"
        else [multiline]
    )
    prepare(polygon0)
    prepare(polygon1)
    gdf_polygon0 = gpd.GeoDataFrame(geometry=[polygon0], crs=geo_crs).to_crs(
        distance_crs
    )
    gdf_polygon1 = gpd.GeoDataFrame(geometry=[polygon1], crs=geo_crs).to_crs(
        distance_crs
    )

    idx = None
    for line in list_lines:
        prepare(line)
        gdf_line = gpd.GeoDataFrame(geometry=[line], crs=geo_crs).to_crs(distance_crs)
        touches = gdf_line.intersects(gdf_polygon0.buffer(1e-2)) & gdf_line.intersects(
            gdf_polygon1.buffer(1e-2)
        )
        if touches.any():
            idx = list_lines.index(line)
            break

    return list_lines[idx] if idx is not None else multiline


def _map_endpoints_to_buses(
    connection: gpd.GeoDataFrame,
    buses: gpd.GeoDataFrame,
    shape: str = "station_polygon",
    id_col: str = "line_id",
    sjoin: str = "intersects",
    distance_crs: str = DISTANCE_CRS,
    geo_crs: str = GEO_CRS,
) -> gpd.GeoDataFrame:
    """
    Maps the endpoints of lines to buses based on spatial relationships.

    Parameters
    ----------
        - connection (GeoDataFrame): GeoDataFrame containing the line connections.
        - buses (GeoDataFrame): GeoDataFrame containing the bus information.
        - shape (str, optional): The shape type to use for mapping. Default is "station_polygon".
        - id_col (str, optional): The column name for line IDs. Default is "line_id".
        - sjoin (str, optional): The spatial join method to use ("intersects" or "nearest"). Default is "intersects".
        - distance_crs (CRS, optional): Coordinate reference system for distance calculations. Default is DISTANCE_CRS.
        - geo_crs (CRS, optional): Coordinate reference system for geographic data. Default is GEO_CRS.

    Returns
    -------
        - GeoDataFrame: Updated GeoDataFrame with mapped endpoints and filtered lines.
    """
    logger.info("Mapping endpoints of lines to buses.")
    buses_all = buses.copy().set_index("bus_id")
    buses_all["station_polygon"] = buses_all["polygon"].copy()
    buses_all = gpd.GeoDataFrame(buses_all, geometry="polygon", crs=buses.crs)

    lines_all = connection.copy().set_index(id_col)

    for coord in range(2):
        # Obtain endpoints
        endpoints = lines_all[["voltage", "geometry"]].copy()
        # -1 * coord returns 0 for coord=0 and -1 for coord=1
        endpoints["geometry"] = get_point(
            endpoints.geometry.apply(_remove_loops_from_multiline), -1 * coord
        )
        if sjoin == "intersects":
            endpoints = gpd.sjoin(
                endpoints, buses_all, how="left", predicate="intersects"
            )
            endpoints = endpoints[
                endpoints["voltage_left"] == endpoints["voltage_right"]
            ]
        if sjoin == "nearest":
            endpoints = gpd.sjoin_nearest(
                endpoints.to_crs(distance_crs),
                buses_all.to_crs(distance_crs),
                how="left",
            )
            # Groupby index and keep the row with highest voltage_right
            endpoints.reset_index(inplace=True)
            endpoints = endpoints.loc[
                endpoints.groupby("link_id")["voltage_right"].idxmax()
            ]
            endpoints.set_index("link_id", inplace=True)

        # rename voltage_left
        endpoints = endpoints.drop(columns=["voltage_right"])
        endpoints = endpoints.rename(columns={"voltage_left": "voltage"})

        lines_all[f"poi_perimeter{coord}"] = endpoints["poi_perimeter"]
        lines_all[f"station_polygon{coord}"] = endpoints["station_polygon"]
        lines_all[f"bus{coord}"] = endpoints["bus_id"]

    lines_all["geometry"] = lines_all.apply(
        lambda row: row["geometry"].difference(row[shape + "0"]), axis=1
    )
    lines_all["geometry"] = lines_all.apply(
        lambda row: row["geometry"].difference(row[shape + "1"]), axis=1
    )

    # Drop lines that have same bus0 and bus1
    lines_all = lines_all[lines_all["bus0"] != lines_all["bus1"]]

    contains_stubs = lines_all["geometry"].apply(
        lambda x: isinstance(x, MultiLineString)
    )
    if contains_stubs.any():
        lines_stubs = lines_all.loc[contains_stubs].copy()
        lines_stubs["linestrings"] = lines_stubs["geometry"].apply(
            lambda x: list(x.geoms) if x.geom_type == "MultiLineString" else [x]
        )

        # Remove closed subgeometries (circles), if any
        lines_stubs["geometry"] = lines_stubs["geometry"].apply(
            _remove_loops_from_multiline
        )

        if shape == "station_polygon":
            # Only keep linestrings that are actually connection shape of bus0 and bus1
            lines_stubs["geometry"] = lines_stubs.apply(
                lambda row: _identify_linestring_between_polygons(
                    row["geometry"],
                    row[f"{shape}0"],
                    row[f"{shape}1"],
                ),
                axis=1,
            )
            lines_all.loc[lines_stubs.index, "geometry"] = lines_stubs["geometry"]

        # If the cutton should be done at the poi_perimeters
        if shape == "poi_perimeter":
            for coord in range(2):
                lines_stubs = lines_all.loc[contains_stubs].copy()
                lines_stubs["linestrings"] = lines_stubs["geometry"].apply(
                    lambda x: list(x.geoms) if x.geom_type == "MultiLineString" else [x]
                )

                # Check for each individual element in list of linestrings, if they are within the station_polygon, if yes delete
                lines_stubs["linestrings"] = lines_stubs.apply(
                    lambda row: [
                        line
                        for line in row["linestrings"]
                        if not row[f"station_polygon{coord}"].contains(line)
                    ],
                    axis=1,
                )

                # Update geometry through linemerge
                lines_stubs["geometry"] = lines_stubs["linestrings"].apply(
                    lambda x: linemerge(x)
                )

                # Update lines_all
                lines_all.loc[lines_stubs.index, "geometry"] = lines_stubs["geometry"]

    lines_all.reset_index(inplace=True)
    lines_all.drop(
        columns=[
            "poi_perimeter0",
            "poi_perimeter1",
            "station_polygon0",
            "station_polygon1",
        ],
        inplace=True,
    )

    return lines_all


def _add_point_to_line(linestring: LineString, point: Point) -> LineString:
    """
    Adds the bus coordinate to a linestring by extending the linestring with a
    new segment.

    Parameters
    ----------
        - linestring (LineString): The original linestring to extend.
        - point (Point): The shapely.Point of the bus.

    Returns
    -------
        - merged (LineString): The extended linestring with the new segment.
    """
    start = linestring.boundary.geoms[0]
    end = linestring.boundary.geoms[1]

    dist_to_start = point.distance(start)
    dist_to_end = point.distance(end)

    if dist_to_start < dist_to_end:
        new_segment = LineString([point, start])
    else:
        new_segment = LineString([point, end])

    merged = linemerge([linestring, new_segment])

    return merged


def _extend_lines_to_buses(
    connection: gpd.GeoDataFrame, buses: gpd.GeoDataFrame
) -> gpd.GeoDataFrame:
    """
    Extends the geometry of lines/links to include mapped bus points.
    This function takes a DataFrame of connections (lines/links) and a DataFrame of buses,
    and extends the geometry of each line/link to include the geometry of the bus points
    at both ends (bus0 and bus1). The resulting DataFrame will have updated geometries
    that include these bus points.

    Parameters
    ----------
        - connection (pd.DataFrame): DataFrame containing the lines/links with their geometries.
        - buses (pd.DataFrame): DataFrame containing the bus points with their geometries.

    Returns
    -------
        - pd.DataFrame: DataFrame with updated geometries for the lines/links, including the bus points.
    """
    lines_all = connection.copy()
    buses_all = buses.copy()

    logger.info("Extending line/link geometry to mapped bus points.")
    lines_all = lines_all.merge(
        buses_all[["geometry", "bus_id"]],
        left_on="bus0",
        right_on="bus_id",
        how="left",
        suffixes=("", "_right"),
    )
    lines_all.drop(columns=["bus_id"], inplace=True)
    lines_all.rename(columns={"geometry_right": "bus0_point"}, inplace=True)

    lines_all = lines_all.merge(
        buses_all[["geometry", "bus_id"]],
        left_on="bus1",
        right_on="bus_id",
        how="left",
        suffixes=("", "_right"),
    )
    lines_all.drop(columns=["bus_id"], inplace=True)
    lines_all.rename(columns={"geometry_right": "bus1_point"}, inplace=True)

    # TODO: Relevant only for sub 220 kV AC lines: Implement fix for MultiLineStrings
    # For now, remove MultiLineStrings, only 5 elements in Europe
    b_multi = lines_all["geometry"].apply(lambda x: isinstance(x, MultiLineString))
    if b_multi.any():
        lines_all = lines_all[~b_multi]

    lines_all["geometry"] = lines_all.apply(
        lambda row: _add_point_to_line(row["geometry"], row["bus0_point"]), axis=1
    )
    lines_all["geometry"] = lines_all.apply(
        lambda row: _add_point_to_line(row["geometry"], row["bus1_point"]), axis=1
    )

    # Drop bus0_point and bus1_point
    lines_all.drop(columns=["bus0_point", "bus1_point"], inplace=True)

    return lines_all


def _determine_bus_capacity(
    buses: gpd.GeoDataFrame,
    lines: gpd.GeoDataFrame,
    voltages: list[float],
    line_types: dict[float, str],
) -> gpd.GeoDataFrame:
    """
    Determines the bus capacity based on the sum of connected line capacities.

    Parameters
    ----------
        - buses (pd.DataFrame): DataFrame containing bus information.
        - lines (pd.DataFrame): DataFrame containing line information.
        - voltages (list): List of voltage levels based on config file.
        - line_types (dict): Dictionary mapping voltage levels to line types based on config file.

    Returns
    -------
        - buses_all (pd.DataFrame): Containing the updated bus information with calculated capacities.
    """
    logger.info("Determining total capacity of connected lines for each bus.")
    pypsa_line_types = pypsa.Network().line_types
    buses_all = buses.copy().set_index("bus_id")
    lines_all = lines.copy()

    lines_all["closest_voltage_kV"] = lines_all["voltage"].apply(
        lambda x: _closest_voltage(x / 1000, voltages)
    )
    lines_all["line_type"] = lines_all["closest_voltage_kV"].apply(
        lambda x: line_types[x]
    )
    lines_all["i_nom"] = lines_all.apply(
        lambda row: pypsa_line_types.loc[row["line_type"]]["i_nom"], axis=1
    )
    lines_all["s_nom"] = lines_all.apply(
        lambda row: np.sqrt(3) * row["i_nom"] * row["voltage"] / 1e3, axis=1
    )

    buses_all["s_nom_sum0"] = lines_all.groupby("bus0")["s_nom"].sum()
    buses_all["s_nom_sum0"] = buses_all["s_nom_sum0"].fillna(0)
    buses_all["s_nom_sum1"] = lines_all.groupby("bus1")["s_nom"].sum()
    buses_all["s_nom_sum1"] = buses_all["s_nom_sum1"].fillna(0)
    buses_all["s_nom_sum"] = buses_all["s_nom_sum0"] + buses_all["s_nom_sum1"]
    buses_all.drop(columns=["s_nom_sum0", "s_nom_sum1"], inplace=True)
    buses_all["s_nom_sum"] = np.ceil(buses_all["s_nom_sum"]).astype(int)

    buses_all.reset_index(inplace=True)

    return buses_all


def _add_transformers(
    buses: gpd.GeoDataFrame, geo_crs: str = GEO_CRS
) -> gpd.GeoDataFrame:
    """
    Adds unique transformers between buses of different voltage levels at each station.

    The function performs the following steps:
    - Groups the buses by 'station_id' and identifies stations with buses of different voltage levels.
    - Creates unique combinations of buses within each station and calculates the geometry for each transformer.
    - Assigns unique transformer IDs based on station ID and voltage levels.
    - Calculates the capacity of transformers based on the maximum capacity of connected buses.

    Parameters
    ----------
        - buses (GeoDataFrame): A GeoDataFrame containing bus information with columns including 'bus_id', 'station_id', 'voltage', and 'geometry'.
        - geo_crs (CRS, optional): Coordinate reference system for the GeoDataFrame. Defaults to GEO_CRS.

    Returns
    -------
        - GeoDataFrame: A GeoDataFrame containing the added transformers with columns including 'transformer_id' and TRANSFORMERS_COLUMNS.
    """
    buses_all = buses.copy().set_index("bus_id")
    logger.info(
        "Adding unique transformers between buses of different voltage levels at each station."
    )

    all_transformers = gpd.GeoDataFrame(
        columns=TRANSFORMERS_COLUMNS + ["transformer_id"], crs=geo_crs
    )

    for g_name, g_value in buses_all.groupby("station_id"):
        if g_value["voltage"].nunique() > 1:
            combinations = list(
                itertools.combinations(
                    g_value.sort_values("voltage", ascending=False).index, 2
                )
            )

            station_transformers = pd.DataFrame(combinations, columns=["bus0", "bus1"])
            station_transformers["voltage_bus0"] = station_transformers["bus0"].map(
                g_value["voltage"]
            )
            station_transformers["voltage_bus1"] = station_transformers["bus1"].map(
                g_value["voltage"]
            )
            station_transformers["geometry"] = station_transformers.apply(
                lambda row: LineString(
                    [
                        g_value.loc[row["bus0"]]["geometry"],
                        g_value.loc[row["bus1"]]["geometry"],
                    ]
                ),
                axis=1,
            )
            station_transformers["station_id"] = g_name
            station_transformers["transformer_id"] = (
                g_name
                + "-"
                + station_transformers["voltage_bus0"].div(1e3).astype(int).astype(str)
                + "-"
                + station_transformers["voltage_bus1"].div(1e3).astype(int).astype(str)
            )
            station_transformers = gpd.GeoDataFrame(station_transformers, crs=geo_crs)

            all_transformers = pd.concat(
                [all_transformers, station_transformers]
            ).reset_index(drop=True)

    # Calculate capacity of transformers based on maximum of connected lines
    all_transformers["s_nom_sum0"] = all_transformers.apply(
        lambda row: buses_all.loc[row["bus0"]]["s_nom_sum"], axis=1
    )
    all_transformers["s_nom_sum1"] = all_transformers.apply(
        lambda row: buses_all.loc[row["bus1"]]["s_nom_sum"], axis=1
    )
    all_transformers["s_nom"] = all_transformers[["s_nom_sum0", "s_nom_sum1"]].max(
        axis=1
    )
    all_transformers.drop(columns=["s_nom_sum0", "s_nom_sum1"], inplace=True)

    logger.info(
        f"Added {len(all_transformers)} transformers to {len(all_transformers['station_id'].unique())} stations."
    )

    return all_transformers[["transformer_id"] + TRANSFORMERS_COLUMNS]


def _add_dc_buses(
    converters_polygon: gpd.GeoDataFrame,
    links: gpd.GeoDataFrame,
    buses: gpd.GeoDataFrame,
    country_shapes: gpd.GeoDataFrame,
    tol: float = BUS_TOL,
    distance_crs: str = DISTANCE_CRS,
    geo_crs: str = GEO_CRS,
) -> gpd.GeoDataFrame:
    """
    Adds DC buses to the network and mapping them to the nearest AC buses.

    Parameters
    ----------
        - converters_polygon (GeoDataFrame): GeoDataFrame containing the polygons of the DC converters.
        - links (GeoDataFrame): GeoDataFrame containing the links in the network.
        - buses (GeoDataFrame): GeoDataFrame containing the AC buses in the network.
        - tol (float, optional): Tolerance value for determining the point of interest (PoI) within the DC bus polygon. Defaults to BUS_TOL.
        - distance_crs (CRS, optional): Coordinate reference system for distance calculations. Defaults to DISTANCE_CRS.
        - geo_crs (CRS, optional): Coordinate reference system for geographic calculations. Defaults to GEO_CRS.

    Returns
    -------
        - GeoDataFrame: A GeoDataFrame containing the DC buses with their corresponding PoI and mapped to the nearest AC bus.
    """
    dc_buses = converters_polygon.copy()
    max_distance = 50000  # m, Arbitrary, maximum distance between DC bus and AC bus (value needs to be high for Gotland HVDC to be connected)

    logger.info(
        "Adding DC buses to the network and mapping them to the nearest AC buses."
    )
    # Rough filtering: Only keep dc_buses if distance to links union is less than 5000 meters
    links_closeby = (
        dc_buses.to_crs(distance_crs).distance(links.to_crs(distance_crs).union_all())
        < 5000
    )
    dc_buses = dc_buses[links_closeby]

    dc_buses.rename(columns={"id": "bus_id", "geometry": "polygon"}, inplace=True)

    # Determine PoI for each dc bus
    dc_buses["poi"] = (
        dc_buses["polygon"]
        .to_crs(distance_crs)
        .apply(lambda polygon: polylabel(polygon, tolerance=tol / 2))
        .to_crs(geo_crs)
    )
    dc_buses["geometry"] = dc_buses["poi"]

    # Map dc_buses to stations
    ac_buses = buses.copy().set_index("bus_id")
    # Group ac_buses by station, keep row with highest voltage
    ac_buses = ac_buses.loc[ac_buses.groupby("station_id")["voltage"].idxmax()]
    ac_buses_polygon = gpd.GeoDataFrame(
        ac_buses[["station_id", "polygon", "country"]],
        geometry="polygon",
        crs=ac_buses.crs,
    )

    dc_buses = gpd.sjoin_nearest(
        dc_buses.to_crs(distance_crs),
        ac_buses_polygon.to_crs(distance_crs),
        how="left",
        lsuffix=None,
        rsuffix="ac",
        max_distance=max_distance,
    ).to_crs(geo_crs)
    logger.info(f"Added {len(dc_buses)} DC buses to the network.")

    # Remaining DC buses that could not be mapped to an AC bus:
    dc_buses_unmapped = dc_buses[dc_buses["bus_id_ac"].isna()].copy()
    dc_buses_unmapped["station_id"] = dc_buses_unmapped["bus_id"]

    # Update countries based on the PoI location:
    dc_buses_unmapped["country"] = gpd.sjoin_nearest(
        dc_buses_unmapped.to_crs(distance_crs),
        country_shapes.to_crs(distance_crs),
        how="left",
    )["name"]

    dc_buses.loc[dc_buses_unmapped.index, "country"] = dc_buses_unmapped["country"]
    dc_buses.loc[dc_buses_unmapped.index, "station_id"] = dc_buses_unmapped[
        "station_id"
    ]

    return dc_buses


def _map_links_to_dc_buses(
    links: gpd.GeoDataFrame,
    dc_buses: gpd.GeoDataFrame,
    distance_crs: str = DISTANCE_CRS,
) -> tuple[gpd.GeoDataFrame, gpd.GeoDataFrame]:
    """
    Maps links to DC buses based on geographical proximity and updates DC bus attributes.

    Parameters
    ----------
        - links (GeoDataFrame): GeoDataFrame containing link geometries and attributes.
        - dc_buses (GeoDataFrame): GeoDataFrame containing DC bus geometries and attributes.
        - distance_crs (CRS, optional): Coordinate reference system to use for distance calculations. Defaults to DISTANCE_CRS.

    Returns
    -------
        - tuple: A tuple containing:
            - links_all (GeoDataFrame): Updated GeoDataFrame of links with mapped DC buses.
            - dc_buses_all (GeoDataFrame): Updated GeoDataFrame of DC buses with additional attributes.
    """
    logger.info("Mapping links to DC buses based on geographical proximity.")
    links_all = links.copy().set_index("link_id")
    max_distance = 120000  # m, arbitrary maximum relevant for islands, and if second country is missing
    dc_buses_all = dc_buses.copy().set_index("bus_id")
    dc_buses_polygon = gpd.GeoDataFrame(
        dc_buses_all["polygon"], geometry="polygon", crs=dc_buses.crs
    )

    links_all["bus0"] = links_all["geometry"].apply(lambda x: x.boundary.geoms[0])
    links_all["bus1"] = links_all["geometry"].apply(lambda x: x.boundary.geoms[1])

    links_all["bus0"] = gpd.sjoin_nearest(
        gpd.GeoDataFrame(links_all["bus0"], geometry="bus0", crs=links_all.crs).to_crs(
            distance_crs
        ),
        dc_buses_polygon.to_crs(distance_crs),
        how="left",
        max_distance=max_distance,
    )["bus_id"]

    links_all["bus1"] = gpd.sjoin_nearest(
        gpd.GeoDataFrame(links_all["bus1"], geometry="bus1", crs=links_all.crs).to_crs(
            distance_crs
        ),
        dc_buses_polygon.to_crs(distance_crs),
        how="left",
        max_distance=max_distance,
    )["bus_id"]

    # Drop incomplete links (missing buses) before deriving DC bus attributes,
    # relevant if network is built for single (islanded) regions
    bool_incomplete_links = links_all["bus0"].isna() | links_all["bus1"].isna()
    if bool_incomplete_links.any():
        logger.info(
            f"Dropping {bool_incomplete_links.sum()} incomplete links that could not be mapped to two DC buses."
        )
        links_all = links_all[~bool_incomplete_links]

    # list of dc_buses that have been used
    mapped_dc_buses = links_all[["bus0", "bus1"]].stack().unique()
    # Drop remaining dc_buses
    dc_buses_all = dc_buses_all[dc_buses_all.index.isin(mapped_dc_buses)]

    # Obtain voltage for DC buses
    bus_voltages0 = links_all.set_index("bus0")["voltage"]
    bus_voltages1 = links_all.set_index("bus1")["voltage"]
    bus_voltages = pd.DataFrame(pd.concat([bus_voltages0, bus_voltages1], axis=0))
    bus_voltages = bus_voltages.groupby(bus_voltages.index).max()
    dc_buses_all["voltage"] = bus_voltages

    # Obtain aggregated capacity connected to each DC bus
    dc_buses_all["p_nom_sum0"] = links_all.groupby("bus0")["p_nom"].sum()
    dc_buses_all["p_nom_sum0"] = dc_buses_all["p_nom_sum0"].fillna(0)
    dc_buses_all["p_nom_sum1"] = links_all.groupby("bus1")["p_nom"].sum()
    dc_buses_all["p_nom_sum1"] = dc_buses_all["p_nom_sum1"].fillna(0)
    dc_buses_all["p_nom_sum"] = dc_buses_all["p_nom_sum0"] + dc_buses_all["p_nom_sum1"]
    dc_buses_all.drop(columns=["p_nom_sum0", "p_nom_sum1"], inplace=True)

    # Reset index
    links_all.reset_index(inplace=True)
    dc_buses_all.reset_index(inplace=True)

    logger.info(
        f"Mapped {len(links_all)} links to {len(dc_buses_all)} DC buses. Dropping {len(dc_buses) - len(dc_buses_all)} DC buses."
    )

    return links_all, dc_buses_all


def _add_converter_links(dc_buses, buses):
    """
    Adds (PyPSA) converter links between DC buses and AC buses.
    This function processes the provided DataFrames of DC buses and AC buses to create
    links (converters) between them. It filters out DC buses that do not have an associated
    AC bus, renames columns for clarity, and constructs geometries for the links.

    Parameters
    ----------
        - dc_buses (pd.DataFrame): DataFrame containing DC bus information.
        - buses (pd.DataFrame): DataFrame containing AC bus information.

    Returns
    -------
        - pd.DataFrame: DataFrame containing the converter links.
    """
    logger.info("Adding converter links between DC buses and AC buses.")
    converter_links = dc_buses.copy()
    # Drop rows that do not have a bus_id_ac
    converter_links = converter_links[~converter_links["bus_id_ac"].isna()]

    ac_buses_geometry = buses.copy().set_index("bus_id")[["geometry"]]
    ac_buses_geometry = ac_buses_geometry[
        ac_buses_geometry.index.isin(converter_links["bus_id_ac"])
    ]

    converter_links.rename(columns={"bus_id": "converter_id"}, inplace=True)
    converter_links["bus0"] = converter_links["converter_id"]
    converter_links["bus1"] = converter_links["bus_id_ac"]
    converter_links["ac_bus_geometry"] = converter_links["bus_id_ac"].apply(
        lambda x: ac_buses_geometry.loc[x]
    )

    converter_links["geometry"] = converter_links.apply(
        lambda row: LineString([row["geometry"], row["ac_bus_geometry"]]), axis=1
    )

    converter_links["converter_id"] = "conv-" + converter_links["converter_id"]
    converter_links.rename(columns={"p_nom_sum": "p_nom"}, inplace=True)

    logger.info(f"Added {len(converter_links)} converter links to the network.")

    return converter_links[
        ["converter_id", "bus0", "bus1", "voltage", "p_nom", "geometry"]
    ]


def _closest_voltage(voltage: float, voltage_list: list[float]) -> float:
    """
    Returns the closest voltage from a list of voltages to a given voltage.

    Parameters
    ----------
        - voltage (float): The source voltage.
        - voltage_list (list): List of voltages to compare against.

    Returns
    -------
        - float: The closest voltage to the source voltage
    """
    return min(voltage_list, key=lambda x: abs(x - voltage))


def _treat_under_construction(
    df: gpd.GeoDataFrame, decision: str, remove_after: str | None
) -> gpd.GeoDataFrame:  # decision is "keep" or "remove"
    """
    Keep or remove elements that are under construction based on the provided boolean flag.

    Parameters
    ----------
    df (pandas.DataFrame): The input DataFrame containing the data.
    decision (str): A string indicating whether to "keep" or "remove" elements under construction.
    remove_after (str): A date-time string in 'YYYY-MM-DD' format. Elements under construction with a date after this will be removed.

    Returns
    -------
    pandas.DataFrame: The DataFrame with under construction elements removed if the flag is True.
    """
    if decision == "keep":
        logger.info("Keeping elements under construction.")

    elif decision == "remove":
        logger.info("Removing elements under construction...")
        len_before = len(df)
        idx_remove = df.index[df["under_construction"]]
        df = df.drop(index=idx_remove)
        len_after = len(df)
        logger.info(f"Removed {len_before - len_after} elements under construction.")

    if remove_after is not None:
        logger.info(f"Removing elements with a start date after {remove_after}...")
        df["start_date"] = pd.to_datetime(df["start_date"], errors="coerce")
        len_before = len(df)
        idx_remove = df.index[df["start_date"] > pd.to_datetime(remove_after)]
        df = df.drop(index=idx_remove)
        len_after = len(df)
        logger.info(
            f"Removed {len_before - len_after} elements with start date after {remove_after}."
        )

    return df


def _finalise_network(all_buses, converters, lines, links, transformers):
    """
    Finalises network components and prepares for export.

    Parameters
    ----------
        - buses (pd.DataFrame): DataFrame containing bus information.
        - converters (pd.DataFrame): DataFrame containing converter information.
        - lines (pd.DataFrame): DataFrame containing line information.
        - links (pd.DataFrame): DataFrame containing link information.
        - transformers (pd.DataFrame): DataFrame containing transformer information.

    Returns
    -------
        - tuple: A tuple containing the updated DataFrames for buses, converters, lines, links, and transformers
    """

    def _contains_to_tags(x: list[str] | str | float) -> str:
        if isinstance(x, list):
            return ";".join({item.split("-")[0] for item in x if isinstance(item, str)})
        elif isinstance(x, str):
            return x.split("-")[0]
        else:
            return ""  # handles NaN / float from concat of AC+DC buses

    def _tags_to_osm_ids(tags: str) -> str:
        if not isinstance(tags, str) or not tags:
            return ""
        return ";".join(sorted(set(re.findall(r"(?:way|relation)/\d+", tags))))

    logger.info("Finalising network components and preparing for export.")
    buses_all = all_buses.copy()
    converters_all = converters.copy()
    lines_all = lines.copy()
    links_all = links.copy()
    transformers_all = transformers.copy()

    # BUSES
    logger.info("- buses")
    buses_all["symbol"] = "Substation"
    buses_all["under_construction"] = False
    buses_all["tags"] = buses_all["contains"].apply(_contains_to_tags)
    buses_all["tags"] = buses_all["tags"].apply(_tags_to_osm_ids)
    buses_all["voltage"] = buses_all["voltage"] / 1000
    buses_all["x"] = buses_all["geometry"].x
    buses_all["y"] = buses_all["geometry"].y
    buses_all = buses_all.replace({True: "t", False: "f"})
    # Move to tags
    buses_all = buses_all[["bus_id"] + BUSES_COLUMNS]
    buses_all.set_index("bus_id", inplace=True)

    # LINES
    logger.info("- lines")
    lines_all["voltage"] = lines_all["voltage"] / 1000
    lines_all["length"] = lines_all["length"].round(2)
    lines_all["under_construction"] = False
    lines_all["tags"] = lines_all["contains_lines"].apply(_contains_to_tags)
    lines_all["tags"] = lines_all["tags"].apply(_tags_to_osm_ids)
    lines_all["underground"] = lines_all["underground"].replace({True: "t", False: "f"})
    lines_all["under_construction"] = lines_all["under_construction"].replace(
        {True: "t", False: "f"}
    )
    lines_all = lines_all[["line_id"] + LINES_COLUMNS]
    lines_all.set_index("line_id", inplace=True)

    # TRANSFORMERS
    logger.info("- transformers.")
    transformers_all["voltage_bus0"] = transformers_all["voltage_bus0"] / 1000
    transformers_all["voltage_bus1"] = transformers_all["voltage_bus1"] / 1000
    transformers_all = transformers_all[["transformer_id"] + TRANSFORMERS_COLUMNS]
    transformers_all.set_index("transformer_id", inplace=True)

    # LINKS
    if not links_all.empty:
        logger.info("- links")
        links_all["voltage"] = links_all["voltage"] / 1000
        links_all["length"] = links_all["length"].round(2)
        links_all["under_construction"] = False
        links_all["tags"] = links_all["link_id"].str.split("-").str[0]
        links_all["tags"] = links_all["tags"].apply(_tags_to_osm_ids)
        links_all = links_all.replace({True: "t", False: "f"})
        links_all = links_all[["link_id"] + LINKS_COLUMNS]
        links_all.set_index("link_id", inplace=True)

    # CONVERTERS
    if not converters_all.empty:
        logger.info("- converters")
        converters_all["voltage"] = converters_all["voltage"] / 1000
        converters_all = converters_all.replace({True: "t", False: "f"})
        converters_all = converters_all[["converter_id"] + CONVERTERS_COLUMNS]
        converters_all.set_index("converter_id", inplace=True)

    return buses_all, converters_all, lines_all, links_all, transformers_all


def build_network(
    inputs,
    country_shapes,
    voltages,
    line_types,
    under_construction,
    remove_after,
):
    logger.info("Reading input data.")

    # Buses
    buses = gpd.read_file(inputs["substations"])
    buses.drop(columns=["country"], inplace=True)
    buses = _treat_under_construction(
        buses, decision=under_construction, remove_after=remove_after
    ).drop(columns=["start_date"])

    buses_polygon = gpd.read_file(inputs["substations_polygon"])
    buses_polygon = buses_polygon[
        buses_polygon["bus_id"].isin(buses["bus_id"])
    ]  # Only keep buses that are in buses
    buses_polygon["bus_id"] = buses_polygon["bus_id"].apply(lambda x: x.split("-")[0])
    buses_polygon.drop_duplicates(subset=["bus_id", "geometry"], inplace=True)
    buses_polygon.drop(columns=["voltage"], inplace=True)

    # Lines
    lines = gpd.read_file(inputs["lines"])
    lines = _treat_under_construction(
        lines, decision=under_construction, remove_after=remove_after
    ).drop(columns=["start_date"])
    lines = _merge_identical_lines(lines)

    # Floor voltages to 3 decimal places (e.g., 66600 becomes 66000, 220000 stays 220000)
    buses["voltage"] = (np.floor(buses["voltage"] / 1000) * 1000).astype(
        buses["voltage"].dtype
    )
    lines["voltage"] = (np.floor(lines["voltage"] / 1000) * 1000).astype(
        lines["voltage"].dtype
    )

    ### DATA PROCESSING (AC)
    buses_line_endings = _add_line_endings(lines)

    buses = pd.concat([buses, buses_line_endings], ignore_index=True)

    # Split lines overpassing nearby buses (tolerance 1 m)
    lines = split_overpassing_lines(lines, buses)

    # Update end points
    bool_virtual_buses = buses["bus_id"].str.startswith("virtual")
    buses = buses[~bool_virtual_buses]
    buses_updated_line_endings = _add_line_endings(lines)
    buses = pd.concat([buses, buses_updated_line_endings], ignore_index=True)

    # Update length of lines
    lines["length"] = lines.to_crs(DISTANCE_CRS).length

    # Merging lines over virtual buses (buses that are not designated as substations, e.g. junctions)<
    merged_lines_map = _create_merge_mapping(lines, buses, buses_polygon)
    lines, buses = _merge_lines_over_virtual_buses(lines, buses, merged_lines_map)

    # Create station seeds
    stations = _create_station_seeds(buses, buses_polygon, country_shapes)
    buses = _merge_buses_to_stations(buses, stations)

    # Round stations to 8 decimals to avoid floating point errors (e.g. voronoi creation)
    # Round POINT in "geometry" and "poi"
    buses["geometry"] = gpd.points_from_xy(
        buses.geometry.x.round(COORD_PRECISION),
        buses.geometry.y.round(COORD_PRECISION),
        crs=buses.crs,
    )

    buses["poi"] = gpd.points_from_xy(
        buses.poi.x.round(COORD_PRECISION),
        buses.poi.y.round(COORD_PRECISION),
        crs=buses.crs,
    )

    # Drop lines that are fully within stations.polygon
    internal_lines = gpd.sjoin(lines, stations, how="inner", predicate="within").line_id
    logger.info(
        f"Dropping {len(internal_lines)} lines that are fully within aggregated substations."
    )
    lines = lines[~lines.line_id.isin(internal_lines)].reset_index(drop=True)
    logger.info(f"Keeping {len(lines)} lines.")

    # Map AC lines to buses
    lines = _map_endpoints_to_buses(
        connection=lines,
        buses=buses,
        shape="station_polygon",
        id_col="line_id",
        sjoin="intersects",
    )

    # Extend line geometries
    lines = _extend_lines_to_buses(lines, buses)

    # Drop buses that are not connected to any line
    bool_not_connected = ~(
        buses["bus_id"].isin(lines["bus0"]) | buses["bus_id"].isin(lines["bus1"])
    )
    logger.info(
        f"Dropping {bool_not_connected.sum()} buses that are not connected to any line."
    )
    buses = buses[~bool_not_connected].reset_index(drop=True)

    # Obtain connected line capacities for each bus
    buses = _determine_bus_capacity(
        buses,
        lines,
        voltages,
        line_types,
    )

    # Add transformers
    transformers = _add_transformers(buses)

    ### DATA PROCESSING (DC)
    links = gpd.read_file(inputs["links"])
    links = _treat_under_construction(
        links, decision=under_construction, remove_after=remove_after
    ).drop(columns=["start_date"])

    converters_polygon = gpd.read_file(inputs["converters_polygon"])
    converters_polygon = _treat_under_construction(
        converters_polygon, decision=under_construction, remove_after=remove_after
    ).drop(columns=["start_date"])

    # Create DC buses
    dc_buses = _add_dc_buses(converters_polygon, links, buses, country_shapes)

    # Import DC switching stations
    dc_switching = gpd.read_file(inputs["dc_switching"])

    if not dc_switching.empty:
        dc_switching = _treat_under_construction(
            dc_switching,
            decision=under_construction,
            remove_after=remove_after,
        ).drop(columns=["start_date"])
        dc_switching_polygon = gpd.read_file(inputs["dc_switching_polygon"])
        dc_switching_polygon = dc_switching_polygon[
            dc_switching_polygon["bus_id"].isin(dc_switching["bus_id"])
        ]
        dc_switching["polygon"] = (
            dc_switching_polygon.set_index("bus_id")
            .loc[dc_switching["bus_id"], "geometry"]
            .values
        )
        dc_switching["poi"] = dc_switching["geometry"]
        dc_switching["station_id"] = dc_switching["bus_id"]
        dc_switching = dc_switching[
            [col for col in dc_switching.columns if col in dc_buses.columns]
        ]
        dc_buses = pd.concat([dc_buses, dc_switching], ignore_index=True)

    links, dc_buses = _map_links_to_dc_buses(links, dc_buses)

    # Concatenate AC and DC buses
    buses["dc"] = False
    dc_buses["dc"] = True
    dc_buses["contains"] = dc_buses["bus_id"].str.split("-").str[0]
    all_buses = pd.concat([buses, dc_buses], ignore_index=True)

    if not links.empty:
        # Add suffix
        links["link_id"] = (
            links["link_id"]
            + "-"
            + links["voltage"].div(1e3).astype(int).astype(str)
            + "-DC"
        )

        # Extend DC links to DC buses
        links = _extend_lines_to_buses(links, dc_buses)

    # Add PyPSA converter links between DC buses and AC buses
    converters = _add_converter_links(dc_buses, buses)

    # Update all lengths
    lines["length"] = lines.to_crs(DISTANCE_CRS).length
    links["length"] = links.to_crs(DISTANCE_CRS).length

    # Shapes
    stations_polygon = stations[["station_id", "geometry"]].copy()
    all_buses_polygon = buses_polygon.copy()
    all_buses_polygon["dc"] = False
    all_buses_polygon = pd.concat(
        [
            all_buses_polygon,
            dc_buses[["bus_id", "polygon", "dc"]].rename(
                columns={"polygon": "geometry"}
            ),
        ]
    )

    ### Saving outputs to PyPSA-compatible format
    buses_final, converters_final, lines_final, links_final, transformers_final = (
        _finalise_network(all_buses, converters, lines, links, transformers)
    )

    return (
        buses_final,
        converters_final,
        lines_final,
        links_final,
        transformers_final,
        stations_polygon,
        all_buses_polygon,
    )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake("build_osm_network")

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Parameters
    inputs = snakemake.input
    country_shapes = gpd.read_file(snakemake.input["country_shapes"]).set_index("name")
    voltages = snakemake.params.voltages
    line_types = snakemake.params.line_types
    under_construction = snakemake.params.under_construction
    remove_after = snakemake.params.remove_after

    # Build network
    buses, converters, lines, links, transformers, stations_polygon, buses_polygon = (
        build_network(
            inputs,
            country_shapes,
            voltages,
            line_types,
            under_construction,
            remove_after,
        )
    )

    names = pd.read_csv(snakemake.input["substation_names"], index_col=0).name
    buses["osm_name"] = buses.tags.str.split(";").map(
        lambda ids: ";".join(names.reindex(ids).dropna().unique())
    )

    # Export to csv for base_network
    buses.to_csv(snakemake.output["substations"], quotechar="'")
    lines.to_csv(snakemake.output["lines"], quotechar="'")
    links.to_csv(snakemake.output["links"], quotechar="'")
    converters.to_csv(snakemake.output["converters"], quotechar="'")
    transformers.to_csv(snakemake.output["transformers"], quotechar="'")

    # Export to GeoJSON for quick validations
    buses.to_file(snakemake.output["substations_geojson"])
    lines.to_file(snakemake.output["lines_geojson"])
    links.to_file(snakemake.output["links_geojson"])
    converters.to_file(snakemake.output["converters_geojson"])
    transformers.to_file(snakemake.output["transformers_geojson"])

    # Export polygons for visualisation
    stations_polygon.to_file(snakemake.output["stations_polygon"])
    buses_polygon.to_file(snakemake.output["buses_polygon"])
