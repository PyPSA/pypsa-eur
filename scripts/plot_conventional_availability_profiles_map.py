# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Plots an interactive map of the availability of one conventional carrier per bus and month.

Each bus with units of the carrier is a bubble whose area is the bus's installed
capacity and whose shade is the mean ``p_max_pu`` over the month's snapshots, with a
month slider and play button. With ``method: historical``, buses with plants mapped to
ENTSO-E units take their own profile and the others their country's (drawn with a
thinner outline). With ``method: typical``, all buses of a country share its profile.

Shades use the carrier's colour from ``plotting: tech_colors`` on one range over all
configured carriers. The clustered onshore regions are drawn in EPSG:3035 as background.
The HTML file is self-contained and works offline.
"""

import logging

import geopandas as gpd
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import pypsa
from matplotlib.colors import to_hex

from scripts._helpers import configure_logging, set_scenario_config
from scripts.build_conventional_availability_profiles import FIRST_YEAR, LAST_YEAR
from scripts.definitions.conventional_carriers import PPM_FUELTYPES
from scripts.plot_conventional_availability_profiles import (
    DEFAULT_COLOR,
    MONTHS,
    TEXT_DARK,
    carrier_cmap,
)

logger = logging.getLogger(__name__)

CRS = 3035  # ETRS89 / LAEA Europe
MAX_DIAMETER = 45  # px, for the bus with the most capacity of the carrier
MIN_DIAMETER = 6


def monthly_means(profiles: pd.DataFrame) -> pd.DataFrame:
    """Mean availability per carrier, level (bus or country), location and month."""
    df = profiles[profiles.unit.isna()].copy()
    month = pd.to_numeric(df.period, errors="coerce")  # typical: calendar month
    if month.isna().any():  # historical: snapshots
        month = pd.to_datetime(df.period).dt.month
    df["month"] = month.astype(int)
    df["location"] = df.bus.fillna(df.country)
    df["level"] = np.where(df.bus.notna(), "bus", "country")
    return (
        df.groupby(["carrier", "level", "location", "month"])
        .p_max_pu.mean()
        .unstack("month")
        .reindex(columns=range(1, 13))
    )


def bus_capacity(powerplants: pd.DataFrame, carrier: str) -> pd.Series:
    """Installed capacity [MW] of `carrier` per bus in the power plant list."""
    ppl = powerplants[powerplants.Fueltype.isin(PPM_FUELTYPES.get(carrier, []))]
    return ppl.groupby("bus").Capacity.sum()


def outline_coordinates(regions: gpd.GeoDataFrame) -> tuple[list, list]:
    """Exterior rings of all region polygons as one path, separated by None."""
    xs, ys = [], []
    for geom in regions.geometry:
        for poly in getattr(geom, "geoms", [geom]):
            x, y = poly.exterior.xy
            xs += [*x, None]
            ys += [*y, None]
    return xs, ys


def bubble_profiles(
    means: pd.DataFrame, capacity: pd.Series, buses: pd.DataFrame, carrier: str
) -> pd.DataFrame:
    """
    Coordinates, capacity and monthly availability per bus with capacity of `carrier`,
    using the bus's own profile if available, else its country's.
    """
    own = means.xs((carrier, "bus")) if (carrier, "bus") in means.index else None
    national = (
        means.xs((carrier, "country")) if (carrier, "country") in means.index else None
    )
    rows = {}
    for bus, mw in capacity.items():
        country = buses.at[bus, "country"]
        if own is not None and bus in own.index:
            profile, has_own = own.loc[bus], True
        elif national is not None and country in national.index:
            profile, has_own = national.loc[country], False
        else:
            continue
        rows[bus] = {
            "x": buses.at[bus, "x"],
            "y": buses.at[bus, "y"],
            "capacity": mw,
            "own": has_own,
            **profile.to_dict(),
        }
    return pd.DataFrame.from_dict(rows, orient="index")


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "plot_conventional_availability_profiles_map",
            configfiles="config/test/config.nuclear-historical.yaml",
            carrier="nuclear",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    carrier = snakemake.wildcards.carrier
    plotting = snakemake.params.plotting
    nice_name = plotting.get("nice_names", {}).get(carrier, carrier)
    name = nice_name[0].upper() + nice_name[1:]

    profiles = pd.read_csv(snakemake.input.profiles, dtype={"bus": str, "unit": str})
    means = monthly_means(profiles)
    values = means.to_numpy().ravel()
    values = values[~np.isnan(values)]
    vmin, vmax = (values.min(), values.max()) if len(values) else (0.0, 1.0)

    powerplants = pd.read_csv(
        snakemake.input.powerplants, index_col=0, dtype={"bus": str}
    )
    n = pypsa.Network(snakemake.input.network)
    buses = n.buses
    capacity = bus_capacity(powerplants, carrier)
    capacity = capacity[capacity.index.isin(buses.index) & (capacity > 0)]
    bubbles = bubble_profiles(means, capacity, buses, carrier)
    logger.info(
        f"{len(bubbles)} buses with {carrier}, "
        f"{int(bubbles.own.sum()) if len(bubbles) else 0} with their own profile."
    )

    cmap = carrier_cmap(plotting["tech_colors"].get(carrier, DEFAULT_COLOR))
    colorscale = [[f, to_hex(cmap(f))] for f in np.linspace(0, 1, 11)]
    regions = gpd.read_file(snakemake.input.regions).to_crs(CRS)
    regions["geometry"] = regions.simplify(1000)  # m
    rx, ry = outline_coordinates(regions)
    background = go.Scatter(
        x=rx,
        y=ry,
        mode="lines",
        fill="toself",
        fillcolor="#f2f2f2",
        line=dict(color="white", width=0.8),
        hoverinfo="skip",
        showlegend=False,
    )
    if not bubbles.empty:
        points = gpd.points_from_xy(bubbles.x, bubbles.y, crs=4326).to_crs(CRS)
        bubbles["px"], bubbles["py"] = points.x, points.y

    def bubble_trace(month: int) -> go.Scatter:
        if bubbles.empty:
            return go.Scatter(x=[], y=[], showlegend=False)
        diameter = MAX_DIAMETER * np.sqrt(bubbles.capacity / bubbles.capacity.max())
        return go.Scatter(
            x=bubbles.px,
            y=bubbles.py,
            mode="markers",
            showlegend=False,
            marker=dict(
                size=diameter.clip(lower=MIN_DIAMETER),
                color=bubbles[month],
                colorscale=colorscale,
                cmin=vmin,
                cmax=vmax,
                colorbar=dict(title="p_max_pu"),
                line=dict(
                    color=TEXT_DARK,
                    # thinner for country profiles among buses with their own
                    width=np.where(bubbles.own | ~bubbles.own.any(), 1.0, 0.3).tolist(),
                ),
                opacity=0.95,
            ),
            customdata=bubbles.capacity.round(),
            text=bubbles.index,
            hovertemplate=(
                "<b>%{text}</b><br>Capacity %{customdata:,.0f} MW<br>"
                "p_max_pu %{marker.color:.2f}<extra></extra>"
            ),
        )

    frames = [
        go.Frame(data=[background, bubble_trace(m)], name=MONTHS[m - 1])
        for m in range(1, 13)
    ]
    params = snakemake.params.availability_profile
    if params["method"] == "historical":
        replayed = params["historical"]["year"] or "the modelled year"
        source = f"historical, outages of {replayed}"
    else:
        include = params["typical"]["include"] or [f"{FIRST_YEAR}-{LAST_YEAR}"]
        source = f"typical year over {', '.join(map(str, include))}"
    title = f"{name} availability per bus and month ({source})"

    def animate(duration: int) -> dict:
        return dict(
            frame=dict(duration=duration, redraw=False),
            mode="immediate",
            fromcurrent=True,
            transition=dict(duration=0, easing="linear"),
        )

    fig = go.Figure(data=frames[0].data, frames=frames)
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False, scaleanchor="x", scaleratio=1)
    fig.update_layout(
        title=dict(text=title, x=0.02, font=dict(color=TEXT_DARK)),
        height=750,
        margin=dict(l=10, r=10, t=60, b=10),
        plot_bgcolor="white",
        sliders=[
            dict(
                active=0,
                currentvalue=dict(prefix="Month: "),
                x=0.1,
                len=0.9,
                pad=dict(t=30),
                steps=[
                    dict(label=f.name, method="animate", args=[[f.name], animate(0)])
                    for f in frames
                ],
            )
        ],
        # as in plotly express, so the slider follows the frames while playing
        updatemenus=[
            dict(
                type="buttons",
                direction="left",
                showactive=False,
                x=0.1,
                xanchor="right",
                y=0,
                yanchor="top",
                pad=dict(r=10, t=40),
                buttons=[
                    dict(label="▶", method="animate", args=[None, animate(800)]),
                    dict(label="◼", method="animate", args=[[None], animate(0)]),
                ],
            )
        ],
    )
    fig.write_html(snakemake.output.map)
