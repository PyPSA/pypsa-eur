# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Plots the availability of one conventional carrier per country and calendar month.

Compares the monthly ``p_max_pu`` built by ``build_conventional_availability_profiles``
with the static value used when ``conventional: availability_profile: enable`` is off.
One heatmap per carrier: a row per country with units of the carrier in the power plant
list, a column per month, the annual mean ("Year") and the static value for the modelled
year ("Without"). Row labels give the number of reference years behind a country's
profile, or ``median`` for the fallback. For ``method: historical`` the country rows are
averaged per calendar month.

Cells are shaded in the carrier's colour from ``plotting: tech_colors``. The colour
range spans the monthly values of all configured carriers, so shades compare across
figures.
"""

import logging

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import powerplantmatching  # noqa: F401 (registers the .powerplant accessor)
from matplotlib.colors import LinearSegmentedColormap, to_rgb

from scripts._helpers import configure_logging, get_snapshots, set_scenario_config
from scripts.build_conventional_availability_profiles import FIRST_YEAR, LAST_YEAR
from scripts.definitions.conventional_carriers import PPM_FUELTYPES

logger = logging.getLogger(__name__)

MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun"]
MONTHS += ["Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
DEFAULT_COLOR = "#3987e5"
TEXT_DARK, TEXT_LIGHT = "#333333", "#ffffff"
HEADER = dict(ha="center", va="bottom", fontsize=8, color=TEXT_DARK, weight="bold")


def carrier_cmap(color: str) -> LinearSegmentedColormap:
    """Colormap from a light tint to a dark shade of `color`."""
    rgb = np.array(to_rgb(color))
    light = rgb + 0.8 * (1 - rgb)  # 80 % towards white
    dark = 0.55 * rgb  # 45 % towards black
    return LinearSegmentedColormap.from_list("availability", [light, rgb, dark])


def text_color(rgba) -> str:
    """Dark text on light cells, white on dark ones (relative luminance)."""
    r, g, b = rgba[:3]
    return TEXT_LIGHT if 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.5 else TEXT_DARK


def national(profiles: pd.DataFrame, carrier: str) -> pd.DataFrame:
    """Country rows (no plant or bus) of one carrier."""
    return profiles[
        (profiles.carrier == carrier) & profiles.unit.isna() & profiles.bus.isna()
    ]


def monthly_table(profiles: pd.DataFrame, carrier: str) -> pd.DataFrame:
    """Country rows of one carrier as a country x calendar month table."""
    df = national(profiles, carrier)
    period = pd.to_numeric(df.period, errors="coerce")
    if period.isna().any():  # historical: snapshots instead of months
        period = pd.to_datetime(df.period).dt.month
    return df.assign(month=period.astype(int)).pivot_table(
        index="country", columns="month", values="p_max_pu"
    )


def static_values(fn: str, year: int) -> tuple[pd.Series, str]:
    """
    Static values for the modelled year as picked in `add_electricity`, falling back to
    the last column, and the column name.
    """
    df = pd.read_csv(fn, index_col=0)
    try:
        df.columns = df.columns.astype(int)
        return df[year], str(year)
    except (ValueError, TypeError, KeyError):
        return df.iloc[:, -1], str(df.columns[-1])


def fleet_countries(powerplants: pd.DataFrame, carrier: str) -> list[str]:
    """Country codes with units of `carrier` in the power plant list."""
    fueltypes = PPM_FUELTYPES.get(carrier, [])
    return sorted(
        powerplants.loc[powerplants.Fueltype.isin(fueltypes), "Country"].unique()
    )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "plot_conventional_availability_profiles",
            configfiles="config/test/config.nuclear-typical.yaml",
            carrier="nuclear",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    carrier = snakemake.wildcards.carrier
    nice_name = snakemake.params.nice_names.get(carrier, carrier)
    name = nice_name[0].upper() + nice_name[1:]
    params = snakemake.params.availability_profile
    profiles = pd.read_csv(snakemake.input.profiles, dtype={"bus": str, "unit": str})
    powerplants = pd.read_csv(
        snakemake.input.powerplants, index_col=0
    ).powerplant.convert_country_to_alpha2()
    year = get_snapshots(snakemake.params.snapshots)[0].year

    # common colour range across carriers
    tables = {c: monthly_table(profiles, c) for c in params["carriers"]}
    values = np.concatenate([t.to_numpy().ravel() for t in tables.values()] or [[]])
    values = values[~np.isnan(values)]
    vmin, vmax = (values.min(), values.max()) if len(values) else (0, 1)

    table = tables[carrier]
    countries = [c for c in fleet_countries(powerplants, carrier) if c in table.index]
    static_source = None
    if countries:
        table = table.loc[countries].reindex(columns=range(1, 13))
        table["year"] = table.mean(axis=1)
        if "static" in snakemake.input.keys():  # noqa: SIM118
            static, static_year = static_values(snakemake.input.static, year)
            table["static"] = static.reindex(countries)
            static_source = (snakemake.input.static, static_year)
        info = (
            national(profiles, carrier)
            .groupby("country")[["source", "years"]]
            .first()
            .loc[countries]
        )
        labels = [
            f"{c}  (median)"
            if info.at[c, "source"] == "median"
            else f"{c}  ({info.at[c, 'years']:.0f} yr)"
            if pd.notna(info.at[c, "years"])
            else c
            for c in countries
        ]
        order = np.argsort(table.iloc[:, :12].mean(axis=1).to_numpy())
        table, labels = table.iloc[order], [labels[i] for i in order]

    fig, ax = plt.subplots(figsize=(9.0, 1.6 + 0.4 * max(len(countries), 1)))
    if not countries:
        logger.info(f"No {carrier} units with an availability profile.")
        ax.text(
            0.5,
            0.5,
            f"No country with {carrier} units passes the reporting check; their "
            "generators keep the static p_max_pu.",
            ha="center",
            fontsize=8,
            wrap=True,
        )
        ax.set_axis_off()
    else:
        color = snakemake.params.tech_colors.get(carrier, DEFAULT_COLOR)
        cmap = carrier_cmap(color)
        grid = table.to_numpy(dtype=float)
        has_static = "static" in table
        # empty columns set the annual mean and the static value apart
        grid = np.insert(grid, 12, np.nan, axis=1)
        if has_static:
            grid = np.insert(grid, 14, np.nan, axis=1)
        image = ax.imshow(grid, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
        for (i, j), v in np.ndenumerate(grid):
            if not np.isnan(v):
                ax.text(
                    j,
                    i,
                    f"{v:.2f}".lstrip("0"),
                    ha="center",
                    va="center",
                    fontsize=7.5,
                    color=text_color(cmap(image.norm(v))),
                )
        ax.set_xticks(np.arange(-0.5, grid.shape[1]), minor=True)
        ax.set_yticks(np.arange(-0.5, grid.shape[0]), minor=True)
        ax.grid(which="minor", color="white", linewidth=2)
        ax.tick_params(which="both", length=0)
        xlabels = MONTHS + ["", "Year"]
        if has_static:
            xlabels += ["", f"Static\n{static_source[1]}"]
        ax.set_xticks(range(len(xlabels)), xlabels, fontsize=8)
        top = ax.get_xaxis_transform()  # x in columns, y in axes fraction
        ax.text(6.5, 1.03, "With availability profile", transform=top, **HEADER)
        if has_static:
            ax.text(15, 1.03, "Without", transform=top, **HEADER)
        ax.set_yticks(range(len(labels)), labels, fontsize=8)
        for spine in ax.spines.values():
            spine.set_visible(False)
    ax.set_title(
        f"{name} availability per country and month (p_max_pu)",
        loc="left",
        fontsize=10,
        color=TEXT_DARK,
        pad=18,
    )

    periods = params["typical"]
    if params["method"] == "historical":
        replayed = params["historical"]["year"] or "the modelled year"
        source = f"outages of {replayed}, hourly, here averaged per calendar month"
    else:
        include = periods["include"] or [f"{FIRST_YEAR}-{LAST_YEAR}"]
        source = (
            f"typical year of the outages reported in {', '.join(map(str, include))}"
        )
        if periods["exclude"]:
            source += f" without {', '.join(map(str, periods['exclude']))}"
    note = (
        "With availability profile (conventional: availability_profile: enable): "
        f"ENTSO-E Transparency Platform, {source} (method: {params['method']}). "
        "Year: mean of the months."
    )
    if static_source:
        fn, static_year = static_source
        note += (
            f"\nWithout: static p_max_pu of {carrier} for {static_year} from {fn}, "
            "used when the availability profile is disabled."
        )
    fig.text(0.01, 0.01, note, fontsize=6.5, color="#666666", va="bottom")
    fig.tight_layout(rect=(0, 0.06 + 0.02 * bool(static_source), 1, 1))
    fig.savefig(snakemake.output.plot, bbox_inches="tight")
