# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Adds JAO line parameters, planned transmission projects and dynamic line rating to the base network.

If enabled, impedances and ratings of lines matched to the JAO Core static grid
model replace the estimates from standard line types. Transmission projects
arrive as tables of new buses, lines and links and of adjustments to existing
lines and links, which are added to or applied on the network. If dynamic line rating is active, the precomputed line rating time
series is converted into a per-unit capacity `s_max_pu` for each overhead line,
scaled by a correction factor and optionally capped by a maximum voltage angle
difference across the line and a maximum line rating. The result is the extended
base network used for simplification and clustering.

References
----------
- Glaum and Hofmann (2023), [Leveraging the existing German transmission grid with dynamic line rating](https://doi.org/10.1016/j.apenergy.2023.121199)
"""

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import pypsa
import xarray as xr

from scripts._helpers import configure_logging, set_scenario_config

logger = logging.getLogger(__name__)


def attach_transmission_projects(
    n: pypsa.Network, transmission_projects: list[str]
) -> None:
    logger.info("Adding transmission projects to network.")
    for fn in transmission_projects:
        path = Path(fn)
        df = pd.read_csv(path, index_col=0, dtype={"bus0": str, "bus1": str})
        if df.empty:
            continue
        if "new_buses" in path.name:
            n.add("Bus", df.index, **df)
        elif "new_lines" in path.name:
            n.add("Line", df.index, **df)
        elif "new_links" in path.name:
            n.add("Link", df.index, **df)
        elif "adjust_lines" in path.name:
            n.lines.update(df)
        elif "adjust_links" in path.name:
            n.links.update(df)


def attach_jao_line_parameters(
    n: pypsa.Network, fn: str, attributes: list[str]
) -> None:
    """
    Replace attributes and numbers of circuits of lines matched to the JAO static grid model.

    Matched lines lose their line type. Their impedances are first derived from
    the type, so that impedances not replaced keep their values.
    """
    df = pd.read_csv(fn, index_col=0)
    logger.info(f"Replacing {attributes} of {len(df)} lines with JAO values.")
    n.calculate_dependent_values()
    n.lines.loc[df.index, "type"] = ""
    n.lines.update(df[["num_parallel", *attributes]])


def attach_line_rating(
    n: pypsa.Network,
    rating: pd.DataFrame,
    s_max_pu: float,
    correction_factor: float,
    max_voltage_difference: float | bool,
    max_line_rating: float | bool,
) -> None:
    logger.info("Attaching dynamic line rating to network.")
    # TODO: Only considers overhead lines
    n.lines_t.s_max_pu = (rating / n.lines.s_nom[rating.columns]) * correction_factor
    if max_voltage_difference:
        x_per_line = n.lines.type.map(n.line_types["x_per_length"]) * n.lines.length
        x_per_line = x_per_line.fillna(n.lines.x * n.lines.num_parallel)
        x_pu = x_per_line / n.lines.v_nom**2
        # need to clip here as cap values might be below 1
        # -> would mean the line cannot be operated at actual given pessimistic ampacity
        s_max_pu_cap = (
            np.deg2rad(max_voltage_difference) / (x_pu * n.lines.s_nom)
        ).clip(lower=1)
        n.lines_t.s_max_pu = n.lines_t.s_max_pu.clip(
            lower=1, upper=s_max_pu_cap, axis=1
        )
    if max_line_rating:
        n.lines_t.s_max_pu = n.lines_t.s_max_pu.clip(upper=max_line_rating)
    n.lines_t.s_max_pu *= s_max_pu


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake("add_transmission_projects_and_dlr")
    configure_logging(snakemake)  # pylint: disable=E0606
    set_scenario_config(snakemake)

    params = snakemake.params

    n = pypsa.Network(snakemake.input.network)

    if params["jao"]["enable"]:
        attach_jao_line_parameters(
            n, snakemake.input.jao_lines, params["jao"]["attributes"]
        )

    if params["transmission_projects"]["enable"]:
        attach_transmission_projects(n, snakemake.input.transmission_projects)

    if params["dlr"]["activate"]:
        rating = xr.open_dataarray(snakemake.input.dlr).to_pandas().transpose()

        s_max_pu = params["s_max_pu"]
        correction_factor = params["dlr"]["correction_factor"]
        max_voltage_difference = params["dlr"]["max_voltage_difference"]
        max_line_rating = params["dlr"]["max_line_rating"]

        attach_line_rating(
            n,
            rating,
            s_max_pu,
            correction_factor,
            max_voltage_difference,
            max_line_rating,
        )

    n.export_to_netcdf(snakemake.output[0])
