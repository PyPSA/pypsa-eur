# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Mappings of PyPSA-Eur conventional carriers to the production types of other datasets.
"""

# PyPSA-Eur carrier -> powerplantmatching `Fueltype`
PPM_FUELTYPES = {
    "nuclear": ["Nuclear"],
    "CCGT": ["Natural Gas"],
    "OCGT": ["Natural Gas"],
    "coal": ["Hard Coal"],
    "lignite": ["Lignite"],
    "oil": ["Oil"],
    "biomass": ["Solid Biomass"],
}

# PyPSA-Eur carrier -> ENTSO-E Transparency Platform production type (PSR type name)
ENTSOE_PLANT_TYPES = {
    "nuclear": ["Nuclear"],
    "CCGT": ["Fossil Gas"],
    "OCGT": ["Fossil Gas"],
    "coal": ["Fossil Hard coal"],
    "lignite": ["Fossil Brown coal/Lignite"],
    "oil": ["Fossil Oil"],
    "biomass": ["Biomass"],
}


def entsoe_plant_types(carriers: list[str]) -> dict[str, list[str]]:
    """
    ENTSO-E production type -> PyPSA-Eur carriers, for the given carriers.

    One production type can stand for several carriers ("Fossil Gas" for CCGT and OCGT),
    which then share its outages.
    """
    types = {}
    for c in carriers:
        for t in ENTSOE_PLANT_TYPES.get(c, []):
            types.setdefault(t, []).append(c)
    return types
