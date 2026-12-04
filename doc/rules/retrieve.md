<!-- SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur> -->
<!---->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Retrieving Data {#data}

Not all data dependencies are shipped with the git repository, since git is not suited for handling large changing files.
Instead we use separate steps in the workflow (`rules` executed by `snakemake`) to download external data using the `retrieve_<dataset>` rules.

Data is generally retrieved in a version-controlled manner, enabling control over input data versions, reproducibility and consistency of modelling runs.
The rules download data into subfolders in the `data/` directory, following the structure
`data/{dataset}/{source}/{version}`, e.g. `data/jrc_idees/primary/March-2025-V1/`.
Which specific data version is retrieved can be controlled in the [data configuration](../configuration.md#data_cf).

Every dataset is listed with its owner, link and license in the
[data inventory](../data_sources.md#data-inventory). Its available versions and
sources (`archive`, `primary` or `build`) are registered in `data/versions.csv`.
Most `retrieve_<dataset>` rules simply download the registered URL for the
selected source. The rules below need more than that.

## Rules requiring credentials {#credentials}

Credentials are read from environment variables. You can put them into a `.env`
file in the repository root, which is loaded automatically and ignored by git.

| Rule | Requirement |
|------|-------------|
| [build_cutout][] | A [Copernicus Climate Data Store](https://cds.climate.copernicus.eu) account with the `cdsapi` key set up as described [on their website](https://cds.climate.copernicus.eu/how-to-api). Only needed when `data: cutout: source: build`. |
| `retrieve_entsoe_electricity_demand` | An [ENTSO-E Transparency Platform](https://transparency.entsoe.eu) API token in `ENTSOE_API_TOKEN`. Only needed when `data: entsoe_electricity_demand: source: build`. |
| `retrieve_entsoe_unavailability`, `retrieve_entsoe_actual_generation` | An [ENTSO-E Transparency Platform](https://transparency.entsoe.eu) API token in `ENTSOE_API_TOKEN`. Only needed when `data: entsoe_unavailability: source: build` or `data: entsoe_actual_generation: source: build`. |
| `retrieve_corine` | A [Copernicus Land Monitoring Service](https://land.copernicus.eu/user/login) API key in `CORINE_API_TOKEN`. Only needed when `data: corine: source: primary`. |
| `retrieve_seawater_temperature` | [Copernicus Marine Service](https://marine.copernicus.eu/) credentials configured for the `copernicusmarine` package. Only needed when `data: seawater_temperature: source: primary`. |

??? example "Example `.env` file"

    A `.env` file with all credentials looks like this. Only add the lines for
    the rules you run. The file is listed in `.gitignore`, so git does not
    commit it.

    ```bash title=".env"
    # build_cutout: Copernicus Climate Data Store (alternative to ~/.cdsapirc)
    CDSAPI_URL=https://cds.climate.copernicus.eu/api
    CDSAPI_KEY=<your-personal-access-token>

    # retrieve_entsoe_electricity_demand, retrieve_entsoe_unavailability,
    # retrieve_entsoe_actual_generation: ENTSO-E Transparency Platform
    ENTSOE_API_TOKEN=<your-entsoe-token>

    # retrieve_corine: Copernicus Land Monitoring Service
    CORINE_API_TOKEN=<your-clms-api-key>

    # retrieve_seawater_temperature: Copernicus Marine Service
    COPERNICUSMARINE_SERVICE_USERNAME=<your-username>
    COPERNICUSMARINE_SERVICE_PASSWORD=<your-password>
    ```

## Rules with special handling {#special}

- `retrieve_cutout` downloads pre-built weather cutouts; see [cutouts](../configuration.md#atlite_cf).
- `retrieve_osm_data_raw` queries the [Overpass API](https://overpass-api.de) per country when `data: osm: source: build`. The endpoint, retries and user agent are set under [overpass_api](../configuration.md#overpass_api_cf).
- `retrieve_wdpa` and `retrieve_wdpa_marine` resolve the monthly changing download URL of the [World Database on Protected Areas](https://www.protectedplanet.net/). The data may not be redistributed, so the `archive` source points to a web archive copy.
- `retrieve_seawater_temperature` and `retrieve_hera_data` download one file per snapshot year. The `archive` source only holds the year 2013. For other years, set the `primary` source.
- `retrieve_bidding_zones_entsoepy` and `retrieve_bidding_zones_electricitymaps` download bidding zone shapes via the [entsoe-py](https://github.com/EnergieID/entsoe-py) package and from [Electricity Maps](https://github.com/electricitymaps/electricitymaps-contrib). They are combined by [build_bidding_zones][].
- `retrieve_co2_removal_data` downloads the [CO2-removal dataset](https://doi.org/10.5281/zenodo.23954311) and unpacks the afforestation rates and the upstream emission factors of unsustainable bioliquids. Only needed with `sector: afforestation` or `sector: unsustainable_biomass_upstream_emissions`.
- `retrieve_entsoe_unavailability` queries outages (15.1.A-D) and installed capacities per unit (14.1.B) per country and year when `data: entsoe_unavailability: source: build`. One job per country and year parallelises the slow API; `--resources entsoe_api=<n>` caps the concurrent requests. `retrieve_entsoe_actual_generation` queries the hourly output per generation unit (16.1.A) per country and year when `data: entsoe_actual_generation: source: build`. The API serves it one day per request (about 8 s each), so each job queries the days with its threads; a country-year takes several minutes rather than an hour. Both rules keep all conventional production types regardless of the configured carriers, so their files have the same format and content as the archived versions, which cover 2015-2025 for the countries of the default configuration. Both feed [build_conventional_availability_profiles][].
- `retrieve_costs` downloads techno-economic assumptions from the [technology-data repository](https://github.com/pypsa/technology-data) as `data/costs/{source}/{version}/costs_{horizon}.csv`. The cost year can be fixed with `costs: year:` (see [costs](../configuration.md#costs_cf)).

## Electricity demand data {#demand}

Historical hourly electricity demand is retrieved from three sources and
combined by [build_electricity_demand][]:

| Rule | Source | Output |
|------|--------|--------|
| `retrieve_opsd_electricity_demand` | [OPSD platform](https://data.open-power-system-data.org/time_series/2019-06-05/time_series_60min_singleindex.csv), per country | `data/opsd_electricity_demand/{source}/{version}/electricity_demand_opsd_raw.csv` |
| `retrieve_entsoe_electricity_demand` | [ENTSO-E Transparency Platform](https://transparency.entsoe.eu), per country | `data/entsoe_electricity_demand/{source}/{version}/electricity_demand_entsoe_raw.csv` |
| `retrieve_neso_electricity_demand` | [NESO Data Portal](https://www.neso.energy/data-portal/historic-demand-data), United Kingdom | `data/neso_electricity_demand/{source}/{version}/electricity_demand_neso_raw.csv` |

The spatial distribution of demand within countries uses:

- `retrieve_jrc_energy_atlas`: a 1 km by 1 km raster of estimated annual electricity demand from the [JRC Energy Atlas](https://energy-industry-geolab.jrc.ec.europa.eu/energy-atlas/).
- `retrieve_desnz_electricity_consumption`: subnational electricity consumption for Great Britain from the [Department for Energy Security and Net Zero](https://www.gov.uk/government/statistics/regional-and-local-authority-electricity-consumption-statistics).
- `retrieve_ons_lad`: shapefiles of local authorities in the United Kingdom from the [Office for National Statistics](https://geoportal.statistics.gov.uk/datasets/ons::local-authority-districts-may-2024-boundaries-uk-bsc-2/about).
