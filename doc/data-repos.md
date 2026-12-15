<!-- SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Repository

Data in this section is included in the PyPSA-Eur repository in the `data` folder.
While most external data is stored outside of the repository, this data is inside the repository either for simplicity or historic reasons.
New data should generally not be added to the data, but externally retrieved in a versioned manner.

`data/entsoegridkit`

- **Source:** ENTSO-E
- **Link:** https://www.entsoe.eu/data/map/, extracted with https://github.com/PyPSA/GridKit/tree/master/entsoe
- **License:** unknown
- **Description:** Data of high-voltage transmission grid in Europe from ENTSO-E.

`data/existing_infrastructure`

- **Source:** European Commission DG ENER; Mapping and analyses of the current and future (2020 - 2030) heating/cooling fuel deployment
- **Link:** https://energy.ec.europa.eu/publications/mapping-and-analyses-current-and-future-2020-2030-heatingcooling-fuel-deployment-fossilrenewables-1_en
- **License:** CC-BY 4.0 ([reference](https://commission.europa.eu/legal-notice_en))
- **Description:** Contains country-level data on existing heating infrastructure, i.e. gas, oil, coal, biomass boilers, resistive heaters, air- and ground-sourced heat pumps.

`data/retro/comparative_level_investment.csv`

- **Source:** Eurostat
- **Link:** https://ec.europa.eu/eurostat/statistics-explained/index.php?title=Comparative_price_levels_for_investment
- **License:** [custom](https://web.archive.org/web/20240923005932/https://ec.europa.eu/eurostat/about-us/policies/copyright)
- **Description:** Contains data on comparative price levels for investment in Europe.

`data/retro/data_building_stock.csv`

- **Source:** Simon Pezzutto, Stefano Zambotti, Silvia Croce, Pietro Zambelli,
  Giulia Garegnani, Chiara Scaramuzzino, Ramon Pascual Pascuas, Alyona
  Zubaryeva, Franziska Haas, Dagmar Exner (EURAC), Andreas Mueller (e-think),
  Michael Hartner (TUW), Tobias Fleiter, Anna-Lena Klingler, Matthias Kuehnbach,
  Pia Manz, Simon Marwitz, Matthias Rehfeldt, Jan Steinbach, Eftim Popovski
  (Fraunhofer ISI) Reviewed by Lukas Kranzl, Sara Fritz (TUW) Hotmaps Project,
  D2.3 WP2 Report - Open Data Set for the EU28, 2018 www.hotmaps-project.eu
- **Link:** https://gitlab.com/hotmaps/building-stock
- **License:** CC-BY 4.0
- **Description:** Contains data on European building stock.

`data/retro/electricity_taxes_eu.csv`

- **Source:** Eurostat
- **Link:** https://ec.europa.eu/eurostat/databrowser/view/NRG_PC_204/default/table?lang=en
- **License:** [custom](https://web.archive.org/web/20240923005932/https://ec.europa.eu/eurostat/about-us/policies/copyright)
- **Description:** Electricity prices for household consumers.

`data/retro/floor_area_missing.csv` and `data/retro/u_values_poland.csv`

- **Source:** EU Building Stock Observatory
- **Link:** https://data.europa.eu/euodp/de/data/dataset/building-stock-observatory
- **License:** [custom](https://data.europa.eu/data/datasets/building-stock-observatory?locale=en)
- **Description:** The EU Building Stock Observatory monitors the energy
  performance of buildings across Europe. It assesses improvements in the energy
  efficiency of buildings and the impact of this on the actual energy
  consumption of the buildings sector overall.

`data/retro/retro_cost_germany.csv`

- **Source:** Institut Wohnen und Umwelt (IWU)
- **Link:** https://www.iwu.de/forschung/handlungslogiken/kosten-energierelevanter-bau-und-anlagenteile-bei-modernisierung/
- **License:** unknown
- **Description:** Contains thermal envelop costs for retrofitting buildings in
  Germany.

`data/retro/window_assumptions.csv`

- **Source:** ifeu, Fraunhofer IEE and Consentec (2018): Building sector
  Efficiency: A crucial Component of the Energy Transition. A study commissioned
  by Agora Energiewende.
- **Link:** https://www.agora-energiewende.de/en/publications/building-sector-efficiency-a-crucial-component-of-the-energy-transition/
- **License:** unknown
- **Description:** Contains data on physical parameters of double- and triple-glazed windows.

`data/transmission_projects/nep`

- **Source:** German Federal Network Agency (Bundesnetzagentur, BNetzA)
- **Link:** https://web.archive.org/web/20241114091345/https://data.netzausbau.de/2037-2023/NEP/NEP_2037_2045_Bestaetigung.pdf
- **License:** unknown
- **Description:** Contains transmission projects in Europe from German network development plan (Netzentwicklungsplan).

`data/transmission_projects/tyndp2020`

- **Source:** ENTSO-E
- **Link:** https://tyndp2020-project-platform.azurewebsites.net/projectsheets
- **License:** unknown
- **Description:** Contains transmission projects in Europe from ENTSO-E Ten Year Network Development Plan (TYNDP).

`data/ch_cantons.csv`

- **Source:** Wikipedia
- **Link:** https://en.wikipedia.org/wiki/Data_codes_for_Switzerland
- **License:** CC-BY-SA 4.0
- **Description:** Contains NUTS codes for regions in Switzerland.

`data/ch_industrial_production_per_subsector.csv`

- **Source:** Swiss Federal Office of Energy (SFOE)
- **Link:** https://pubdb.bfe.admin.ch/de/publication/download/11817
- **License:** [custom](https://www.admin.ch/gov/de/start/rechtliches.html)
- **Description:** Contains energy consumption in industry and the service sector in Switzerland.

`data/district_heat_share.csv`

- **Source:** Euroheat & Power
- **Link:** https://web.archive.org/web/20210921235424/https://www.euroheat.org/knowledge-hub/country-profiles/
- **License:** unknown
- **Description:** Contains district heating shares for European countries.

`data/egs_costs.json`

- **Source:** Arman Aghahosseini, Christian Breyer, From hot rock to useful
  energy: A global estimate of enhanced geothermal systems potential, Applied
  Energy, Volume 279, 2020, 115769.
- **Link:** https://doi.org/10.1016/j.apenergy.2020.115769
- **License:** unknown
- **Description:** Contains rastered potentials and capital costs for enhanced geothermal electricity generation in Europe.

`data/eia_hydro_annual_capacity.csv`

- **Source:** Energy Information Agency (EIA)
- **Link:** https://www.eia.gov/international/data/world/electricity/electricity-generation
- **License:** CC0 ([reference](https://www.eia.gov/about/copyrights_reuse.php))
- **Description:** Contains country-level hydro-electric capacity for Europe by year.

`data/eia_hydro_annual_generation.csv`

- **Source:** Energy Information Agency (EIA)
- **Link:** https://www.eia.gov/international/data/world/electricity/electricity-generation
- **License:** CC0 ([reference](https://www.eia.gov/about/copyrights_reuse.php))
- **Description:** Contains country-level hydro-electric generation for Europe by year.

`data/heat_load_profile_BDEW.csv`

- **Source:** oemof/demandlib
- **Link:** https://github.com/oemof/demandlib
- **License:** unknown
- **Description:** Contains standard heat load profiles based on data from BDEW (German Association of Energy and Water Industries).

`data/hydro_capacities.csv`

!!! warning
    The provenance of the data is unclear. We will improve this in the future.

`data/links_p_nom.csv`

- **Source:** Wikipedia
- **Link:** https://en.wikipedia.org/wiki/List_of_HVDC_projects
- **License:** CC-BY-SA 4.0
- **Description:** Contains list of HVDC transmission line projects.

`data/nuclear_p_max_pu.csv`

- **Source:** International Atomic Energy Agency (IAEA)
- **Link:** https://pris.iaea.org/PRIS/WorldStatistics/ThreeYrsEnergyAvailabilityFactor.aspx
- **License:** [custom](https://www.iaea.org/about/terms-of-use)
- **Description:** Country-level nuclear power plant availability factors.

`data/biomass_availability.csv` and `data/waste_availability.csv`

- **Source:** Eurostat, `nrg_bal_peh` (electricity and derived heat production by type of fuel) and `nrg_inf_epcrw` (renewables and wastes' electricity production capacities), downloaded on 13 December 2026
- **Link:** https://doi.org/10.2908/NRG_BAL_PEH, https://doi.org/10.2908/NRG_INF_EPCRW
- **License:** [custom](https://web.archive.org/web/20240923005932/https://ec.europa.eu/eurostat/about-us/policies/copyright)
- **Description:** Country-level availability of biomass and waste power plants per year, computed as gross electricity production (`nrg_bal_peh`, `nrg_bal` `GEP`, GWh) divided by net maximum electrical capacity at the end of the year (`nrg_inf_epcrw`, `plant_tec` `CAP_NET_ELC`, MW) times the hours of the year. Biomass: SIEC `R5110-5150_W6000RI` and `R5300` over `R5100` and `R5300`. Waste: `W6100`, `W6210` and `W6220` over `W6000`. Cells are empty where the ratio is above 1, where there is generation without capacity, for GB from 2020 and where data are missing.

`data/industry_heat_temperature_shares.csv`

- **Source:** Fleiter et al. (2025), supplementary data, sheet `Industry_ESC_FEC`; own estimates for subsectors not covered, with sources per row
- **Link:** https://doi.org/10.1002/ente.202300981
- **License:** CC-BY 4.0
- **Description:** Shares of industry process heat demand per subsector in the temperature bands below 100 °C, 100-200 °C, 200-500 °C and above 500 °C.

`data/refineries-noneu.csv`

- **Source:** manually collected, mostly from Energy Information Agency (EIA)
- **Link:** https://www.eia.gov/petroleum/refinerycapacity/table3.pdf
- **License:** CC0 ([reference](https://www.eia.gov/about/copyrights_reuse.php))
- **Description:** Contains locations and capacities of oil refineries in Europe.

`data/unit_commitment.csv`

- **Source:** [DIW](https://www.diw.de/documents/publikationen/73/diw_01.c.524200.de/dp1540.pdf),
  [IRENA](https://www.irena.org/-/media/Files/IRENA/Agency/Publication/2019/Sep/IRENA_Flexibility_in_CPPs_2019.pdf?la=en&hash=AF60106EA083E492638D8FA9ADF7FD099259F5A1),
  [Agora Energiewende](https://www.agora-energiewende.de/fileadmin/Projekte/2017/Flexibility_in_thermal_plants/115_flexibility-report-WEB.pdf).
- **License:** CC-BY 4.0
- **Description:** Contains unit commitment parameters for thermal power plants.

`data/biomass_transport_costs_supplychain{1,2}.csv`

- **Source:** European Commission Joint Research Centre (JRC)
- **Link:** https://publications.jrc.ec.europa.eu/repository/handle/JRC98626
- **License:** CC-BY 4.0 ([reference](https://commission.europa.eu/legal-notice_en#copyright-notice))
- **Description:** Contains transport costs for different types of biomass.

## User-editable files

These files in `data/` are templates or registries rather than data sources.

- `data/agg_p_nom_minmax.csv`: minimum and maximum capacities per country and carrier for `solving: agg_p_nom_limits`.
- `data/custom_costs.csv`: overrides for the technology cost assumptions, applied by `process_cost_data` (`costs: custom_cost_fn`).
- `data/custom_powerplants.csv`: additional power plants merged into the powerplant list by [build_powerplants][] (`electricity: custom_powerplants`).
- `data/custom_extra_functionality.py`: template for custom constraints added during solving (`solving: options: custom_extra_functionality`).
- `data/parameter_corrections.yaml`: manual corrections of line and link parameters of the `entsoegridkit` base network.
- `data/versions.csv`: registry of dataset versions and sources, see [data versioning](data_sources.md#managing_data_versions).
