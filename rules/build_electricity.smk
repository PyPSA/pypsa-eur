# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT


rule build_electricity_demand:
    """Builds national hourly electricity demand time series from ENTSO-E, OPSD and NESO data."""
    input:
        opsd=rules.retrieve_opsd_electricity_demand.output["csv"],
        neso=rules.retrieve_neso_electricity_demand.output["csv"],
        entsoe=rules.retrieve_entsoe_electricity_demand.output["csv"],
        synthetic=lambda w: (
            ancient(rules.retrieve_synthetic_electricity_demand.output["csv"])
            if config_provider("load", "supplement_synthetic")(w)
            or config_provider("load", "prefer_synthetic")(w)
            else []
        ),
    output:
        resources("electricity_demand.csv"),
    log:
        logs("build_electricity_demand.log"),
    benchmark:
        benchmarks("build_electricity_demand")
    resources:
        mem_mb=5000,
    params:
        snapshots=config_provider("snapshots"),
        drop_leap_day=config_provider("enable", "drop_leap_day"),
        countries=config_provider("countries"),
        load=config_provider("load"),
    script:
        scripts("build_electricity_demand.py")


rule build_powerplants:
    """Assigns conventional power plant capacities from powerplantmatching to clustered buses."""
    input:
        network=resources("networks/clustered.nc"),
        regions_onshore=resources("onshore_regions.geojson"),
        regions_offshore=resources("offshore_regions.geojson"),
        powerplants=rules.retrieve_powerplants.output["powerplants"],
        custom_powerplants=branch(
            config_provider("electricity", "custom_powerplants"),
            then=config_provider("electricity", "custom_powerplants_fn"),
        ),
    output:
        resources("powerplants.csv"),
    log:
        logs("build_powerplants.log"),
    benchmark:
        benchmarks("build_powerplants")
    threads: 1
    resources:
        mem_mb=7000,
    params:
        powerplants_filter=config_provider("electricity", "powerplants_filter"),
        custom_powerplants=config_provider("electricity", "custom_powerplants"),
        everywhere_powerplants=config_provider("electricity", "everywhere_powerplants"),
        countries=config_provider("countries"),
    script:
        scripts("build_powerplants.py")


def conventional_availability_profiles_years(w):
    """Calendar years of outage data: the `typical` periods, or the modelled years."""
    from scripts.build_conventional_availability_profiles import (
        reference_years,
        snapshot_years,
    )

    cfg = config_provider("conventional", "availability_profile")(w)
    if cfg["method"] == "historical" and cfg["historical"]["year"] is not None:
        years = [cfg["historical"]["year"]]
    elif cfg["method"] == "historical":
        years = snapshot_years(
            config_provider("snapshots")(w),
            config_provider("enable", "drop_leap_day")(w),
        )
    else:
        years = reference_years(cfg["typical"])
    missing = sorted(set(years) - set(ENTSOE_ARCHIVE_YEARS))
    for name, data in [
        ("entsoe_unavailability", ENTSOE_UNAVAILABILITY_DATA),
        ("entsoe_actual_generation", ENTSOE_ACTUAL_GENERATION_DATA),
    ]:
        if data["source"] == "archive" and missing:
            raise ValueError(
                f"Outage data for {missing} is requested, but the {name} archive "
                f"covers {ENTSOE_ARCHIVE_YEARS[0]}-"
                f"{ENTSOE_ARCHIVE_YEARS[-1]}. "
                f"Use `data: {name}: source: build`."
            )
    return years


def static_availability(w):
    """Static `p_max_pu` tables of the carriers, used to check reporting completeness."""
    carriers = config_provider("conventional", "availability_profile", "carriers")(w)
    tables = {}
    for carrier in carriers:
        fn = config_provider("conventional", carrier, "p_max_pu", default="")(w)
        if str(fn).startswith("data/"):
            tables[carrier] = fn
    return tables


def input_conventional_availability_profiles(w):
    cfg = config_provider("conventional", "availability_profile")(w)
    countries = config_provider("countries")(w)
    if "archive" in [
        ENTSOE_UNAVAILABILITY_DATA["source"],
        ENTSOE_ACTUAL_GENERATION_DATA["source"],
    ]:
        countries = [
            c for c in countries if c in ENTSOE_ARCHIVE_COUNTRIES
        ]
    years = conventional_availability_profiles_years(w)
    folder = ENTSOE_UNAVAILABILITY_DATA["folder"]
    files = {
        kind: [f"{folder}/{c}/{y}_{kind}.csv" for c in countries for y in years]
        for kind in ["outages", "capacity"]
    }
    files["generation"] = [
        f"{ENTSOE_ACTUAL_GENERATION_DATA['folder']}/{c}/{y}.csv"
        for c in countries
        for y in years
    ]
    files["static"] = list(static_availability(w).values())
    if cfg["method"] == "historical":
        files["powerplants"] = resources("powerplants.csv")
    return files


rule build_conventional_availability_profiles:
    """Builds the availability of conventional generators from outages reported to ENTSO-E."""
    input:
        unpack(input_conventional_availability_profiles),
    output:
        resources("conventional_availability_profiles.csv"),
    log:
        logs("build_conventional_availability_profiles.log"),
    benchmark:
        benchmarks("build_conventional_availability_profiles")
    threads: 1
    resources:
        mem_mb=8000,
    params:
        availability_profile=config_provider("conventional", "availability_profile"),
        countries=config_provider("countries"),
        years=conventional_availability_profiles_years,
        snapshots=config_provider("snapshots"),
        drop_leap_day=config_provider("enable", "drop_leap_day"),
        static=static_availability,
    script:
        scripts("build_conventional_availability_profiles.py")


def input_base_network(w):
    base_network = config_provider("electricity", "base_network")(w)
    source = config_provider("data", "osm", "source")(w)
    components = {"buses", "lines", "links", "converters", "transformers"}
    if (base_network == "osm") and (source == "archive"):
        OSM_DATASET = dataset_version("osm")
        inputs = {c: f"{OSM_DATASET['folder']}/{c}.csv" for c in components}
    elif base_network == "osm" and (source == "build"):
        inputs = {c: resources(f"osm/build/{c}.csv") for c in components}
    elif base_network == "tyndp":
        inputs = {c: resources(f"tyndp/build/{c}.csv") for c in components}
    elif base_network == "entsoegridkit":
        inputs = {c: f"data/entsoegridkit/{c}.csv" for c in components}
        inputs["parameter_corrections"] = "data/parameter_corrections.yaml"
        inputs["links_p_nom"] = "data/links_p_nom.csv"
    return inputs


rule base_network:
    """Builds the base PyPSA network and bus Voronoi regions from OSM, TYNDP or ENTSO-E grid data."""
    input:
        unpack(input_base_network),
        nuts3_shapes=resources("nuts3_shapes.geojson"),
        country_shapes=resources("country_shapes.geojson"),
        offshore_shapes=resources("offshore_shapes.geojson"),
        europe_shape=resources("europe_shape.geojson"),
    output:
        base_network=resources("networks/base.nc"),
        onshore_regions=resources("onshore_regions_base.geojson"),
        offshore_regions=resources("offshore_regions_base.geojson"),
        admin_shapes=resources("admin_shapes.geojson"),
    log:
        logs("base_network.log"),
    benchmark:
        benchmarks("base_network")
    threads: 4
    resources:
        mem_mb=4000,
    params:
        countries=config_provider("countries"),
        snapshots=config_provider("snapshots"),
        drop_leap_day=config_provider("enable", "drop_leap_day"),
        voltages=config_provider("electricity", "voltages"),
        base_network=config_provider("electricity", "base_network"),
        osm_version=config_provider("data", "osm", "version"),
        lines=config_provider(
            "lines",
            subset=["types", "s_max_pu", "under_construction", "reconnect_crimea"],
        ),
        links=config_provider(
            "links", subset=["p_max_pu", "p_min_pu", "under_construction"]
        ),
        transformers=config_provider("transformers"),
        clustering=config_provider("clustering", "mode"),
        admin_levels=config_provider("clustering", "administrative"),
    script:
        scripts("base_network.py")


rule build_osm_boundaries:
    """Builds first-level administrative boundaries of a country from OSM data clipped to land."""
    input:
        json=f"{OSM_BOUNDARIES_DATASET['folder']}/{{country}}_adm1.json",
        eez=ancient(rules.retrieve_eez.output["gpkg"]),
    output:
        boundary=f"data/osm_boundaries/build/{OSM_BOUNDARIES_DATASET['version']}/{{country}}_adm1.geojson",
    log:
        "logs/build_osm_boundaries_{country}.log",
    threads: 1
    resources:
        mem_mb=1500,
    script:
        scripts("build_osm_boundaries.py")


rule build_bidding_zones:
    """Merges bidding zone shapes from electricitymaps and entsoe-py into one harmonised layer."""
    input:
        bidding_zones_entsoepy=f"{BIDDING_ZONES_ENTSOEPY_DATASET['folder']}/bidding_zones_entsoepy.geojson",
        bidding_zones_electricitymaps=f"{BIDDING_ZONES_ELECTRICITYMAPS_DATASET['folder']}/bidding_zones_electricitymaps.geojson",
    output:
        file=resources("bidding_zones.geojson"),
    log:
        logs("build_bidding_zones.log"),
    threads: 1
    resources:
        mem_mb=1500,
    params:
        countries=config_provider("countries"),
        remove_islands=config_provider(
            "clustering", "build_bidding_zones", "remove_islands"
        ),
        aggregate_to_tyndp=config_provider(
            "clustering", "build_bidding_zones", "aggregate_to_tyndp"
        ),
    script:
        scripts("build_bidding_zones.py")


rule build_offshore_shapes:
    """Builds offshore shapes from exclusive economic zones of the selected countries."""
    input:
        eez=ancient(rules.retrieve_eez.output["gpkg"]),
    output:
        offshore_shapes=resources("offshore_shapes.geojson"),
    log:
        logs("build_offshore_shapes.log"),
    benchmark:
        benchmarks("build_offshore_shapes")
    threads: 1
    resources:
        mem_mb=4000,
    params:
        countries=config_provider("countries"),
    script:
        scripts("build_offshore_shapes.py")


rule build_nuts3_shapes:
    """Builds NUTS3 and ADM1 region shapes enriched with GDP and population data."""
    input:
        nuts3_2021=rules.retrieve_eu_nuts2021.output["shapes_level_3"],
        ba_adm1=f"data/osm_boundaries/build/{OSM_BOUNDARIES_DATASET['version']}/BA_adm1.geojson",
        md_adm1=f"data/osm_boundaries/build/{OSM_BOUNDARIES_DATASET['version']}/MD_adm1.geojson",
        ua_adm1=f"data/osm_boundaries/build/{OSM_BOUNDARIES_DATASET['version']}/UA_adm1.geojson",
        xk_adm1=f"data/osm_boundaries/build/{OSM_BOUNDARIES_DATASET['version']}/XK_adm1.geojson",
        nuts3_gdp=rules.retrieve_jrc_ardeco.output["ardeco_gdp"],
        nuts3_pop=rules.retrieve_jrc_ardeco.output["ardeco_pop"],
        offshore_shapes=resources("offshore_shapes.geojson"),
        bidding_zones=lambda w: (
            resources("bidding_zones.geojson")
            if config_provider("clustering", "mode")(w) == "administrative"
            else []
        ),
        other_gdp=rules.retrieve_gdp_per_capita.output["gdp"],
        other_pop=rules.retrieve_population_count.output["tif"],
    output:
        nuts3_shapes=resources("nuts3_shapes.geojson"),
    log:
        logs("build_nuts3_shapes.log"),
    benchmark:
        benchmarks("build_nuts3_shapes")
    threads: 1
    resources:
        mem_mb=4000,
    params:
        countries=config_provider("countries"),
    script:
        scripts("build_nuts3_shapes.py")


rule build_shapes:
    """Builds country shapes and the Europe shape from NUTS3 regions and offshore shapes."""
    input:
        nuts3_shapes=resources("nuts3_shapes.geojson"),
        offshore_shapes=resources("offshore_shapes.geojson"),
    output:
        country_shapes=resources("country_shapes.geojson"),
        europe_shape=resources("europe_shape.geojson"),
    log:
        logs("build_shapes.log"),
    benchmark:
        benchmarks("build_shapes")
    threads: 1
    resources:
        mem_mb=1500,
    script:
        scripts("build_shapes.py")


if CUTOUT_DATASET["source"] in ["build"]:

    rule build_cutout:
        """Builds weather data cutouts from ERA5 or SARAH with atlite."""
        output:
            cutout=CUTOUT_DATASET["folder"] + "/{cutout}.nc",
        log:
            "logs/build_cutout/{cutout}.log",
        benchmark:
            "benchmarks/build_cutout/{cutout}"
        threads: atlite_threads
        resources:
            mem_mb=atlite_mem_mb(1000),
        params:
            cutouts=config_provider("atlite", "cutouts"),
        script:
            scripts("build_cutout.py")


rule build_ship_raster:
    """Crops the global ship traffic density raster to the cutout extent."""
    input:
        ship_density=rules.retrieve_ship_raster.output["zip_file"],
        cutout=lambda w: input_cutout(w),
    output:
        resources("shipdensity_raster.tif"),
    log:
        logs("build_ship_raster.log"),
    benchmark:
        benchmarks("build_ship_raster")
    resources:
        mem_mb=5000,
    script:
        scripts("build_ship_raster.py")


rule determine_availability_matrix_MD_UA:
    """Computes land availability for renewables in Ukraine and Moldova from Copernicus land cover."""
    input:
        copernicus=rules.retrieve_copernicus_land_cover.output["tif"],
        wdpa=lambda w: (
            rules.retrieve_wdpa.output["gpkg"]
            if config_provider("renewable", w.technology, "natura")(w)
            else []
        ),
        wdpa_marine=lambda w: (
            rules.retrieve_wdpa_marine.output["gpkg"]
            if config_provider("renewable", w.technology, "natura")(w)
            else []
        ),
        gebco=lambda w: (
            rules.retrieve_gebco.output["gebco"]
            if config_provider("renewable", w.technology)(w).get("max_depth")
            else []
        ),
        ship_density=lambda w: (
            resources("shipdensity_raster.tif")
            if "ship_threshold" in config_provider("renewable", w.technology)(w).keys()
            else []
        ),
        country_shapes=resources("country_shapes.geojson"),
        regions=lambda w: (
            resources("onshore_regions.geojson")
            if w.technology in ("onwind", "solar", "solar-hsat")
            else resources("offshore_regions.geojson")
        ),
        cutout=lambda w: input_cutout(
            w, config_provider("renewable", w.technology, "cutout")(w)
        ),
    output:
        nc=resources("availability_matrix_MD-UA_{technology}.nc"),
        plot=branch(
            config["atlite"]["plot_availability_matrix"],
            then=resources("availability_matrix_MD-UA_{technology}.png"),
        ),
    log:
        logs("determine_availability_matrix_MD_UA_{technology}.log"),
    benchmark:
        benchmarks("determine_availability_matrix_MD_UA_{technology}")
    threads: atlite_threads
    resources:
        mem_mb=atlite_mem_mb(5000),
    params:
        technology=lambda w: config_provider("renewable", w.technology)(w),
        plot_availability_matrix=config_provider("atlite", "plot_availability_matrix"),
        show_progress=config_provider("atlite", "show_progress"),
    script:
        scripts("determine_availability_matrix_MD_UA.py")


# Optional input when having Ukraine (UA) or Moldova (MD) in the countries list
def input_ua_md_availability_matrix(w):
    countries = set(config_provider("countries")(w))
    if w.technology.startswith("offwind"):
        countries.discard("MD")  # landlocked, no offshore regions
    if {"UA", "MD"}.intersection(countries):
        return {
            "availability_matrix_MD_UA": resources(
                "availability_matrix_MD-UA_{technology}.nc"
            )
        }
    return {}


rule determine_availability_matrix:
    """Computes the share of each cutout grid cell available to a renewable technology from land use data."""
    input:
        unpack(input_ua_md_availability_matrix),
        corine=ancient(rules.retrieve_corine.output["tif_file"]),
        natura=lambda w: (
            f"{NATURA_DATASET['folder']}/natura.tiff"
            if config_provider("renewable", w.technology, "natura")(w)
            else []
        ),
        luisa=lambda w: (
            rules.retrieve_luisa_land_cover.output["tif"]
            if config_provider("renewable", w.technology, "luisa")(w)
            else []
        ),
        gebco=ancient(
            lambda w: (
                rules.retrieve_gebco.output["gebco"]
                if (
                    config_provider("renewable", w.technology)(w).get("max_depth")
                    or config_provider("renewable", w.technology)(w).get("min_depth")
                )
                else []
            )
        ),
        ship_density=lambda w: (
            resources("shipdensity_raster.tif")
            if "ship_threshold" in config_provider("renewable", w.technology)(w).keys()
            else []
        ),
        country_shapes=resources("country_shapes.geojson"),
        regions=lambda w: (
            resources("onshore_regions.geojson")
            if w.technology in ("onwind", "solar", "solar-hsat")
            else resources("offshore_regions.geojson")
        ),
        cutout=lambda w: input_cutout(
            w, config_provider("renewable", w.technology, "cutout")(w)
        ),
    output:
        nc=resources("availability_matrix_{technology}.nc"),
        plot=branch(
            config["atlite"]["plot_availability_matrix"],
            then=resources("availability_matrix_{technology}.png"),
        ),
    log:
        logs("determine_availability_matrix_{technology}.log"),
    benchmark:
        benchmarks("determine_availability_matrix_{technology}")
    wildcard_constraints:
        technology=r"(?!MD-UA_)[^/]+",
    threads: atlite_threads
    resources:
        mem_mb=atlite_mem_mb(5000),
    params:
        technology=lambda w: config_provider("renewable", w.technology)(w),
        plot_availability_matrix=config_provider("atlite", "plot_availability_matrix"),
        disable_progressbar=config_provider("run", "disable_progressbar"),
        show_progress=config_provider("atlite", "show_progress"),
    script:
        scripts("determine_availability_matrix.py")


rule build_renewable_profiles:
    """Computes {wildcards.technology} capacity factors, potentials and grid distances per region."""
    input:
        availability_matrix=resources("availability_matrix_{technology}.nc"),
        distance_regions=resources("onshore_regions.geojson"),
        resource_regions=lambda w: (
            resources("onshore_regions.geojson")
            if w.technology in ("onwind", "solar", "solar-hsat")
            else resources("offshore_regions.geojson")
        ),
        cutout=lambda w: input_cutout(
            w, config_provider("renewable", w.technology, "cutout")(w)
        ),
    output:
        profile=resources("profile_{technology}.nc"),
        class_regions=resources("regions_by_class_{technology}.geojson"),
    log:
        logs("build_renewable_profile_{technology}.log"),
    benchmark:
        benchmarks("build_renewable_profile_{technology}")
    wildcard_constraints:
        technology="(?!hydro).*",  # Any technology other than hydro
    threads: atlite_threads
    resources:
        mem_mb=atlite_mem_mb(10000),
    params:
        snapshots=config_provider("snapshots"),
        drop_leap_day=config_provider("enable", "drop_leap_day"),
        technology=lambda w: config_provider("renewable", w.technology)(w),
        disable_progressbar=config_provider("run", "disable_progressbar"),
        show_progress=config_provider("atlite", "show_progress"),
    script:
        scripts("build_renewable_profiles.py")


rule build_co2_prices:
    """Builds a smoothed CO2 price time series from historical daily emission allowance prices."""
    input:
        csv=rules.retrieve_instrat_co2_prices.output["csv"],
    output:
        csv=resources("co2_price.csv"),
    log:
        logs("build_co2_prices.log"),
    benchmark:
        benchmarks("build_co2_prices")
    threads: 1
    resources:
        mem_mb=5000,
    params:
        rolling_window=config_provider("costs", "emission_prices", "rolling_window"),
    script:
        scripts("build_co2_prices.py")


rule build_fossil_fuel_prices:
    """Builds monthly oil, gas and coal price time series from World Bank commodity price data."""
    input:
        fuel_price_raw=rules.retrieve_worldbank_commodity_prices.output["xlsx"],
    output:
        fuel_price=resources("monthly_fuel_price.csv"),
    log:
        logs("build_monthly_prices.log"),
    benchmark:
        benchmarks("build_monthly_prices")
    threads: 1
    resources:
        mem_mb=5000,
    params:
        rolling_window=config_provider("conventional", "fuel_price_rolling_window"),
    script:
        scripts("build_monthly_prices.py")


if COUNTRY_RUNOFF_DATASET["source"] == "build":

    # This rule uses one or multiple cutouts.
    # To update the output files to include a new year, e.g. 2025 using an existing cutout,
    # either create a new cutout covering the whole timespan or add another cutout that covers the additional year(s).
    # E.g. cutouts=[<cutout for 1940-2024>, <cutout for 2025-2025>]
    rule build_country_runoff:
        """Computes daily runoff per country from ERA5 cutouts to fill missing EIA hydro statistics."""
        input:
            cutouts=lambda w: input_cutout(w, ["europe-1940-2024-era5"]),
            country_shapes=resources("country_shapes.geojson"),
        output:
            era5_runoff=COUNTRY_RUNOFF_DATASET["folder"] / "era5-runoff-per-country.csv",
        log:
            logs("build_country_runoff.log"),
        benchmark:
            benchmarks("build_country_runoff")
        script:
            scripts("build_country_runoff.py")


rule build_hydro_profile:
    """Builds hydro inflow time series per country from runoff scaled to EIA generation statistics."""
    input:
        country_shapes=resources("country_shapes.geojson"),
        eia_hydro_generation="data/eia_hydro_annual_generation.csv",
        eia_hydro_capacity="data/eia_hydro_annual_capacity.csv",
        era5_runoff=f"{COUNTRY_RUNOFF_DATASET['folder']}/era5-runoff-per-country.csv",
        cutout=lambda w: input_cutout(
            w, config_provider("renewable", "hydro", "cutout")(w)
        ),
    output:
        profile=resources("profile_hydro.nc"),
    log:
        logs("build_hydro_profile.log"),
    benchmark:
        benchmarks("build_hydro_profile")
    resources:
        mem_mb=5000,
    params:
        hydro=config_provider("renewable", "hydro"),
        countries=config_provider("countries"),
        snapshots=config_provider("snapshots"),
        drop_leap_day=config_provider("enable", "drop_leap_day"),
    script:
        scripts("build_hydro_profile.py")


rule build_line_rating:
    """Computes dynamic line rating time series for transmission lines from weather data."""
    input:
        base_network=resources("networks/base.nc"),
        cutout=lambda w: input_cutout(
            w, config_provider("lines", "dynamic_line_rating", "cutout")(w)
        ),
    output:
        output=resources("dlr.nc"),
    log:
        logs("build_line_rating.log"),
    benchmark:
        benchmarks("build_line_rating")
    threads: atlite_threads
    resources:
        mem_mb=atlite_mem_mb(1000),
    params:
        snapshots=config_provider("snapshots"),
        drop_leap_day=config_provider("enable", "drop_leap_day"),
        disable_progressbar=config_provider("run", "disable_progressbar"),
        show_progress=config_provider("atlite", "show_progress"),
    script:
        scripts("build_line_rating.py")


rule build_transmission_projects:
    """Collects, deduplicates and maps transmission projects onto base network buses."""
    input:
        base_network=resources("networks/base.nc"),
        offshore_shapes=resources("offshore_shapes.geojson"),
        europe_shape=resources("europe_shape.geojson"),
        transmission_projects=lambda w: [
            "data/transmission_projects/" + name
            for name, include in config_provider("transmission_projects", "include")(
                w
            ).items()
            if include
        ],
    output:
        new_lines=resources("transmission_projects/new_lines.csv"),
        new_links=resources("transmission_projects/new_links.csv"),
        adjust_lines=resources("transmission_projects/adjust_lines.csv"),
        adjust_links=resources("transmission_projects/adjust_links.csv"),
        new_buses=resources("transmission_projects/new_buses.csv"),
    log:
        logs("build_transmission_projects.log"),
    benchmark:
        benchmarks("build_transmission_projects")
    threads: 1
    resources:
        mem_mb=8000,
    params:
        transmission_projects=config_provider("transmission_projects"),
        line_factor=config_provider("lines", "length_factor"),
        s_max_pu=config_provider("lines", "s_max_pu"),
    script:
        scripts("build_transmission_projects.py")


rule add_transmission_projects_and_dlr:
    """Adds transmission projects and dynamic line ratings to the base network."""
    input:
        network=resources("networks/base.nc"),
        dlr=lambda w: (
            resources("dlr.nc")
            if config_provider("lines", "dynamic_line_rating", "activate")(w)
            else []
        ),
        transmission_projects=lambda w: (
            [
                resources("transmission_projects/new_buses.csv"),
                resources("transmission_projects/new_lines.csv"),
                resources("transmission_projects/new_links.csv"),
                resources("transmission_projects/adjust_lines.csv"),
                resources("transmission_projects/adjust_links.csv"),
            ]
            if config_provider("transmission_projects", "enable")(w)
            else []
        ),
    output:
        network=resources("networks/base_extended.nc"),
    log:
        logs("add_transmission_projects_and_dlr.log"),
    benchmark:
        benchmarks("add_transmission_projects_and_dlr")
    threads: 1
    resources:
        mem_mb=8000,
    params:
        transmission_projects=config_provider("transmission_projects"),
        dlr=config_provider("lines", "dynamic_line_rating"),
        s_max_pu=config_provider("lines", "s_max_pu"),
    script:
        scripts("add_transmission_projects_and_dlr.py")


def input_class_regions(w):
    return {
        f"class_regions_{tech}": resources(f"regions_by_class_{tech}.geojson")
        for tech in set(config_provider("electricity", "renewable_carriers")(w))
        - {"hydro"}
    }


rule build_electricity_demand_base:
    """Distributes national electricity demand to simplified network regions by spatial keys."""
    input:
        base_network=resources("networks/simplified.nc"),
        regions=resources("onshore_regions_simplified.geojson"),
        raster=rules.retrieve_jrc_energy_atlas.output["tif"],
        gb_excel=rules.retrieve_desnz_electricity_consumption.output["xlsx"],
        gb_geojson=rules.retrieve_ons_lad.output["geojson"],
        nuts3=resources("nuts3_shapes.geojson"),
        load=resources("electricity_demand.csv"),
    output:
        resources("electricity_demand_simplified.nc"),
    log:
        logs("build_electricity_demand_simplified.log"),
    benchmark:
        benchmarks("build_electricity_demand_simplified")
    resources:
        mem_mb=5000,
    params:
        distribution_key=config_provider("load", "distribution_key"),
        substation_only=config_provider("load", "substation_only"),
    script:
        scripts("build_electricity_demand_base.py")


rule build_hac_features:
    """Aggregates cutout weather data to simplified regions as features for hierarchical clustering."""
    input:
        cutout=lambda w: input_cutout(w),
        regions=resources("onshore_regions_simplified.geojson"),
    output:
        resources("hac_features.nc"),
    log:
        logs("build_hac_features.log"),
    benchmark:
        benchmarks("build_hac_features")
    threads: atlite_threads
    resources:
        mem_mb=10000,
    params:
        snapshots=config_provider("snapshots"),
        drop_leap_day=config_provider("enable", "drop_leap_day"),
        features=config_provider("clustering", "cluster_network", "hac_features"),
    script:
        scripts("build_hac_features.py")


rule process_cost_data:
    """Prepares technology cost data with unit alignment, annualised costs and custom modifications."""
    input:
        network=resources("networks/simplified.nc"),
        costs=lambda w: rules.retrieve_costs.output["costs"].format(
            horizon=cost_year(w)
        ),
        custom_costs=input_custom_costs,
    output:
        resources("costs_{horizon}_processed.csv"),
    log:
        logs("build_cost_data_{horizon}.log"),
    benchmark:
        benchmarks("build_cost_data_{horizon}")
    threads: 1
    resources:
        mem_mb=4000,
    params:
        costs=config_provider("costs"),
        max_hours=config_provider("electricity", "max_hours"),
        cost_year=cost_year,
        solar_dc_ac_ratio=config_provider(
            "renewable", "solar", "resource", "dc_ac_ratio"
        ),
        solar_ac_cost_share=config_provider("renewable", "solar", "ac_cost_share"),
        solar_hsat_dc_ac_ratio=config_provider(
            "renewable", "solar-hsat", "resource", "dc_ac_ratio"
        ),
        solar_hsat_ac_cost_share=config_provider(
            "renewable", "solar-hsat", "ac_cost_share"
        ),
        solar_rooftop_dc_ac_ratio=config_provider("sector", "solar_rooftop_dc_ac_ratio"),
        solar_rooftop_ac_cost_share=config_provider(
            "sector", "solar_rooftop_ac_cost_share"
        ),
    script:
        scripts("process_cost_data.py")


rule simplify_network:
    """Maps the network to a single 380 kV layer, collapses HVDC chains and removes stubs."""
    input:
        network=resources("networks/base_extended.nc"),
        onshore_regions=resources("onshore_regions_base.geojson"),
        offshore_regions=resources("offshore_regions_base.geojson"),
        admin_shapes=resources("admin_shapes.geojson"),
    output:
        network=resources("networks/simplified.nc"),
        onshore_regions=resources("onshore_regions_simplified.geojson"),
        offshore_regions=resources("offshore_regions_simplified.geojson"),
        busmap=resources("busmap_simplify_network.csv"),
    log:
        logs("simplify_network.log"),
    benchmark:
        benchmarks("simplify_network_b")
    threads: 1
    resources:
        mem_mb=12000,
    params:
        countries=config_provider("countries"),
        mode=config_provider("clustering", "mode"),
        administrative=config_provider("clustering", "administrative"),
        simplify_network=config_provider("clustering", "simplify_network"),
        cluster_network=config_provider("clustering", "cluster_network"),
        aggregation_strategies=config_provider(
            "clustering", "aggregation_strategies", default={}
        ),
        p_max_pu=config_provider("links", "p_max_pu", default=1.0),
        p_min_pu=config_provider("links", "p_min_pu", default=-1.0),
        linetype_380=config_provider("lines", "types", 380),
    script:
        scripts("simplify_network.py")


# Optional input when using custom busmaps - Needs to be tailored to selected base_network
def input_custom_busmap(w):

    custom_busmap = []
    custom_busshapes = []

    mode = config_provider("clustering", "mode", default="busmap")(w)
    n_clusters_label = str(
        config_provider("clustering", "cluster_network", "n_clusters")(w)
    )

    if mode == "custom_busmap":
        base_network = config_provider("electricity", "base_network")(w)
        custom_busmap = f"data/busmaps/simplified_{n_clusters_label}_{base_network}.csv"

    if mode == "custom_busshapes":
        base_network = config_provider("electricity", "base_network")(w)
        custom_busshapes = (
            f"data/busshapes/simplified_{n_clusters_label}_{base_network}.geojson"
        )

    return {
        "custom_busmap": custom_busmap,
        "custom_busshapes": custom_busshapes,
    }


rule cluster_network:
    """Clusters the simplified network to the configured number of buses and regions."""
    input:
        unpack(input_custom_busmap),
        network=resources("networks/simplified.nc"),
        admin_shapes=resources("admin_shapes.geojson"),
        onshore_regions=resources("onshore_regions_simplified.geojson"),
        offshore_regions=resources("offshore_regions_simplified.geojson"),
        hac_features=lambda w: (
            resources("hac_features.nc")
            if config_provider("clustering", "cluster_network", "algorithm")(w)
            == "hac"
            else []
        ),
        load=resources("electricity_demand_simplified.nc"),
    output:
        network=resources("networks/clustered.nc"),
        onshore_regions=resources("onshore_regions.geojson"),
        offshore_regions=resources("offshore_regions.geojson"),
        busmap=resources("busmap_cluster_network.csv"),
        linemap=resources("linemap_cluster_network.csv"),
    log:
        logs("cluster_network.log"),
    benchmark:
        benchmarks("cluster_network")
    threads: 1
    resources:
        mem_mb=10000,
    params:
        countries=config_provider("countries"),
        mode=config_provider("clustering", "mode"),
        administrative=config_provider("clustering", "administrative"),
        cluster_network=config_provider("clustering", "cluster_network"),
        n_clusters=config_provider("clustering", "cluster_network", "n_clusters"),
        aggregation_strategies=config_provider(
            "clustering", "aggregation_strategies", default={}
        ),
        focus_weights=config_provider("clustering", "focus_weights", default=None),
        copperplate_regions=config_provider("clustering", "copperplate_regions"),
        solver_name=config_provider("solving", "solver", "name"),
    script:
        scripts("cluster_network.py")


rule chain_busmaps:
    """Chains the simplify and cluster busmaps into one mapping from base to clustered buses."""
    input:
        busmap_simplify_network=resources("busmap_simplify_network.csv"),
        busmap_cluster_network=resources("busmap_cluster_network.csv"),
    output:
        busmap=resources("busmap.csv"),
    log:
        logs("chain_busmaps.log"),
    threads: 1
    script:
        scripts("chain_busmaps.py")


rule cluster_electricity_demand:
    """Aggregates simplified per-bus electricity demand to clustered network buses."""
    input:
        load=resources("electricity_demand_simplified.nc"),
        busmap=resources("busmap_cluster_network.csv"),
    output:
        resources("electricity_demand.nc"),
    log:
        logs("cluster_electricity_demand.log"),
    benchmark:
        benchmarks("cluster_electricity_demand")
    resources:
        mem_mb=8000,
    script:
        scripts("cluster_electricity_demand.py")


def input_profile_tech(w):
    return {
        f"profile_{tech}": resources(
            "profile_" + tech + ".nc" if tech != "hydro" else f"profile_{tech}.nc"
        )
        for tech in config_provider("electricity", "renewable_carriers")(w)
    }


def input_conventional(w):
    carriers = [
        *config_provider("electricity", "conventional_carriers")(w),
        *config_provider("electricity", "extendable_carriers", "Generator")(w),
    ]
    inputs = {
        f"conventional_{carrier}_{attr}": fn
        for carrier, d in config_provider("conventional", default={})(w).items()
        if carrier in carriers
        for attr, fn in d.items()
        if str(fn).startswith("data/")
    }
    if config_provider("conventional", "availability_profile", "enable")(w):
        inputs["conventional_availability_profiles"] = resources(
            "conventional_availability_profiles.csv"
        )
    return inputs


rule clean_osm_data:
    """Cleans raw OSM substation, line and cable data into consistent GeoJSON layers."""
    input:
        cables_way=expand(
            f"{OSM_DATASET['folder']}/{{country}}/cables_way.json",
            country=config_provider("countries"),
        ),
        lines_way=expand(
            f"{OSM_DATASET['folder']}/{{country}}/lines_way.json",
            country=config_provider("countries"),
        ),
        routes_relation=expand(
            f"{OSM_DATASET['folder']}/{{country}}/routes_relation.json",
            country=config_provider("countries"),
        ),
        substations_way=expand(
            f"{OSM_DATASET['folder']}/{{country}}/substations_way.json",
            country=config_provider("countries"),
        ),
        substations_relation=expand(
            f"{OSM_DATASET['folder']}/{{country}}/substations_relation.json",
            country=config_provider("countries"),
        ),
    output:
        substations=resources(f"osm/clean/substations.geojson"),
        substations_polygon=resources(f"osm/clean/substations_polygon.geojson"),
        dc_switching=resources(f"osm/clean/dc_switching.geojson"),
        dc_switching_polygon=resources(f"osm/clean/dc_switching_polygon.geojson"),
        converters_polygon=resources(f"osm/clean/converters_polygon.geojson"),
        lines=resources(f"osm/clean/lines.geojson"),
        links=resources(f"osm/clean/links.geojson"),
    log:
        logs("clean_osm_data.log"),
    benchmark:
        benchmarks("clean_osm_data")
    threads: 1
    resources:
        mem_mb=4000,
    params:
        voltages=config_provider("electricity", "voltages"),
    script:
        scripts("clean_osm_data.py")


rule build_osm_network:
    """Builds buses, lines, links, converters and transformers from cleaned OSM data."""
    input:
        substations=resources(f"osm/clean/substations.geojson"),
        substations_polygon=resources(f"osm/clean/substations_polygon.geojson"),
        dc_switching=resources(f"osm/clean/dc_switching.geojson"),
        dc_switching_polygon=resources(f"osm/clean/dc_switching_polygon.geojson"),
        converters_polygon=resources(f"osm/clean/converters_polygon.geojson"),
        lines=resources(f"osm/clean/lines.geojson"),
        links=resources(f"osm/clean/links.geojson"),
        country_shapes=resources("country_shapes.geojson"),
    output:
        lines=resources(f"osm/build/lines.csv"),
        links=resources(f"osm/build/links.csv"),
        converters=resources(f"osm/build/converters.csv"),
        transformers=resources(f"osm/build/transformers.csv"),
        substations=resources(f"osm/build/buses.csv"),
        lines_geojson=resources(f"osm/build/geojson/lines.geojson"),
        links_geojson=resources(f"osm/build/geojson/links.geojson"),
        converters_geojson=resources(f"osm/build/geojson/converters.geojson"),
        transformers_geojson=resources(f"osm/build/geojson/transformers.geojson"),
        substations_geojson=resources(f"osm/build/geojson/buses.geojson"),
        stations_polygon=resources(f"osm/build/geojson/stations_polygon.geojson"),
        buses_polygon=resources(f"osm/build/geojson/buses_polygon.geojson"),
    log:
        logs("build_osm_network.log"),
    benchmark:
        benchmarks("build_osm_network")
    threads: 1
    resources:
        mem_mb=4000,
    params:
        voltages=config_provider("electricity", "voltages"),
        line_types=config_provider("lines", "types"),
        under_construction=config_provider("osm_network_release", "under_construction"),
        remove_after=config_provider("osm_network_release", "remove_after"),
    script:
        scripts("build_osm_network.py")


rule build_tyndp_network:
    """Builds buses and links of the TYNDP reference grid from node data and bidding zone shapes."""
    input:
        reference_grid=rules.retrieve_tyndp.output.reference_grid,
        buses=rules.retrieve_tyndp.output.nodes,
        bidding_shapes=resources("bidding_zones.geojson"),
    output:
        lines=resources("tyndp/build/lines.csv"),
        links=resources("tyndp/build/links.csv"),
        converters=resources("tyndp/build/converters.csv"),
        transformers=resources("tyndp/build/transformers.csv"),
        substations=resources("tyndp/build/buses.csv"),
        substations_h2=resources("tyndp/build/buses_h2.csv"),
        lines_geojson=resources("tyndp/build/geojson/lines.geojson"),
        links_geojson=resources("tyndp/build/geojson/links.geojson"),
        converters_geojson=resources("tyndp/build/geojson/converters.geojson"),
        transformers_geojson=resources("tyndp/build/geojson/transformers.geojson"),
        substations_geojson=resources("tyndp/build/geojson/buses.geojson"),
        substations_h2_geojson=resources("tyndp/build/geojson/buses_h2.geojson"),
    log:
        logs("build_tyndp_network.log"),
    benchmark:
        benchmarks("build_tyndp_network")
    threads: 1
    resources:
        mem_mb=4000,
    params:
        countries=config_provider("countries"),
    script:
        scripts("build_tyndp_network.py")
