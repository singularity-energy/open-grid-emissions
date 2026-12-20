"""
Entry point for creating final dataset and intermediate cleaned data products.

Run from `src` as `python data_pipeline.py` after installing the uv environment

Optional arguments are --year (default 2025)
Optional arguments for development are --skip_outputs
"""

import argparse
import gc
import os
import pandas as pd
import shutil

# import local modules
import oge.data_cleaning as data_cleaning
import oge.consumed as consumed
import oge.download_data as download_data
import oge.egrid_comparison as egrid_comparison
import oge.eia930 as eia930
import oge.eia930a as eia930a
import oge.emissions as emissions
import oge.energy_storage as energy_storage
import oge.grid_gross_loss as grid_gross_loss
import oge.gross_to_net_generation as gross_to_net_generation
import oge.helpers as helpers
import oge.impute_hourly_profiles as impute_hourly_profiles
import oge.load_data as load_data
import oge.output_data as output_data
import oge.output_egrid_file as output_egrid_file
import oge.physics_reconciliation as physics_reconciliation
import oge.subplant_identification as subplant_identification
import oge.validation as validation

from oge import PUDL_ENGINE
from oge.constants import (
    TIME_RESOLUTIONS,
    latest_validated_year,
    current_early_release_year,
    earliest_hourly_data_year,
)
from oge.column_checks import DATA_COLUMNS, HG_DATA_COLUMNS, STORAGE_DATA_COLUMNS
from oge.filepaths import downloads_folder, outputs_folder, results_folder
from oge.logging_util import get_logger, configure_root_logger


def get_args() -> argparse.Namespace:
    """Specify arguments here.

    Returns dictionary of {arg_name: arg_value}
    """
    parser = argparse.ArgumentParser()
    parser.add_argument("--year", help="Year for analysis", default=2025, type=int)
    parser.add_argument(
        "--skip_outputs",
        help="Skip outputting data to csv files for quicker testing.",
        default=False,
        action=argparse.BooleanOptionalAction,
    )

    args = parser.parse_args()

    return args


def print_args(args: argparse.Namespace, logger):
    """Print out the command line arguments."""
    argstring = "\n".join([f"  * {k} = {v}" for k, v in vars(args).items()])
    logger.info(f"\n\nRunning with the following options:\n{argstring}\n")


def main(args):
    """Runs the OGE data pipeline."""
    args = get_args()
    year = args.year

    validation.validate_year(year)

    if os.getenv("OGE_DATA_STORE") in ["s3", "2"]:
        raise OSError(
            "Invalid OGE_DATA_STORE environment variable. Should be 'local' or '1'"
        )
    # 0. Set up directory structure
    path_prefix = f"{year}/"
    os.makedirs(downloads_folder(), exist_ok=True)
    os.makedirs(outputs_folder(f"{path_prefix}"), exist_ok=True)
    os.makedirs(outputs_folder(f"{path_prefix}/eia930"), exist_ok=True)
    if not args.skip_outputs:
        # If we are outputing, wipe results dir so we can be confident there are no old
        # result files (eg because of a file name change)
        if os.path.exists(results_folder(f"{path_prefix}")):
            shutil.rmtree(results_folder(f"{path_prefix}"))
        os.makedirs(results_folder(f"{path_prefix}"), exist_ok=False)
    else:
        # still make sure results dir exists, but exist is ok and we won't be writing
        # to it
        os.makedirs(results_folder(f"{path_prefix}"), exist_ok=True)
    os.makedirs(
        results_folder(f"{path_prefix}data_quality_metrics"),
        exist_ok=True,
    )
    os.makedirs(results_folder(f"{path_prefix}grid_gross_loss"), exist_ok=True)
    # Make results subfolders
    for unit in ["us_units", "metric_units"]:
        for time_resolution in TIME_RESOLUTIONS.keys():
            for subfolder in ["plant_data", "carbon_accounting", "power_sector_data"]:
                os.makedirs(
                    results_folder(
                        f"{path_prefix}/{subfolder}/{time_resolution}/{unit}"
                    ),
                    exist_ok=True,
                )

    # configure the logger
    # Log the print statements to a file for debugging.
    configure_root_logger(
        logfile=results_folder(f"{year}/data_quality_metrics/data_pipeline.log")
    )
    logger = get_logger("data_pipeline")
    print_args(args, logger)

    logger.info(f"Running data pipeline for year {year}")

    # 1. Download data
    ####################################################################################
    logger.info("1. Downloading data")
    # PUDL
    if PUDL_ENGINE:
        download_data.download_pudl_data(source="aws")
    # eGRID
    download_data.download_egrid_files()
    # Power Sector Data Crosswalk
    # NOTE: Check for new releases at https://github.com/USEPA/camd-eia-crosswalk
    download_data.download_epa_psdc(
        psdc_url="https://github.com/USEPA/camd-eia-crosswalk/releases/download/v0.3/epa_eia_crosswalk.csv"
    )
    # CAMPD facility attributes, used to fill unit attributes missing from EIA data
    download_data.download_campd_facility(year)
    # download the raw EIA-923 and EIA-860 files for use in NOx/SO2 calculations until
    # integrated into pudl
    download_data.download_raw_eia860(year)
    # download raw EIA-860 from the latest validated year for use in subplant
    # identification
    download_data.download_raw_eia860(
        max(latest_validated_year, current_early_release_year)
    )
    download_data.download_raw_eia923(year)
    # grid gross loss uses customer-sited sales from the raw EIA-861 and international
    # trade from EIA's Electric Power Monthly (Form EIA-111), which aren't in PUDL. It
    # also uses the raw EIA-923, downloaded above.
    if year >= grid_gross_loss.EARLIEST_GRID_GROSS_LOSS_YEAR:
        download_data.download_raw_eia861(year)
        download_data.download_eia_electric_power_monthly_trade()
    # EIA-930A, the generators that each BA includes in its EIA-930 data
    download_data.download_raw_eia930a(year)
    # NOTE: the cleaned EIA-930A tables are not used by the pipeline yet
    eia930a.clean_eia930a(year, path_prefix=path_prefix)
    # Puerto Rico generators are only reported in EIA-860M, and are needed for every
    # year when identifying subplants. The raw EIA-923 is used to find plants that
    # report generation before their generators appear in EIA-860M.
    # NOTE: (2026-11-06) remove once PUDL keeps a yearly history of Puerto Rico
    # generators and includes the EIA-923 Puerto Rico data. See:
    # https://github.com/catalyst-cooperative/pudl/issues/5370
    # https://github.com/catalyst-cooperative/pudl/issues/457
    for puerto_rico_year in range(
        download_data.earliest_puerto_rico_data_year,
        max(latest_validated_year, current_early_release_year) + 1,
    ):
        download_data.download_raw_eia860m_december(puerto_rico_year)
        download_data.download_raw_eia923(puerto_rico_year)

    # 2. Identify subplants
    ####################################################################################
    logger.info("2. Identifying subplant IDs")
    subplant_crosswalk = subplant_identification.generate_subplant_ids()
    output_data.output_intermediate_data(
        subplant_crosswalk,
        "subplant_crosswalk",
        path_prefix,
        year,
        skip_outputs=False,  # always output the crosswalk because it is loaded later
    )
    del subplant_crosswalk

    # 3. Clean EIA-923 Generation and Fuel Data at the Monthly Level
    ####################################################################################
    logger.info("3. Cleaning EIA-923 data")
    (
        eia923_allocated,
        primary_fuel_table,
        subplant_emission_factors,
        subplant_eia923,
        electric_allocation_factors,
    ) = data_cleaning.clean_eia923(year)
    # output the electric allocation factors of CHP plants
    output_data.output_intermediate_data(
        emissions.select_chp_plants(electric_allocation_factors),
        "electric_allocation_factors",
        path_prefix,
        year,
        args.skip_outputs,
    )
    # output primary fuel table
    output_data.output_intermediate_data(
        primary_fuel_table,
        "primary_fuel_table",
        path_prefix,
        year,
        skip_outputs=False,
    )
    # output subplant-level EIA-923 data
    output_data.output_intermediate_data(
        subplant_eia923,
        "subplant_eia923",
        path_prefix,
        year,
        skip_outputs=args.skip_outputs,
    )
    del subplant_eia923
    # create monthly energy storage charging and discharging data for each subplant
    monthly_storage_data = energy_storage.create_monthly_energy_storage_data(
        primary_fuel_table, year
    )
    # Add primary fuel data to each generator
    eia923_allocated = eia923_allocated.merge(
        primary_fuel_table[
            [
                "plant_id_eia",
                "subplant_id",
                "generator_id",
                "energy_source_code",
                "plant_primary_fuel",
                "subplant_primary_fuel",
            ]
        ],
        how="left",
        on=["plant_id_eia", "subplant_id", "generator_id"],
        validate="m:1",
    )

    # 4. Clean Hourly Data from CEMS
    ####################################################################################
    logger.info("4. Cleaning CEMS data")
    cems = data_cleaning.clean_cems(year, primary_fuel_table, subplant_emission_factors)
    # output data quality metrics about measured vs imputed CEMS data
    output_data.output_data_quality_metrics(
        validation.summarize_cems_measurement_quality(cems),
        "cems_pollutant_measurement_quality",
        path_prefix,
        args.skip_outputs,
    )

    # output cleaned cems data
    output_data.output_intermediate_data(
        cems,
        "cems_cleaned",
        path_prefix,
        year,
        args.skip_outputs,
    )

    # remove emissions measurement quality columns and steam load columns to reduce memory
    # NOTE: steam load columns may be used in the future
    cems.drop(
        columns=[
            "steam_load_lbs",
            "co2_mass_measurement_code",
            "nox_mass_measurement_code",
            "so2_mass_measurement_code",
            "hg_mass_measurement_code",
        ],
        inplace=True,
    )

    # calculate biomass-adjusted emissions while cems data is at the unit level
    cems = emissions.adjust_emissions_for_biomass(cems, subplant_emission_factors)
    del subplant_emission_factors

    # 5. Assign static characteristics to CEMS and EIA data to aid in aggregation
    ####################################################################################
    logger.info("5. Loading plant static attributes")
    plant_attributes = helpers.create_plant_attributes_table(
        cems, eia923_allocated, year, primary_fuel_table
    )
    # plants on small isolated grids in Alaska and Hawaii have no interconnection, and
    # add_plant_interconnection already logs any other plant without one
    validation.test_for_missing_values(
        plant_attributes,
        skip_cols=[
            "plant_retirement_date",
            "plant_storage_category",
            "interconnection",
        ],
    )

    # 6. Crosswalk CEMS and EIA data
    ####################################################################################
    logger.info("6. Identifying source for hourly data")
    eia923_allocated = data_cleaning.identify_hourly_data_source(
        eia923_allocated, cems, year
    )
    # Export data cleaned by above for later validation, visualization, analysis
    output_data.output_intermediate_data(
        eia923_allocated.drop(columns=["plant_primary_fuel", "subplant_primary_fuel"]),
        "eia923_allocated",
        path_prefix,
        year,
        args.skip_outputs,
    )
    # output data quality metrics about annually-reported EIA-923 data
    output_data.output_data_quality_metrics(
        output_data.summarize_annually_reported_eia_data(
            eia923_allocated, year, monthly_storage_data
        ),
        "annually_reported_eia_data",
        path_prefix,
        args.skip_outputs,
    )

    # 7. Aggregate CEMS data to subplant
    ####################################################################################
    logger.info("7. Aggregating CEMS data from unit to subplant")
    # only keep Hg data for subplant-months that are completely covered by MATS data
    cems = data_cleaning.remove_incomplete_hg_data(cems, eia923_allocated)
    # aggregate cems data to subplant level
    cems = data_cleaning.aggregate_cems_to_subplant(cems)

    # 8. Calculate hourly data for partial_cems plants
    ####################################################################################
    logger.info("8. Shaping partial CEMS data")
    # shape partial CEMS plant data
    partial_cems_plant = impute_hourly_profiles.shape_partial_cems_plants(
        cems, eia923_allocated, year
    )
    validation.validate_unique_datetimes(
        year,
        df=partial_cems_plant,
        df_name="partial_cems_plant",
        keys=["plant_id_eia", "subplant_id"],
    )
    validation.check_for_complete_hourly_timeseries(
        df=partial_cems_plant,
        df_name="partial_cems_plant",
        keys=["plant_id_eia", "subplant_id"],
        period="month",
    )
    output_data.output_intermediate_data(
        partial_cems_plant,
        "partial_cems_plant",
        path_prefix,
        year,
        args.skip_outputs,
    )
    # shape partial CEMS subplant data
    (
        cems,
        partial_cems_subplant,
    ) = impute_hourly_profiles.shape_partial_cems_subplants(
        cems, eia923_allocated, year
    )

    validation.validate_unique_datetimes(
        year,
        df=partial_cems_subplant,
        df_name="partial_cems_subplant",
        keys=["plant_id_eia", "subplant_id"],
    )
    validation.check_for_complete_hourly_timeseries(
        df=partial_cems_subplant,
        df_name="partial_cems_subplant",
        keys=["plant_id_eia", "subplant_id"],
        period="month",
    )
    output_data.output_intermediate_data(
        partial_cems_subplant,
        "partial_cems_subplant",
        path_prefix,
        year,
        args.skip_outputs,
    )

    # 9. Convert CEMS Hourly Gross Generation to Hourly Net Generation
    ####################################################################################
    logger.info("9. Converting CEMS gross generation to net generation")
    cems, gtn_conversions = gross_to_net_generation.convert_gross_to_net_generation(
        cems, eia923_allocated, primary_fuel_table, year
    )
    # calculate the percent of gross generation converted using each method
    output_data.output_data_quality_metrics(
        validation.identify_cems_gtn_method(cems),
        "cems_gross_to_net_methods",
        path_prefix,
        args.skip_outputs,
    )
    # export the gtn conversion data
    output_data.output_intermediate_data(
        gtn_conversions,
        "gross_to_net_conversions",
        path_prefix,
        year,
        args.skip_outputs,
    )
    del gtn_conversions

    # 10. Adjust CEMS emission data for CHP
    ####################################################################################
    logger.info("10. Adjusting CEMS emissions for CHP")
    # CEMS does not report the data needed to calculate electric allocation factors, so
    # use the factors calculated from EIA-923 data
    cems_factors = emissions.calculate_cems_electric_allocation_factors(
        cems, electric_allocation_factors
    )
    cems = emissions.adjust_fuel_and_emissions_for_chp(cems, cems_factors)
    del electric_allocation_factors, cems_factors
    cems = emissions.calculate_co2e_mass(
        cems, year, gwp_horizon=100, ar5_climate_carbon_feedback=True
    )
    validation.test_emissions_adjustments(cems, year)
    validation.validate_unique_datetimes(
        year,
        df=cems,
        df_name="cems_subplant",
        keys=["plant_id_eia", "subplant_id"],
    )
    validation.check_for_complete_hourly_timeseries(
        df=cems,
        df_name="cems_subplant",
        keys=["plant_id_eia", "subplant_id"],
        period="month",
    )
    # now that GTN calculations are complete, we can remove zero observations from the
    # cems data to free up memory
    # dropping here means cems_subplant will contain missing timestamps
    cems = data_cleaning.remove_cems_with_zero_monthly_data(
        cems,
        ["gross_generation_mwh", "net_generation_mwh", "fuel_consumed_mmbtu"],
        remove_all_zeros=True,
    )
    partial_cems_plant = data_cleaning.remove_cems_with_zero_monthly_data(
        partial_cems_plant,
        ["net_generation_mwh", "fuel_consumed_mmbtu"],
        remove_all_zeros=True,
    )
    partial_cems_subplant = data_cleaning.remove_cems_with_zero_monthly_data(
        partial_cems_subplant,
        ["net_generation_mwh", "fuel_consumed_mmbtu"],
        remove_all_zeros=True,
    )
    output_data.output_intermediate_data(
        cems, "cems_subplant", path_prefix, year, args.skip_outputs
    )

    # 11. Export monthly and annual plant-level results
    ####################################################################################
    logger.info("11. Exporting monthly and annual plant-level results")
    # write the data source of each subplant-month. This is written for every year,
    # not only years with hourly data, because the eGRID-format workbook uses it
    output_data.write_plant_metadata(
        plant_attributes,
        eia923_allocated,
        cems,
        partial_cems_subplant,
        partial_cems_plant,
        path_prefix,
        args.skip_outputs,
        year,
    )
    # create a separate dataframe containing only the EIA data that is missing from cems
    monthly_eia_data_to_shape = eia923_allocated[
        (eia923_allocated["hourly_data_source"] == "eia")
    ]
    output_data.output_data_quality_metrics(
        output_data.identify_percent_of_data_by_input_source(
            cems,
            partial_cems_subplant,
            partial_cems_plant,
            monthly_eia_data_to_shape,
            year,
            plant_attributes,
            primary_fuel_table,
        ),
        "input_data_source",
        path_prefix,
        args.skip_outputs,
    )
    # group EIA data to subplant level
    monthly_eia_data_to_shape = (
        monthly_eia_data_to_shape.groupby(
            ["plant_id_eia", "subplant_id", "report_date"], dropna=False
        )[DATA_COLUMNS]
        .sum(min_count=1)
        .reset_index()
    )
    # combine and export plant data at monthly and annual level
    validation.ensure_non_overlapping_data_from_all_sources(
        cems, partial_cems_subplant, partial_cems_plant, monthly_eia_data_to_shape
    )
    monthly_subplant_data = helpers.combine_subplant_data(
        cems,
        partial_cems_subplant,
        partial_cems_plant,
        monthly_eia_data_to_shape,
        resolution="monthly",
        data_columns=DATA_COLUMNS + HG_DATA_COLUMNS,
    )
    # Hg is zero in subplant-months without fuel at subplants that report Hg
    monthly_subplant_data = helpers.fill_hg_without_fuel(
        monthly_subplant_data, ["plant_id_eia", "subplant_id"], hg_data=cems
    )
    # add energy storage charging and discharging data from EIA-923. This is added
    # after combining the data so that it is kept for storage at plants that report to
    # CEMS, and so that it is not shaped using the hourly profiles of other resources
    monthly_subplant_data = energy_storage.add_monthly_energy_storage_data(
        monthly_subplant_data, monthly_storage_data
    )

    # export subplant attributes table
    helpers.create_subplant_attributes_table(
        monthly_subplant_data, plant_attributes, primary_fuel_table, year, path_prefix
    )
    # export plant static attributes table
    output_data.output_intermediate_data(
        plant_attributes,
        "plant_static_attributes",
        path_prefix,
        year,
        args.skip_outputs,
    )
    if not args.skip_outputs:
        plant_attributes.to_csv(
            results_folder(f"{path_prefix}plant_data/plant_static_attributes.csv"),
            index=False,
        )

    validation.check_for_complete_monthly_timeseries(
        df=monthly_subplant_data,
        df_name="monthly_plant_data",
        keys=["plant_id_eia", "subplant_id"],
        columns_to_check=["net_generation_mwh", "fuel_consumed_for_electricity_mmbtu"],
        year=year,
    )
    # output plant and subplant data, with each plant's capacity factor and nonbaseload
    # factor in the annual plant data
    plant_factors = output_data.calculate_plant_factors(
        monthly_subplant_data,
        plant_attributes,
        primary_fuel_table,
        eia923_allocated,
        year,
    )
    for plant_part in ["subplant", "plant"]:
        for resolution in ["monthly", "annual"]:
            output_data.write_plant_data_to_results(
                monthly_subplant_data,
                year,
                path_prefix=path_prefix,
                plant_part=plant_part,
                resolution=resolution,
                skip_outputs=args.skip_outputs,
                plant_attributes=plant_attributes,
                plant_factors=plant_factors,
            )
    # 12. Export monthly and annual power sector data
    ####################################################################################
    logger.info("12. Exporting monthly and annual fleet-level results")
    # output monthly/annual power sector results
    fleet_data = data_cleaning.aggregate_subplant_data_to_fleet(
        monthly_subplant_data, plant_attributes, primary_fuel_table, year
    )
    output_data.write_power_sector_results(
        fleet_data,
        year,
        path_prefix,
        args.skip_outputs,
        include_hourly=False,
        include_monthly=True,
        include_annual=True,
    )
    # free up memory
    del monthly_subplant_data
    del fleet_data
    gc.collect()

    # 13. Clean EIA-930 data
    ####################################################################################
    # grid gross loss uses the interchange between BAs from its first year, and hourly
    # profiles use the reconciled data
    eia930_folder = outputs_folder(f"{path_prefix}/eia930/")
    if (
        year >= grid_gross_loss.EARLIEST_GRID_GROSS_LOSS_YEAR
        or year >= earliest_hourly_data_year
    ):
        logger.info("13. Cleaning EIA-930 data")
        # Loads, adjusts and reconciles EIA-930 data, and writes each step to
        # outputs/{path_prefix}/eia930/. EIA-930 can only be reconciled from
        # earliest_hourly_data_year, so earlier years only have the raw data.
        final_stage = "reconciled" if year >= earliest_hourly_data_year else "raw"
        # only reuse the cleaned data if all of its tables were written, in case a
        # previous run was interrupted
        if not physics_reconciliation.eia930_tables_exist(eia930_folder, final_stage):
            eia930.clean_930(year, path_prefix=path_prefix)
        else:
            logger.info(
                "Not re-running 930 cleaning. If you'd like to re-run, "
                f"please delete data/outputs/{path_prefix}/eia930/"
            )

    # 14. Calculate grid gross loss
    ####################################################################################
    if year >= grid_gross_loss.EARLIEST_GRID_GROSS_LOSS_YEAR:
        logger.info("14. Calculating grid gross loss")
        grid_gross_loss_data = grid_gross_loss.calculate_grid_gross_loss(
            year, plant_attributes, grid_gross_loss.load_eia930_interchange(year)
        )
        output_data.write_grid_gross_loss_results(
            grid_gross_loss_data, path_prefix, args.skip_outputs
        )

    # 15. Export annual results in the eGRID format and compare them with eGRID
    ####################################################################################
    # this only reads the annual and monthly results written above, so it doesn't
    # need to wait for the hourly data
    logger.info(
        "15. Exporting annual results in the eGRID format and comparing them with eGRID"
    )
    output_egrid_file.write_egrid_files(year, path_prefix, args.skip_outputs)
    egrid_comparison.compare_results_to_egrid(year, path_prefix, args.skip_outputs)

    # calculate hourly outputs for years after 2019
    if year >= earliest_hourly_data_year:
        # 16. Calculate hourly profiles for monthly EIA data
        ################################################################################
        logger.info("16. Estimating hourly profiles for EIA data")
        # storage is shaped using its monthly charging and discharging
        monthly_eia_data_to_shape = (
            impute_hourly_profiles.add_storage_data_to_monthly_eia_data(
                monthly_eia_data_to_shape, monthly_storage_data
            )
        )
        # the EIA-930 data cleaned in step 13
        eia930_tables = physics_reconciliation.read_eia930_tables(
            eia930_folder, "reconciled"
        )
        # identify when each BA started to report the energy sources that EIA-930
        # introduced in 2024, and compare them with the generators in each BA
        energy_source_cutover_dates = eia930.calculate_energy_source_cutover_dates(
            year, plant_attributes, primary_fuel_table
        )
        if not args.skip_outputs:
            energy_source_cutover_dates.to_csv(
                eia930_folder + "eia930_energy_source_cutover.csv", index=False
            )
        # the new energy sources keep their own category after each BA's cutover
        eia930_data = eia930.prepare_eia930_for_shaping(
            eia930_tables.net_generation_by_energy_source,
            year=year,
            cutover_dates=energy_source_cutover_dates,
        )
        # months with no EIA-930 generation get an imputed profile instead
        eia930_data = eia930.remove_months_with_zero_data(eia930_data)

        # discharging and charging profiles for storage
        storage_profiles, other_storage_months = (
            impute_hourly_profiles.calculate_storage_profiles(
                eia930_tables.net_generation_by_energy_source,
                eia930_tables.operations,
                monthly_eia_data_to_shape,
                monthly_storage_data,
                plant_attributes,
                primary_fuel_table,
                year,
                cutover_dates=energy_source_cutover_dates,
            )
        )
        del monthly_storage_data
        hourly_profiles = impute_hourly_profiles.calculate_hourly_profiles(
            cems,
            partial_cems_subplant,
            partial_cems_plant,
            eia930_data,
            plant_attributes,
            primary_fuel_table,
            monthly_eia_data_to_shape,
            year,
            transmission_only=False,
            ba_column_name="ba_code",
            cutover_dates=energy_source_cutover_dates,
            storage_profiles=storage_profiles,
            other_storage_months=other_storage_months,
        )
        del eia930_data, eia930_tables, storage_profiles
        gc.collect()
        # validate how well the wind and solar imputation methods work
        output_data.output_data_quality_metrics(
            impute_hourly_profiles.validate_wind_solar_imputation(
                hourly_profiles, year
            ),
            "wind_solar_profile_imputation_performance",
            path_prefix,
            args.skip_outputs,
        )
        output_data.output_intermediate_data(
            hourly_profiles, "hourly_profiles", path_prefix, year, args.skip_outputs
        )

        # tag each ba's own hourly profile with its native local_timezone_offset, and
        # build a reassembled absolute profile for every other offset actually used
        # by a plant in that ba, so that off-timezone plants can be shaped using a
        # profile aligned to their own local calendar rather than the ba's.
        # local_timezone_offset (see helpers.add_local_timezone_offset) is used
        # instead of the raw timezone name as the merge key throughout, since
        # ba_reference.csv's ba timezones use legacy aliases (e.g. "US/Eastern")
        # while plant timezones use canonical IANA names (e.g. "America/New_York")
        # that can refer to the exact same physical timezone -- comparing their
        # standard-time offsets instead of the raw names collapses those onto the
        # same value wherever they're equivalent.
        ba_reference = helpers.add_local_timezone_offset(
            load_data.load_ba_reference()[["ba_code", "timezone_local"]],
            year,
            timezone_col="timezone_local",
        )
        ba_native_timezone = ba_reference[["ba_code", "local_timezone_offset"]]
        hourly_profiles = hourly_profiles.merge(
            ba_native_timezone, how="left", on="ba_code", validate="m:1"
        )
        plant_attributes_with_offset = helpers.add_local_timezone_offset(
            plant_attributes, year
        )
        non_native_profiles = (
            impute_hourly_profiles.expand_hourly_profiles_to_plant_timezones(
                hourly_profiles, plant_attributes_with_offset, year
            )
        )
        hourly_profiles = pd.concat(
            [hourly_profiles, non_native_profiles], ignore_index=True
        )

        hourly_profiles = impute_hourly_profiles.convert_profile_to_percent(
            hourly_profiles,
            group_keys=["ba_code", "fuel_category", "local_timezone_offset"],
            columns_to_convert=["profile", "flat_profile"]
            + impute_hourly_profiles.STORAGE_PROFILE_COLUMNS,
        )

        # 17. Export hourly plant-level data
        ################################################################################
        # This provides a complete hourly timeseries for each plant, but is more
        # memory-intensive and results in larger output files.
        # This data is immediately exported and not held in memory for the rest of the
        # pipeline. Instead, this data is re-combined again using the aggregated shaped
        # plants in step 19.
        logger.info("17. Exporting Hourly Plant-level data for each BA")
        impute_hourly_profiles.combine_and_export_hourly_plant_data(
            year,
            cems,
            partial_cems_subplant,
            partial_cems_plant,
            monthly_eia_data_to_shape,
            plant_attributes_with_offset,
            primary_fuel_table,
            hourly_profiles,
            path_prefix,
            args.skip_outputs,
            region_to_group="ba_code",
        )

        # When running the early release pipeline, we do not want to output aggregated
        # power sector or carbon accounting data because the plant-level data is
        # incomplete (analysis of 2024 data revealed that the EIa-923 generation fuel
        # table is missing about 6-7% of records representing about 2% of the total
        # generation and fuel).
        if year <= latest_validated_year:
            # 18. Shape fleet-level data
            ################################################################################
            logger.info("18. Assigning hourly profiles to monthly EIA-923 data")
            # Aggregate EIA data to BA/fuel/month, then assign hourly profile per BA/fuel
            monthly_eia_fleet_data = impute_hourly_profiles.aggregate_eia_data_to_fleet(
                monthly_eia_data_to_shape, plant_attributes, primary_fuel_table, year
            )
            # the fleet/power-sector product stays on the ba's own local calendar,
            # regardless of the timezone of the individual plants that make it up
            monthly_eia_fleet_data = monthly_eia_fleet_data.merge(
                ba_native_timezone, how="left", on="ba_code", validate="m:1"
            )
            shaped_eia_fleet_data = (
                impute_hourly_profiles.shape_monthly_eia_data_as_hourly(
                    monthly_eia_fleet_data,
                    hourly_profiles,
                    year,
                    fuel_category_col_for_shaping="fuel_category_for_shaping",
                )
            )
            del hourly_profiles
            gc.collect()

            output_data.output_data_quality_metrics(
                validation.hourly_profile_source_metric(
                    cems,
                    partial_cems_subplant,
                    partial_cems_plant,
                    shaped_eia_fleet_data,
                    plant_attributes,
                ),
                "hourly_profile_method",
                path_prefix,
                args.skip_outputs,
            )

            # validate that the shaping did not alter data at the monthly level
            validation.validate_shaped_totals(
                shaped_eia_fleet_data,
                monthly_eia_fleet_data,
                year,
                group_keys=["ba_code", "fuel_category"],
            )
            del monthly_eia_fleet_data

            del eia923_allocated
            gc.collect()
            # group shaped data by fleet, since the fuel category used for shaping might
            # not match the fuel category for fleet aggregation. Storage data stays
            # blank for fleets without any
            fleet_groups = shaped_eia_fleet_data.groupby(
                [
                    "ba_code",
                    "fuel_category",
                    "datetime_utc",
                    "report_date",
                ],
                dropna=False,
                sort=False,
            )
            shaped_eia_fleet_data = fleet_groups[DATA_COLUMNS].sum().reset_index()
            shaped_eia_fleet_data[STORAGE_DATA_COLUMNS] = (
                fleet_groups[STORAGE_DATA_COLUMNS]
                .sum(min_count=1)
                .reset_index(drop=True)
            )
            del fleet_groups

            # 19. Combine plant-level data from all sources
            ################################################################################
            logger.info("19. Combining hourly CEMS data")
            # Because EIA data is already aggregated to the fleet level, at this point, we
            # only want to combine CEMS data together. We pass a blank dataframe as the
            # EIA data
            validation.ensure_non_overlapping_data_from_all_sources(
                cems,
                partial_cems_subplant,
                partial_cems_plant,
                eia_data=pd.DataFrame(
                    columns=[
                        "plant_id_eia",
                        "subplant_id",
                        "report_date",
                        "datetime_utc",
                    ]
                ),
            )
            combined_cems_subplant_data = helpers.combine_subplant_data(
                cems,
                partial_cems_subplant,
                partial_cems_plant,
                eia_data=pd.DataFrame(
                    columns=[
                        "plant_id_eia",
                        "subplant_id",
                        "report_date",
                        "datetime_utc",
                    ]
                ),
                resolution="hourly",
            )
            # free memory back to python
            del (
                cems,
                partial_cems_subplant,
                partial_cems_plant,
            )
            gc.collect()
            # ensure complete timeseries
            combined_cems_subplant_data = data_cleaning.complete_hourly_timeseries(
                combined_cems_subplant_data,
                year,
                group_cols=["plant_id_eia", "subplant_id"],
                columns_to_fill_with_zero=DATA_COLUMNS,
            )
            validation.validate_unique_datetimes(
                year,
                df=combined_cems_subplant_data,
                df_name="combined_plant_data",
                keys=["plant_id_eia", "subplant_id"],
            )

            # 20. Aggregate CEMS data to fleet and write power sector results
            ################################################################################
            logger.info(
                "20. Creating and exporting hourly, fleet-level power sector results"
            )
            # aggregate CEMS data to the fleet level
            cems_fleet_data = data_cleaning.aggregate_subplant_data_to_fleet(
                combined_cems_subplant_data, plant_attributes, primary_fuel_table, year
            )
            del combined_cems_subplant_data
            del plant_attributes
            del primary_fuel_table
            gc.collect()

            # combine fleet-level CEMS data and EIA data into a single df and group
            # fleets together
            combined_fleet_data = pd.concat(
                [cems_fleet_data, shaped_eia_fleet_data], axis=0, copy=False
            )
            del cems_fleet_data
            del shaped_eia_fleet_data
            gc.collect()
            # storage data is only in the shaped EIA data, and stays blank for fleets
            # without any
            fleet_groups = combined_fleet_data.groupby(
                ["ba_code", "fuel_category", "datetime_utc", "report_date"],
                dropna=False,
            )
            combined_fleet_data = fleet_groups[DATA_COLUMNS].sum().reset_index()
            combined_fleet_data[STORAGE_DATA_COLUMNS] = (
                fleet_groups[STORAGE_DATA_COLUMNS]
                .sum(min_count=1)
                .reset_index(drop=True)
            )
            del fleet_groups

            # a ba can span more than one plant timezone, so summing plants that were each
            # completed onto their own local year can span the union of two local years.
            # filter down to each ba's own native local year
            combined_fleet_data = data_cleaning.filter_to_ba_local_year(
                combined_fleet_data, year
            )

            # Output final data: per-ba and national hourly generation and rate
            output_data.write_power_sector_results(
                combined_fleet_data,
                year,
                path_prefix,
                args.skip_outputs,
                include_hourly=True,
                include_monthly=False,
                include_annual=False,
            )

            # 21. Calculate consumption-based emissions and write carbon accounting results
            ################################################################################
            logger.info("21. Calculating and exporting consumption-based results")
            hourly_consumed_calc = consumed.HourlyConsumed(
                outputs_folder(f"{path_prefix}/eia930/"),
                path_prefix,
                year,
                skip_outputs=args.skip_outputs,
            )
            hourly_consumed_calc.run()
            hourly_consumed_calc.output_results()


if __name__ == "__main__":
    import sys

    main(sys.argv[1:])
