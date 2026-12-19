import pandas as pd
import numpy as np
from itertools import product

import pudl.analysis.allocate_gen_fuel as allocate_gen_fuel

import oge.load_data as load_data
import oge.validation as validation
import oge.emissions as emissions
import oge.energy_storage as energy_storage
from oge.constants import CLEAN_FUELS, earliest_data_year
from oge.column_checks import (
    get_dtypes,
    apply_dtypes,
    DATA_COLUMNS,
    STORAGE_DATA_COLUMNS,
)
from oge.filepaths import reference_table_folder, outputs_folder
from oge.helpers import (
    flag_missing_hg,
    remove_incomplete_hg,
    create_plant_ba_table,
    add_subplant_ids_to_df,
    assign_fleet_to_subplant_data,
    create_local_year_timestamps,
)
from oge.logging_util import get_logger

logger = get_logger(__name__)


def clean_eia923(
    year: int,
    calculate_nox_emissions: bool = True,
    calculate_so2_emissions: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """This is the coordinating function for cleaning and allocating generation and
    fuel data in EIA-923.

    Args:
        year (int): year to consider.
        calculate_nox_emissions (bool, optional): whether or not clculate NOx emission
            from fuel consumption. Defaults to True.
        calculate_so2_emissions (bool, optional): whether or not clculate So2 emission
            from fuel consumption. Defaults to True.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
            the first data frame has the generation, fuel alocated and GHG emissions
            data, and only NOX and SO2 emissions if requested. The second data frame is
            the primary fuel table. The third data frame has subplant-specific emission
            factors, which is used for filling missing emissions data in CEMS later in
            the pipeline. The fourth data frame has EIA-923 generation and fuel by
            subplant-month and energy source. Finally, the fifth data frame has the
            electric allocation factor of each subplant-month and energy source, which
            is used to adjust CEMS data for CHP later in the pipeline.
    """
    # Allocate fuel and generation across each generator-pm-energy source
    gf = load_data.load_pudl_table("out_eia923__monthly_generation_fuel_combined", year)
    bf = load_data.load_pudl_table("out_eia923__monthly_boiler_fuel", year)
    gen = load_data.load_pudl_table("out_eia923__monthly_generation", year)
    gens = load_data.load_pudl_table("out_eia__yearly_generators", year)
    bga = load_data.load_pudl_table("core_eia860__assn_boiler_generator", year)

    # NOTE: As of 12/7/2024, there is a bug in the pudl data where incorrect generators
    # are getting introduced.
    # See: https://github.com/catalyst-cooperative/pudl/issues/3987
    # To fix this, we need to filter `gens` to remove data with a missing
    # "data_maturity" column
    # (As of 11/27/25) this is no longer needed, since these generators should be filtered out
    # in the cleaning proces
    # gens = gens[~gens["data_maturity"].isna()]

    gf, bf, gen, bga, gens = allocate_gen_fuel.select_input_data(
        gf=gf, bf=bf, gen=gen, bga=bga, gens=gens
    )
    gen_fuel_allocated = allocate_gen_fuel.allocate_gen_fuel_by_generator_energy_source(
        gf,
        bf,
        gen,
        bga,
        gens,
        freq="MS",
    )
    # NOTE: instead of running this in pudl, we can load the data directly from pudl.
    # however, we have some changes to this code in the oge_dev
    """
    gen_fuel_allocated = load_data.load_pudl_table(
        "out_eia923__monthly_generation_fuel_by_generator_energy_source", year
    )
    """

    # Remove plant/generator combinations not in EIA-860.
    # This situation can occur because some generators present in the allocated EIA-923
    # data are filtered out of EIA-860 based on their operational status codes (e.g.,
    # 'CN', 'IP', 'P', 'L'). These codes are excluded from the EIA-860 generator list
    # used for subplant assignments. As a result, plant/generator pairs may exist in
    # the allocated EIA-923 data but not in EIA-860, so we remove them here to ensure
    # consistency.
    to_remove = set(
        gen_fuel_allocated[["plant_id_eia", "generator_id"]]
        .drop_duplicates()
        .apply(tuple, axis=1)
    ).difference(
        set(
            load_data.load_complete_eia_generators_for_subplants()[
                ["plant_id_eia", "generator_id"]
            ]
            .drop_duplicates()
            .apply(tuple, axis=1)
        )
    )
    if len(to_remove) > 0:
        # Check that we are not removing any generators with non-zero generation or
        # fuel consumption
        for p, g in to_remove:
            gen_fuel_allocated_to_remove = gen_fuel_allocated[
                (
                    (gen_fuel_allocated["plant_id_eia"] == p)
                    & (gen_fuel_allocated["generator_id"] == g)
                )
            ]
            if (gen_fuel_allocated_to_remove["net_generation_mwh"] > 0).any() or (
                gen_fuel_allocated_to_remove["fuel_consumed_mmbtu"] > 0
            ).any():
                continue
            else:
                logger.warning(
                    f"Removing ({p},{g}) not in EIA-860 with zero generation and fuel "
                    "consumption"
                )
                gen_fuel_allocated = gen_fuel_allocated[
                    ~(
                        (gen_fuel_allocated["plant_id_eia"] == p)
                        & (gen_fuel_allocated["generator_id"] == g)
                    )
                ]

    # drop bad data where there is negative fuel consumption
    # NOTE(greg) this is in response to a specific issue with the input data for
    # plant 10613 in May 2022, where the data is reported incorrectly in the source
    # data from EIA. EIA has been notified to fix this as of 12/15/2023
    for column in ["fuel_consumed_mmbtu", "fuel_consumed_for_electricity_mmbtu"]:
        bad_fuel_data = gen_fuel_allocated[gen_fuel_allocated[column] < 0]
        if len(bad_fuel_data) > 0:
            logger.warning("Bad input fuel data detected for the following generators:")
            logger.warning(
                bad_fuel_data[
                    [
                        "report_date",
                        "plant_id_eia",
                        "generator_id",
                        "energy_source_code",
                        "prime_mover_code",
                        column,
                    ]
                ]
                .merge(
                    create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                    how="left",
                    on="plant_id_eia",
                    validate="m:1",
                )
                .to_string()
            )
            logger.warning("These values will be treated as missing values")
            gen_fuel_allocated.loc[gen_fuel_allocated[column] < 0, column] = np.NaN

    # test to make sure allocated totals match input totals
    validation.check_allocated_gf_matches_input_gf(year, gen_fuel_allocated)

    # remove the generation and fuel that EIA-923 reports twice for plant 6559 in 2025
    gen_fuel_allocated = remove_double_counted_data_for_plant_6559(
        gen_fuel_allocated, year
    )

    # remove Elwood Energy's (55199) 2025 data, which EIA-923 reports for turbines that
    # EIA-860 splits across two plants, so that both plants use their CEMS data
    gen_fuel_allocated = remove_eia923_data_for_plant_55199(gen_fuel_allocated, year)

    # manually update energy source code when OTH
    gen_fuel_allocated = update_energy_source_codes(gen_fuel_allocated, year)

    # round all values to the nearest tenth of a unit
    gen_fuel_allocated.loc[
        :,
        [
            "net_generation_mwh",
            "fuel_consumed_mmbtu",
            "fuel_consumed_for_electricity_mmbtu",
        ],
    ] = gen_fuel_allocated.loc[
        :,
        [
            "net_generation_mwh",
            "fuel_consumed_mmbtu",
            "fuel_consumed_for_electricity_mmbtu",
        ],
    ].round(1)

    validation.test_for_missing_energy_source_code(gen_fuel_allocated)
    validation.test_for_negative_values(gen_fuel_allocated, year)

    # create a table that identifies the primary fuel of each generator and plant
    primary_fuel_table = create_primary_fuel_table(gen_fuel_allocated, year)

    # calculate co2 emissions for each generator-fuel based on allocated fuel
    # consumption
    gen_fuel_allocated = emissions.calculate_ghg_emissions_from_fuel_consumption(
        df=gen_fuel_allocated,
        year=year,
        include_co2=True,
        include_ch4=True,
        include_n2o=True,
    )

    # Calculate NOx and SO2 emissions
    if calculate_nox_emissions:
        gen_fuel_allocated = emissions.calculate_nox_from_fuel_consumption(
            gen_fuel_allocated, year
        )
    if calculate_so2_emissions:
        gen_fuel_allocated = emissions.calculate_so2_from_fuel_consumption(
            gen_fuel_allocated, year
        )

    # adjust total emissions for biomass
    gen_fuel_allocated = emissions.adjust_emissions_for_biomass(gen_fuel_allocated)

    # adjust emissions for CHP
    logger.info("Adding subplant_id to gen_fuel_allocated for CHP adjustment")
    gen_fuel_allocated = add_subplant_ids_to_df(
        gen_fuel_allocated,
        year,
        plant_part_to_map="generator_id",
        how_merge="left",
        validate_merge="m:1",
    )
    electric_allocation_factors = emissions.calculate_electric_allocation_factor(
        gen_fuel_allocated
    )
    gen_fuel_allocated = emissions.adjust_fuel_and_emissions_for_chp(
        gen_fuel_allocated, electric_allocation_factors
    )

    gen_fuel_allocated = emissions.calculate_co2e_mass(
        gen_fuel_allocated, year, gwp_horizon=100, ar5_climate_carbon_feedback=True
    )

    # set emissions to zero for resources that do not have any emissions, so that the
    # remaining missing values represent data that is actually missing
    gen_fuel_allocated = fill_emissions_for_non_emitting_resources(gen_fuel_allocated)

    validation.test_emissions_adjustments(gen_fuel_allocated, year)

    # calculate weighted emission factors for each subplant-month
    subplant_emission_factors = calculate_subplant_efs(gen_fuel_allocated)

    # before aggregating, output a table of allocated fuels for each subplant (for GRETA)
    subplant_923 = (
        gen_fuel_allocated.groupby(
            by=["plant_id_eia", "subplant_id", "report_date", "energy_source_code"]
        )[["net_generation_mwh", "fuel_consumed_mmbtu"]]
        .sum(min_count=1)
        .reset_index()
    )
    subplant_923 = validation.identify_reporting_frequency(subplant_923, year)

    # aggregate the allocated data to the generator level
    gen_fuel_allocated = (
        gen_fuel_allocated.groupby(by=["report_date", "plant_id_eia", "generator_id"])[
            DATA_COLUMNS
        ]
        .sum(min_count=1)
        .reset_index()
        .pipe(apply_dtypes)
    )

    # remove any generators that do not report any generation or fuel data in any month
    gen_fuel_allocated = remove_generators_without_data(gen_fuel_allocated)

    # remove any plants that we don't want in the data
    gen_fuel_allocated = remove_plants(
        gen_fuel_allocated,
        year,
        non_grid_connected=True,
        remove_steam_only=False,
        distribution_connected_plants=False,
    )

    # round all values to the nearest tenth of a unit
    gen_fuel_allocated.loc[:, DATA_COLUMNS] = gen_fuel_allocated.loc[
        :, DATA_COLUMNS
    ].round(1)

    # map subplant ids to the data
    logger.info("Adding subplant_id to gen_fuel_allocated")
    gen_fuel_allocated = add_subplant_ids_to_df(
        gen_fuel_allocated,
        year,
        plant_part_to_map="generator_id",
        how_merge="left",
        validate_merge="m:1",
    )

    # add the cleaned prime mover code to the data
    gen_pm = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year,
        columns=["plant_id_eia", "generator_id", "prime_mover_code"],
    )
    gen_fuel_allocated = gen_fuel_allocated.merge(
        gen_pm, how="left", on=["plant_id_eia", "generator_id"], validate="m:1"
    )

    gen_fuel_allocated = apply_dtypes(gen_fuel_allocated)
    primary_fuel_table = apply_dtypes(primary_fuel_table)

    # run validation checks on EIA-923 data
    validation.test_for_negative_values(gen_fuel_allocated, year)

    return (
        gen_fuel_allocated,
        primary_fuel_table,
        subplant_emission_factors,
        subplant_923,
        electric_allocation_factors,
    )


def remove_double_counted_data_for_plant_6559(
    gen_fuel_allocated: pd.DataFrame, year: int
) -> pd.DataFrame:
    """Removes the generation and fuel allocated to generator GT8 of plant 6559 in 2025,
    which EIA-923 reports twice.

    In the 2025 EIA-923 generation and fuel table, plant 6559 reports a GT/NG row
    (886,676 MWh; 6,657,791 MMBtu) that is about the sum of its CT/NG and CA/NG rows
    (884,941 MWh; 6,665,813 MMBtu). Those rows match the generator and boiler fuel
    tables, so the plant's other generators already account for its total, while the
    GT/NG row is allocated to GT8, the plant's only GT generator, which is on standby.
    The data allocated to GT8 is therefore removed rather than redistributed to the
    other generators, which would keep the plant's total double counted.

    The correction is only applied while GT8's allocated data still matches the values
    above. Otherwise, a warning is logged, since EIA may have corrected the data and
    this function can be removed.

    Args:
        gen_fuel_allocated (pd.DataFrame): allocated generation and fuel data by
            generator and energy source.
        year (int): the year of the data.

    Returns:
        pd.DataFrame: `gen_fuel_allocated` without GT8's data in 2025.
    """
    # NOTE: (2026-12-10) temporary correction for an error in the 2025 Final EIA-923
    # data, which EIA has been notified of. Remove once EIA publishes corrected data.
    if year != 2025:
        return gen_fuel_allocated

    is_gt8 = (gen_fuel_allocated["plant_id_eia"] == 6559) & (
        gen_fuel_allocated["generator_id"] == "GT8"
    )
    gt8_generation = gen_fuel_allocated.loc[is_gt8, "net_generation_mwh"].sum(
        min_count=1
    )
    gt8_fuel = gen_fuel_allocated.loc[is_gt8, "fuel_consumed_mmbtu"].sum(min_count=1)

    # only remove the data while it still matches the double-counted values, so
    # missing data (e.g. if EIA removes the row) is not removed either
    still_double_counted = (
        not pd.isna(gt8_generation)
        and not pd.isna(gt8_fuel)
        and np.isclose(gt8_generation, 886_676, atol=1)
        and np.isclose(gt8_fuel, 6_657_791, atol=1)
    )
    if not still_double_counted:
        logger.warning(
            "The 2025 EIA-923 data allocated to generator GT8 of plant 6559 "
            f"({gt8_generation} MWh; {gt8_fuel} MMBtu) no longer matches the values "
            "that double count the plant's generation and fuel (886,676 MWh; "
            "6,657,791 MMBtu). EIA may have corrected the data, so it was not changed, "
            "and `remove_double_counted_data_for_plant_6559` may no longer be needed."
        )
        return gen_fuel_allocated

    logger.info(
        "Removing 2025 EIA-923 generation and fuel allocated to generator GT8 of plant "
        "6559, which double counts the plant's generation and fuel"
    )
    return gen_fuel_allocated[~is_gt8]


def remove_eia923_data_for_plant_55199(
    gen_fuel_allocated: pd.DataFrame, year: int
) -> pd.DataFrame:
    """Removes the 2025 EIA-923 generation and fuel of Elwood Energy (plant 55199), so
    that its turbines' net generation is calculated from their CEMS data.

    EIA-860 2025 moved six of Elwood Energy's nine gas turbines (GT1-GT4, GT8 and GT9)
    to a new plant, MPH Elwood (69979), while EPA still reports all nine CEMS units
    under facility 55199. EIA-923 2025 reports the output of all nine turbines under
    55199 (191,685 MWh; 2,542,216 MMBtu) and nothing under 69979, so the allocation
    assigns all of it to 55199's three remaining generators (GT5-GT7). Combined with
    the CEMS data of all nine turbines, this roughly doubles the two plants' net
    generation. The reported totals are correct but can't be split between the two
    plants, so they are removed, and the CEMS data of both plants is converted to net
    generation using the fleet gross-to-net ratio.

    The split in EIA-860 2025 may itself be an error: the December 2025 EIA-860M still
    reports all nine turbines at 55199, and 69979 first reports to EIA-923 in March
    2026. If EIA moves the six turbines back to 55199 in EIA-860 2025, the allocation
    spreads the same totals across all nine generators and this correction is no
    longer needed.

    The correction is only applied while 55199's allocated data still matches the
    values above, is allocated only to GT5-GT7, and 69979 has no allocated data.
    Otherwise, the data is kept and a warning is logged that says which upstream fix
    the data suggests:
    - EIA-923 reports data for 69979: this function is no longer needed.
    - 55199's data is allocated to more generators than GT5-GT7, which means EIA-860
      moved turbines back to 55199: this function is no longer needed, and the 2025
      crosswalk rows mapping CEMS units to 69979 should start in 2026.
    - 55199's totals changed in some other way: the data should be checked.

    Args:
        gen_fuel_allocated (pd.DataFrame): allocated generation and fuel data by
            generator and energy source.
        year (int): the year of the data.

    Returns:
        pd.DataFrame: `gen_fuel_allocated` without plant 55199's data in 2025.
    """
    # NOTE: (2026-12-19) temporary correction for EIA-923 2025 reporting all of Elwood
    # Energy's generation under 55199 while EIA-860 2025 splits the plant, which EIA
    # has been asked about. See https://github.com/cornerstone-data/egrid/issues/13.
    # Remove if EIA revises either EIA-860 or EIA-923 so that they agree. We are also
    # looking into correcting this upstream in PUDL; once PUDL makes the two consistent,
    # this function is no longer needed, and the warnings below say whether the 2025
    # crosswalk rows mapping CEMS units to 69979 should then start in 2026.
    if year != 2025:
        return gen_fuel_allocated

    is_55199 = gen_fuel_allocated["plant_id_eia"] == 55199
    generation = gen_fuel_allocated.loc[is_55199, "net_generation_mwh"].sum(min_count=1)
    fuel = gen_fuel_allocated.loc[is_55199, "fuel_consumed_mmbtu"].sum(min_count=1)
    generators = set(gen_fuel_allocated.loc[is_55199, "generator_id"])
    remaining_generators = {"GT5", "GT6", "GT7"}
    reports_69979 = (gen_fuel_allocated["plant_id_eia"] == 69979).any()
    matches_combined_totals = (
        not pd.isna(generation)
        and not pd.isna(fuel)
        and np.isclose(generation, 191_685, atol=1)
        and np.isclose(fuel, 2_542_216, atol=1)
    )

    # if EIA-923 now reports the moved turbines under 69979, the two plants' EIA-923
    # data match the EIA-860 split and the CEMS mapping, so nothing needs removing
    if reports_69979:
        logger.warning(
            "EIA-923 now reports 2025 data for plant 69979 (MPH Elwood), so it no "
            "longer combines all of Elwood Energy's turbines under plant 55199. The "
            "data was not changed, and `remove_eia923_data_for_plant_55199` is no "
            "longer needed and can be removed."
        )
        return gen_fuel_allocated

    # if 55199's data is allocated to more generators than the three that EIA-860
    # 2025 keeps at 55199, EIA-860 has moved turbines back to 55199, so its data
    # matches its generators again, but the CEMS units mapped to 69979 no longer do
    if not generators <= remaining_generators:
        logger.warning(
            "The 2025 EIA-923 data of plant 55199 is now allocated to generators "
            f"{sorted(generators)}, not only {sorted(remaining_generators)}, so EIA-860 "
            "appears to report Elwood Energy's turbines at 55199 again. The data was "
            "not changed, and `remove_eia923_data_for_plant_55199` is no longer needed "
            "and can be removed. The 2025 rows mapping CEMS units 55199/1-4, 8 and 9 "
            "to plant 69979 in `epa_eia_crosswalk_manual.csv` should also start in "
            "2026 instead."
        )
        return gen_fuel_allocated

    # if 55199's totals changed in some other way, the data needs to be checked
    # before deciding whether this correction still applies
    if not matches_combined_totals:
        logger.warning(
            f"The 2025 EIA-923 data of plant 55199 ({generation} MWh; {fuel} MMBtu) "
            "no longer matches the totals that combine all of Elwood Energy's turbines "
            "(191,685 MWh; 2,542,216 MMBtu). EIA may have revised the data, so it was "
            "not changed. Check whether `remove_eia923_data_for_plant_55199` is still "
            "needed."
        )
        return gen_fuel_allocated

    logger.info(
        "Removing 2025 EIA-923 generation and fuel of plant 55199, which also covers "
        "the turbines that EIA-860 moved to plant 69979"
    )
    return gen_fuel_allocated[~is_55199]


def remove_generators_without_data(gen_fuel_allocated: pd.DataFrame) -> pd.DataFrame:
    """Removes generators that do not report generation or fuel data in any month.

    Generators that report generation or fuel data in some months but not others are
    kept, and their missing values are left missing.

    Args:
        gen_fuel_allocated (pd.DataFrame): allocated generation and fuel data by
            generator-month.

    Returns:
        pd.DataFrame: `gen_fuel_allocated` without generators that do not report any
            generation or fuel data.
    """
    reported_data_columns = [
        "net_generation_mwh",
        "fuel_consumed_mmbtu",
        "fuel_consumed_for_electricity_mmbtu",
    ]
    generator_has_data = (
        gen_fuel_allocated[reported_data_columns]
        .notna()
        .any(axis=1)
        .groupby(
            [gen_fuel_allocated["plant_id_eia"], gen_fuel_allocated["generator_id"]],
            dropna=False,
        )
        .transform("any")
    )
    generators_without_data = gen_fuel_allocated.loc[
        ~generator_has_data, ["plant_id_eia", "generator_id"]
    ].drop_duplicates()
    if len(generators_without_data) > 0:
        logger.info(
            f"Removing {len(generators_without_data)} generators that do not report any "
            "generation or fuel data in EIA-923:\n"
            + validation.limit_error_output_df(generators_without_data).to_string()
        )

    return gen_fuel_allocated[generator_has_data]


def fill_emissions_for_non_emitting_resources(
    gen_fuel_allocated: pd.DataFrame,
) -> pd.DataFrame:
    """Sets missing emissions to zero for resources that do not have any emissions.

    Emissions are not calculated for some resources, which leaves them missing rather
    than zero. Where fuel consumption data is reported, missing emissions are set to
    zero for:

    - resources with an energy source code in `CLEAN_FUELS` (e.g. solar, wind, and
      hydro), which do not have any direct emissions.
    - resources that did not consume any fuel.

    Emissions that are missing for any other reason, or for records where no fuel
    consumption data was reported, are left missing.

    Args:
        gen_fuel_allocated (pd.DataFrame): allocated generation and fuel data with
            `energy_source_code`, `fuel_consumed_mmbtu`, and emissions columns.

    Returns:
        pd.DataFrame: `gen_fuel_allocated` with missing emissions set to zero for
            resources that do not have any emissions.
    """
    emissions_columns = [
        column
        for column in DATA_COLUMNS
        if "_mass_" in column and column in gen_fuel_allocated.columns
    ]
    has_no_emissions = gen_fuel_allocated["fuel_consumed_mmbtu"].notna() & (
        gen_fuel_allocated["energy_source_code"].isin(CLEAN_FUELS)
        | (gen_fuel_allocated["fuel_consumed_mmbtu"] == 0)
    )
    gen_fuel_allocated.loc[has_no_emissions, emissions_columns] = (
        gen_fuel_allocated.loc[has_no_emissions, emissions_columns].fillna(0)
    )

    return gen_fuel_allocated


def update_energy_source_codes(df, year):
    """Manually update fuel source codes."""
    # load the table of updated fuel types
    updated_esc = pd.read_csv(
        reference_table_folder("updated_oth_energy_source_codes.csv")
    )

    for index, row in updated_esc.iterrows():
        plant_id = row["plant_id_eia"]
        updated_code = row["updated_energy_source_code"]
        df.loc[
            (df["plant_id_eia"] == plant_id) & (df["energy_source_code"] == "OTH"),
            "energy_source_code",
        ] = updated_code

    # print warning if any plants are still other and have nonzero fuel consumption
    plants_with_other_fuel = df[
        (df["energy_source_code"] == "OTH") & (df["fuel_consumed_mmbtu"] > 0)
    ]
    if len(plants_with_other_fuel) > 0:
        id2ba = (
            create_plant_ba_table(year).set_index("plant_id_eia")["ba_code"].to_dict()
        )
        plants_to_check = {
            i: id2ba[i] for i in plants_with_other_fuel["plant_id_eia"].unique()
        }
        logger.warning(
            f"""
            After cleaning energy source codes, some fuel consumption is still 
            associated with an 'OTH' fuel type. This will lead to incorrect emissions 
            calculations. Check the following plants: {plants_to_check}. Assign a fuel 
            type in `data_cleaning.update_energy_source_codes`"""
        )

    return df


def create_primary_fuel_table(
    gen_fuel_allocated: pd.DataFrame, year: int
) -> pd.DataFrame:
    """Identifies the primary fuel for each generator and plant. Generator primary fuel
    is identified based on the energy source code with the highest allocated fuel
    consumption for electricity, then the "energy source code 1" identified in EIA-860.
    Plant primary fuel is based on the most-consumed fuel at a plant based on allocated
    heat input.

    Args:
        gen_fuel_allocated (pd.DataFrame): data frame of generation and fuel allocated.
        year (int): year under consideration.

    Returns:
        pd.DataFrame: the primary fuel table.
    """
    logger.info("Creating Primary Fuel Table")
    # add subplant ids so that we can create subplant-specific primary fuels
    logger.info("Adding subplant_id to gen_fuel_allocated for primary_fuel_table")
    gen_fuel_allocated = add_subplant_ids_to_df(
        gen_fuel_allocated,
        year,
        plant_part_to_map="generator_id",
        how_merge="left",
        validate_merge="m:1",
    )

    # add generators for any subplants that report to CEMS but are missing from the
    # EIA-923 data (e.g. retired or under construction units that still report to CEMS)
    # so that every CEMS subplant is assigned a primary fuel
    gen_fuel_allocated = add_generators_for_missing_cems_subplants(
        gen_fuel_allocated, year
    )

    # flag and remove any missing ESCs
    gen_fuel_allocated = validation.test_for_missing_energy_source_code(
        gen_fuel_allocated, drop_missing=True
    )

    # get a table of primary energy source codes by generator
    # this will be used in `calculate_aggregated_primary_fuel()` to determine the
    # mode of energy source codes by plant
    gen_primary_fuel = identify_generator_primary_fuel(gen_fuel_allocated, year)

    # calculate the subplant primary fuel
    subplant_primary_fuel = calculate_aggregated_primary_fuel(
        gen_fuel_allocated,
        gen_primary_fuel,
        "subplant",
        year,
    )
    primary_fuel_table = gen_primary_fuel.merge(
        subplant_primary_fuel,
        how="outer",
        on=["plant_id_eia", "subplant_id"],
        validate="many_to_one",
    )

    plant_primary_fuel = calculate_aggregated_primary_fuel(
        gen_fuel_allocated, gen_primary_fuel, "plant", year
    )

    validation.flag_possible_primary_fuel_mismatches(plant_primary_fuel, year)

    # merge the plant primary fuel into the gen primary fuel
    primary_fuel_table = primary_fuel_table.merge(
        plant_primary_fuel,
        how="outer",
        on="plant_id_eia",
        validate="many_to_one",
    )
    # load manual manual assignment of primary fuel
    # TODO: temporary fix. Need to be removed when EIA adds missing generators at
    # plants listed in file
    primary_fuel_manual = pd.read_csv(
        reference_table_folder("temporary_primary_fuel_manual.csv")
    )
    primary_fuel_manual = primary_fuel_manual[primary_fuel_manual["year"] == year]

    # Drop columns from manual table in-place before concatenation
    primary_fuel_manual.drop(columns=["year", "notes"], inplace=True)

    # Only concatenate if primary_fuel_manual is not empty
    if not primary_fuel_manual.empty:
        primary_fuel_table = pd.concat(
            [primary_fuel_table, primary_fuel_manual],
            axis=0,
            ignore_index=True,
            copy=False,
        ).sort_values(by=["plant_id_eia", "subplant_id"])
    else:
        primary_fuel_table = primary_fuel_table.sort_values(
            by=["plant_id_eia", "subplant_id"]
        )

    # identify whether each storage subplant and plant is standalone, co-located, or
    # hybrid
    primary_fuel_table = energy_storage.identify_energy_storage_categories(
        primary_fuel_table, year
    )

    return primary_fuel_table


def identify_generator_primary_fuel(
    gen_fuel_allocated: pd.DataFrame, year: int
) -> pd.DataFrame:
    """Identifies the primary energy source code for each generator.

    This is the generator-level counterpart of `calculate_aggregated_primary_fuel()`,
    which identifies the primary fuel of each subplant and plant. The primary fuel is
    the energy source code with the highest allocated fuel consumption for
    electricity, consistent with the subplant and plant primary fuel. Ties are broken
    using the generator's `energy_source_code_1` from EIA-860, then alphabetically
    so that the result is deterministic. Ties are common
    for generators that don't consume any fuel themselves but list multiple energy
    source codes, such as combined cycle steam turbines (whose fuel is reported for the
    combustion turbines). Without the tiebreaker, these generators could be assigned an
    arbitrary energy source code (e.g. SUN instead of NG for an integrated solar
    combined cycle steam turbine).

    Args:
        gen_fuel_allocated (pd.DataFrame): allocated fuel data by generator and energy
            source code, with `subplant_id` assigned.
        year (int): the data year, used to load `energy_source_code_1` from EIA-860.

    Returns:
        pd.DataFrame: one row per generator with `plant_id_eia`, `subplant_id`,
            `generator_id`, and `energy_source_code`.
    """
    gen_keys = ["plant_id_eia", "subplant_id", "generator_id"]

    # sum the fuel consumption by ESC within each generator.
    # NOTE: min_count is intentionally omitted so that missing fuel consumption is
    # treated as zero when ranking each generator's ESCs
    gen_primary_fuel = (
        gen_fuel_allocated.groupby(gen_keys + ["energy_source_code"], dropna=False)[
            "fuel_consumed_for_electricity_mmbtu"
        ]
        .sum()
        .reset_index()
    )

    # flag which ESC matches energy_source_code_1 to use as a tiebreaker
    gen_esc_1 = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year,
        columns=["plant_id_eia", "generator_id", "energy_source_code_1"],
    ).drop_duplicates(subset=["plant_id_eia", "generator_id"])
    gen_primary_fuel = gen_primary_fuel.merge(
        gen_esc_1, how="left", on=["plant_id_eia", "generator_id"], validate="m:1"
    )
    gen_primary_fuel["matches_esc_1"] = (
        gen_primary_fuel["energy_source_code"]
        == gen_primary_fuel["energy_source_code_1"]
    ).fillna(False)

    # only keep the ESC associated with the highest fuel consumption for each gen,
    # breaking ties with energy_source_code_1, then alphabetically
    gen_primary_fuel = gen_primary_fuel.sort_values(
        by=gen_keys
        + [
            "fuel_consumed_for_electricity_mmbtu",
            "matches_esc_1",
            "energy_source_code",
        ],
        ascending=[True, True, True, True, True, False],
        kind="stable",
    ).drop_duplicates(subset=gen_keys, keep="last")[gen_keys + ["energy_source_code"]]

    return gen_primary_fuel


def calculate_aggregated_primary_fuel(
    gen_fuel_allocated: pd.DataFrame,
    gen_primary_fuel: pd.DataFrame,
    agg_level: str,
    year: int,
) -> pd.DataFrame:
    """Calculates the primary fuel and primary prime mover for each subplant or plant.

    The primary fuel is assigned using a hierarchy of methods: fuel consumed for
    electricity, then nameplate capacity, then net generation, then the most common
    generator fuel. The primary prime mover is the prime mover code with the most
    nameplate capacity among generators whose primary energy source code matches the
    primary fuel, and is used to identify energy storage resources. If no generators
    match the primary fuel, the prime mover with the most capacity across all
    generators is used instead.

    Args:
        gen_fuel_allocated (pd.DataFrame): allocated fuel, generation, and emissions
            data by generator.
        gen_primary_fuel (pd.DataFrame): primary energy source code for each generator.
        agg_level (str): level to aggregate to, either "plant" or "subplant".
        year (int): the data year.

    Returns:
        pd.DataFrame: one row per subplant or plant with `{agg_level}_primary_fuel`,
            the intermediate `{agg_level}_primary_fuel_from_*` columns, and
            `{agg_level}_primary_prime_mover_code`.

    Raises:
        UserWarning: if `agg_level` is not "plant" or "subplant", or if a primary fuel
            cannot be assigned to every subplant or plant.
    """
    if agg_level == "plant":
        agg_keys = ["plant_id_eia"]
    elif agg_level == "subplant":
        agg_keys = ["plant_id_eia", "subplant_id"]
    else:
        raise UserWarning(
            f"Argument agg_level must be 'plant' or 'subplant', not '{agg_level}'"
        )

    primary_fuel_from_capacity = calculate_capacity_based_primary_attribute(
        gen_fuel_allocated,
        agg_level,
        agg_keys,
        year,
        attribute_col="energy_source_code_1",
    )

    # NOTE: In some rare cases, a plant will have no fuel specified by
    # energy_source_code_1, and will have zero fuel consumption and net generation for
    # all fuel types. When that happens, we simply assign a plant to have the same fuel
    # type as the majority of its generators.
    primary_fuel_from_mode = (
        gen_primary_fuel.groupby(agg_keys, dropna=False)["energy_source_code"]
        .agg(lambda x: pd.Series.mode(x)[0])
        .to_frame()
        .reset_index()
        .rename(columns={"energy_source_code": f"{agg_level}_primary_fuel_from_mode"})
    )

    # create a blank dataframe with all of the plant ids to hold primary fuel data
    agg_primary_fuel = gen_fuel_allocated[agg_keys].drop_duplicates()

    # calculate the total annual fuel consumption, generation, and capacity by fuel type
    #  for each plant
    agg_totals_by_fuel = (
        gen_fuel_allocated.groupby(agg_keys + ["energy_source_code"], dropna=False)[
            ["fuel_consumed_for_electricity_mmbtu", "net_generation_mwh"]
        ]
        .sum()
        .reset_index()
    )

    # we will calculate primary fuel based on the fuel with the most consumption,
    # generation, and capacity
    for source in ["fuel_consumed_for_electricity_mmbtu", "net_generation_mwh"]:
        # only keep values greater than zero so that these can be filled by other
        # methods if non-zero
        primary_fuel_calc = agg_totals_by_fuel[agg_totals_by_fuel[source] > 0]

        # identify the fuel type with the maximum value for each plant
        primary_fuel_calc = primary_fuel_calc[
            primary_fuel_calc.groupby(agg_keys, dropna=False)[source].transform("max")
            == primary_fuel_calc[source]
        ][agg_keys + ["energy_source_code"]]

        # remove duplicate values (if two fuels are both the maximum)
        primary_fuel_calc = primary_fuel_calc.drop_duplicates(
            subset=agg_keys, keep=False
        )
        primary_fuel_calc = primary_fuel_calc.rename(
            columns={"energy_source_code": f"{agg_level}_primary_fuel_from_{source}"}
        )

        # merge the primary fuel into the main table
        agg_primary_fuel = agg_primary_fuel.merge(
            primary_fuel_calc, how="left", on=agg_keys, validate="1:1"
        )

    # merge the primary fuel into the main table
    agg_primary_fuel = agg_primary_fuel.merge(
        primary_fuel_from_capacity, how="outer", on=agg_keys, validate="1:1"
    )

    agg_primary_fuel = agg_primary_fuel.merge(
        primary_fuel_from_mode, how="left", on=agg_keys, validate="1:1"
    )

    # Use the fuel consumption-based primary fuel first, then fill using capacity-based
    # primary fuel, then generation based. Finally, to break all ties, use the energy
    # source code that appears most often for generators of a plant (mode).
    agg_primary_fuel[f"{agg_level}_primary_fuel"] = agg_primary_fuel[
        f"{agg_level}_primary_fuel_from_fuel_consumed_for_electricity_mmbtu"
    ]
    agg_primary_fuel[f"{agg_level}_primary_fuel"] = agg_primary_fuel[
        f"{agg_level}_primary_fuel"
    ].fillna(agg_primary_fuel[f"{agg_level}_primary_fuel_from_capacity_mw"])
    agg_primary_fuel[f"{agg_level}_primary_fuel"] = agg_primary_fuel[
        f"{agg_level}_primary_fuel"
    ].fillna(agg_primary_fuel[f"{agg_level}_primary_fuel_from_net_generation_mwh"])
    agg_primary_fuel[f"{agg_level}_primary_fuel"] = agg_primary_fuel[
        f"{agg_level}_primary_fuel"
    ].fillna(agg_primary_fuel[f"{agg_level}_primary_fuel_from_mode"])

    # sometimes nuclear generators report 0 fuel consumption in EIA-923.
    # To ensure that a nuclear plant does not get assigned a fuel code of
    # a backup generator, we use the nameplate capacity to assign the
    # primary fuel for any plants that contain a nuclear generator
    agg_primary_fuel.loc[
        agg_primary_fuel[f"{agg_level}_primary_fuel_from_capacity_mw"] == "NUC",
        f"{agg_level}_primary_fuel",
    ] = "NUC"

    # check that there are no missing primary fuels
    if len(agg_primary_fuel[agg_primary_fuel[f"{agg_level}_primary_fuel"].isna()]) > 0:
        plants_with_no_primary_fuel = agg_primary_fuel[
            agg_primary_fuel[f"{agg_level}_primary_fuel"].isna()
        ]
        id2ba = (
            create_plant_ba_table(year).set_index("plant_id_eia")["ba_code"].to_dict()
        )
        plants_to_check = {
            i: id2ba[i] for i in plants_with_no_primary_fuel["plant_id_eia"].unique()
        }
        logger.warning(f"Check the following plants: {plants_to_check}")
        raise UserWarning(
            f"{agg_level} primary fuel table contains missing primary fuels.\
            Update method of `create_primary_fuel_table()` to fix"
        )

    # to enable correct energy storage fuel category assignment, we need to add a primary
    # prime_mover_code for each subplant and plant. So that the primary fuel and primary
    # prime mover describe the same generators, only consider generators whose primary
    # energy source code matches the primary fuel
    generators_matching_primary_fuel = gen_primary_fuel.merge(
        agg_primary_fuel[agg_keys + [f"{agg_level}_primary_fuel"]],
        how="left",
        on=agg_keys,
        validate="m:1",
    )
    generators_matching_primary_fuel = generators_matching_primary_fuel.loc[
        generators_matching_primary_fuel["energy_source_code"]
        == generators_matching_primary_fuel[f"{agg_level}_primary_fuel"],
        ["plant_id_eia", "generator_id"],
    ]
    primary_prime_mover_code = calculate_capacity_based_primary_attribute(
        generators_matching_primary_fuel,
        agg_level,
        agg_keys,
        year,
        attribute_col="prime_mover_code",
    )
    agg_primary_fuel = agg_primary_fuel.merge(
        primary_prime_mover_code, how="left", on=agg_keys, validate="1:1"
    )

    # if no generators match the primary fuel (e.g. because the energy source code
    # reported in EIA-923 does not match energy_source_code_1 in EIA-860), fall back to
    # using the prime mover with the most capacity across all generators
    if agg_primary_fuel[f"{agg_level}_primary_prime_mover_code"].isna().any():
        fallback_prime_mover_code = calculate_capacity_based_primary_attribute(
            gen_fuel_allocated,
            agg_level,
            agg_keys,
            year,
            attribute_col="prime_mover_code",
        )
        agg_primary_fuel = agg_primary_fuel.merge(
            fallback_prime_mover_code,
            how="left",
            on=agg_keys,
            validate="1:1",
            suffixes=(None, "_fallback"),
        )
        agg_primary_fuel[f"{agg_level}_primary_prime_mover_code"] = agg_primary_fuel[
            f"{agg_level}_primary_prime_mover_code"
        ].fillna(agg_primary_fuel[f"{agg_level}_primary_prime_mover_code_fallback"])
        agg_primary_fuel = agg_primary_fuel.drop(
            columns=[f"{agg_level}_primary_prime_mover_code_fallback"]
        )

    return agg_primary_fuel


def calculate_capacity_based_primary_attribute(
    gen_fuel_allocated: pd.DataFrame,
    agg_level: str,
    agg_keys: list[str],
    year: int,
    attribute_col: str = "energy_source_code_1",
) -> pd.DataFrame:
    """Identifies the attribute with the most nameplate capacity at each subplant or plant.

    Generator nameplate capacity from the most recent available EIA-860 data (up to
    four years before `year`) is summed by each value of `attribute_col`, and the value
    with the most capacity is chosen. Ties are handled differently for each attribute:

    - "energy_source_code_1": subplants or plants where two fuels tie are excluded, so
      that the tie can be resolved by the other methods in
      `calculate_aggregated_primary_fuel()`.
    - "prime_mover_code": the prime mover associated with the most generators is
      chosen. Any remaining ties are broken by choosing the alphabetically first value.

    Args:
        gen_fuel_allocated (pd.DataFrame): allocated fuel, generation, and emissions
            data by generator. Used to identify the complete set of generators to
            include.
        agg_level (str): level to aggregate to, either "plant" or "subplant".
        agg_keys (list[str]): columns to group by for `agg_level`.
        year (int): the data year.
        attribute_col (str, optional): EIA-860 generator column to aggregate, either
            "energy_source_code_1" or "prime_mover_code". Defaults to
            "energy_source_code_1".

    Returns:
        pd.DataFrame: the primary attribute for each subplant or plant, named
            `{agg_level}_primary_fuel_from_capacity_mw` for "energy_source_code_1" or
            `{agg_level}_primary_prime_mover_code` for "prime_mover_code".

    Raises:
        ValueError: if `attribute_col` is not "energy_source_code_1" or
            "prime_mover_code".
    """
    if attribute_col == "energy_source_code_1":
        output_label = f"{agg_level}_primary_fuel_from_capacity_mw"
    elif attribute_col == "prime_mover_code":
        output_label = f"{agg_level}_primary_prime_mover_code"
    else:
        raise ValueError(f"Invalid attribute column: {attribute_col}")

    # load generator nameplate capacity data
    gen_capacity = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year=max(earliest_data_year, year - 4),
        end_year=year,
        columns=[
            "report_date",
            "plant_id_eia",
            "generator_id",
            "capacity_mw",
            attribute_col,
        ],
    )
    # only keep data for the most recent availble data year
    gen_capacity = gen_capacity[
        gen_capacity["report_date"]
        == gen_capacity.groupby(["plant_id_eia", "generator_id"])[
            "report_date"
        ].transform("max")
    ]
    # drop the report date column in-place
    gen_capacity.drop(columns=["report_date"], inplace=True)

    # only keep keys that exist in gen_fuel_allocated
    gen_capacity = gen_capacity.merge(
        gen_fuel_allocated[["plant_id_eia", "generator_id"]].drop_duplicates(),
        how="right",
        on=["plant_id_eia", "generator_id"],
        validate="1:1",
    )

    if "subplant_id" in agg_keys:
        logger.info("Adding subplant_id to gen_capacity")
        gen_capacity = add_subplant_ids_to_df(
            gen_capacity,
            year,
            plant_part_to_map="generator_id",
            how_merge="left",
            validate_merge="m:1",
        )

    gen_capacity = (
        gen_capacity.groupby(agg_keys + [attribute_col], dropna=False)
        .agg(
            capacity_mw=("capacity_mw", "sum"),
            generator_count=("generator_id", "count"),
        )
        .reset_index()
    )

    # find the attribute value with the greatest capacity
    gen_capacity = gen_capacity[
        gen_capacity.groupby(agg_keys, dropna=False)["capacity_mw"].transform("max")
        == gen_capacity["capacity_mw"]
    ]

    if attribute_col == "prime_mover_code":
        # if multiple prime movers have the same nameplate capacity, use the count of
        # generators to break ties (using the value that matches the most generators).
        # NOTE: if values are still tied, keep the alphabetically first value so that
        # the result is deterministic
        gen_capacity = gen_capacity.sort_values(
            by=agg_keys + ["generator_count", attribute_col],
            ascending=[True] * len(agg_keys) + [False, True],
        ).drop_duplicates(subset=agg_keys, keep="first")
    else:
        # drop any duplicate entries (if two fuel types have the same nameplate
        # capacity) so that ties can be resolved by the other primary fuel methods in
        # `calculate_aggregated_primary_fuel()`
        gen_capacity = gen_capacity[
            ~(gen_capacity.duplicated(subset=agg_keys, keep=False))
        ]

    gen_capacity = gen_capacity[agg_keys + [attribute_col]].rename(
        columns={attribute_col: output_label}
    )

    return gen_capacity


def add_generators_for_missing_cems_subplants(
    gen_fuel_allocated: pd.DataFrame, year: int
) -> pd.DataFrame:
    """Adds generators for CEMS subplants that are missing from gen_fuel_allocated.

    Some units report to CEMS in a year without reporting to EIA-923 (for example,
    retired units that continue to report to CEMS, or new units that report test
    generation before coming online). To ensure that every CEMS subplant can be assigned
    a primary fuel and prime mover, this function identifies the subplants of units that
    report to CEMS in `year` that do not have any generators in `gen_fuel_allocated`,
    and adds a row for each generator in those subplants, including generators that are
    not linked to a CEMS unit (such as the steam turbine of a combined cycle unit). The
    energy source code of each added generator is the `energy_source_code_1` from the
    most recent EIA-860 data available from `year` and the four years prior.

    Generators are only added for subplants that are entirely missing from
    `gen_fuel_allocated`, so that the primary fuel and prime mover of subplants that
    report to EIA-923 are not affected.

    Args:
        gen_fuel_allocated (pd.DataFrame): allocated fuel and generation data by
            generator, including a `subplant_id` column.
        year (int): the data year.

    Returns:
        pd.DataFrame: `gen_fuel_allocated` with rows added for the generators of missing
            CEMS subplants. Only the `plant_id_eia`, `subplant_id`, `generator_id`, and
            `energy_source_code` columns are filled for the added rows.
    """
    # load the units that report to CEMS in the data year and map them to subplants.
    # Non-grid-connected plants are removed from CEMS in clean_cems(), so remove them
    # here as well
    cems_ids = remove_plants(
        load_data.load_cems_ids(year).drop_duplicates(),
        year,
        non_grid_connected=True,
        remove_states=["PR"],
    )
    subplant_crosswalk = pd.read_csv(
        outputs_folder(f"{year}/subplant_crosswalk_{year}.csv.zip"),
        dtype=get_dtypes(),
    )[
        ["plant_id_eia", "emissions_unit_id_epa", "generator_id", "subplant_id"]
    ].drop_duplicates()
    cems_generators = cems_ids.merge(
        subplant_crosswalk,
        how="left",
        on=["plant_id_eia", "emissions_unit_id_epa"],
        validate="1:m",
    )

    # identify CEMS subplants that do not have any generators in gen_fuel_allocated
    cems_generators = cems_generators.merge(
        gen_fuel_allocated[["plant_id_eia", "subplant_id"]].drop_duplicates(),
        how="left",
        on=["plant_id_eia", "subplant_id"],
        validate="m:1",
        indicator="subplant_in_eia",
    )
    missing_units = cems_generators[
        cems_generators["subplant_in_eia"] == "left_only"
    ].drop(columns="subplant_in_eia")

    # identify every generator in each missing subplant, including generators that are
    # not linked to a CEMS unit (e.g. the steam turbine of a combined cycle unit), so
    # that the primary fuel and prime mover are based on the complete subplant
    missing_generators = (
        missing_units[["plant_id_eia", "subplant_id"]]
        .dropna(subset="subplant_id")
        .drop_duplicates()
        .merge(
            subplant_crosswalk[["plant_id_eia", "subplant_id", "generator_id"]]
            .dropna(subset="generator_id")
            .drop_duplicates(),
            how="inner",
            on=["plant_id_eia", "subplant_id"],
            validate="1:m",
        )
    )

    # CEMS units in subplants that do not contain any EIA generators cannot be added
    # here. Some of these are manually assigned a primary fuel in
    # create_primary_fuel_table(), so only log units that are not in the manual table
    primary_fuel_manual = pd.read_csv(
        reference_table_folder("temporary_primary_fuel_manual.csv"),
        dtype=get_dtypes(),
    )
    primary_fuel_manual = primary_fuel_manual.loc[
        primary_fuel_manual["year"] == year, ["plant_id_eia", "subplant_id"]
    ].drop_duplicates()
    units_without_generators = missing_units.loc[
        missing_units["generator_id"].isna(),
        ["plant_id_eia", "emissions_unit_id_epa", "subplant_id"],
    ].merge(
        missing_generators[["plant_id_eia", "subplant_id"]].drop_duplicates(),
        how="left",
        on=["plant_id_eia", "subplant_id"],
        validate="m:1",
        indicator="subplant_has_generators",
    )
    units_without_generators = (
        units_without_generators[
            units_without_generators["subplant_has_generators"] == "left_only"
        ]
        .drop(columns="subplant_has_generators")
        .merge(
            primary_fuel_manual,
            how="left",
            on=["plant_id_eia", "subplant_id"],
            validate="m:1",
            indicator="in_manual_table",
        )
    )
    units_without_generators = units_without_generators[
        units_without_generators["in_manual_table"] == "left_only"
    ].drop(columns="in_manual_table")
    # NOTE: most of these units (e.g. steam-only units) are removed later in
    # clean_cems(), so this is logged as info rather than a warning
    if len(units_without_generators) > 0:
        logger.info(
            f"{len(units_without_generators)} CEMS units are not mapped to an EIA "
            "generator, so their subplants will not be assigned a primary fuel unless "
            "they are removed in clean_cems() or added to "
            "reference_tables/temporary_primary_fuel_manual.csv:\n"
            f"{units_without_generators.to_string()}"
        )

    if len(missing_generators) == 0:
        return gen_fuel_allocated

    # load the energy source code of each generator from the most recent EIA-860 data
    gen_esc = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year=max(earliest_data_year, year - 4),
        end_year=year,
        columns=[
            "report_date",
            "plant_id_eia",
            "generator_id",
            "energy_source_code_1",
        ],
    )
    gen_esc = gen_esc[
        gen_esc["report_date"]
        == gen_esc.groupby(["plant_id_eia", "generator_id"])["report_date"].transform(
            "max"
        )
    ]
    missing_generators = missing_generators.merge(
        gen_esc[["plant_id_eia", "generator_id", "energy_source_code_1"]].rename(
            columns={"energy_source_code_1": "energy_source_code"}
        ),
        how="left",
        on=["plant_id_eia", "generator_id"],
        validate="m:1",
    )

    logger.info(
        f"Adding {len(missing_generators)} generators for "
        f"{len(missing_generators[['plant_id_eia', 'subplant_id']].drop_duplicates())} "
        "CEMS subplants that are missing from EIA-923 to the primary fuel calculation"
    )
    gen_fuel_allocated = pd.concat(
        [gen_fuel_allocated, missing_generators], axis=0, ignore_index=True
    )

    return gen_fuel_allocated


def calculate_subplant_efs(gen_fuel_allocated):
    """
    Calculates weighted emission factors for each subplant-month for filling in missing
    data, and the fraction of each subplant-month's CO2 that comes from biomass, which
    is used to biomass-adjust CEMS data.
    """

    # Select only needed columns from gen_fuel_allocated to reduce memory
    subplant_efs = gen_fuel_allocated[
        [
            "plant_id_eia",
            "subplant_id",
            "report_date",
            "fuel_consumed_mmbtu",
            "co2_mass_lb",
            "co2_mass_lb_adjusted",
            "ch4_mass_lb",
            "n2o_mass_lb",
            "co2e_mass_lb",
            "nox_mass_lb",
            "so2_mass_lb",
        ]
    ].copy()

    # calculate the total emissions and fuel consumption by subplant-month
    subplant_efs = subplant_efs.groupby(
        ["plant_id_eia", "subplant_id", "report_date"], dropna=False
    )[
        [
            "fuel_consumed_mmbtu",
            "co2_mass_lb",
            "co2_mass_lb_adjusted",
            "ch4_mass_lb",
            "n2o_mass_lb",
            "co2e_mass_lb",
            "nox_mass_lb",
            "so2_mass_lb",
        ]
    ].sum()

    # drop any observations with no fuel consumption
    subplant_efs = subplant_efs[subplant_efs["fuel_consumed_mmbtu"] > 0]

    # calculate the fuel emission factor
    for pollutant in ["co2", "ch4", "n2o", "co2e", "nox", "so2"]:
        subplant_efs[f"{pollutant}_lb_per_mmbtu"] = (
            subplant_efs[f"{pollutant}_mass_lb"] / subplant_efs["fuel_consumed_mmbtu"]
        )

    # calculate the fraction of CO2 from biomass fuels. Round to remove floating point
    # error, which can make the fraction slightly negative when there is no biomass and
    # would make adjusted CO2 slightly greater than unadjusted CO2
    subplant_efs["biomass_co2_fraction"] = (
        1 - (subplant_efs["co2_mass_lb_adjusted"] / subplant_efs["co2_mass_lb"])
    ).round(4)

    # only keep relevant columns
    subplant_efs = subplant_efs.reset_index()[
        [
            "plant_id_eia",
            "subplant_id",
            "report_date",
            "co2_lb_per_mmbtu",
            "ch4_lb_per_mmbtu",
            "n2o_lb_per_mmbtu",
            "co2e_lb_per_mmbtu",
            "nox_lb_per_mmbtu",
            "so2_lb_per_mmbtu",
            "biomass_co2_fraction",
        ]
    ]

    return subplant_efs


def remove_plants(
    df,
    year,
    non_grid_connected=False,
    remove_states=[],
    remove_steam_only=False,
    distribution_connected_plants=False,
):
    """
    Coordinating function to remove specific plants based on specified options
    Each function should identify how many plants are being removed
    Args:
        df: dataframe containing plant_id_eia column
        non_grid_connected: if True, remove all plants that are not grid connected
        remove_states: list of two-letter state codes for which plants should be
        removed if located within remove_steam_only: if True, remove plants that only
        generate heat and no electricity (not yet implemented)
        distribution_connected_plants: if True, remove plants that are connected to the
        distribution grid (not yet implemented)
    """
    if non_grid_connected:
        df = remove_non_grid_connected_plants(df, year)
    if len(remove_states) > 0:
        plant_states = load_data.load_pudl_table(
            "core_eia__entity_plants", columns=["plant_id_eia", "state"]
        )
        plants_in_states_to_remove = list(
            plant_states[
                plant_states["state"].isin(remove_states)
            ].plant_id_eia.unique()
        )

        logger.info(
            f"Removing {len(plants_in_states_to_remove)} plants located in the following states: {remove_states}"
        )
        df = df[~df["plant_id_eia"].isin(plants_in_states_to_remove)]
    if remove_steam_only:
        # df = manually_remove_steam_units(df)
        df = remove_unmapped_fuel(df, year)
        df = identify_and_remove_steam_only_units(df, year)

    if distribution_connected_plants:
        pass

    return df


def remove_non_grid_connected_plants(df: pd.DataFrame, year: int) -> pd.DataFrame:
    """Removes any records from a dataframe associated with plants that are not
    connected to the electricity grid.

    Args:
        df (pd.DataFrame): any pandas dataframe containing the column 'plant_id_eia'
        year (int): The data year

    Returns:
        pd.DataFrame: The df with NGCs removed
    """

    # get the list of plant_id_eia from the static table
    ngc_plants = list(
        pd.read_csv(
            reference_table_folder("plants_not_connected_to_grid.csv"),
            dtype=get_dtypes(),
        )["Plant ID"]
    )

    num_plants = len(
        df[df["plant_id_eia"].isin(ngc_plants)]["plant_id_eia"].unique()
    ) + len(
        df[(df["plant_id_eia"] >= 880000) & (df["plant_id_eia"] < 890000)][
            "plant_id_eia"
        ].unique()
    )
    logger.info(f"Removing {num_plants} plants that are not grid-connected")

    df = df[~df["plant_id_eia"].isin(ngc_plants)]

    # for CEMS data, remove any units marked as "Manual CAMD Excluded".
    # Their documentation notes: "Any CAMD units in the manual match file that should be
    # excluded from the matching process, mostly due to the lack of a connection to the
    # electricity grid (e.g., industrial boilers), are added to the crosswalk with an
    # indicator that they were manually excluded."
    if "emissions_unit_id_epa" in df.columns:
        epa_crosswalk = load_data.load_epa_eia_crosswalk_from_raw()[
            ["plant_id_eia", "emissions_unit_id_epa", "epa_match_type"]
        ]
        epa_ngc = epa_crosswalk[
            epa_crosswalk["epa_match_type"] == "Manual CAMD Excluded"
        ].drop_duplicates()
        # merge into dataframe and exclude these plants
        df = df.merge(
            epa_ngc,
            how="left",
            on=["plant_id_eia", "emissions_unit_id_epa"],
            validate="m:1",
        )
        df = df[df["epa_match_type"] != "Manual CAMD Excluded"]
        df.drop(columns=["epa_match_type"], inplace=True)

    # according to the egrid documentation, any plants that have an id of 88XXXX are
    # not grid connected only keep plants that dont have an id of 88XXXX
    df = df[(df["plant_id_eia"] < 880000) | (df["plant_id_eia"] >= 890000)]

    return df


def remove_unmapped_fuel(cems: pd.DataFrame, year: int) -> pd.DataFrame:
    """Removes units that only report fuel input but no outputs, and are unmapped to
    an EIA generator

    Args:
        cems (pd.DataFrame): The CEMS data to assess and remove steam units from
        year (int): The data year

    Returns:
        pd.DataFrame: The CEMS data with any unmapped steam-only units removed
    """
    # calculate annual totals by unit
    annual_cems = (
        cems.groupby(["plant_id_eia", "emissions_unit_id_epa"], dropna=False)[
            ["gross_generation_mwh", "steam_load_lbs", "fuel_consumed_mmbtu"]
        ]
        .sum()
        .reset_index()
    )

    # merge in mapped generator ids so that we can check which CEMS data is mapped to
    # an EIA generator, and thus will not be double counted
    subplant_crosswalk = (
        pd.read_csv(
            outputs_folder(f"{year}/subplant_crosswalk_{year}.csv.zip"),
            dtype=get_dtypes(),
        )[["plant_id_eia", "emissions_unit_id_epa", "generator_id"]].drop_duplicates()
    ).dropna(subset=["emissions_unit_id_epa"])
    annual_cems = annual_cems.merge(
        subplant_crosswalk,
        how="left",
        on=["plant_id_eia", "emissions_unit_id_epa"],
        validate="1:m",
    )
    # raise a warning about units that have non-zero generation but are missing a
    # generator_id. This may result in double-counting of generation and emissions
    potential_missing_map = annual_cems[
        (annual_cems["generator_id"].isna()) & (annual_cems["gross_generation_mwh"] > 0)
    ]
    if len(potential_missing_map) > 0:
        logger.error(
            "The following CEMS units report non-zero generation but are missing a mapping to an EIA generator_id"
        )
        logger.error(
            "These may need to be mapped to prevent double-counting of generation"
        )
        logger.error(
            validation.limit_error_output_df(potential_missing_map).to_string(
                index=False
            )
        )

    # flag units that report fuel input but no generation or steam output, and which
    # are not mapped to an EIA unit. This is potentially anomalous data that we want
    # to remove
    fuel_only_unmapped = annual_cems[
        (annual_cems["generator_id"].isna())
        & (annual_cems["gross_generation_mwh"] == 0)
        & (annual_cems["steam_load_lbs"] == 0)
        & (annual_cems["fuel_consumed_mmbtu"] > 0)
    ]
    if len(fuel_only_unmapped) > 0:
        logger.warning(
            "The following CEMS units report fuel consumption but no generation or steam output"
        )
        logger.warning(
            "These units also are missing a mapping to an EIA generator, meaning they will have their own subplant ID"
        )
        logger.warning(
            "To prevent these fuel and emissions from being counted, they will be removed"
        )
        logger.warning(
            validation.limit_error_output_df(fuel_only_unmapped).to_string(index=False)
        )

        cems = cems.merge(
            fuel_only_unmapped[
                ["plant_id_eia", "emissions_unit_id_epa"]
            ].drop_duplicates(),
            how="left",
            on=["plant_id_eia", "emissions_unit_id_epa"],
            validate="m:1",
            indicator="fuel_only_unmapped",
        )
        cems = cems[cems["fuel_only_unmapped"] != "both"]
        cems.drop(columns="fuel_only_unmapped", inplace=True)

    return cems


def clean_cems(year: int, primary_fuel_table, subplant_emission_factors):
    """
    Coordinating function for all of the cems data cleaning
    """
    # load the CEMS data
    cems = load_data.load_cems_data(year)
    validation.validate_unique_datetimes(
        year, cems, "cems", ["plant_id_eia", "emissions_unit_id_epa"]
    )

    # add hourly mercury data reported under MATS
    cems = add_mats_hg_data(cems, year)

    cems = remove_negative_cems_data(cems, year)

    # remove non-grid connected plants
    cems = remove_plants(
        cems,
        year,
        non_grid_connected=True,
        remove_states=["PR"],
        remove_steam_only=True,
        distribution_connected_plants=False,
    )

    # add a report date
    cems = load_data.add_report_date(cems)

    # remove data for any unit-months where there are incomplete data reported
    # this is generally when there is a single observation reported for an entire month
    cems = remove_incomplete_unit_months(cems)

    # create an inventory of which plant-months have input data from any source
    inventory_input_data_sources(cems, year)

    # Flag outliers in generation, fuel consumption and CO2 emission data
    validation.check_for_outliers_in_cems_generation_fuel_and_co2_time_series(cems)

    # Flag units that report generation but no fuel, which are missing fuel and
    # emissions data
    validation.check_for_cems_units_with_generation_but_no_fuel(cems)

    # TODO: identify and remove any hourly values that appear to be outliers
    # See: https://github.com/singularity-energy/open-grid-emissions/issues/50

    # add subplant id
    logger.info("Adding subplant_id to cems")
    cems = add_subplant_ids_to_df(
        cems,
        year,
        plant_part_to_map="emissions_unit_id_epa",
        how_merge="left",
        validate_merge="m:1",
    )

    # add a fuel type to each observation
    cems = assign_fuel_type_to_cems(cems, year, primary_fuel_table)

    # fill in missing hourly emissions data using the fuel type and heat input
    validation.test_for_missing_energy_source_code(cems)
    cems = emissions.fill_cems_missing_co2(cems, year, subplant_emission_factors)

    # TODO: Add functions for filling missing NOx and SOx
    # See: https://github.com/singularity-energy/open-grid-emissions/issues/153

    # calculate ch4 and n2o emissions
    cems = emissions.calculate_ghg_emissions_from_fuel_consumption(
        df=cems, year=year, include_co2=False, include_ch4=True, include_n2o=True
    )

    validation.test_for_negative_values(cems, year)
    validation.validate_unique_datetimes(
        year, cems, "cems", ["plant_id_eia", "emissions_unit_id_epa"]
    )

    cems = apply_dtypes(cems)

    return cems


def add_mats_hg_data(cems: pd.DataFrame, year: int) -> pd.DataFrame:
    """Adds hourly unit-level mercury (Hg) mass reported under EPA MATS to the CEMS
    data.

    Units that do not report to MATS keep missing `hg_mass_lb` values. Missing hours
    for MATS units are not filled. Any MATS data that does not match a CEMS unit-hour
    is dropped and logged.

    Args:
        cems (pd.DataFrame): hourly unit-level CEMS data
        year (int): the data year

    Returns:
        pd.DataFrame: CEMS data with `hg_mass_lb` and `hg_mass_measurement_code`
            columns added.
    """
    mats = load_data.load_mats_data(year)
    cems = cems.merge(
        mats,
        how="left",
        on=["plant_id_epa", "emissions_unit_id_epa", "datetime_utc"],
        validate="1:1",
    )

    # log any Hg data from MATS that did not match a CEMS unit-hour
    unmatched_hg = mats["hg_mass_lb"].sum() - cems["hg_mass_lb"].sum()
    if unmatched_hg > 0.01:
        unit_keys = ["plant_id_epa", "emissions_unit_id_epa"]
        unmatched_units = (
            mats.groupby(unit_keys)["hg_mass_lb"]
            .sum()
            .sub(cems.groupby(unit_keys)["hg_mass_lb"].sum(), fill_value=0)
        )
        logger.warning(
            f"{unmatched_hg:.1f} lb of MATS Hg data did not match CEMS data and "
            "will be dropped:"
        )
        logger.warning(unmatched_units[unmatched_units > 0.01].to_string())

    return cems


def remove_negative_cems_data(cems: pd.DataFrame, year: int) -> pd.DataFrame:
    """Removes anomalous data, defined as negative fuel or emisisons data.

    Args:
        cems (pd.DataFrame): The CEMS data to screen and remove data from
        year (int): The data year

    Returns:
        pd.DataFrame: CEMS data with anomalous data removed
    """

    # treat negative emissions as bad data and replace with missing values
    for column in ["co2_mass_lb", "nox_mass_lb", "so2_mass_lb", "hg_mass_lb"]:
        negative_emissions_data = cems[cems[column] < 0]
        if len(negative_emissions_data) > 0:
            logger.warning(
                f"Bad input {column} data detected for the following plants:"
            )
            logger.warning(
                negative_emissions_data[
                    [
                        "datetime_utc",
                        "plant_id_eia",
                        "plant_id_epa",
                        "gross_generation_mwh",
                        column,
                        f"{column.split('_')[0]}_mass_measurement_code",
                    ]
                ]
                .merge(
                    create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                    how="left",
                    on="plant_id_eia",
                    validate="m:1",
                )
                .to_string()
            )
            logger.warning("These values will be treated as missing values")
            cems.loc[cems[column] < 0, column] = np.NaN

    return cems


def manually_remove_steam_units(df):
    """
    Removes any records from CEMS that we've identified as being steam only plants that need to be removed
    """

    # get the list of plant_id_eia from the static table
    units_to_remove = pd.read_csv(
        reference_table_folder("steam_units_to_remove.csv"),
        dtype=get_dtypes(),
    )[["plant_id_eia", "emissions_unit_id_epa"]]

    logger.info(
        f"Removing {len(units_to_remove)} units that only produce steam and do not report to EIA"
    )

    df = df.merge(
        units_to_remove,
        how="outer",
        on=["plant_id_eia", "emissions_unit_id_epa"],
        indicator="source",
        validate="m:1",
    )

    df = df[df["source"] == "left_only"].drop(columns=["source"])

    return df


def identify_and_remove_steam_only_units(cems: pd.DataFrame, year: int) -> pd.DataFrame:
    """Identifies CEMS units that report steam output data and either removes or flags
    the data.

    Where steam-only output data is unmapped to an EIA generator, it is removed.
    Where steam-only output data is mapped to an EIA generator, it is flagged.

    Args:
        cems (pd.DataFrame): The CEMS data to assess and remove steam units from
        year (int): The data year

    Returns:
        pd.DataFrame: The CEMS data with any unmapped steam-only units removed
    """
    # calculate annual totals by unit
    annual_cems = (
        cems.groupby(["plant_id_eia", "emissions_unit_id_epa"], dropna=False)[
            ["gross_generation_mwh", "steam_load_lbs", "fuel_consumed_mmbtu"]
        ]
        .sum()
        .reset_index()
    )

    # merge in mapped generator ids so that we can check which CEMS data is mapped to
    # an EIA generator, and thus will not be double counted
    subplant_crosswalk = (
        pd.read_csv(
            outputs_folder(f"{year}/subplant_crosswalk_{year}.csv.zip"),
            dtype=get_dtypes(),
        )[["plant_id_eia", "emissions_unit_id_epa", "generator_id"]].drop_duplicates()
    ).dropna(subset=["emissions_unit_id_epa"])
    annual_cems = annual_cems.merge(
        subplant_crosswalk,
        how="left",
        on=["plant_id_eia", "emissions_unit_id_epa"],
        validate="1:m",
    )

    # flag units that report only steam output but no generation, and are not mapped to
    # an EIA generator. We want to remove these so that the steam only generation is not
    # counted
    steam_only_unmapped = annual_cems[
        (annual_cems["generator_id"].isna())
        & (annual_cems["gross_generation_mwh"] == 0)
        & (annual_cems["steam_load_lbs"] > 0)
        & (annual_cems["fuel_consumed_mmbtu"] > 0)
    ]
    if len(steam_only_unmapped) > 0:
        logger.warning(
            "The following CEMS units report only steam output and are missing a generator ID mapping"
        )
        logger.warning(
            "This means they would have their own subplant ID and potentially be double counted, so will be removed"
        )
        logger.warning(
            validation.limit_error_output_df(steam_only_unmapped).to_string(index=False)
        )

        cems = cems.merge(
            steam_only_unmapped[
                ["plant_id_eia", "emissions_unit_id_epa"]
            ].drop_duplicates(),
            how="left",
            on=["plant_id_eia", "emissions_unit_id_epa"],
            validate="m:1",
            indicator="unmapped_steam",
        )
        cems = cems[cems["unmapped_steam"] != "both"]
        cems.drop(columns="unmapped_steam", inplace=True)

    # flag units that report non-zero steam output and are mapped to a generator. We
    # are still not entirely certain how to interpret steam data in CEMS, so its
    # inclusion could result in potentially anomalous results
    mapped_steam = annual_cems[
        (annual_cems["steam_load_lbs"] > 0) & (~annual_cems["generator_id"].isna())
    ]
    if len(mapped_steam) > 0:
        logger.warning(
            "The following CEMS units report non-zero steam output and are mapped to an EIA generator"
        )
        logger.warning(
            "This may result in anomalous results for these units until steam output data is handled in the pipeline"
        )
        logger.warning(
            validation.limit_error_output_df(mapped_steam).to_string(index=False)
        )

    return cems


def remove_incomplete_unit_months(cems):
    # get a count of how many hours are reported in each month for each unit
    unit_hours_in_month = (
        cems[["plant_id_eia", "report_date", "emissions_unit_id_epa", "datetime_utc"]]
        .groupby(["plant_id_eia", "report_date", "emissions_unit_id_epa"], dropna=False)
        .count()
        .reset_index()
    )

    # identify months where there is less than a single day of data
    # The fewest number of hours in a month is 28*24 = 672
    unit_months_to_remove = unit_hours_in_month[
        unit_hours_in_month["datetime_utc"] < 24
    ].drop(columns="datetime_utc")

    logger.info(
        f"Removing {len(unit_months_to_remove)} unit-months with incomplete hourly data"
    )

    cems = cems.merge(
        unit_months_to_remove,
        how="outer",
        on=["plant_id_eia", "report_date", "emissions_unit_id_epa"],
        validate="m:1",
        indicator="to_remove",
    )

    cems = cems[cems["to_remove"] != "both"].drop(columns="to_remove")

    return cems


def assign_fuel_type_to_cems(cems, year, primary_fuel_table):
    "Assigns a fuel type to each observation in CEMS"

    # merge in the subplant primary fuel type
    cems = cems.merge(
        primary_fuel_table[
            ["plant_id_eia", "subplant_id", "subplant_primary_fuel"]
        ].drop_duplicates(),
        how="left",
        on=["plant_id_eia", "subplant_id"],
        validate="m:1",
    )
    cems = cems.rename(columns={"subplant_primary_fuel": "energy_source_code"})

    # fill missing fuel codes for plants that only have a single fuel type
    if len(cems[cems["energy_source_code"].isna()]) > 0:
        single_fuel_plants = (
            primary_fuel_table.drop_duplicates(
                subset=["plant_id_eia", "energy_source_code"]
            ).drop_duplicates(subset=["plant_id_eia"], keep=False)
        )[["plant_id_eia", "energy_source_code"]]
        cems = cems.merge(
            single_fuel_plants,
            how="left",
            on=["plant_id_eia"],
            suffixes=(None, "_plant"),
            validate="m:1",
        )
        cems = fillna_with_missing_strings(
            cems,
            column_to_fill="energy_source_code",
            filler_column="energy_source_code_plant",
        )

    # Fill fuel codes for plants that only have a single fossil type identified in EIA
    if len(cems[cems["energy_source_code"].isna()]) > 0:
        cems = fill_missing_fuel_for_single_fuel_plant_months(cems, year)

    # fill any remaining missing fuel codes with the plant primary fuel identified from EIA-923
    if len(cems[cems["energy_source_code"].isna()]) > 0:
        cems = cems.merge(
            primary_fuel_table[
                ["plant_id_eia", "plant_primary_fuel"]
            ].drop_duplicates(),
            how="left",
            on="plant_id_eia",
            validate="m:1",
        )
        cems = fillna_with_missing_strings(
            cems,
            column_to_fill="energy_source_code",
            filler_column="plant_primary_fuel",
        )

    # if there are still missing fuels, the plant might be proposed and not yet in EIA-923
    # in this case, load data from EIA-860 to see if the plant exists in the proposed category
    if len(cems[cems["energy_source_code"].isna()]) > 0:
        gen_fuel = load_data.load_pudl_table(
            "core_eia860__scd_generators",
            year,
            columns=["plant_id_eia", "generator_id", "energy_source_code_1"],
        ).drop_duplicates()
        logger.info("Adding subplant_id to gen_fuel for cems fuel assignment")
        gen_fuel = add_subplant_ids_to_df(
            gen_fuel, year, "generator_id", how_merge="inner", validate_merge="1:1"
        )

        # make sure there are no duplicate unit entries
        gen_fuel = gen_fuel.drop_duplicates(subset=["plant_id_eia", "subplant_id"])
        cems = cems.merge(
            gen_fuel[["plant_id_eia", "subplant_id", "energy_source_code_1"]],
            how="left",
            on=["plant_id_eia", "subplant_id"],
            validate="m:1",
        )
        cems = fillna_with_missing_strings(
            cems,
            column_to_fill="energy_source_code",
            filler_column="energy_source_code_1",
        )

    # if we are still missing fuel codes, merge in the primary fuel reported to CAMPD
    if (len(cems[cems["energy_source_code"].isna()]) > 0) and (
        "emissions_unit_id_epa" in cems.columns
    ):
        campd_fuels = load_data.load_campd_facility(year)[
            ["plant_id_eia", "emissions_unit_id_epa", "energy_source_code_epa"]
        ].drop_duplicates(subset=["plant_id_eia", "emissions_unit_id_epa"])
        cems = cems.merge(
            campd_fuels,
            how="left",
            on=["plant_id_eia", "emissions_unit_id_epa"],
            validate="m:1",
        )
        cems = fillna_with_missing_strings(
            cems,
            column_to_fill="energy_source_code",
            filler_column="energy_source_code_epa",
        )

    # if we are still missing fuel codes, use energy_source_code_1 of generator with
    # greatest nameplate capacity
    if len(cems[cems["energy_source_code"].isna()]) > 0:
        plant_backstop_fuel = load_backstop_energy_source_codes_for_plant()
        cems = cems.merge(
            plant_backstop_fuel,
            how="left",
            on=["plant_id_eia"],
            validate="m:1",
        )
        cems = fillna_with_missing_strings(
            cems,
            column_to_fill="energy_source_code",
            filler_column="energy_source_code_plant",
        )

    # update
    cems = update_energy_source_codes(cems, year)

    return cems


def load_backstop_energy_source_codes_for_plant() -> pd.DataFrame:
    """Assign an energy_source_code to plant using energy_source_code_1 of generator
    with the greatest nameplate capacity. This backstop was primarily written to
    address issues where a plant no longer exists in EIA due to retirement but
    continues to report data to CEMS, and/or has an emissions_unit_id that is not
    mapped to a generator_id that exists in EIA.

    Returns:
        pd.DataFrame: a data frame relating a plant to an energy source code.
    """

    gens = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        columns=[
            "plant_id_eia",
            "generator_id",
            "report_date",
            "capacity_mw",
            "energy_source_code_1",
        ],
    )
    # keep the set of records for the most recent year for which data is available for
    # that plant
    plant_backstop_fuel = gens[
        (
            gens["report_date"].dt.year
            == gens.groupby("plant_id_eia")["report_date"].transform("max").dt.year
        )
    ]
    # calculate the total capacity associated with each ESC at each plant
    plant_backstop_fuel = (
        plant_backstop_fuel.groupby(["plant_id_eia", "energy_source_code_1"])[
            "capacity_mw"
        ]
        .sum()
        .reset_index()
    )
    # identify the ESC associated with the greatest amount of capacity
    plant_backstop_fuel = plant_backstop_fuel[
        plant_backstop_fuel["capacity_mw"]
        == plant_backstop_fuel.groupby("plant_id_eia")["capacity_mw"].transform("max")
    ]
    # prepare the table for merging by renaming the column and dropping any duplicate
    # primary fuels
    plant_backstop_fuel = plant_backstop_fuel.drop_duplicates(
        subset=["plant_id_eia"], keep=False
    )
    plant_backstop_fuel = plant_backstop_fuel.rename(
        columns={"energy_source_code_1": "energy_source_code_plant"}
    ).drop(columns="capacity_mw")

    return plant_backstop_fuel


def inventory_input_data_sources(cems: pd.DataFrame, year: int):
    """
    Exports a csv that identifies for each plant-month whether input data exists from
    CEMS or EIA-923. This will be used when checking for missing timestamps in the
    output data.

    This function expects CEMS data after it has been loaded, non-grid connected plants
    removed, report date added, and incomplete unit-months removed.
    """

    # load EIA-923 generation and fuel data
    gf = load_data.load_pudl_table("out_eia923__generation_fuel_combined", year)

    # sum generation and fuel by plant-month
    plant_months_in_eia = (
        gf.groupby(["plant_id_eia", "report_date"], dropna=False)[
            ["net_generation_mwh", "fuel_consumed_mmbtu"]
        ]
        .sum(min_count=1)
        .reset_index()
    )
    # add a flag if the data exists
    plant_months_in_eia["data_in_eia"] = 1
    # add a flag if the data is nonzero
    plant_months_in_eia["nonzero_data_in_eia"] = 0
    plant_months_in_eia.loc[
        plant_months_in_eia[["net_generation_mwh", "fuel_consumed_mmbtu"]].sum(axis=1)
        > 0,
        "nonzero_data_in_eia",
    ] = 1

    plant_months_in_eia = plant_months_in_eia[
        ["plant_id_eia", "report_date", "data_in_eia", "nonzero_data_in_eia"]
    ].sort_values(by=["plant_id_eia", "report_date"])

    # sum the generation and fuel data for each plant-month,
    # if there is at least one non-na value
    plant_months_in_cems = (
        cems.groupby(["plant_id_eia", "report_date"], dropna=False)[
            ["gross_generation_mwh", "fuel_consumed_mmbtu"]
        ]
        .sum(min_count=1)
        .reset_index()
    )
    # add an indicator column if any data exists
    plant_months_in_cems["data_in_cems"] = 0
    plant_months_in_cems.loc[
        (
            ~plant_months_in_cems[["gross_generation_mwh", "fuel_consumed_mmbtu"]]
            .isna()
            .all(axis=1)
        ),
        "data_in_cems",
    ] = 1

    # add a flag if the data is zero
    plant_months_in_cems["nonzero_data_in_cems"] = 0
    plant_months_in_cems.loc[
        plant_months_in_cems[["gross_generation_mwh", "fuel_consumed_mmbtu"]].sum(
            axis=1
        )
        > 0,
        "nonzero_data_in_cems",
    ] = 1

    plant_months_in_cems = plant_months_in_cems[
        ["plant_id_eia", "report_date", "data_in_cems", "nonzero_data_in_cems"]
    ].sort_values(by=["plant_id_eia", "report_date"])

    # outer merge cems and eia inventories together
    input_data_exists = plant_months_in_eia.merge(
        plant_months_in_cems,
        how="outer",
        on=["plant_id_eia", "report_date"],
        validate="1:1",
    ).sort_values(by=["plant_id_eia", "report_date"])

    # create a dataframe with a complete set of plant-months in case some months
    # are missing from the inventory
    complete_plant_months = pd.DataFrame(
        list(
            product(
                list(input_data_exists.plant_id_eia.unique()),
                list(input_data_exists.report_date.unique()),
            )
        ),
        columns=["plant_id_eia", "report_date"],
    )
    # make sure the datetime dtypes match before merging
    complete_plant_months["report_date"] = complete_plant_months.report_date.astype(
        input_data_exists.report_date.dtype
    )
    # complete the report dates
    input_data_exists = input_data_exists.merge(
        complete_plant_months,
        how="outer",
        on=["plant_id_eia", "report_date"],
        validate="1:1",
    ).sort_values(by=["plant_id_eia", "report_date"])

    # fill missing values with zeros
    input_data_exists["data_in_eia"] = input_data_exists["data_in_eia"].fillna(0)
    input_data_exists["data_in_cems"] = input_data_exists["data_in_cems"].fillna(0)
    input_data_exists["nonzero_data_in_eia"] = input_data_exists[
        "nonzero_data_in_eia"
    ].fillna(0)
    input_data_exists["nonzero_data_in_cems"] = input_data_exists[
        "nonzero_data_in_cems"
    ].fillna(0)

    # create a column to indicate if data exists from any source
    input_data_exists["input_data_exists"] = 0
    input_data_exists.loc[
        input_data_exists[["data_in_eia", "data_in_cems"]].sum(axis=1) > 0,
        "input_data_exists",
    ] = 1
    # create a column to indicate if nonzero data exists from any source
    input_data_exists["nonzero_input_data_exists"] = 0
    input_data_exists.loc[
        input_data_exists[["nonzero_data_in_eia", "nonzero_data_in_cems"]].sum(axis=1)
        > 0,
        "nonzero_input_data_exists",
    ] = 1

    # export to csv
    input_data_exists.to_csv(
        outputs_folder(f"{year}/input_data_inventory_{year}.csv.zip"),
        index=False,
        compression="zip",
    )


def fillna_with_missing_strings(df, column_to_fill, filler_column):
    """
    Fills missing values in string columns using another string column with missing values.

    If the column you are using to fill missing values in a string column also has missing values,
    pandas raises a `ValueError: Must provide strings.` To get around this, we must convert NA
    values to strings, fillna, then convert back to NA.

    Args:
        df: dataframe containing column_to_fill and filler_column
        column_to_fill: name of the column that you want to fill
        filler_column: name of the column from which you will fill values
    """
    # replace missing values with a string
    df[filler_column] = df[filler_column].fillna("MISSING")
    # fill missing values
    df[column_to_fill] = df[column_to_fill].fillna(df[filler_column])
    # drop the filler column in-place
    df.drop(columns=[filler_column], inplace=True)
    # convert the missing string back into a missing value
    df[column_to_fill] = df[column_to_fill].replace("MISSING", np.NaN)

    return df


def fill_missing_fuel_for_single_fuel_plant_months(df, year):
    """
    Identifies all plant-months where a single fuel was burned based on the EIA-923 generation fuel table
    Uses this to fill in the energy source code if a match was not made based on the PSDC
    """

    # identify plant-months for which there is a single fossil fuel type reported
    gf = load_data.load_pudl_table(
        "out_eia923__generation_fuel_combined",
        year,
        columns=[
            "plant_id_eia",
            "report_date",
            "energy_source_code",
            "fuel_consumed_mmbtu",
        ],
    )

    # remove any rows for clean fuels
    gf = gf[~gf["energy_source_code"].isin(CLEAN_FUELS)]

    # group the data by plant, month, and fuel
    gf = (
        gf.groupby(["plant_id_eia", "report_date", "energy_source_code"], dropna=False)
        .sum()
        .reset_index()
    )

    # only keep rows with >0 fuel consumed reported
    gf = gf[gf["fuel_consumed_mmbtu"] > 0]

    # identify which plant months have multiple fuels reported
    multi_fuels = (
        gf.groupby(["plant_id_eia", "report_date"], dropna=False)["energy_source_code"]
        .count()
        .reset_index()
        .rename(columns={"energy_source_code": "num_fuels"})
    )

    # merge this information back into the other dataframe
    gf = gf.merge(
        multi_fuels, how="left", on=["plant_id_eia", "report_date"], validate="m:1"
    )

    # only keep rows that have a single fuel type in a month
    gf = gf[gf["num_fuels"] == 1]

    # clean up the columns
    gf = gf.rename(columns={"energy_source_code": "energy_source_code_single"})
    gf.drop(columns=["num_fuels", "fuel_consumed_mmbtu"], inplace=True)
    gf["report_date"] = pd.to_datetime(gf["report_date"]).astype("datetime64[s]")

    # merge this data into the df
    df = df.merge(gf, how="left", on=["plant_id_eia", "report_date"], validate="m:1")

    df = fillna_with_missing_strings(
        df,
        column_to_fill="energy_source_code",
        filler_column="energy_source_code_single",
    )

    return df


def remove_cems_with_zero_monthly_data(
    cems: pd.DataFrame, column_to_check: list[str], remove_all_zeros: bool = False
) -> pd.DataFrame:
    """
    Identifies months where zero generation or heat inputare reported.
    from each unit and removes associated hours from CEMS so that these can be filled
    using the eia923 data

    Args:
        cems (pd.DataFrame): pandas dataframe of hourly cems data containing columns
            "plant_id_eia", "emissions_unit_id_epa" and "report_date"
        column_to_check (list[str]): list of columns to check for zero values
        remove_all_zeros (bool): if true, removes all rows where all values in `column_to_check` are zero,
            if false, it only removes observations for months where all values in that
            month are zero.
    Returns:
        pd.DataFrame: `cems` with hourly observations for months when no emissions
            reported removed
    """
    if remove_all_zeros:
        rows_to_remove = cems[column_to_check].sum(axis=1) == 0
    else:
        # calculate the totals reported in each month
        # NOTE: columns_to_check = ["gross_generation_mwh", "fuel_consumed_mmbtu"]
        data_with_zero_monthly_values = cems.groupby(
            ["plant_id_eia", "subplant_id", "report_date"], dropna=False
        )[column_to_check].sum()
        # identify unit-months where zero emissions reported
        data_with_zero_monthly_values = data_with_zero_monthly_values[
            data_with_zero_monthly_values.sum(axis=1) == 0
        ]
        # add a flag to these observations
        data_with_zero_monthly_values["zero_data_flag"] = "remove"

        # merge the missing data flag into the cems data
        cems = cems.merge(
            data_with_zero_monthly_values.reset_index()[
                [
                    "plant_id_eia",
                    "subplant_id",
                    "report_date",
                    "zero_data_flag",
                ]
            ],
            how="left",
            on=["plant_id_eia", "subplant_id", "report_date"],
            validate="m:1",
        )
        rows_to_remove = cems["zero_data_flag"] == "remove"

        # get a count of the total number of zero observations in the data
        total_zero_observations = len(cems[rows_to_remove])
        # remove any observations with the missing data flag
        logger.info(
            f"{total_zero_observations / len(cems) * 100:.2f}% of rows in the data have zero values that will be removed"
        )

    validation.check_removed_data_is_empty(cems, rows_to_remove)
    pre_memory_usage_gb = cems.memory_usage().sum() / 1_000_000_000
    # remove all zero obeservations
    cems = cems[~rows_to_remove]
    post_memory_usage_gb = cems.memory_usage().sum() / 1_000_000_000
    logger.info(
        f"Removing zeros reduced dataframe memory use from  {pre_memory_usage_gb:.2f} GB to {post_memory_usage_gb:.2f} GB ({((post_memory_usage_gb - pre_memory_usage_gb) / pre_memory_usage_gb * 100):.2f}% reduction)"
    )
    if not remove_all_zeros:
        # drop the missing data flag column in-place
        cems.drop(columns="zero_data_flag", inplace=True)

    return cems


def complete_hourly_timeseries(
    df: pd.DataFrame,
    year: int,
    group_cols: list[str] = [],
    columns_to_fill_with_zero: list[str] = [],
    columns_to_bffill: list[str] = [],
) -> pd.DataFrame:
    """
    Completes a hourly timeseries for each plantgroup in a given dataframe.


    This function will create a complete timeseries for each group in the dataframe,
    assuming the data is supposed to represent a complete year. It will create a complete
    timeseries for each group in UTC time.

    Because we are repairing the "datetime_utc" column, but the complete set of utc
    timestamps for a year depends on the local timezone of the underlying data, we
    have to consider the timezone of each plant_id_eia in the data, and assign the
    appropriate complete timeseries to each. This approach is more robust than just
    creating a complete date_range between the min and max datetimes already in the
    timeseries, in case that timeseries is missing timestamps at the beginning or end
    of the year.

    If "report_date" is passed in as one of the `group_cols`, the behavior of this
    function is that it will only complete timeseries for "report_date"s that already
    exist in `df`. For example, if `df` only contained data for January-June, if
    "report_date" is included, then this function will only repair hourly timeseries for
    January-June, but will not add timestamps for July-December. If that same df were
    passed in without "report_date" in the `group_cols`, the function would also add
    hourly timestamps for July-December. This functionality exists so that when we repair
    `combined_cems_subplant_data` before combining it with the shaped eia data in step
    18, we don't end up with overlapping timeseries.

    Every group is always reindexed onto its own complete local-year timeseries, even
    if it already has the expected number of rows: a group can have the correct row
    count but the wrong set of hours (e.g. if it was shaped onto another timezone's
    local year), and only reindexing onto the actual expected hours can catch that. Any
    row in `df` whose "datetime_utc" falls outside its group's complete local-year
    timeseries is dropped (and logged), rather than being kept as an extra row.

    Args:
        df (pd.DataFrame): dataframe to complete the timeseries for
        year (int): year to create a complete timeseries for (should match the local year of the data)
        group_cols (list[str]): columns to group by (one column must be "plant_id_eia")
        columns_to_fill_with_zero (list[str]): a list of columns (generally containing numeric data)
            that should be filled with zero values for missing timestamps that are filled
        columns_to_bffill (list[str]): a list of columns that should be filled based on
            the values in the previous and next rows within each group (bbffill refers
            to both bfill and ffill)
    Returns:
        pd.DataFrame: dataframe with complete timeseries
    """

    # if the dataframe is empty, return the dataframe
    # this is necessary in case a small generation-only BA has no active generation
    # in a year
    if df.empty:
        return df

    # get all unique groups for which to create complete timeseries
    complete_timeseries = df[group_cols].drop_duplicates()

    # merge in timezone data for each plant
    plant_timezone = load_data.load_pudl_table(
        "core_eia__entity_plants", columns=["plant_id_eia", "timezone"]
    )
    complete_timeseries = complete_timeseries.merge(
        plant_timezone, on="plant_id_eia", how="left", validate="m:1"
    )

    # localize the datetime_local column using the timezone column
    # get a list of timezones to iterate through. Becuase pandas has trouble with
    # tz localization and conversion if multiple tz's exist in a single column, we
    # need to do these operations one at a time for each timezone, then concat them
    timezones = complete_timeseries["timezone"].unique()
    timeseries_for_timezones = []
    for timezone in timezones:
        timezone_df = create_local_year_timestamps(year, timezone)
        timezone_df["timezone"] = timezone
        timeseries_for_timezones.append(timezone_df)
    timeseries_for_timezones = pd.concat(timeseries_for_timezones)

    # merge the complete timeseries for each timezone into the groups to create
    # complete timeseries for each group
    if "report_date" in group_cols:
        complete_timeseries = complete_timeseries.merge(
            timeseries_for_timezones,
            on=["timezone", "report_date"],
            how="left",
            validate="m:m",
        )
    else:
        complete_timeseries = complete_timeseries.merge(
            timeseries_for_timezones.drop(columns=["report_date"]),
            on=["timezone"],
            how="left",
            validate="m:m",
        )
    complete_timeseries = complete_timeseries.drop(columns=["timezone"])

    # reindex the original dataframe onto the complete timeseries for each group. This
    # is a left join onto `complete_timeseries` (rather than an outer join) so that the
    # result always matches the target grid: any row in `df` whose "datetime_utc" isn't
    # part of its group's expected local year is dropped rather than kept as an extra
    # row alongside the grid's own hours.
    pre_completion_size = len(df)
    df = complete_timeseries.merge(
        df,
        on=(group_cols + ["datetime_utc"]),
        how="left",
        validate="1:1",
        indicator=True,
    ).sort_values(by=group_cols + ["datetime_utc"], ascending=True)
    added_count = (df["_merge"] == "left_only").sum()
    dropped_count = pre_completion_size - (df["_merge"] == "both").sum()
    df = df.drop(columns=["_merge"])

    if added_count > 0:
        logger.info(
            f"{added_count / len(df) * 100:.2f}% of timestamps were missing and filled by complete_hourly_timeseries()"
        )
    if dropped_count > 0:
        logger.warning(
            f"complete_hourly_timeseries() dropped {dropped_count} rows from the "
            "dataframe whose datetime_utc fell outside their group's expected "
            f"{year} local-year timeseries"
        )

    # fill values for missing timestamps
    df[columns_to_fill_with_zero] = df[columns_to_fill_with_zero].fillna(0.0)

    # forward and backfill columns within each group. This can be used for
    # non-numeric columns
    df[columns_to_bffill] = (
        df.groupby(group_cols, dropna=False)[columns_to_bffill].ffill().bfill()
    )

    return df


def filter_to_ba_local_year(df: pd.DataFrame, year: int) -> pd.DataFrame:
    """Filters an hourly, ba-level dataframe down to each ba's own complete local year.

    Plant-level hourly data is completed onto each plant's own physical timezone (see
    complete_hourly_timeseries), which is correct for the plant-level product. But a
    ba can have plants in more than one physical timezone (e.g. SOCO reports as
    US/Central but has some plants in America/New_York); once that plant-level data
    is aggregated up to the ba level, the result can span the union of two different
    local years -- an extra hour or two at the year boundary -- rather than a single,
    consistent ba-local year.

    Since every plant is already completed (and zero-filled for genuine gaps) onto
    its own local year before aggregation, any hour in a ba's own local year that's
    covered by at least one of its plants already has a real (possibly zero) value in
    the aggregate. So the fix is a simple filter rather than a further reindex: keep
    only the rows that fall within each ba's own native local year (from
    ba_reference.csv's "timezone_local"), dropping whatever hours the union of its
    plants' local years added beyond that.

    Args:
        df (pd.DataFrame): hourly, ba-level dataframe with "ba_code" and
            "datetime_utc" columns.
        year (int): the year to filter each ba to its own local year for.

    Returns:
        pd.DataFrame: `df` filtered to only the rows within each ba's own local year.
    """
    # check that there are no missing ba_codes in df, since this would drop data at the
    # end of this function
    if len(df[df["ba_code"].isna()]) > 0:
        raise ValueError(
            "The df passed into filter_to_ba_local_year() has missing ba_codes."
        )

    ba_reference = load_data.load_ba_reference()[["ba_code", "timezone_local"]]

    # only keep BAs that appear in df
    ba_codes_in_df = list(df["ba_code"].dropna().unique())
    # raise an error if any BAs in df are not in ba_reference
    missing_ba_codes = set(ba_codes_in_df) - set(ba_reference["ba_code"])
    if missing_ba_codes:
        raise ValueError(
            f"The following BAs are missing from ba_reference: {missing_ba_codes}"
        )
    ba_reference = ba_reference[ba_reference["ba_code"].isin(ba_codes_in_df)]
    # raise an error if any BAs are missing timezone_local
    if len(ba_reference[ba_reference["timezone_local"].isna()]) > 0:
        raise ValueError(
            f"The following BAs are missing timezone_local: {ba_reference[ba_reference['timezone_local'].isna()]['ba_code'].unique()}"
        )

    # create a dataframe that has the complete hourly timeseries for each timezone in
    # the ba_reference.
    timeseries_for_timezones = []
    for timezone in ba_reference["timezone_local"].unique():
        timezone_df = create_local_year_timestamps(year, timezone)[["datetime_utc"]]
        timezone_df["timezone_local"] = timezone
        timeseries_for_timezones.append(timezone_df)
    timeseries_for_timezones = pd.concat(timeseries_for_timezones, ignore_index=True)

    # this produces a dataframe with complete datetime_utc timestamps for each BA's local year
    ba_local_year_hours = ba_reference.merge(
        timeseries_for_timezones, on="timezone_local", how="left", validate="m:m"
    )[["ba_code", "datetime_utc"]]

    return df.merge(
        ba_local_year_hours, on=["ba_code", "datetime_utc"], how="inner", validate="m:1"
    )


def identify_hourly_data_source(eia923_allocated, cems, year):
    """Identifies whether there is hourly CEMS data available for each subplant-month.
    Possible categories:
        1. `cems`: For subplant-months for which we have hourly CEMS data for all CEMS
            units that make up that subplant, we will use the hourly values reported in
            CEMS.
        2. `partial_cems_subplant`: For subplant-months for which we have hourly CEMS data
            for only some of the CEMS units that make up a subplant, we will use the reported
            EIA-923 values to scale the partial hourly CEMS data from the other units to
            match the total value for the entire subplant. We will also calculate a partial
            subplant scaling factor for each data column (e.g. net generation, fuel
            consumption) by comparing the total monthly CEMS data to the monthly EIA-923 data.
        3. `partial_cems_plant`: when some subplants in a plant have CEMS data, use the shape
            from those subplants to shape the remaining generation from that plant.
            NOTE: This method only applies if the subplants missing CEMS data have a primary
            fuel that would report to CEMS (ie no clean generators). This prevents a diesel
            backup generator that reports to CEMS from being used to shape the generation of
            a nuclear plant (for example) that does not report to CEMS.
        4. `eia`: for subplant-months for which no hourly data is reported in CEMS, we will
            attempt to use EIA-930 data to assign an hourly profile to the monthly EIA-923 data
    Inputs:
        eia923_allocated:
        cems:
        year:
    Returns:
        eia923_allocated with new column `hourly_data_source`
    """

    # Note: We copy here to avoid modifying the original dataframe passed by the caller
    all_data = eia923_allocated.copy()

    # create a binary column indicating whether any data was reported in 923
    columns_to_test = [
        "net_generation_mwh",
        "fuel_consumed_mmbtu",
        "fuel_consumed_for_electricity_mmbtu",
        "co2_mass_lb",
    ]
    all_data = all_data.assign(
        reported_eia923=lambda x: np.where(
            x[columns_to_test].notnull().all(axis=1), 1, 0
        )
    )

    # identify which cems data only represents part of a subplant
    cems_status = identify_partial_cems_subplants(year, cems, eia923_allocated)

    # merge in the data source column from CEMS
    all_data = all_data.merge(
        cems_status,
        how="left",
        on=["plant_id_eia", "subplant_id", "report_date"],
        validate="m:1",
    )

    # for the remaining plants, identify the hourly data source as EIA
    all_data["hourly_data_source"] = all_data["hourly_data_source"].fillna("eia")
    all_data.drop(columns=["reported_eia923"], inplace=True)

    # identify the partial cems plants
    all_data = identify_partial_cems_plants(all_data)

    return all_data


def identify_partial_cems_subplants(
    year: int, cems: pd.DataFrame, eia923_allocated: pd.DataFrame
) -> pd.DataFrame:
    """Identifies subplants for which data for only some units is reported in CEMS.

    If the number of unique emissions_unit_id_epa reported in cems for a subplant is less than the
    number of units that make up the subplant per the subplant crosswalk, and the
    amount of fuel reported for that subplant in CEMS is less than 95% of the fuel
    reported for that subplant in EIA, then we mark the subplant-month as "partial cems"

    A subplant-month is also marked as "partial cems" if at least one of its units only
    reports generation to CEMS (see `identify_generation_only_cems_units`). The fuel
    and emissions of these units are missing from CEMS, so the EIA data is used
    instead, shaped using the CEMS data.

    This means that we will only use the cems data for this subplant month to shape the
    EIA data.

    Args:
        year (int): a four-digit year.
        cems (pd.DataFrame): hourly unit-level CEMS data.
        eia923_allocated (pd.DataFrame): monthly generator-level EIA-923 data.

    Returns:
        pd.DataFrame: the `hourly_data_source` ("cems" or "partial_cems_subplant") of
            each subplant-month in CEMS.
    """
    units_in_subplant = count_total_units_in_subplant(year)

    # aggregate cems data to plant-unit-month
    # NOTE: missing values are intentionally treated as zero here, since units with
    # missing fuel are identified separately below
    cems_unit_month_agg = (
        cems.groupby(
            ["plant_id_eia", "subplant_id", "emissions_unit_id_epa", "report_date"],
            dropna=False,
        )[["fuel_consumed_mmbtu", "gross_generation_mwh"]]
        .sum()
        .reset_index()
    )

    # create a dataframe that counts the number of units reported in CEMS in each subplant-month
    cems_units_reported = count_reported_units_in_subplant(cems_unit_month_agg)

    # count the units in each subplant-month that report generation but no fuel, since
    # their fuel and emissions are missing from CEMS
    generation_only_units = identify_generation_only_cems_units(cems_unit_month_agg)
    cems_units_reported = cems_units_reported.merge(
        generation_only_units,
        how="left",
        on=["plant_id_eia", "subplant_id", "report_date"],
        validate="1:1",
    )
    # subplant-months without generation-only units are known to have zero of them
    cems_units_reported["generation_only_units"] = cems_units_reported[
        "generation_only_units"
    ].fillna(0)

    # merge in the total number of units that exist in each subplant
    # this will allow us to compare where a subplant-month is missing data from one or more units
    cems_units_reported = cems_units_reported.merge(
        units_in_subplant,
        how="left",
        on=["plant_id_eia", "subplant_id"],
        validate="m:1",
    )

    # aggregate fuel reported in EIA by subplant month and merge into our cems units reported
    # This will allow us to compare whether reported fuel consumption is significantly less
    eia_subplant_month_agg = (
        eia923_allocated.groupby(
            ["report_date", "plant_id_eia", "subplant_id"], dropna=False
        )[["fuel_consumed_mmbtu"]]
        .sum(min_count=1)
        .reset_index()
    )
    cems_units_reported = cems_units_reported.merge(
        eia_subplant_month_agg,
        how="left",
        on=["plant_id_eia", "subplant_id", "report_date"],
        suffixes=("_cems", "_eia"),
        validate="1:1",
    )

    # identify which subplant-months have complete or partial cems data
    # subplant-months with missing units are partial if the number of CEMS reported
    # units is less than the total number of units in that subplant (with non-zero fuel
    # reported in CEMS), AND the total fuel reported in CEMS is less than 95% of the
    # non-zero fuel reported in EIA. The 95% threshold allows for small differences
    # between CEMS and EIA, e.g. if a unit's retirement date is incorrect
    missing_units = (
        cems_units_reported["reported_units_in_subplant"]
        < cems_units_reported["units_in_subplant"]
    ) & (cems_units_reported["fuel_consumed_mmbtu_cems"] > 0)
    cems_less_than_eia = (
        cems_units_reported["fuel_consumed_mmbtu_cems"]
        < (cems_units_reported["fuel_consumed_mmbtu_eia"] * 0.95)
    ) & (cems_units_reported["fuel_consumed_mmbtu_eia"] > 0)

    # subplant-months with generation-only units are always missing fuel in CEMS
    has_generation_only_units = cems_units_reported["generation_only_units"] > 0
    cems_status = cems_units_reported.assign(
        hourly_data_source=np.where(
            (missing_units & cems_less_than_eia) | has_generation_only_units,
            "partial_cems_subplant",
            "cems",
        )
    )
    generation_only_subplants = cems_status[has_generation_only_units]
    if len(generation_only_subplants) > 0:
        logger.info(
            f"Using EIA-923 data for {len(generation_only_subplants)} subplant-months "
            "with units that report generation but no fuel to CEMS "
            f"({generation_only_subplants['fuel_consumed_mmbtu_eia'].sum():,.0f} "
            "mmbtu in EIA-923):\n"
            + generation_only_subplants.groupby(
                ["plant_id_eia", "subplant_id"], dropna=False
            )[["fuel_consumed_mmbtu_cems", "fuel_consumed_mmbtu_eia"]]
            .sum(min_count=1)
            .to_string()
        )

    cems_status = cems_status[
        ["plant_id_eia", "subplant_id", "report_date", "hourly_data_source"]
    ]

    return cems_status


def identify_generation_only_cems_units(cems_unit_month: pd.DataFrame) -> pd.DataFrame:
    """Counts the units in each subplant-month that report positive gross generation
    but no fuel consumption to CEMS.

    Some units only report gross generation to CEMS and leave heat input and emissions
    blank (or zero) in every operating hour of the month, even though they burn fuel
    (e.g. Healy unit 2 and Sunnyside unit 1). Since a unit cannot generate without
    burning fuel, the fuel and emissions of these units are missing from CEMS, rather
    than zero. Units with blank or zero fuel for only some hours of the month (e.g.
    during start-up) are not identified, since their monthly fuel is positive.

    Args:
        cems_unit_month (pd.DataFrame): monthly unit-level CEMS data with
            "plant_id_eia", "subplant_id", "emissions_unit_id_epa", "report_date",
            "fuel_consumed_mmbtu" and "gross_generation_mwh" columns, where missing
            values have been summed as zero.

    Returns:
        pd.DataFrame: the number of generation-only units ("generation_only_units") in
            each subplant-month that has at least one.
    """
    generation_only = cems_unit_month[
        (cems_unit_month["fuel_consumed_mmbtu"] == 0)
        & (cems_unit_month["gross_generation_mwh"] > 0)
    ]
    generation_only_units = (
        generation_only.groupby(
            ["plant_id_eia", "subplant_id", "report_date"], dropna=False
        )["emissions_unit_id_epa"]
        .count()
        .reset_index()
        .rename(columns={"emissions_unit_id_epa": "generation_only_units"})
    )

    return generation_only_units


def count_total_units_in_subplant(year):
    # load the subplant crosswalk and identify unique emissions_unit_id_epas in each subplant
    units_in_subplant = (
        pd.read_csv(
            outputs_folder(f"{year}/subplant_crosswalk_{year}.csv.zip"),
            dtype=get_dtypes(),
            parse_dates=[
                "current_planned_generator_operating_date",
                "generator_retirement_date",
            ],
        )[
            [
                "plant_id_eia",
                "emissions_unit_id_epa",
                "subplant_id",
                "generator_retirement_date",
            ]
        ]
        .drop_duplicates()
        .dropna(subset="emissions_unit_id_epa")
    )

    # remove units that retired before the current year
    units_in_subplant = units_in_subplant[
        ~(units_in_subplant["generator_retirement_date"].dt.year < year)
    ]

    # get a count of the number of CEMS units in each subplant
    units_in_subplant = (
        units_in_subplant.groupby(["plant_id_eia", "subplant_id"], dropna=False)
        .count()["emissions_unit_id_epa"]
        .reset_index()
        .rename(columns={"emissions_unit_id_epa": "units_in_subplant"})
    )

    return units_in_subplant


def count_reported_units_in_subplant(cems_monthly):
    """Counts the number of units in each subplant-month in CEMS.

    Also sums the total fuel reported in each subplant-month to compare with EIA
    """

    reported_units_in_subplant = (
        cems_monthly.groupby(
            ["plant_id_eia", "subplant_id", "report_date"], dropna=False
        )
        .agg({"emissions_unit_id_epa": "count", "fuel_consumed_mmbtu": "sum"})
        .reset_index()
        .rename(columns={"emissions_unit_id_epa": "reported_units_in_subplant"})
    )

    return reported_units_in_subplant


def identify_partial_cems_plants(all_data):
    """Identifies subplants for which CEMS data is reported for at least one other subplant at the plant.

    Args:
        all_data: dataframe identifying the hourly data source for each subplant-month
    Returns:
        all_data with updated hourly_data_source column indicating partial cems plants
    """

    # create a column that indicates EIA-only subplant data
    all_data = all_data.assign(
        eia_data=lambda x: np.where(x.hourly_data_source == "eia", 1, 0)
    )

    # create a column that indicates whether cems data is reported
    all_data = all_data.assign(
        cems_data=lambda x: np.where(
            x.hourly_data_source.isin(["cems", "partial_cems_subplant"]), 1, 0
        )
    )

    # count the number of records for each plant-month that have EIA-only data and CEMS data
    partial_plant = (
        all_data.groupby(["plant_id_eia", "report_date"], dropna=False)[
            ["eia_data", "cems_data"]
        ]
        .sum()
        .reset_index()
    )

    # we want to identify plants where there is some EIA data and some cems data
    # if eia_data = 0, then all of the data for that plant-month is from cems
    # if if cems_data = 0, then all of the data for that plant-month is from EIA
    partial_plant = partial_plant[
        (partial_plant["eia_data"] > 0) & (partial_plant["cems_data"] > 0)
    ]

    # drop intermediate columns in-place
    partial_plant.drop(columns=["eia_data", "cems_data"], inplace=True)

    # merge this data into all_data
    all_data = all_data.merge(
        partial_plant,
        how="outer",
        on=["plant_id_eia", "report_date"],
        indicator="partial_plant",
        validate="m:1",
    )

    # Plants with these primary fuel types shouldn't be shaped using CEMS data --
    # any cems data is likely to be a backup generator and therefore not representative of overall generation.
    non_cems_fuels = CLEAN_FUELS + ["GEO"]

    # for plants where the data source is eia only, and it exists in partial plant,
    # change the source to partial_cems_plant
    # but only if the fuel type is consistent with CEMS fuel types
    # Battery storage isn't operated like the plant's combustion units, so it keeps the
    # eia source and is shaped with storage profiles (see
    # impute_hourly_profiles.calculate_storage_profiles)
    all_data.loc[
        (all_data["hourly_data_source"] == "eia")
        & (all_data["partial_plant"] == "both")
        & (
            ~all_data["plant_primary_fuel"].isin(non_cems_fuels)
        )  # CEMS data should only be used to shape if plant is primarilly fossil
        & (all_data["subplant_primary_fuel"] != "MWH"),
        "hourly_data_source",
    ] = "partial_cems_plant"

    # It is possible to have generators within a subplant assigned different hourly methods
    # due to the source code check above if subplant_id is mixing fuel types.
    # This was an issue before PR #239; this check will catch it if it reoccurs
    mixed_method_subplants = (
        all_data.groupby(
            [
                "plant_id_eia",
                "subplant_id",
                "report_date",
            ],
            dropna=False,
        )
        .nunique()
        .reset_index()
    )
    mixed_method_subplants = mixed_method_subplants[
        mixed_method_subplants.hourly_data_source > 1
    ]
    if len(mixed_method_subplants) > 0:
        # Check for subplants with mixed hourly data sources,
        # likely resulting from mixed fuel types.
        # If subplant_id assignment is working, there shouldn't be any
        print(mixed_method_subplants)
        raise Exception(
            f"ERROR: {len(mixed_method_subplants)} subplant-months have multiple hourly methods assigned."
        )

    # remove the intermediate indicator columns in-place
    all_data.drop(
        columns=[
            "partial_plant",
            "eia_data",
            "cems_data",
        ],
        inplace=True,
    )

    return all_data


def filter_unique_cems_data(cems, partial_cems):
    """Removes subplant-months from cems that also appear in partial_cems."""
    # filter the cems data to remove data that was scaled in partial_cems
    partial_cems_subplant_months = partial_cems[
        ["plant_id_eia", "subplant_id", "report_date"]
    ].drop_duplicates()
    filtered_cems = cems.merge(
        partial_cems_subplant_months,
        how="outer",
        on=["plant_id_eia", "subplant_id", "report_date"],
        indicator="source",
        validate="m:1",
    )

    filtered_cems = filtered_cems[filtered_cems["source"] == "left_only"]
    filtered_cems.drop(columns=["source"], inplace=True)

    return filtered_cems


def aggregate_subplant_data_to_fleet(
    combined_subplant_data: pd.DataFrame,
    plant_attributes_table: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
) -> pd.DataFrame:
    """Group plant data by BA and fuel category (fleet).

    Args:
        combined_subplant_data (pd.DataFrame): the combined subplant data.
        plant_attributes_table (pd.DataFrame): the plant attributes table with the
            BA code of each plant.
        primary_fuel_table (pd.DataFrame): table with subplant and plant-level fuels
        year (int): the data year

    Raises:
        UserWarning: if no BA or fuel category can be assigned to any subplant

    Returns:
        pd.DataFrame: a data frame grouped by fuel category and BA
    """

    # Assign fleet to subplant data
    ba_fuel_data = assign_fleet_to_subplant_data(
        combined_subplant_data,
        plant_attributes_table,
        primary_fuel_table,
        year,
        ba_col="ba_code",
        primary_fuel_col="subplant_primary_fuel",
        fuel_category_col="fuel_category",
    )

    # drop subplants that have missing fuel category and no generation or fuel data
    # (either reported as zero or missing). This prevents them from creating blank
    # entries in the power sector results data
    ba_fuel_data = ba_fuel_data[
        ~(
            ba_fuel_data["fuel_category"].isna()
            & (ba_fuel_data["net_generation_mwh"].fillna(0) == 0)
            & (ba_fuel_data["fuel_consumed_for_electricity_mmbtu"].fillna(0) == 0)
        )
    ]

    # if the input data is hourly, aggregate at the hourly level
    if "datetime_utc" in ba_fuel_data.columns:
        agg_cols = ["ba_code", "fuel_category", "datetime_utc", "report_date"]
    else:
        agg_cols = ["ba_code", "fuel_category", "report_date"]
    # include any energy storage data, which is only available at the monthly level
    data_columns = DATA_COLUMNS + [
        column for column in STORAGE_DATA_COLUMNS if column in ba_fuel_data.columns
    ]
    ba_fuel_data = (
        ba_fuel_data.groupby(agg_cols, dropna=False)[data_columns]
        .sum(min_count=1)
        .reset_index()
    )

    return ba_fuel_data


def aggregate_cems_to_subplant(cems):
    GROUPBY_COLUMNS = ["plant_id_eia", "subplant_id", "datetime_utc", "report_date"]

    cems_columns_to_aggregate = [
        "gross_generation_mwh",
        # "steam_load_lbs",
        "fuel_consumed_mmbtu",
        "co2_mass_lb",
        "ch4_mass_lb",
        "n2o_mass_lb",
        "nox_mass_lb",
        "so2_mass_lb",
        "co2_mass_lb_adjusted",
        "ch4_mass_lb_adjusted",
        "n2o_mass_lb_adjusted",
        "nox_mass_lb_adjusted",
        "so2_mass_lb_adjusted",
    ]

    cems["missing_hg"] = flag_missing_hg(cems)
    subplant_cems = (
        cems.groupby(GROUPBY_COLUMNS, dropna=False)[
            cems_columns_to_aggregate + ["missing_hg"]
        ]
        .sum()
        .reset_index()
    )

    # Hg is summed separately so that it remains missing in subplant-hours where no
    # unit reported Hg, and is only kept where every operating unit reported Hg. Both
    # groupbys use the same keys, so their rows are aligned.
    subplant_cems["hg_mass_lb"] = (
        cems.groupby(GROUPBY_COLUMNS, dropna=False)["hg_mass_lb"]
        .sum(min_count=1)
        .to_numpy()
    )
    subplant_cems = remove_incomplete_hg(subplant_cems)

    subplant_cems = apply_dtypes(subplant_cems)

    return subplant_cems


def remove_incomplete_hg_data(
    cems: pd.DataFrame, eia923_allocated: pd.DataFrame
) -> pd.DataFrame:
    """Removes unit-level Hg data from subplants and months in the `cems` dataframe
    that cannot have complete Hg data, and sets Hg to zero in hours without fuel
    consumption.

    MATS Hg data is only reported for some units, so Hg is only kept for subplants
    that report to MATS (report Hg in at least one hour of the year), so that subplants
    without Hg monitoring remain blank rather than zero in hours without fuel
    consumption. Hg is also removed from subplant-months with fuel consumption that is
    not reported in CEMS (the hourly data source is not "cems" in EIA-923), since Hg
    data for these months is not complete.

    For the remaining data, missing Hg values in hours with no fuel consumption (zero
    or missing in CEMS) are set to zero, so that Hg is only missing for operating hours
    with missing data. Missing Hg values in operating hours are not filled, and make
    any aggregation of that hour incomplete (see `helpers.flag_missing_hg()`).

    Args:
        cems (pd.DataFrame): hourly unit-level CEMS data with `hg_mass_lb` and
            `subplant_id` columns
        eia923_allocated (pd.DataFrame): EIA-923 data with a `hourly_data_source` column

    Returns:
        pd.DataFrame: CEMS data where `hg_mass_lb` is missing for subplants that don't
            report to MATS and for subplant-months with fuel that is not in CEMS
    """
    subplant_keys = ["plant_id_eia", "subplant_id"]
    month_keys = subplant_keys + ["report_date"]

    # subplants that report to MATS
    mats_subplants = pd.MultiIndex.from_frame(
        cems.loc[cems["hg_mass_lb"].notna(), subplant_keys].drop_duplicates()
    )
    # subplant-months with fuel consumption that is not reported in CEMS
    non_cems = pd.MultiIndex.from_frame(
        eia923_allocated.loc[
            (eia923_allocated["hourly_data_source"] != "cems")
            & (eia923_allocated["fuel_consumed_mmbtu"] > 0),
            month_keys,
        ].drop_duplicates()
    )

    keep_hg = pd.MultiIndex.from_frame(cems[subplant_keys]).isin(
        mats_subplants
    ) & ~pd.MultiIndex.from_frame(cems[month_keys]).isin(non_cems)
    removed_hg = cems.loc[~keep_hg & cems["hg_mass_lb"].notna()]
    logger.info(
        f"Removing {removed_hg['hg_mass_lb'].sum():.1f} lb of Hg data from "
        f"{len(removed_hg[month_keys].drop_duplicates())} subplant-months with fuel "
        "consumption that is not reported in CEMS."
    )
    cems.loc[~keep_hg, "hg_mass_lb"] = np.nan
    cems.loc[
        keep_hg & cems["hg_mass_lb"].isna() & ~(cems["fuel_consumed_mmbtu"] > 0),
        "hg_mass_lb",
    ] = 0

    return cems
