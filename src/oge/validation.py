import pandas as pd
import numpy as np

import oge.load_data as load_data
from oge.anomaly_screening import flag_cems_outliers
from oge.column_checks import get_dtypes
from oge.helpers import create_plant_ba_table
from oge.filepaths import reference_table_folder, outputs_folder
from oge.logging_util import get_logger
from oge.constants import (
    earliest_data_year,
    latest_validated_year,
    current_early_release_year,
)

logger = get_logger(__name__)


# DATA PIPELINE VALIDATION FUNCTIONS
########################################################################################


def validate_year(year):
    """Raises a warning if the year specified is not known to work with the pipeline.

    Args:
        year (_type_): a four-digit year.

    Raises:
        UserWarning: if `year` is not supported.
    """
    start = earliest_data_year
    end = latest_validated_year
    year_warning = f"""
    #########################################################################
    Invalid year. The data pipeline has only been validated to work for years 
    {start}-{end}. 
    
    Input data for {end + 1} should be available from the EIA in Fall {end + 2} and we 
    will work to validate that the pipeline works with {end + 1} data as soon as 
    possible after the data is released.

    If you are looking to run the pipeline with Early Release data, check that
    this data is available and integrated into PUDL, then update 
    `constants.current_early_release_year`
    #########################################################################
    """
    if (year == current_early_release_year) and (year != latest_validated_year):
        logger.warning(
            f"Running pipeline with unvalidated Early Release data for {year}"
        )
    if year < earliest_data_year or year > current_early_release_year:
        raise UserWarning(year_warning)


def check_allocated_gf_matches_input_gf(year, gen_fuel_allocated):
    """
    Checks that the allocated generation and fuel from EIA-923 matches the input totals.

    We use np.isclose() to identify any values that are off by more than 1e-9% different
    from the total input generation or fuel.
    """
    gf = load_data.load_pudl_table("out_eia923__monthly_generation_fuel_combined", year)
    plant_total_gf = gf.groupby(["plant_id_eia", "energy_source_code"], dropna=False)[
        [
            "net_generation_mwh",
            "fuel_consumed_mmbtu",
            "fuel_consumed_for_electricity_mmbtu",
        ]
    ].sum(min_count=1)

    plant_total_alloc = gen_fuel_allocated.groupby(
        ["plant_id_eia", "energy_source_code"], dropna=False
    )[
        [
            "net_generation_mwh",
            "fuel_consumed_mmbtu",
            "fuel_consumed_for_electricity_mmbtu",
        ]
    ].sum(min_count=1)

    mismatched_allocation = plant_total_gf.merge(
        plant_total_alloc,
        how="outer",
        on=["plant_id_eia", "energy_source_code"],
        validate="1:1",
        suffixes=("_gf", "_alloc"),
        indicator="source_table",
    )
    mismatched_allocation = mismatched_allocation[
        mismatched_allocation[
            [
                "net_generation_mwh_gf",
                "fuel_consumed_mmbtu_gf",
                "fuel_consumed_for_electricity_mmbtu_gf",
                "net_generation_mwh_alloc",
                "fuel_consumed_mmbtu_alloc",
                "fuel_consumed_for_electricity_mmbtu_alloc",
            ]
        ].sum(axis=1)
        != 0
    ]
    mismatched_allocation["source_table"] = mismatched_allocation["source_table"].map(
        {"left_only": "input_gf", "right_only": "allocated_gf", "both": "both"}
    )
    mismatched_allocation = mismatched_allocation[
        ~np.isclose(
            mismatched_allocation["net_generation_mwh_gf"],
            mismatched_allocation["net_generation_mwh_alloc"],
            atol=0.0001,
        )
        | ~np.isclose(
            mismatched_allocation["fuel_consumed_mmbtu_gf"],
            mismatched_allocation["fuel_consumed_mmbtu_alloc"],
            atol=0.0001,
        )
        | ~np.isclose(
            mismatched_allocation["fuel_consumed_for_electricity_mmbtu_gf"],
            mismatched_allocation["fuel_consumed_for_electricity_mmbtu_alloc"],
            atol=0.0001,
        )
    ]

    if len(mismatched_allocation) > 0:
        # rearrange columnes and shorten column names
        mismatched_allocation = mismatched_allocation[
            [
                "net_generation_mwh_gf",
                "fuel_consumed_mmbtu_gf",
                "fuel_consumed_for_electricity_mmbtu_gf",
                "net_generation_mwh_alloc",
                "fuel_consumed_mmbtu_alloc",
                "fuel_consumed_for_electricity_mmbtu_alloc",
                "source_table",
            ]
        ]
        mismatched_allocation = mismatched_allocation.rename(
            columns={
                "net_generation_mwh_gf": "gen_gf",
                "net_generation_mwh_alloc": "gen_alloc",
                "fuel_consumed_mmbtu_gf": "fuel_gf",
                "fuel_consumed_mmbtu_alloc": "fuel_alloc",
                "fuel_consumed_for_electricity_mmbtu_gf": "e_fuel_gf",
                "fuel_consumed_for_electricity_mmbtu_alloc": "e_fuel_alloc",
            }
        )

        logger.warning(
            f"There are {len(mismatched_allocation)} plant/fuel combinations with "
            "non-zero (missing) net generation or fuel consumed that are different "
            "in allocated EIA-923 and EIA-923 Input"
        )
        logger.warning("\n" + limit_error_output_df(mismatched_allocation).to_string())


def flag_possible_primary_fuel_mismatches(plant_primary_fuel, year):
    """
    Since we do not know exactly how plants are assigned to fuel categories in EIA-930,
    it is possible that the primary fuel we assign to the plant may differ from the
    primary fuel category used in EIA-930. The most likely source of this disconnect is
    if these plants are assigned a primary fuel based on the type of generation with the
    highest nameplate capacity (since this is relatively static over time), rather than
    based on fuel consumption (which may change year-to-year).

    This test identifies where the primary fuel that the pipeline assigns would lead to
    the plant being categorized under a different fuel category than if a capacity-based
    method were used.

    Plants flagged by this test are not necessarily incorrectly assigned, but rather
    this is intended to bring this issue to our attention as a potential source of
    inconsistency.
    """
    test = plant_primary_fuel.copy()[
        ["plant_id_eia", "plant_primary_fuel_from_capacity_mw", "plant_primary_fuel"]
    ]

    for esc_column in ["plant_primary_fuel_from_capacity_mw", "plant_primary_fuel"]:
        # load the fuel category table
        energy_source_groups = pd.read_csv(
            reference_table_folder("energy_source_groups.csv"),
            dtype=get_dtypes(),
        )[["energy_source_code", "fuel_category_eia930"]].rename(
            columns={
                "energy_source_code": esc_column,
                "fuel_category_eia930": f"{esc_column}_category",
            }
        )

        # assign a fuel category to the monthly eia data
        test = test.merge(
            energy_source_groups,
            how="left",
            on=esc_column,
            validate="m:1",
        )

    mismatched_primary_fuels = test[
        (
            test["plant_primary_fuel_from_capacity_mw_category"]
            != test["plant_primary_fuel_category"]
        )
        & (~test["plant_primary_fuel_from_capacity_mw_category"].isna())
    ]

    if len(mismatched_primary_fuels) > 0:
        logger.warning(
            f"There are {len(mismatched_primary_fuels)} plants where the assigned primary fuel doesn't match the capacity-based primary fuel.\nIt is possible that these plants will categorized as a different fuel in EIA-930"
        )
        logger.warning(
            "\n"
            + limit_error_output_df(
                mismatched_primary_fuels.merge(
                    create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                    how="left",
                    on="plant_id_eia",
                    validate="m:1",
                )
            ).to_string()
        )


def test_for_negative_values(df, year):
    """Checks that there are no unexpected negative values in the data."""
    logger.info("Checking that fuel and emissions values are positive...  ")
    columns_that_can_be_negative = ["net_generation_mwh"]
    negative_warnings = 0
    for column in df.columns:
        # if the column is allowed to be negative, skip the test
        if column in columns_that_can_be_negative:
            pass
        else:
            # if the column is not numeric, skip the test
            if pd.api.types.is_numeric_dtype(df[column].dtype):
                negative_test = df[df[column] < 0]
                if not negative_test.empty:
                    logger.warning(
                        f"There are {len(negative_test)} records where {column} is negative."
                    )
                    if (
                        "plant_id_eia" in negative_test.columns
                        or negative_test.index.name == "plant_id_eia"
                    ):
                        logger.warning(
                            limit_error_output_df(
                                negative_test[
                                    [
                                        col
                                        for col in df.columns
                                        if col
                                        in [
                                            "report_date",
                                            "plant_id_eia",
                                            "generator_id",
                                            "energy_source_code",
                                            "prime_mover_code",
                                            column,
                                        ]
                                    ]
                                ]
                            )
                            .merge(
                                create_plant_ba_table(year)[
                                    ["plant_id_eia", "ba_code"]
                                ],
                                how="left",
                                on="plant_id_eia",
                                validate="m:1",
                            )
                            .to_string()
                        )
                    else:
                        logger.warning(
                            limit_error_output_df(
                                negative_test[
                                    [
                                        col
                                        for col in df.columns
                                        if col
                                        in [
                                            "report_date",
                                            "plant_id_eia",
                                            "generator_id",
                                            "energy_source_code",
                                            "prime_mover_code",
                                            column,
                                        ]
                                    ]
                                ]
                            ).to_string()
                        )
                    negative_warnings += 1
            else:
                pass
    if negative_warnings > 0:
        logger.error("The above negative values are errors and must be fixed!")
    else:
        logger.info("OK")
    return negative_test


def test_for_missing_values(df, skip_cols: list = []):
    """Checks that there are no unexpected missing values in the output data."""
    logger.info("Checking that no values are missing...  ")
    missing_warnings = 0

    for column in df.columns:
        missing_test = df[df[column].isna()]
        if not missing_test.empty and column not in skip_cols:
            logger.warning(
                f"There are {len(missing_test)} records where {column} is missing."
            )
            missing_warnings += 1
    if missing_warnings > 0:
        logger.error("The above missing values are errors and must be fixed")
    else:
        logger.info("OK")
    return missing_test


def test_for_missing_rates_with_positive_generation(
    df: pd.DataFrame, rate_cols: list[str]
) -> pd.DataFrame:
    """Checks that emission rates are not missing where net generation is positive.

    Generated emission rates are expected to be blank where there are emissions but
    net generation is zero or negative, so `test_for_missing_values` skips them. A
    blank rate where net generation is positive is still unexpected, e.g. if a mass
    was dropped when aggregating generators or plants into a region or fleet.

    Args:
        df (pd.DataFrame): data frame with a `net_generation_mwh` column and the rate
            columns.
        rate_cols (list[str]): rate columns to check. Columns not in `df` are skipped.

    Returns:
        pd.DataFrame: the records with positive net generation and a missing rate.
    """
    logger.info(
        "Checking that no rates are missing where net generation is positive..."
    )
    rate_cols = [column for column in rate_cols if column in df.columns]
    positive_generation = df["net_generation_mwh"] > 0
    missing_rate = df[rate_cols].isna().any(axis=1)
    missing_test = df[positive_generation & missing_rate]
    for column in rate_cols:
        missing_count = (positive_generation & df[column].isna()).sum()
        if missing_count > 0:
            logger.warning(
                f"There are {missing_count} records with positive net generation "
                f"where {column} is missing."
            )
    if not missing_test.empty:
        logger.error("The above missing rates are errors and must be fixed")
    else:
        logger.info("OK")
    return missing_test


def check_for_capacity_factors_above_one(df: pd.DataFrame) -> pd.DataFrame:
    """Warns about plants whose annual capacity factor is greater than 1, i.e. that
    generated more than their nameplate capacity could in every hour of the year.

    These are not corrected, since they point to problems in the input data rather
    than in the capacity factor, such as missing capacity (e.g. generators that are
    still testing and not yet counted as operating) or net generation that is too
    high (e.g. CEMS gross generation that is much higher than EIA-923 net generation).

    Args:
        df (pd.DataFrame): annual plant data with 'plant_id_eia', 'capacity_mw',
            'net_generation_mwh' and 'capacity_factor' columns.

    Returns:
        pd.DataFrame: the plants whose capacity factor is greater than 1.
    """
    logger.info("Checking that capacity factors are not greater than 1...  ")
    above_one = df[df["capacity_factor"] > 1]
    if not above_one.empty:
        logger.warning(
            f"There are {len(above_one)} plants with a capacity factor greater than 1, "
            "which suggests that their capacity is missing or their net generation is "
            "too high:"
        )
        logger.warning(
            "\n"
            + limit_error_output_df(
                above_one[
                    [
                        column
                        for column in [
                            "plant_id_eia",
                            "plant_name_eia",
                            "fuel_category",
                            "capacity_mw",
                            "net_generation_mwh",
                            "capacity_factor",
                        ]
                        if column in above_one.columns
                    ]
                ].sort_values("capacity_factor", ascending=False)
            ).to_string()
        )
    else:
        logger.info("OK")
    return above_one


def check_for_1_to_many_subplant_mappings(
    subplant_crosswalk: pd.DataFrame, plant_part: str
):
    """
    Each generator_id or emissions_unit_id at a plant should only be mapped to a single
    subplant_id. This test checks this.

    plant_part is either "generator_id" or "emissions_unit_id_eia"
    """
    test = subplant_crosswalk[
        ["plant_id_eia", plant_part, "subplant_id"]
    ].drop_duplicates()
    test = test[
        (~test[plant_part].isna())
        & (test.duplicated(subset=["plant_id_eia", plant_part], keep=False))
    ]
    if len(test) > 0:
        print(test)
        raise UserWarning(
            f"The subplant crosswalk contains 1:m mappings of {plant_part} to subplant_id."
        )


def check_for_orphaned_cc_part_in_subplant(subplant_crosswalk, year):
    """
    Combined cycle generators contain a steam part (CA) and turbine part (CT) that are
    linked together. Thus, our subplant groups that contain one part of a combined cycle
    plant should always in theory contain the other part as well. This test checks that
    both parts exist in a subplant if one exists.

    Besides CT and CA prime movers, there is also CS prime movers which represent a
    "single shaft" combined cycle unit where the steam and turbine parts share a single
    generator. These prime movers are allowed to be by themselves in a subplant, as are
    CC prime movers, which represent a "total unit."
    """
    # for each subplant, identify a list of all CC prime movers in that subplant
    cc_subplants = subplant_crosswalk.groupby(["plant_id_eia", "subplant_id"])[
        "prime_mover_code"
    ].agg(["unique"])
    cc_subplants["unique_cc_pms"] = [
        ",".join(map(str, L)) for L in cc_subplants["unique"]
    ]
    cc_subplants = cc_subplants.drop(columns="unique")
    # identify where there are subplants that only contain a single CC part
    orphaned_cc_parts = cc_subplants[
        (cc_subplants["unique_cc_pms"] == "CA")
        | (cc_subplants["unique_cc_pms"] == "CT")
    ]
    if len(orphaned_cc_parts) > 0:
        logger.warning(
            f"There are {len(orphaned_cc_parts)} subplants that only contain one part of a combined cycle system.\nSubplants that represent combined cycle generation should contain both CA and CT parts."
        )
        id2ba = (
            create_plant_ba_table(year).set_index("plant_id_eia")["ba_code"].to_dict()
        )
        logger.warning(
            "\n"
            + limit_error_output_df(
                orphaned_cc_parts.assign(
                    ba_code=[
                        id2ba[i]
                        for i in orphaned_cc_parts.index.get_level_values(
                            "plant_id_eia"
                        )
                    ]
                )
            ).to_string()
        )


def test_chp_allocation(df):
    """Checks that the CHP allocation didn't create any anomalous values."""
    logger.info(
        "Checking that total fuel consumed >= fuel consumed for electricity...  "
    )

    chp_allocation_test = df[
        df["fuel_consumed_for_electricity_mmbtu"] > df["fuel_consumed_mmbtu"]
    ]
    if not chp_allocation_test.empty:
        raise UserWarning(
            f"There are {len(chp_allocation_test)} records where fuel consumed for electricity is greater than total fuel consumption. Check `chp_allocation_test` for complete list"
        )
    else:
        logger.info("OK")

    return chp_allocation_test


def test_for_missing_energy_source_code(
    df: pd.DataFrame, drop_missing: bool = False
) -> pd.DataFrame:
    """Checks that there are no missing energy source codes

    Args:
        df (pd.DataFrame): the data to check, containing an energy_source_code column
        drop_missing (bool, optional): Whether to drop data that has a missing energy
            source code. Defaults to False.

    Returns:
        pd.DataFrame: Only returned if drop_missing is True
    """
    logger.info("Checking that there are no missing energy source codes...  ")
    missing_esc_test = df[(df["energy_source_code"].isna())]
    if not missing_esc_test.empty:
        logger.warning(
            f"There are {len(missing_esc_test)} records where there is a missing energy source code associated with non-zero fuel consumption."
        )
        logger.warning(limit_error_output_df(missing_esc_test).to_string())
        if drop_missing:
            logger.warning("These entries will be removed from the dataframe")
            df = df[~(df["energy_source_code"].isna())]
    else:
        logger.info("OK")

    # if missing are being dropped, return the df with the dropped entries
    if drop_missing:
        return df


def check_non_missing_cems_co2_values_unchanged(cems_original, cems):
    """Checks that no non-missing CO2 values were modified during the process of
    filling."""
    logger.info(
        "Checking that original CO2 data in CEMS was not modified by filling missing values...",
    )
    # only keep non-zero and non-missing co2 values, since these should have not been modified
    cems_original = cems_original.loc[
        cems_original["co2_mass_lb"] > 0,
        ["plant_id_eia", "emissions_unit_id_epa", "datetime_utc", "co2_mass_lb"],
    ]
    test_fill = cems_original.merge(
        cems[["plant_id_eia", "emissions_unit_id_epa", "datetime_utc", "co2_mass_lb"]],
        how="left",
        on=["plant_id_eia", "emissions_unit_id_epa", "datetime_utc"],
        validate="1:1",
        suffixes=("_original", "_postfill"),
    )
    test_fill["diff"] = (
        test_fill["co2_mass_lb_postfill"] - test_fill["co2_mass_lb_original"]
    )
    num_nonzero_rows = len(test_fill[test_fill["diff"] != 0])
    if num_nonzero_rows > 0:
        logger.warning(
            f"There are {num_nonzero_rows} non-missing CO2 CEMS records that were modified by `fill_cems_missing_co2` in error"
        )
    else:
        logger.info("OK")


def check_removed_data_is_empty(cems: pd.DataFrame, rows_to_remove: pd.Series) -> None:
    """
    Checks that the rows removed by `data_cleaning.remove_cems_with_zero_monthly_data()`
    don't actually contain non-zero data

    Args:
        cems (pd.DataFrame): The CEMS data to check
        rows_to_remove (pd.Series): A boolean series of rows to remove
    """
    columns_to_check = [
        "gross_generation_mwh",
        "steam_load_lbs",
        "fuel_consumed_mmbtu",
        "co2_mass_lb",
        "nox_mass_lb",
        "so2_mass_lb",
    ]
    # get a count of the number of observations with the zero data flag
    check_that_data_is_zero = cems.loc[
        rows_to_remove,
        [col for col in columns_to_check if col in cems.columns],
    ].sum(numeric_only=True)
    if check_that_data_is_zero.sum() > 0:
        logger.warning("Some data being removed has non-zero data associated with it:")
        logger.warning(
            "\n" + limit_error_output_df(check_that_data_is_zero).to_string()
        )


def check_missing_or_zero_generation_matches(combined_gen_data, year):
    """checks that gross generation is positive when net generation is positive.

    This could indicate an issue with missing data or incorrect subplant matching.
    """

    # identify when there is zero or NA gross generation associated with positive net generation
    missing_gross_gen = combined_gen_data[
        (combined_gen_data["net_generation_mwh"] > 0)
        & (combined_gen_data["gross_generation_mwh"] == 0)
    ]

    # identify when there is zero or NA net generation associated with nonzero gross generation
    missing_net_gen = combined_gen_data[
        (combined_gen_data["gross_generation_mwh"] > 0)
        & (combined_gen_data["net_generation_mwh"] == 0)
    ]

    if len(missing_gross_gen) > 0:
        unique_plants = len(missing_gross_gen[["plant_id_eia"]].drop_duplicates())
        unique_subplants = len(
            missing_gross_gen[["plant_id_eia", "subplant_id"]].drop_duplicates()
        )
        # NOTE: this specific issue may be due to generators that report "AM" frequency
        # data and EIA has allocated the generation to the wrong month
        logger.warning(
            f"There are {unique_subplants} subplants at {unique_plants} plants for which there is zero gross generation associated with positive net generation."
        )
        logger.warning(
            "\n"
            + limit_error_output_df(
                identify_reporting_frequency(
                    missing_gross_gen[
                        [
                            "plant_id_eia",
                            "subplant_id",
                            "report_date",
                            "gross_generation_mwh",
                            "net_generation_mwh",
                            "data_source",
                        ]
                    ],
                    year,
                )
            )
            .merge(
                create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                how="left",
                on="plant_id_eia",
                validate="m:1",
            )
            .to_string()
        )

    if len(missing_net_gen) > 0:
        unique_plants = len(missing_net_gen[["plant_id_eia"]].drop_duplicates())
        unique_subplants = len(
            missing_net_gen[["plant_id_eia", "subplant_id"]].drop_duplicates()
        )
        logger.warning(
            f"There are {unique_subplants} subplants at {unique_plants} plants for which there is zero net generation associated with positive gross generation."
        )
        logger.warning(
            "\n"
            + limit_error_output_df(
                identify_reporting_frequency(
                    missing_net_gen[
                        [
                            "plant_id_eia",
                            "subplant_id",
                            "report_date",
                            "gross_generation_mwh",
                            "net_generation_mwh",
                            "data_source",
                        ]
                    ],
                    year,
                )
            )
            .merge(
                create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                how="left",
                on="plant_id_eia",
                validate="m:1",
            )
            .to_string()
        )


def identify_reporting_frequency(df: pd.DataFrame, year: int) -> pd.DataFrame:
    """Identifies if EIA data was reported as an annual total or monthly totals.

    The reporting frequency comes from the code that EIA-923 reports for each prime
    mover and energy source in the generation and fuel table. "A" means the data was
    reported as an annual total, while "M" and "AM" mean that monthly values were
    reported. A plant is labeled "annual" or "monthly" if all of its prime mover and
    energy source records have the same frequency, and "multiple" if they don't.
    These codes are only available from 2018, so plants without a code are labeled
    "assumed_monthly", following PUDL's EIA-923 allocation.

    Args:
        df (pd.DataFrame): the data to identify the reporting frequency of
        year (int): the data year

    Returns:
        pd.DataFrame: df with the `eia_data_resolution` column added
    """
    # load the reporting frequency of each prime mover and energy source
    frequency = load_data.load_pudl_table(
        "out_eia923__monthly_generation_fuel_combined",
        year,
        columns=["plant_id_eia", "reporting_frequency_code_prime_mover_energy_source"],
    )
    frequency = frequency.rename(
        columns={
            "reporting_frequency_code_prime_mover_energy_source": "eia_data_resolution"
        }
    )
    # "AM" respondents report monthly values on the annual form
    frequency["eia_data_resolution"] = frequency["eia_data_resolution"].replace(
        {"A": "annual", "AM": "monthly", "M": "monthly"}
    )

    # label plants whose records have different frequencies as "multiple"
    frequency = frequency.dropna(subset="eia_data_resolution").drop_duplicates()
    is_mixed = frequency["plant_id_eia"].duplicated(keep=False)
    frequency.loc[is_mixed, "eia_data_resolution"] = "multiple"
    frequency = frequency.drop_duplicates()

    # merge the data resolution column into the EIA data, and assume that plants
    # without a reporting frequency code report monthly
    eia_data = df.merge(frequency, how="left", on="plant_id_eia", validate="m:1")
    eia_data["eia_data_resolution"] = eia_data["eia_data_resolution"].fillna(
        "assumed_monthly"
    )
    return eia_data


def identify_anomalous_annual_plant_gtn_ratios(annual_plant_ratio, year):
    """Identifies when net generation for a plant is substantially higher or lower
    than gross generation."""

    anomalous_gtn = annual_plant_ratio[
        (annual_plant_ratio["annual_plant_ratio"] > 1.25)
        | (annual_plant_ratio["annual_plant_ratio"] < 0.5)
    ]

    if len(anomalous_gtn) > 0:
        logger.warning(
            "The following plants have annual net generation that is >125% or <50% of annual gross generation:"
        )
        logger.warning(
            "\n"
            + limit_error_output_df(
                anomalous_gtn[
                    [
                        "plant_id_eia",
                        "gross_generation_mwh",
                        "net_generation_mwh",
                        "annual_plant_ratio",
                    ]
                ].sort_values(by="annual_plant_ratio", ascending=False)
            )
            .merge(
                create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                how="left",
                on="plant_id_eia",
                validate="m:1",
            )
            .to_string()
        )


def validate_gross_to_net_conversion(cems, eia923_allocated, year):
    """checks whether the calculated net generation matches the reported net generation
    from EIA-923 at the annual plant level."""
    logger.info(
        "Checking that calculated net generation matches reported net generation in EIA-923...  "
    )
    # merge together monthly subplant totals from EIA and calculated from CEMS
    eia_netgen = (
        eia923_allocated.groupby(
            ["plant_id_eia", "subplant_id", "report_date"], dropna=False
        )[["net_generation_mwh"]]
        .sum(min_count=1)
        .reset_index()
        .dropna(subset="net_generation_mwh")
    )
    calculated_netgen = (
        cems.groupby(["plant_id_eia", "subplant_id", "report_date"], dropna=False)[
            "net_generation_mwh"
        ]
        .sum()
        .reset_index()
    )
    validated_ng = eia_netgen.merge(
        calculated_netgen,
        how="inner",
        on=["plant_id_eia", "subplant_id", "report_date"],
        suffixes=("_eia", "_calc"),
        validate="1:1",
    )

    validated_ng = validated_ng.groupby("plant_id_eia")[
        ["net_generation_mwh_eia", "net_generation_mwh_calc"]
    ].sum()

    validated_ng = validated_ng.round(3)
    validated_ng = validated_ng[
        validated_ng[["net_generation_mwh_eia", "net_generation_mwh_calc"]].sum(axis=1)
        != 0
    ]

    validated_ng["pct_error"] = (
        validated_ng["net_generation_mwh_calc"] - validated_ng["net_generation_mwh_eia"]
    ) / validated_ng["net_generation_mwh_eia"]

    cems_net_not_equal_to_eia = validated_ng[validated_ng["pct_error"] != 0]

    # get the gtn method used for these plants
    gtn_method = cems.loc[
        cems["plant_id_eia"].isin(list(cems_net_not_equal_to_eia.index)),
        ["plant_id_eia", "gtn_method"],
    ].drop_duplicates()
    gtn_method["gtn_method"] = gtn_method["gtn_method"].astype(str)
    gtn_method = (
        gtn_method.groupby("plant_id_eia").agg(["unique"]).droplevel(level=1, axis=1)
    )
    cems_net_not_equal_to_eia = cems_net_not_equal_to_eia.merge(
        gtn_method, how="left", left_index=True, right_index=True
    )

    if len(cems_net_not_equal_to_eia) > 0:
        logger.warning(
            f"There are {len(cems_net_not_equal_to_eia)} plants where calculated annual net generation does not match EIA annual net generation."
        )
        logger.warning(
            "\n"
            + limit_error_output_df(
                identify_reporting_frequency(cems_net_not_equal_to_eia, year)
            )
            .merge(
                create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                how="left",
                on="plant_id_eia",
                validate="m:1",
            )
            .to_string()
        )
    else:
        logger.info("OK")


def test_emissions_adjustments(df, year):
    """For each emission, tests that mass_lb >= mass_lb_for_electricity >= mass_lb_for_electricity_adjusted."""

    logger.info(
        "Checking that adjusted emission values are less than total emissions...  "
    )

    pollutants = ["co2", "ch4", "n2o", "co2e", "nox", "so2"]

    columns_to_show = [
        "report_date",
        "plant_id_eia",
        "generator_id",
        "emissions_unit_id_epa",
        "prime_mover_code",
        "energy_source_code",
    ]

    bad_adjustment_count = 0

    for pollutant in pollutants:
        # test that mass_lb >= mass_lb_for_electricity
        bad_adjustment = df[
            (df[f"{pollutant}_mass_lb"] < df[f"{pollutant}_mass_lb_for_electricity"])
        ]
        if len(bad_adjustment) > 0:
            logger.warning(
                f"There are {len(bad_adjustment)} records where {pollutant}_mass_lb_for_electricity > {pollutant}_mass_lb"
            )
            logger.warning(
                limit_error_output_df(
                    bad_adjustment[
                        [
                            col
                            for col in columns_to_show
                            if col in bad_adjustment.columns
                        ]
                        + [
                            f"{pollutant}_mass_lb",
                            f"{pollutant}_mass_lb_adjusted",
                        ]
                    ]
                )
                .merge(
                    create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                    how="left",
                    on="plant_id_eia",
                    validate="m:1",
                )
                .to_string()
            )
            bad_adjustment_count += 1

        # test that mass_lb >= mass_lb_adjusted
        bad_adjustment = df[
            (df[f"{pollutant}_mass_lb"] < df[f"{pollutant}_mass_lb_adjusted"])
        ]
        if len(bad_adjustment) > 0:
            logger.warning(
                f"There are {len(bad_adjustment)} records where {pollutant}_mass_lb_adjusted > {pollutant}_mass_lb"
            )
            logger.warning(
                limit_error_output_df(
                    bad_adjustment[
                        [
                            col
                            for col in columns_to_show
                            if col in bad_adjustment.columns
                        ]
                        + [
                            f"{pollutant}_mass_lb",
                            f"{pollutant}_mass_lb_adjusted",
                        ]
                    ]
                )
                .merge(
                    create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                    how="left",
                    on="plant_id_eia",
                    validate="m:1",
                )
                .to_string()
            )
            bad_adjustment_count += 1

        # test that mass_lb_for_electricity >= mass_lb_for_electricity_adjusted
        bad_adjustment = df[
            (
                df[f"{pollutant}_mass_lb_for_electricity"]
                < df[f"{pollutant}_mass_lb_for_electricity_adjusted"]
            )
        ]
        if len(bad_adjustment) > 0:
            logger.warning(
                f"There are {len(bad_adjustment)} records where {pollutant}_mass_lb_for_electricity_adjusted > {pollutant}_mass_lb_for_electricity"
            )
            logger.warning(
                limit_error_output_df(
                    bad_adjustment[
                        [
                            col
                            for col in columns_to_show
                            if col in bad_adjustment.columns
                        ]
                        + [
                            f"{pollutant}_mass_lb",
                            f"{pollutant}_mass_lb_adjusted",
                        ]
                    ]
                )
                .merge(
                    create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                    how="left",
                    on="plant_id_eia",
                    validate="m:1",
                )
                .to_string()
            )
            bad_adjustment_count += 1

    # if there were any bad adjustments, raise a userwarning.
    if bad_adjustment_count > 0:
        raise UserWarning("The above issues with emissions adjustments must be fixed.")
    else:
        logger.info("OK")


def ensure_non_overlapping_data_from_all_sources(
    cems, partial_cems_subplant, partial_cems_plant, eia_data
):
    """Ensures that there is no duplicated subplant-months from each of the four
    sources of cleaned data."""

    logger.info("Checking that all data to be combined is unique...  ")

    if "hourly_data_source" in eia_data.columns:
        eia_only_data = eia_data.loc[
            eia_data["hourly_data_source"] == "eia",
            ["plant_id_eia", "subplant_id", "report_date"],
        ].drop_duplicates()
    else:
        eia_only_data = eia_data[
            ["plant_id_eia", "subplant_id", "report_date"]
        ].drop_duplicates()
    eia_only_data["in_eia"] = 1

    cems_data = cems[["plant_id_eia", "subplant_id", "report_date"]].drop_duplicates()
    cems_data["in_cems"] = 1

    partial_cems_subplant_data = partial_cems_subplant[
        ["plant_id_eia", "subplant_id", "report_date"]
    ].drop_duplicates()
    partial_cems_subplant_data["in_partial_cems_subplant"] = 1

    partial_cems_plant_data = partial_cems_plant[
        ["plant_id_eia", "subplant_id", "report_date"]
    ].drop_duplicates()
    partial_cems_plant_data["in_partial_cems_plant"] = 1

    data_overlap = eia_only_data.merge(
        cems_data,
        how="outer",
        on=["plant_id_eia", "subplant_id", "report_date"],
        validate="1:1",
    )
    data_overlap = data_overlap.merge(
        partial_cems_subplant_data,
        how="outer",
        on=["plant_id_eia", "subplant_id", "report_date"],
        validate="1:1",
    )
    data_overlap = data_overlap.merge(
        partial_cems_plant_data,
        how="outer",
        on=["plant_id_eia", "subplant_id", "report_date"],
        validate="1:1",
    )
    data_overlap[
        ["in_eia", "in_cems", "in_partial_cems_subplant", "in_partial_cems_plant"]
    ] = data_overlap[
        ["in_eia", "in_cems", "in_partial_cems_subplant", "in_partial_cems_plant"]
    ].fillna(0)
    data_overlap["number_of_locations"] = (
        data_overlap["in_eia"]
        + data_overlap["in_cems"]
        + data_overlap["in_partial_cems_subplant"]
        + data_overlap["in_partial_cems_plant"]
    )

    if len(data_overlap[data_overlap["number_of_locations"] > 1]) > 0:
        eia_cems_overlap = data_overlap[
            (data_overlap["in_eia"] == 1) & (data_overlap["in_cems"] == 1)
        ]
        if len(eia_cems_overlap) > 0:
            logger.warning(
                f"There are {len(eia_cems_overlap)} subplant-months that exist in both shaped EIA data and CEMS"
            )
        eia_pcs_overlap = data_overlap[
            (data_overlap["in_eia"] == 1)
            & (data_overlap["in_partial_cems_subplant"] == 1)
        ]
        if len(eia_pcs_overlap) > 0:
            logger.warning(
                f"There are {len(eia_pcs_overlap)} subplant-months that exist in both shaped EIA data and partial CEMS data"
            )
        cems_pcs_overlap = data_overlap[
            (data_overlap["in_cems"] == 1)
            & (data_overlap["in_partial_cems_subplant"] == 1)
        ]
        if len(cems_pcs_overlap) > 0:
            logger.warning(
                f"There are {len(cems_pcs_overlap)} subplant-months that exist in both CEMS data and partial CEMS data"
            )
        eia_pcp_overlap = data_overlap[
            (data_overlap["in_eia"] == 1) & (data_overlap["in_partial_cems_plant"] == 1)
        ]
        if len(eia_pcp_overlap) > 0:
            logger.warning(
                f"There are {len(eia_pcp_overlap)} subplant-months that exist in both shaped EIA data and partial CEMS data"
            )
        cems_pcp_overlap = data_overlap[
            (data_overlap["in_cems"] == 1)
            & (data_overlap["in_partial_cems_plant"] == 1)
        ]
        if len(cems_pcp_overlap) > 0:
            logger.warning(
                f"There are {len(cems_pcp_overlap)} subplant-months that exist in both CEMS data and partial CEMS data"
            )
        pcs_pcp_overlap = data_overlap[
            (data_overlap["in_partial_cems_subplant"] == 1)
            & (data_overlap["in_partial_cems_plant"] == 1)
        ]
        if len(pcs_pcp_overlap) > 0:
            logger.warning(
                f"There are {len(pcs_pcp_overlap)} subplant-months that exist in both CEMS data and partial CEMS data"
            )
        all_overlap = data_overlap[data_overlap["number_of_locations"] == 4]
        if len(all_overlap) > 0:
            logger.warning(
                f"There are {len(all_overlap)} subplant-months that exist in shaped EIA data, CEMS data, and partial CEMS data."
            )
        raise UserWarning("The above overlaps must be fixed before proceeding.")
    else:
        logger.info("OK")


def validate_shaped_totals(
    shaped_eia_data,
    monthly_eia_data_to_shape,
    year,
    group_keys,
):
    """Checks that any shaped monthly data still adds up to the monthly total after
    shaping."""

    logger.info("Checking that shaped hourly data matches monthly totals...  ")

    monthly_group_keys = group_keys + ["report_date"]

    # aggregate data to ba fuel month
    shaped_data_agg = shaped_eia_data.groupby(monthly_group_keys, dropna=False)[
        ["net_generation_mwh", "fuel_consumed_mmbtu"]
    ].sum()
    eia_data_agg = monthly_eia_data_to_shape.groupby(monthly_group_keys, dropna=False)[
        ["net_generation_mwh", "fuel_consumed_mmbtu"]
    ].sum()

    # calculate the difference between the two datasets. Months missing from either
    # dataset count as zero, so that months lost in shaping are caught too.
    compare = shaped_data_agg.sub(eia_data_agg, fill_value=0).round(0)
    # any difference counts, whether shaping adds to or loses from the monthly totals
    has_differences = (compare != 0).any(axis=None)
    # not all dfs are at the plant level
    if "plant_id_eia" in compare.columns:
        compare = compare.merge(
            create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
            how="left",
            on="plant_id_eia",
            validate="m:1",
        )
    if has_differences:
        logger.warning(
            "\n"
            + limit_error_output_df(
                compare[
                    (compare["net_generation_mwh"] != 0)
                    | (compare["fuel_consumed_mmbtu"] != 0)
                ]
            ).to_string()
        )
        raise UserWarning(
            "The data shaping process is changing the monthly total values compared to reported EIA values. This process should only shape the data, not alter it."
        )
    else:
        logger.info("OK")


def check_totals_are_unchanged(
    before: pd.DataFrame,
    after: pd.DataFrame,
    value_columns: list[str],
    key_columns: list[str] | None = None,
    tolerance: float = 1.0,
) -> None:
    """Checks that a step that splits, allocates or reshapes records keeps the totals
    of its values.

    A step that splits records among groups (for example, among regions) should only
    move values between records, without adding or losing any. The totals are compared
    for each key, if `key_columns` are given (for example, each utility), which also
    catches values that move from one key to another, or else for the whole table.

    Args:
        before (pd.DataFrame): the records before the step.
        after (pd.DataFrame): the records after the step.
        value_columns (list[str]): the columns whose totals must not change.
        key_columns (list[str] | None, optional): the columns to compare totals for,
            which must be in both tables. Defaults to None, which compares the totals
            of the whole table.
        tolerance (float, optional): the largest difference that is ignored, in the
            units of `value_columns`, to allow for rounding errors. Defaults to 1.0.

    Raises:
        ValueError: if any total differs by more than `tolerance`.
    """
    # blank values are treated as zero, which is intended: a step that turns blanks
    # into zeros (or the reverse) doesn't change the totals
    if key_columns:
        before_totals = before.groupby(key_columns, dropna=False)[value_columns].sum()
        after_totals = after.groupby(key_columns, dropna=False)[value_columns].sum()
        # keys missing from either table count as zero, so lost keys are caught too
        difference = after_totals.sub(before_totals, fill_value=0)
    else:
        difference = (
            (after[value_columns].sum() - before[value_columns].sum())
            .to_frame("difference")
            .T
        )
    changed = difference[(difference.abs() > tolerance).any(axis=1)]
    if len(changed) > 0:
        raise ValueError(
            "The totals of these values changed:\n"
            f"{limit_error_output_df(changed).to_string()}"
        )


def validate_unique_datetimes(year, df, df_name, keys):
    """Validates that there are unique datetimes per group in a dataframe.

    Args:
        df: dataframe containing datetime columns
        df_name: a descriptive name for the dataframe
        keys: list of column names that contain the groups within which datetimes should be unique
    """

    for datetime_column in ["datetime_utc", "datetime_local"]:
        if datetime_column in list(df.columns):
            duplicate_dt = df[
                df.duplicated(subset=(keys + [datetime_column]), keep=False)
            ]
            if len(duplicate_dt) > 0:
                if (
                    "plant_id_eia" in duplicate_dt.columns
                    or duplicate_dt.index.name == "plant_id_eia"
                ):
                    logger.warning(
                        "\n"
                        + limit_error_output_df(duplicate_dt)
                        .merge(
                            create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                            how="left",
                            on="plant_id_eia",
                            validate="m:1",
                        )
                        .to_string()
                    )
                else:
                    logger.warning(
                        "\n" + limit_error_output_df(duplicate_dt).to_string()
                    )
                raise UserWarning(
                    f"The dataframe {df_name} contains duplicate {datetime_column} values within each group of {keys}. See above output"
                )


def check_for_complete_hourly_timeseries(
    df: pd.DataFrame, df_name: str, keys: list[str], period: str, fix: bool = False
):
    """Validates that a timeseries contains complete hourly data.

    If the `period` is a 'year', checks that the length of the timeseries is 8760 (for a
    non-leap year) or 8784 (for a leap year). If the `period` is a 'month', checks that
    the length of the timeseries is equal to the length of the complete date_range
    between the earliest and latest timestamp in a month.

    Args:
        df: dataframe containing datetime columns
        df_name: a descriptive name for the dataframe
        keys: list of column names that contain the groups within which datetimes
        should be unique
        period: either 'month' or 'year'. Period within which to ensure complete
        hourly data
    """
    # identify the year of the data
    if df.empty or df.datetime_utc.isna().all():
        logger.warning(
            f"DataFrame {df_name} is empty or has no valid datetime values, skipping validation"
        )
        return
    year = df.datetime_utc.dt.year.mode()[0]
    if period == "year":
        # count the number of timestamps in each group
        test = df.groupby(keys)[["datetime_utc"]].count()
        # if the year is divisible by 4, it is a leap year
        if year % 4 == 0:
            hours_in_year = 8784
        else:
            hours_in_year = 8760
        test["expected_num_hours"] = hours_in_year
        # identify any rows where the number of timestamps is not equal to the total
        # number of hours in the year
        test = test[test["datetime_utc"] != test["expected_num_hours"]]
        if len(test) > 0:
            logger.warning(
                f"There are incomplete timeseries for the following {keys} groups in {df_name}"
            )
            if "plant_id_eia" in test.columns or test.index.name == "plant_id_eia":
                logger.warning(
                    "\n"
                    + limit_error_output_df(test)
                    .merge(
                        create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                        how="left",
                        on="plant_id_eia",
                        validate="m:1",
                    )
                    .to_string()
                )
            else:
                logger.warning("\n" + limit_error_output_df(test).to_string())
    elif period == "month":
        # count the number of timestamps in each group-month
        test = (
            df.groupby(keys + ["report_date"])[["datetime_utc"]]
            .agg(["count", "min", "max"])
            .droplevel(level=0, axis=1)
        )
        # identify the number of hours in a complete date range for that month
        test["expected_num_hours"] = test.apply(
            lambda row: len(pd.date_range(row["min"], row["max"], freq="h")), axis=1
        )
        # identify any rows where the number of timestamps is not equal to the total
        # number of hours in the month
        test = test[test["count"] != test["expected_num_hours"]]
        if len(test) > 0:
            logger.warning(
                f"There are incomplete timeseries for the following {keys} groups in {df_name}"
            )
            if "plant_id_eia" in test.columns or test.index.name == "plant_id_eia":
                logger.warning(
                    "\n"
                    + limit_error_output_df(test)
                    .merge(
                        create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                        how="left",
                        on="plant_id_eia",
                        validate="m:1",
                    )
                    .to_string()
                )
            else:
                logger.warning("\n" + limit_error_output_df(test).to_string())
    else:
        raise UserWarning(
            f"{period} is not a valid value for the `period` argument in `check_for_complete_hourly_timeseries`. Value must be 'year' or 'month'"
        )


def check_for_complete_monthly_timeseries(
    df: pd.DataFrame,
    df_name: str,
    keys: list[str],
    columns_to_check: list[str],
    year: int,
):
    """
    Validates that a dataset contains complete monthly data for all months.

    There are two separate checks that are completed:
    1. Ensure that there is a complete set of 12 report_date's for each group
    2. Ensure that missing data within a month is expected based on the availability
    of input data

    Args:
        df: dataframe containing datetime columns
        df_name: a descriptive name for the dataframe
        keys: list of column names that contain the groups within which datetimes should be unique
    """

    input_data_inventory = pd.read_csv(
        outputs_folder(f"{year}/input_data_inventory_{year}.csv.zip")
    )

    # count the number of report_dates and non-missing data in each group
    test = df.groupby(keys)[["report_date"] + columns_to_check].count().reset_index()
    # identify the expected number of months of data
    expected_months = (
        input_data_inventory.groupby("plant_id_eia")[
            ["input_data_exists", "nonzero_input_data_exists"]
        ]
        .sum()
        .reset_index()
    )

    test = test.merge(
        expected_months,
        how="outer",
        on="plant_id_eia",
    )
    test[["report_date"] + columns_to_check] = test[
        ["report_date"] + columns_to_check
    ].fillna(0)

    # 1. Check that all 12 months exist for each group
    # identify any rows where there are less than 12 months of data
    missing_rd_test = test.loc[
        (test["report_date"] < 12) & (test["nonzero_input_data_exists"] > 0),
        (keys + ["report_date", "input_data_exists", "nonzero_input_data_exists"]),
    ]
    if len(missing_rd_test) > 0:
        logger.warning(
            f"There is less than 12 months of data for the following {keys} groups in {df_name}"
        )
        logger.warning(
            "\n"
            + limit_error_output_df(missing_rd_test)
            .merge(
                create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                how="left",
                on="plant_id_eia",
                validate="m:1",
            )
            .to_string()
        )

    # 2. identify any rows where there is data that is missing
    missing_data_test = test[
        (
            test[columns_to_check].min(axis=1)
            < test[["input_data_exists", "nonzero_input_data_exists"]].max(axis=1)
        )
        & (test["nonzero_input_data_exists"] > 0)
    ]
    if len(missing_data_test) > 0:
        logger.warning(
            f"There appears to be missing data for the following {keys} groups in {df_name}"
        )
        logger.warning(
            "\n"
            + limit_error_output_df(missing_data_test)
            .merge(
                create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                how="left",
                on="plant_id_eia",
                validate="m:1",
            )
            .to_string()
        )


# GRID GROSS LOSS VALIDATION FUNCTIONS
########################################################################################


def check_only_withheld_utilities_repeat(operational_data: pd.DataFrame) -> None:
    """Checks that only withheld utilities have more than one record in a year.

    EIA reports some utilities whose names are withheld under utility ID 88888 (usually
    a couple of retail marketers in Texas), which can have more than one record in a
    year. Every other utility should have one record per year, so that summing records
    by utility and year doesn't combine records that shouldn't be combined.

    Args:
        operational_data (pd.DataFrame): EIA-861 operational data, with the columns
            `report_date` and `utility_id_eia`.

    Raises:
        ValueError: if a utility other than 88888 has more than one record in a year.
    """
    record_counts = operational_data.groupby(
        ["utility_id_eia", "report_date"], dropna=False
    ).size()
    repeated = record_counts[record_counts > 1].reset_index(name="records")
    repeated = repeated[repeated["utility_id_eia"] != 88888]
    if len(repeated) > 0:
        raise ValueError(
            "These utilities have more than one EIA-861 operational data record in a "
            f"year:\n{repeated.to_string(index=False)}"
        )


def check_bundled_adjustment_sales_are_reported(
    bundled_adjustment: pd.DataFrame,
) -> None:
    """Checks that each of EIA's bundled adjustment records has sales.

    Short-form and customer-sited sales are subtracted from EIA's bundled adjustment in
    their state and balancing authority, and an adjustment that doesn't exist is
    treated as zero. An adjustment record with blank sales would be treated as zero
    too, so its remainder would cancel out the short-form and customer-sited sales,
    instead of showing that the adjustment is missing. This hasn't happened in
    2016-2025.

    Args:
        bundled_adjustment (pd.DataFrame): EIA's bundled adjustment records, summed over
            customer classes, with the columns `report_date`, `state`,
            `balancing_authority_code_eia` and `sales_mwh`.

    Raises:
        ValueError: if a bundled adjustment record has blank sales.
    """
    blank = bundled_adjustment[bundled_adjustment["sales_mwh"].isna()]
    if len(blank) > 0:
        raise ValueError(
            f"EIA's bundled adjustment has blank sales in {len(blank)} states and "
            f"balancing authorities:\n{blank.to_string(index=False)}"
        )


def check_adjustment_covers_short_form_and_customer_sited_sales(
    bundled_adjustment: pd.DataFrame, tolerance_mwh: float
) -> None:
    """Warns if short-form and customer-sited sales are larger than EIA's bundled
    adjustment.

    EIA's bundled adjustment in each state and balancing authority includes the sales
    of every short-form utility and customer-sited plant there, so it should
    never be smaller than their total.

    Args:
        bundled_adjustment (pd.DataFrame): bundled adjustment records merged with
            short-form and customer-sited sales totals, with the columns `sales_mwh`,
            `short_form_sales_mwh` and `customer_sited_sales_mwh`.
        tolerance_mwh (float): differences smaller than this are ignored, since sales
            can differ by rounding.
    """
    shortfall = (
        bundled_adjustment["short_form_sales_mwh"].fillna(0.0)
        + bundled_adjustment["customer_sited_sales_mwh"].fillna(0.0)
        - bundled_adjustment["sales_mwh"].fillna(0.0)
    )
    too_large = bundled_adjustment[shortfall > tolerance_mwh]
    if len(too_large) > 0:
        logger.warning(
            "Short-form and customer-sited sales are larger than EIA's bundled "
            f"adjustment in {len(too_large)} states and balancing authorities:\n"
            f"{too_large.to_string(index=False)}"
        )


def check_retail_sales_match(
    utility_losses: pd.DataFrame, tolerance_mwh: float
) -> None:
    """Warns if a full-form utility's retail sales differ between the EIA-861 sales
    table and the operational data.

    The operational data instructions say that retail sales should equal the total
    sales reported in the sales table (Parts A, B and D).

    Args:
        utility_losses (pd.DataFrame): sales and operational data by utility, with the
            columns `sales_record_type`, `sales_mwh` and `retail_sales_mwh`.
        tolerance_mwh (float): differences smaller than this are ignored, since sales
            can differ by rounding.
    """
    full_form = utility_losses[
        utility_losses["sales_record_type"].isin(["full_form", "behind_the_meter"])
    ]
    difference = full_form["retail_sales_mwh"].fillna(0.0) - full_form[
        "sales_mwh"
    ].fillna(0.0)
    mismatched = full_form[difference.abs() > tolerance_mwh]
    if len(mismatched) > 0:
        logger.warning(
            f"Retail sales differ between the EIA-861 sales table and operational data "
            f"for {len(mismatched)} utilities (total difference "
            f"{difference.sum():,.0f} MWh):\n{mismatched.to_string(index=False)}"
        )


def check_sales_totals_are_not_all_blank(
    utility_losses: pd.DataFrame, group_columns: list[str]
) -> None:
    """Checks that each kind of sales that is filled with zero when its total is blank
    has at least one value in each group that has records of that kind.

    The totals of short-form, behind-the-meter and customer-sited sales, and of
    short-form utilities' estimated losses, are filled with zero when they're blank,
    because a blank total should mean that there are no records of that kind. If there
    are records but all of their values are blank, the total is unknown rather than
    zero. Individual records with blank sales (such as a few short-form utilities each
    year) are fine, since the rest of the records are still summed. This hasn't
    happened in 2016-2025.

    Args:
        utility_losses (pd.DataFrame): output of `combine_sales_and_losses`, with the
            columns in `group_columns`, `sales_record_type`, `sales_mwh`, `sales_loss_rate`
            and `estimated_losses_mwh`.
        group_columns (list[str]): the columns that the totals are summed by.

    Raises:
        ValueError: if a group has records of a kind, but all of their values are blank.
    """
    is_short_form = utility_losses["sales_record_type"] == "short_form"
    # the records of each kind, and the column that is summed for them
    kinds = {
        "short-form sales": (is_short_form, "sales_mwh"),
        "short-form estimated losses": (
            is_short_form & utility_losses["sales_loss_rate"].notna(),
            "estimated_losses_mwh",
        ),
        "behind-the-meter sales": (
            utility_losses["sales_record_type"] == "behind_the_meter",
            "sales_mwh",
        ),
        "customer-sited sales": (
            utility_losses["sales_record_type"] == "customer_sited",
            "sales_mwh",
        ),
    }
    for kind, (has_kind, column) in kinds.items():
        # count the values that aren't blank in each group that has records of this
        # kind
        value_counts = (
            utility_losses[has_kind]
            .groupby(group_columns, dropna=False)[column]
            .count()
            .reset_index(name="values")
        )
        all_blank = value_counts[value_counts["values"] == 0]
        if len(all_blank) > 0:
            raise ValueError(
                f"Every record of {kind} is blank in {len(all_blank)} groups, so their "
                f"total is unknown rather than zero:\n"
                f"{all_blank[group_columns].to_string(index=False)}"
            )


def check_unaccounted_electricity_is_not_blank(grid_gross_loss: pd.DataFrame) -> None:
    """Warns about regions whose unaccounted electricity is blank.

    Grid gross loss is calculated from the supply to the grid, so it still has a value
    when a part of the disposition (delivered energy or exports) is blank. Unaccounted
    electricity is calculated from every part of the disposition, so a blank value
    shows that one of them is missing, which would otherwise go unnoticed.

    Args:
        grid_gross_loss (pd.DataFrame): output of
            `grid_gross_loss.calculate_grid_gross_loss_from_totals`, with the columns
            `report_date`, `region` and `unaccounted_mwh`.
    """
    blank = grid_gross_loss[grid_gross_loss["unaccounted_mwh"].isna()]
    if len(blank) > 0:
        logger.warning(
            f"{len(blank)} regions have blank unaccounted electricity, so part of "
            "the disposition of the energy entering their grid is missing:\n"
            f"{blank.to_string(index=False)}"
        )


def check_loss_ratios_are_plausible(
    df: pd.DataFrame,
    ratio_columns: list[str],
    allow_blank: bool = False,
    description: str = "records",
) -> None:
    """Warns about loss ratios that are outside the plausible range of 0% to 20%, or
    blank.

    The range is used for ratios that compare losses with all of the electricity
    entering the grid or handled by a utility: the grid gross loss of each region, and
    utilities' supply loss rates (losses divided by total sources). EIA's national
    ratio of losses to retail sales was between 4.4% and 7.8% from 2001 to 2024, so
    losses well above 20% of a utility's sources are more likely to be a reporting
    error. In 2016-2025, about 20 short-form utilities' rates and 5-17 full-form
    utilities a year are outside the range (28 in 2019, when every utility filed the
    full form). Some of these are legitimate, such as transmission companies, whose
    only disposition is losses.

    Args:
        df (pd.DataFrame): table of loss ratios, such as each region's grid gross loss
            or utilities' loss rates.
        ratio_columns (list[str]): the loss ratio columns to check.
        allow_blank (bool, optional): whether blank ratios are expected, so they
            shouldn't be reported. Defaults to False.
        description (str, optional): what the records of `df` are, for the warning.
            Defaults to "records".
    """
    low, high = 0.0, 0.2
    for column in ratio_columns:
        implausible = df[column].notna() & ~df[column].between(low, high)
        if not allow_blank:
            implausible = implausible | df[column].isna()
        if implausible.any():
            blank_note = "" if allow_blank else " or blank"
            logger.warning(
                f"{implausible.sum()} {description} have a {column} outside the range "
                f"{low:.0%} to {high:.0%}{blank_note}:\n"
                f"{df[implausible].to_string(index=False)}"
            )


# DATA QUALITY METRIC FUNCTIONS
########################################################################################


def hourly_profile_source_metric(
    cems, partial_cems_subplant, partial_cems_plant, shaped_eia_data, plant_attributes
):
    """Calculates the percentage of data whose hourly profile was determined by method"""
    data_metrics = [
        "net_generation_mwh",
        "co2_mass_lb",
        "co2_mass_lb_for_electricity",
        "nox_mass_lb",
        "nox_mass_lb_for_electricity",
        "so2_mass_lb",
        "so2_mass_lb_for_electricity",
    ]

    # add ba codes and fuel categories to all of the data
    cems = cems.merge(
        plant_attributes[["plant_id_eia", "ba_code"]],
        how="left",
        on="plant_id_eia",
        validate="m:1",
    )
    partial_cems_subplant = partial_cems_subplant.merge(
        plant_attributes[["plant_id_eia", "ba_code"]],
        how="left",
        on="plant_id_eia",
        validate="m:1",
    )
    partial_cems_plant = partial_cems_plant.merge(
        plant_attributes[["plant_id_eia", "ba_code"]],
        how="left",
        on="plant_id_eia",
        validate="m:1",
    )

    # determine the source of the hourly profile
    profile_from_cems = (
        cems.groupby(["ba_code"], dropna=False)[data_metrics].sum().reset_index()
    )
    profile_from_cems["profile_method"] = "cems_reported"

    profile_from_partial_cems_subplant = (
        partial_cems_subplant.groupby(["ba_code"], dropna=False)[data_metrics]
        .sum()
        .reset_index()
    )
    profile_from_partial_cems_subplant["profile_method"] = (
        "eia_scaled_partial_cems_subplant"
    )

    profile_from_partial_cems_plant = (
        partial_cems_plant.groupby(["ba_code"], dropna=False)[data_metrics]
        .sum()
        .reset_index()
    )
    profile_from_partial_cems_plant["profile_method"] = "eia_shaped_partial_cems_plant"

    profile_from_eia = (
        shaped_eia_data.groupby(["ba_code", "profile_method"], dropna=False)[
            data_metrics
        ]
        .sum()
        .reset_index()
    )
    profile_from_eia["profile_method"] = (
        "eia_shaped_" + profile_from_eia["profile_method"]
    )

    profile_source = pd.concat(
        [
            profile_from_cems,
            profile_from_partial_cems_subplant,
            profile_from_partial_cems_plant,
            profile_from_eia,
        ]
    )

    # groupby and calculate percentages for the entire country
    national_source = profile_source.groupby("profile_method").sum(numeric_only=True)
    national_source = (national_source / national_source.sum(axis=0)).reset_index()
    national_source["ba_code"] = "US Total"

    profile_source = profile_source.set_index(["ba_code", "profile_method"])
    # calculate percentages by ba
    profile_source = (
        (profile_source / profile_source.groupby(["ba_code"]).sum())
        .round(4)
        .reset_index()
    )

    # sort the methods in this order within each ba, and any other methods after them
    method_order = [
        "cems_reported",
        "eia_scaled_partial_cems_subplant",
        "eia_shaped_partial_cems_plant",
        "eia_shaped_residual_profile",
        "eia_shaped_shifted_residual_profile",
        "eia_shaped_eia930_profile",
        "eia_shaped_other_residual_profile",
        "eia_shaped_integrated_residual_profile",
        "eia_shaped_net_load_proxy",
        "eia_shaped_cems_profile",
        "eia_shaped_DIBA_average",
        "eia_shaped_national_average",
        "eia_shaped_assumed_flat",
        "eia_shaped_flat_negative_generation",
        "eia_shaped_flat_zero_profile",
    ]

    def sort_methods(df: pd.DataFrame) -> pd.DataFrame:
        rank = df["profile_method"].map({m: i for i, m in enumerate(method_order)})
        return (
            df.assign(rank=rank.fillna(len(method_order)))
            .sort_values(by=["ba_code", "rank", "profile_method"])
            .drop(columns="rank")
        )

    # concat the national data to the ba data
    profile_source = pd.concat(
        [sort_methods(profile_source), sort_methods(national_source)], axis=0
    )

    return profile_source


def summarize_cems_measurement_quality(cems):
    """Creates a table summarizing what percent of CO2, SO2, NOx, and Hg mass in CEMS
    was measured or imputed from other hourly values"""
    # replace the CEMS and MATS mass measurement codes with two categories
    measurement_code_map = {
        "Measured": "Measured",
        "Measured and Substitute": "Measured",
        "LME": "Imputed",
        "Substitute": "Imputed",
        "Imputed": "Imputed",
        "Calculated": "Imputed",
        "Other": "Imputed",
        # MATS Hg codes
        "Startup or Shutdown": "Measured",
        "Manually Calculated": "Imputed",
        "Unavailable": "Imputed",
    }

    cems_quality_summary = []
    # calculate the percent of mass for each pollutant that is measured or imputed
    for pollutant in ["co2", "nox", "so2", "hg"]:
        measurement_code = (
            cems[f"{pollutant}_mass_measurement_code"]
            .astype(str)
            .replace(measurement_code_map)
        )
        percent = (
            cems[f"{pollutant}_mass_lb"].groupby(measurement_code).sum()
            / cems[f"{pollutant}_mass_lb"].sum()
        )
        cems_quality_summary.append(percent)
    cems_quality_summary = pd.concat(cems_quality_summary, axis=1).round(4)
    # drop NA values
    cems_quality_summary = cems_quality_summary.loc[["Measured", "Imputed"], :]
    cems_quality_summary = cems_quality_summary.reset_index()

    return cems_quality_summary


def identify_cems_gtn_method(cems):
    method_summary = cems.groupby("gtn_method", dropna=False)[
        "net_generation_mwh"
    ].sum()
    method_summary = method_summary / method_summary.sum(axis=0)
    method_summary = method_summary.reset_index()
    method_summary["gtn_method"] = method_summary["gtn_method"].astype(str)
    method_summary = method_summary.sort_values(by="gtn_method", axis=0)
    return method_summary


def check_for_anomalous_co2_factors(
    df, plant_attributes, year, min_threshold=10, max_threshold=15000
):
    """This function checks that all co2 factors fall within a specified range.

    This is a sanity check to make sure that there are not any obviously
    nonsensical values. On the upper end, we check for co2 factors greater than
    15,000 lb/MWh, which could indicate abnormally high fuel consumption or abnormally
    low net generation. On the lower end, any plant that does not have a co2
    factor equal to zero (carbon-free plants) should have an emission factor that is no
    less than 10.
    """

    pollutant = "co2"
    factor = f"{pollutant}_rate"

    factor_anomaly = df.copy()

    factor_anomaly[factor] = (
        factor_anomaly[f"{pollutant}_mass_lb_for_electricity"]
        / factor_anomaly["net_generation_mwh"]
    )

    # identify if any plants meet these thresholds
    factor_anomaly = factor_anomaly[
        ((factor_anomaly[factor] > 0) & (factor_anomaly[factor] < min_threshold))
        | (factor_anomaly[factor] > max_threshold)
    ]
    # remove any infinity values
    factor_anomaly = factor_anomaly[factor_anomaly[factor] != np.inf]

    if len(factor_anomaly) > 0:
        # merge in plant primary fuel data
        factor_anomaly = factor_anomaly.merge(
            plant_attributes[["plant_id_eia", "plant_primary_fuel"]],
            how="left",
            on="plant_id_eia",
            validate="m:1",
        )
        logger.warning(
            "Potentially anomalous co2 factors detected for the following plants:"
        )
        logger.warning(
            "\n"
            + limit_error_output_df(
                factor_anomaly[
                    [
                        "plant_id_eia",
                        "plant_primary_fuel",
                        "net_generation_mwh",
                        "fuel_consumed_for_electricity_mmbtu",
                        f"{pollutant}_mass_lb_for_electricity",
                        factor,
                    ]
                ]
            )
            .merge(
                create_plant_ba_table(year)[["plant_id_eia", "ba_code"]],
                how="left",
                on="plant_id_eia",
                validate="m:1",
            )
            .sort_values(by=factor)
            .to_string()
        )


def check_for_outliers_in_cems_generation_fuel_and_co2_time_series(cems):
    """Return for each plant amd emission unit combination in CEMS' generation, fuel
    consumption and CO2 emission data the number of global extreme and the mean
    deviation of the global extreme relative to the median value of the time series.

    Arguments
    ---------
    * `cems` : CEMS data as a data frame.
    * `field` : Column to screen for global extreme in CEMS data frame.
    * `global_cut_multiplier` : Cut above which values in the time series will be
                                considered as global extreme. Express as multiple of
                                median value.
    """
    year = cems.loc[0, "datetime_utc"].year
    plant2ba = (
        create_plant_ba_table(year).set_index("plant_id_eia")["ba_code"].to_dict()
    )

    def get_ba(plant):
        try:
            return plant2ba[plant]
        except KeyError:
            return np.NaN

    for i, field in enumerate(
        [
            "gross_generation_mwh",
            "fuel_consumed_mmbtu",
            "co2_mass_lb",
        ]
    ):
        df = flag_cems_outliers(cems, field)[["GLOBAL_EXTREME", "MEAN_DEVIATION"]]
        df.columns = pd.MultiIndex.from_product(
            [
                [field],
                df.columns,
            ],
        )
        if i == 0:
            global_extreme = df.copy()
        else:
            global_extreme = global_extreme.merge(
                df, on=["plant_id_eia", "emissions_unit_id_epa"], how="outer"
            )

    if len(global_extreme) > 0:
        logger.warning("Global extreme detected in CEMS time series")
        logger.warning(
            "\n"
            + limit_error_output_df(
                global_extreme.assign(
                    ba_code=[
                        get_ba(i)
                        for i in global_extreme.index.get_level_values("plant_id_eia")
                    ]
                )
            ).to_string()
        )


def check_for_cems_units_with_generation_but_no_fuel(
    cems: pd.DataFrame,
) -> pd.DataFrame:
    """Warns about CEMS units that report gross generation but no fuel consumption for
    an entire month.

    A unit cannot generate electricity without burning fuel, so the fuel consumption
    and emissions of these units are missing from CEMS. For example, Healy (6288) unit
    2 and Sunnyside (50951) unit 1 leave heat input and emissions blank in every
    operating hour. These unit-months are filled with EIA-923 data when their subplant
    reports more fuel to EIA-923 (see
    `data_cleaning.identify_partial_cems_subplants()`). Units that report no fuel
    consumption for only some hours of a month (e.g. during start-up) are not flagged.

    Args:
        cems (pd.DataFrame): hourly unit-level CEMS data with "plant_id_eia",
            "emissions_unit_id_epa", "report_date", "gross_generation_mwh" and
            "fuel_consumed_mmbtu" columns.

    Returns:
        pd.DataFrame: the monthly gross generation and fuel consumption of each
            flagged unit-month.
    """
    logger.info("Checking for CEMS units with generation but no fuel consumption...  ")
    unit_month = (
        cems.groupby(
            ["plant_id_eia", "emissions_unit_id_epa", "report_date"], dropna=False
        )[["gross_generation_mwh", "fuel_consumed_mmbtu"]]
        .sum(min_count=1)
        .reset_index()
    )

    # blank fuel consumption is also flagged, since the fuel is missing
    generation_but_no_fuel = unit_month[
        (unit_month["gross_generation_mwh"] > 0)
        & ~(unit_month["fuel_consumed_mmbtu"] > 0)
    ]

    if len(generation_but_no_fuel) > 0:
        logger.warning(
            f"There are {len(generation_but_no_fuel)} unit-months in CEMS with gross "
            "generation but no fuel consumption, which are missing fuel and emissions "
            "data:"
        )
        logger.warning(
            "\n"
            + generation_but_no_fuel.groupby(
                ["plant_id_eia", "emissions_unit_id_epa"], dropna=False
            )
            .agg(
                months=("report_date", "count"),
                gross_generation_mwh=("gross_generation_mwh", "sum"),
            )
            .to_string()
        )
    else:
        logger.info("OK")

    return generation_but_no_fuel


# VALIDATION NOTEBOOK FUNCTIONS
########################################################################################


def test_for_missing_fuel(df, generation_column):
    missing_fuel_test = df[
        (df[generation_column] > 0)
        & (
            (df["fuel_consumed_for_electricity_mmbtu"].isnull())
            | (df["fuel_consumed_for_electricity_mmbtu"] == 0)
        )
    ]
    if not missing_fuel_test.empty:
        logger.warning(
            f"There are {len(missing_fuel_test)} records where {generation_column} is positive but no fuel consumption is reported. Check `missing_fuel_test` for complete list"
        )

    return missing_fuel_test


def test_for_missing_co2(df):
    missing_co2_test = df[df["co2_mass_lb"].isna() & ~df["fuel_consumed_mmbtu"].isna()]
    if not missing_co2_test.empty:
        logger.warning(
            f"There are {len(missing_co2_test)} records where co2 data is missing. Check `missing_co2_test` for complete list"
        )
    return missing_co2_test


def test_for_missing_data(df, columns_to_test):
    missing_data_test = df[df[columns_to_test].isnull().all(axis=1)]
    if not missing_data_test.empty:
        logger.warning(
            f"There are {len(missing_data_test)} records for which no data was reported. Check `missing_data_test` for complete list"
        )
    return missing_data_test


def test_for_missing_incorrect_prime_movers(df, year):
    # cehck for incorrect PM by comparing to EIA-860 data
    pms_in_eia860 = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year,
        columns=["plant_id_eia", "generator_id", "prime_mover_code"],
    )
    incorrect_pm_test = df.copy()[["plant_id_eia", "generator_id", "prime_mover_code"]]
    incorrect_pm_test = incorrect_pm_test.merge(
        pms_in_eia860,
        how="left",
        on=["plant_id_eia", "generator_id"],
        suffixes=("_allocated", "_eia860"),
        validate="m:1",
    )
    incorrect_pm_test = incorrect_pm_test[
        incorrect_pm_test["prime_mover_code_allocated"]
        != incorrect_pm_test["prime_mover_code_eia860"]
    ]
    if not incorrect_pm_test.empty:
        logger.warning(
            f"There are {len(incorrect_pm_test)} records for which the allocated prime mover does not match the reported prime mover. Check `incorrect_pm_test` for complete list"
        )

    # check for missing PM code
    missing_pm_test = df[df["prime_mover_code"].isna()]
    if not missing_pm_test.empty:
        logger.warning(
            f"There are {len(missing_pm_test)} records for which no prime mover was assigned. Check `missing_pm_test` for complete list"
        )

    return incorrect_pm_test, missing_pm_test


def test_for_outlier_heat_rates(df):
    # check heat rates
    logger.warning("Heat Rate Test")
    # remove non-fossil fuel types
    thermal_generators = df[
        ~df["energy_source_code"].isin(["SUN", "MWH", "WND", "WAT", "WH", "PUR"])
    ]
    heat_rate_test_all = []
    for fuel_type in sorted(
        list(thermal_generators.energy_source_code.dropna().unique())
    ):
        # identify all generators with a given fuel type
        generators = thermal_generators[
            thermal_generators["energy_source_code"] == fuel_type
        ]
        # identify all unique prime mover codes for generators of that fuel type
        for pm in sorted(list(generators.prime_mover_code.dropna().unique())):
            generators_with_pm = generators[generators["prime_mover_code"] == pm]
            # calculate a heat rate for each generator of the given fuel type
            heat_rate = (
                generators_with_pm["fuel_consumed_for_electricity_mmbtu"]
                / generators_with_pm["net_generation_mwh"]
            )
            # calculate descriptive statistics for all nonnegative heat rates
            heat_rate_stats = heat_rate[
                (heat_rate >= 0) & (heat_rate != np.inf)
            ].describe()
            # set the outlier threhshold to 1.5 x IQR
            outlier_threshold = (
                (heat_rate_stats["75%"] - heat_rate_stats["25%"]) * 1.5
            ) + heat_rate_stats["75%"]
            # identify all generators whose heatrate is outside this threshold
            heat_rate_test = generators_with_pm[
                (
                    (heat_rate > outlier_threshold)
                    & (heat_rate != np.inf)
                    & (generators_with_pm["net_generation_mwh"] >= 1)
                    | (heat_rate.round(2) == 0)
                )
            ]
            if not heat_rate_test.empty:
                logger.warning(
                    f"{len(heat_rate_test)} of {len(generators_with_pm)} records for {fuel_type} generators with {pm} prime mover have heat rate of zero or > {outlier_threshold.round(2)} mmbtu/MWh"
                )
                logger.warning(
                    f"             median = {heat_rate_stats['50%'].round(2)}, max = {heat_rate_stats['max'].round(2)}, min = {heat_rate_stats['min'].round(2)}"
                )
                heat_rate_test_all.append(heat_rate_test)

    heat_rate_test_all = pd.concat(heat_rate_test_all, axis=0)[
        [
            "report_date",
            "plant_id_eia",
            "generator_id",
            "energy_source_code",
            "prime_mover_code",
            "net_generation_mwh",
            "fuel_consumed_mmbtu",
            "fuel_consumed_for_electricity_mmbtu",
        ]
    ]
    heat_rate_test_all["heat_rate"] = (
        heat_rate_test_all["fuel_consumed_for_electricity_mmbtu"]
        / heat_rate_test_all["net_generation_mwh"]
    )
    return heat_rate_test_all


def test_for_zero_data(df, columns_to_test):
    zero_data_test = df[
        (~df[columns_to_test].isnull().all(axis=1))
        & (df[columns_to_test].sum(axis=1) == 0)
    ]
    if not zero_data_test.empty:
        logger.warning(
            f"There are {len(zero_data_test)} records where all operating data are zero. Check `zero_data_test` for complete list"
        )
    return zero_data_test


def test_gtn_results(df):
    gtn_test = df[df["net_generation_mwh"] > df["gross_generation_mwh"]]
    if not gtn_test.empty:
        logger.warning(
            f"There are {round(len(gtn_test) / len(df) * 100, 1)}% of records where net generation > gross generation. See `gtn_test` for details"
        )
    return gtn_test


def limit_error_output_df(df: pd.DataFrame) -> pd.DataFrame:
    """Limits the size of a dataframe to 200 rows, keeping the first 100 and last 100
    entries.

    This is to prevent massive dataframes from being output as a logger message.

    Args:
        df (pd.DataFrame): The error dataframe to limit

    Returns:
        pd.DataFrame: a shortened df
    """
    if len(df) > 200:
        return pd.concat([df.head(100), df.tail(100)], axis=0)
    else:
        return df


# EGRID VALIDATION METRIC FUNCTIONS
########################################################################################


def compare_plant_level_results_to_egrid(
    plant_data, egrid_plant, PLANTS_MISSING_FROM_EGRID
):
    columns_to_compare = [
        "net_generation_mwh",
        "fuel_consumed_mmbtu",
        "fuel_consumed_for_electricity_mmbtu",
        "co2_mass_lb_for_electricity_adjusted",
        "co2_mass_lb",
        "so2_mass_lb",
        "nox_mass_lb",
    ]
    # standardize column names and index so that the two dfs can be divided
    calculated_to_compare = (
        plant_data.groupby("plant_id_egrid", dropna=False)
        .sum()
        .drop(columns=["plant_id_eia"])
    )

    # drop the plants that have no data in eGRID
    plants_with_no_data_in_egrid = list(
        egrid_plant[egrid_plant[columns_to_compare].sum(axis=1) == 0]["plant_id_egrid"]
    )
    egrid_plant = egrid_plant[
        ~egrid_plant["plant_id_eia"].isin(plants_with_no_data_in_egrid)
    ]

    egrid_to_compare = egrid_plant.set_index(["plant_id_egrid"]).drop(
        columns=["ba_code", "state", "plant_name_eia", "plant_id_eia"]
    )
    # only keep plants that are in the comparison data
    egrid_to_compare = egrid_to_compare[
        egrid_to_compare.index.isin(list(calculated_to_compare.index.unique()))
    ]

    # divide calculated value by egrid value
    compared = (
        calculated_to_compare.div(egrid_to_compare)
        .merge(
            egrid_plant[["plant_id_egrid", "plant_name_eia", "ba_code", "state"]],
            how="left",
            left_index=True,
            right_on="plant_id_egrid",
            validate="1:1",
        )
        .set_index("plant_id_egrid")
    )
    compared["plant_name_eia"] = compared["plant_name_eia"].fillna("unknown")

    # create a dataframe that merges the two sources of data together
    compared_merged = calculated_to_compare.merge(
        egrid_to_compare,
        how="left",
        on="plant_id_egrid",
        suffixes=("_calc", "_egrid"),
        validate="1:1",
    )

    # for each column, change missing values to zero if both values are zero (only nan b/c divide by zero)
    for col in columns_to_compare:
        # identify plants with zero values for both
        plant_ids = list(
            compared_merged[
                (compared_merged[f"{col}_calc"] == 0)
                & (compared_merged[f"{col}_egrid"] == 0)
            ].index
        )
        compared.loc[compared.index.isin(plant_ids), col] = 1

    # for each column, categorize the data based on how far it is off from egrid
    for col in columns_to_compare:
        # add a new column
        compared[f"{col}_status"] = pd.cut(
            x=compared[col],
            bins=[
                -999999999,
                -0.0001,
                0.5,
                0.9,
                0.99,
                0.9999,
                1,
                1.0001,
                1.01,
                1.1,
                1.5,
                999999999,
            ],
            labels=[
                "negative",
                "<50%",
                "-50% to -10%",
                "-10% to -1%",
                "+/-1%",
                "!exact",
                "!exact",
                "+/-1%",
                "+1% to 10%",
                "+10% to 50%",
                ">50%",
            ],
            ordered=False,
        )
        # replace any missing values with missing
        compared[f"{col}_status"] = compared[f"{col}_status"].astype(str)
        compared[f"{col}_status"] = compared[f"{col}_status"].fillna("missing")
        compared[f"{col}_status"] = compared[f"{col}_status"].replace("nan", "missing")
        compared.loc[
            (compared.index.isin(PLANTS_MISSING_FROM_EGRID)), f"{col}_status"
        ] = "not_in_egrid"

        # identify which plants are missing from egrid vs calculated values
    for col in columns_to_compare:
        # identify plants that are missing in egrid
        plants_missing_egrid = list(
            compared_merged[
                (compared_merged[f"{col}_calc"] > 0)
                & (compared_merged[f"{col}_egrid"].isna())
            ].index
        )
        compared.loc[compared.index.isin(plants_missing_egrid), f"{col}_status"] = (
            "missing_in_egrid"
        )
        # identify plants that are missing from our calculations
        plants_missing_calc = list(
            compared_merged[
                (compared_merged[f"{col}_calc"].isna())
                & (compared_merged[f"{col}_egrid"] > 0)
            ].index
        )
        compared.loc[compared.index.isin(plants_missing_calc), f"{col}_status"] = (
            "missing_in_calc"
        )
        # identify where our calculations are missing a zero value
        plants_missing_zero_calc = list(
            compared_merged[
                (compared_merged[f"{col}_calc"].isna())
                & (compared_merged[f"{col}_egrid"] == 0)
            ].index
        )
        compared.loc[compared.index.isin(plants_missing_zero_calc), f"{col}_status"] = (
            "calc_missing_zero_value_from_egrid"
        )
        # identify where egrid has a missing value instead of a zero
        plants_missing_zero_egrid = list(
            compared_merged[
                (compared_merged[f"{col}_calc"] == 0)
                & (compared_merged[f"{col}_egrid"].isna())
            ].index
        )
        compared.loc[
            compared.index.isin(plants_missing_zero_egrid), f"{col}_status"
        ] = "egrid_missing_zero_value_from_calc"
        # identify where egrid has a zero value where we have a positive value
        plants_incorrect_zero_egrid = list(
            compared_merged[
                (compared_merged[f"{col}_calc"] > 0)
                & (compared_merged[f"{col}_egrid"] == 0)
            ].index
        )
        compared.loc[
            compared.index.isin(plants_incorrect_zero_egrid), f"{col}_status"
        ] = "calc_positive_but_egrid_zero"

    # create a dataframe that counts how many plants are in each category
    comparison_count = []
    for col in columns_to_compare:
        count = (
            compared.groupby(f"{col}_status", dropna=False)
            .count()["plant_name_eia"]
            .rename(col)
        )
        count.index = count.index.rename("status")
        comparison_count.append(count)

    comparison_count = pd.concat(comparison_count, axis=1).fillna(0).astype(int)
    comparison_count = pd.concat(
        [comparison_count, pd.DataFrame(comparison_count.sum().rename("Total")).T],
        axis=0,
    )

    compared = compared_merged.merge(
        compared[
            [
                "plant_name_eia",
                "ba_code",
                "state",
                "net_generation_mwh_status",
                "fuel_consumed_mmbtu_status",
                "fuel_consumed_for_electricity_mmbtu_status",
                "co2_mass_lb_for_electricity_adjusted_status",
                "co2_mass_lb_status",
                "so2_mass_lb_status",
                "nox_mass_lb_status",
            ]
        ],
        how="left",
        left_index=True,
        right_index=True,
    )

    compared = compared[
        [
            "plant_name_eia",
            "ba_code",
            "state",
            "net_generation_mwh_status",
            "net_generation_mwh_calc",
            "net_generation_mwh_egrid",
            "fuel_consumed_mmbtu_status",
            "fuel_consumed_mmbtu_calc",
            "fuel_consumed_mmbtu_egrid",
            "fuel_consumed_for_electricity_mmbtu_status",
            "fuel_consumed_for_electricity_mmbtu_calc",
            "fuel_consumed_for_electricity_mmbtu_egrid",
            "co2_mass_lb_status",
            "co2_mass_lb_calc",
            "co2_mass_lb_egrid",
            "nox_mass_lb_status",
            "nox_mass_lb_calc",
            "nox_mass_lb_egrid",
            "so2_mass_lb_status",
            "so2_mass_lb_calc",
            "so2_mass_lb_egrid",
            "co2_mass_lb_for_electricity_adjusted_status",
            "co2_mass_lb_for_electricity_adjusted_calc",
            "co2_mass_lb_for_electricity_adjusted_egrid",
        ]
    ]

    return comparison_count, compared


def identify_plants_missing_from_our_calculations(
    egrid_plant, annual_plant_results, year
):
    # remove any plants that have no reported data in egrid
    # NOTE: it seems that egrid includes a lot of proposed projects that are not yet operating, but just has missing data for them
    plants_with_no_data_in_egrid = list(
        egrid_plant[
            egrid_plant[
                [
                    "net_generation_mwh",
                    "fuel_consumed_mmbtu",
                    "fuel_consumed_for_electricity_mmbtu",
                    "co2_mass_lb",
                    "co2_mass_lb_for_electricity_adjusted",
                ]
            ].sum(axis=1)
            == 0
        ]["plant_id_egrid"]
    )
    egrid_plant_no_missing = egrid_plant.copy()[
        ~egrid_plant["plant_id_egrid"].isin(plants_with_no_data_in_egrid)
    ]
    # identify any plants that are in egrid but not our totals, and any plants that are in our totals, but not egrid
    PLANTS_MISSING_FROM_CALCULATION = list(
        set(egrid_plant_no_missing["plant_id_eia"].unique())
        - set(annual_plant_results["plant_id_eia"].unique())
    )

    # Which plants are included in eGRID but are missing from our calculations?
    missing_from_calc = egrid_plant_no_missing[
        egrid_plant_no_missing["plant_id_egrid"].isin(PLANTS_MISSING_FROM_CALCULATION)
    ]

    # see if any of these plants are retired
    generator_status = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year,
        columns=[
            "plant_id_eia",
            "operational_status",
            "current_planned_generator_operating_date",
            "generator_retirement_date",
        ],
    ).drop_duplicates()
    missing_from_calc.merge(
        generator_status,
        how="left",
        on="plant_id_eia",
        validate="m:m",
    )

    return missing_from_calc, PLANTS_MISSING_FROM_CALCULATION


def identify_plants_missing_from_egrid(egrid_plant, annual_plant_results):
    # Which plants are in our calculations, but are missing from eGRID?
    PLANTS_MISSING_FROM_EGRID = list(
        set(annual_plant_results["plant_id_egrid"].unique())
        - set(egrid_plant["plant_id_egrid"].unique())
    )

    plant_names = load_data.load_pudl_table(
        "core_eia__entity_plants", columns=["plant_id_eia", "plant_name_eia"]
    )
    missing_from_egrid = annual_plant_results[
        annual_plant_results["plant_id_egrid"].isin(PLANTS_MISSING_FROM_EGRID)
    ].merge(plant_names, how="left", on="plant_id_eia", validate="m:1")

    return missing_from_egrid, PLANTS_MISSING_FROM_EGRID


def segment_plants_by_known_issues(
    annual_plant_results,
    egrid_plant,
    eia923_allocated,
    year,
    PLANTS_MISSING_FROM_EGRID,
):
    annual_plant_results_segmented = annual_plant_results.copy()
    # missing plants
    annual_plant_results_segmented["flag_missing_egrid"] = 0
    annual_plant_results_segmented.loc[
        annual_plant_results_segmented["plant_id_eia"].isin(PLANTS_MISSING_FROM_EGRID),
        "flag_missing_egrid",
    ] = 1

    # geothermal
    annual_plant_results_segmented["flag_geothermal"] = 0
    annual_plant_results_segmented.loc[
        annual_plant_results_segmented["plant_primary_fuel"] == "GEO", "flag_geothermal"
    ] = 1

    # nuclear
    annual_plant_results_segmented["flag_nuclear"] = 0
    annual_plant_results_segmented.loc[
        annual_plant_results_segmented["plant_primary_fuel"] == "NUC", "flag_nuclear"
    ] = 1

    # fuel cells
    gens_eia860 = load_data.load_pudl_table("core_eia860__scd_generators", year)
    PLANTS_WITH_FUEL_CELLS = list(
        gens_eia860.loc[
            gens_eia860["prime_mover_code"] == "FC", "plant_id_eia"
        ].unique()
    )
    annual_plant_results_segmented["flag_fuel_cell"] = 0
    annual_plant_results_segmented.loc[
        annual_plant_results_segmented["plant_id_eia"].isin(PLANTS_WITH_FUEL_CELLS),
        "flag_fuel_cell",
    ] = 1

    # partial
    # identify all of the plants with generators only report part year to CEMS
    partial_year_reporters = eia923_allocated[
        ["plant_id_eia", "generator_id", "hourly_data_source"]
    ].drop_duplicates()
    PARTIAL_YEAR_PLANTS = list(
        partial_year_reporters.loc[
            partial_year_reporters.duplicated(
                subset=["plant_id_eia", "generator_id"], keep=False
            ),
            "plant_id_eia",
        ].unique()
    )
    annual_plant_results_segmented["flag_partial_year"] = 0
    annual_plant_results_segmented.loc[
        annual_plant_results_segmented["plant_id_eia"].isin(PARTIAL_YEAR_PLANTS),
        "flag_partial_year",
    ] = 1

    # CHP plants
    PLANTS_WITH_CHP = list(
        egrid_plant.loc[egrid_plant["chp_flag"] == "Yes", "plant_id_eia"].unique()
    )
    annual_plant_results_segmented["flag_chp"] = 0
    annual_plant_results_segmented.loc[
        annual_plant_results_segmented["plant_id_eia"].isin(PLANTS_WITH_CHP), "flag_chp"
    ] = 1

    # identify plants that report data to the bf or gen table
    bf_reporter = list(
        load_data.load_pudl_table(
            "out_eia923__boiler_fuel", year, columns=["plant_id_eia"]
        ).unique()
    )
    gen_reporter = list(
        load_data.load_pudl_table(
            "out_eia923__generation", year, columns=["plant_id_eia"]
        ).unique()
    )
    annual_plant_results_segmented["flag_bf_gen_reporter"] = 0
    annual_plant_results_segmented.loc[
        (
            annual_plant_results_segmented["plant_id_eia"].isin(bf_reporter)
            | annual_plant_results_segmented["plant_id_eia"].isin(gen_reporter)
        ),
        "flag_bf_gen_reporter",
    ] = 1

    # identify plants with proposed generators
    status = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year,
        columns=["plant_id_eia", "generator_id", "operational_status"],
    )
    plants_with_proposed_gens = list(
        status.loc[
            status["operational_status"] == "proposed",
            "plant_id_eia",
        ].unique()
    )
    plants_with_proposed_generators = status.loc[
        status["plant_id_eia"].isin(plants_with_proposed_gens),
        ["plant_id_eia", "operational_status"],
    ].drop_duplicates()
    entirely_new_plants = list(
        plants_with_proposed_generators.loc[
            (
                ~plants_with_proposed_generators.duplicated(
                    subset="plant_id_eia", keep=False
                )
            )
            & (plants_with_proposed_generators["operational_status"] == "proposed"),
            "plant_id_eia",
        ].unique()
    )
    annual_plant_results_segmented["flag_plant_w_proposed_gen"] = 0
    annual_plant_results_segmented.loc[
        annual_plant_results_segmented["plant_id_eia"].isin(plants_with_proposed_gens),
        "flag_plant_w_proposed_gen",
    ] = 1
    annual_plant_results_segmented["flag_proposed_plant"] = 0
    annual_plant_results_segmented.loc[
        annual_plant_results_segmented["plant_id_eia"].isin(entirely_new_plants),
        "flag_proposed_plant",
    ] = 1

    return annual_plant_results_segmented


def compare_egrid_fuel_total(plant_data, egrid_plant_df):
    """Calculates the difference in fuel and emissions in our calculation and egrid"""

    # standardize column names and index so that the two dfs can be divided
    calculated_to_compare = (
        plant_data.groupby("plant_id_egrid", dropna=False)
        .sum()
        .drop(columns=["plant_id_eia"])
    )

    # drop the plants that have no data in eGRID
    plants_with_no_data_in_egrid = list(
        egrid_plant_df[
            egrid_plant_df[
                [
                    "net_generation_mwh",
                    "fuel_consumed_mmbtu",
                    "fuel_consumed_for_electricity_mmbtu",
                    "co2_mass_lb",
                    "co2_mass_lb_adjusted",
                ]
            ].sum(axis=1)
            == 0
        ]["plant_id_egrid"]
    )
    egrid_plant_df = egrid_plant_df[
        ~egrid_plant_df["plant_id_eia"].isin(plants_with_no_data_in_egrid)
    ]

    egrid_to_compare = egrid_plant_df.set_index(["plant_id_egrid"]).drop(
        columns=["ba_code", "state", "plant_name_eia", "plant_id_eia"]
    )
    # only keep plants that are in the comparison data
    egrid_to_compare = egrid_to_compare[
        egrid_to_compare.index.isin(list(calculated_to_compare.index.unique()))
    ]

    compare_fuel = calculated_to_compare[["fuel_consumed_mmbtu", "co2_mass_lb"]].merge(
        egrid_to_compare[["fuel_consumed_mmbtu", "co2_mass_lb"]],
        how="left",
        left_index=True,
        right_index=True,
        suffixes=("_calc", "_egrid"),
        validate="1:1",
    )
    compare_fuel["difference_fuel"] = (
        compare_fuel["fuel_consumed_mmbtu_egrid"]
        - compare_fuel["fuel_consumed_mmbtu_calc"]
    )
    compare_fuel["difference_co2"] = (
        compare_fuel["co2_mass_lb_egrid"] - compare_fuel["co2_mass_lb_calc"]
    )

    return compare_fuel


def identify_potential_missing_fuel_in_egrid(year, egrid_plant, cems):
    # load the EIA generator fuel data
    IDX_PM_ESC = [
        "report_date",
        "plant_id_eia",
        "energy_source_code",
        "prime_mover_code",
    ]
    gf = load_data.load_pudl_table(
        "out_eia923__generation_fuel_combined",
        year,
        columns=IDX_PM_ESC
        + [
            "net_generation_mwh",
            "fuel_consumed_mmbtu",
            "fuel_consumed_for_electricity_mmbtu",
        ],
    )

    # add egrid plant ids
    egrid_crosswalk = pd.read_csv(
        reference_table_folder("eGRID_crosswalk_of_EIA_ID_to_EPA_ID.csv")
    )
    eia_to_egrid_id = dict(
        zip(
            list(egrid_crosswalk["plant_id_eia"]),
            list(egrid_crosswalk["plant_id_egrid"]),
        )
    )
    gf["plant_id_egrid"] = gf["plant_id_eia"]
    gf["plant_id_egrid"].update(gf["plant_id_egrid"].map(eia_to_egrid_id))

    # calculate an annual total for each plant
    gf_total = gf.groupby(["plant_id_egrid"]).sum().reset_index()

    # choose a metric to compare
    metric = "fuel_consumed_mmbtu"

    # merge the annual EIA-923 data into the egrid data
    egrid_eia_comparison = (
        egrid_plant[
            [
                "plant_id_egrid",
                "plant_name_eia",
                "ba_code",
                "plant_primary_fuel",
                metric,
            ]
        ]
        .merge(
            gf_total[["plant_id_egrid", metric]],
            how="outer",
            on="plant_id_egrid",
            suffixes=("_egrid", "_eia923"),
            indicator="source",
            validate="1:1",
        )
        .round(0)
    )
    egrid_eia_comparison[f"{metric}_egrid"] = egrid_eia_comparison[
        f"{metric}_egrid"
    ].fillna(0)
    # calculate an absolute difference and percent difference between the two values
    egrid_eia_comparison["difference"] = (
        egrid_eia_comparison[f"{metric}_egrid"]
        - egrid_eia_comparison[f"{metric}_eia923"]
    )
    egrid_eia_comparison["percent_difference"] = (
        egrid_eia_comparison[f"{metric}_egrid"]
        - egrid_eia_comparison[f"{metric}_eia923"]
    ) / egrid_eia_comparison[f"{metric}_eia923"]
    egrid_eia_comparison.loc[
        egrid_eia_comparison["difference"] == 0, "percent_difference"
    ] = 0

    # add cems data so that we can compare fuel totals
    cems_total = cems.copy()[["plant_id_eia", metric]]
    cems_total["plant_id_egrid"] = cems_total["plant_id_eia"]
    cems_total["plant_id_egrid"].update(
        cems_total["plant_id_egrid"].map(eia_to_egrid_id)
    )
    cems_total = (
        cems_total.groupby("plant_id_egrid")[metric]
        .sum()
        .reset_index()
        .rename(columns={metric: f"{metric}_cems"})
    )

    # merge cems data into egrid
    egrid_eia_comparison = egrid_eia_comparison.merge(
        cems_total, how="outer", on="plant_id_egrid", validate="1:1"
    )

    return egrid_eia_comparison
