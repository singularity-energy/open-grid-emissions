import os

import numpy as np
import pandas as pd

import oge.download_data as download_data
import oge.eia930 as eia930
import oge.load_data as load_data
import oge.physics_reconciliation as physics_reconciliation
from oge.column_checks import apply_dtypes
from oge.constants import earliest_data_year, earliest_hourly_data_year
from oge.filepaths import outputs_folder, results_folder
from oge.logging_util import get_logger
from oge.validation import check_totals_are_unchanged

logger = get_logger(__name__)

# kinds of records in the reconciled sales table (`sales_record_type`):
# - `full_form`: a utility that filed the full EIA-861 form, including losses
# - `behind_the_meter`: a company that filed the full form and sells electricity from
#   systems it owns on its customers' premises (for example, rooftop solar), which
#   doesn't travel over the grid
# - `short_form`: a utility that filed the short form (EIA-861S), which has no losses
# - `customer_sited`: a customer-sited plant (a plant that sells directly to an end user
#   on the same site), whose sales EIA includes in its bundled adjustment
# - `bundled_adjustment_remainder`: the part of EIA's bundled adjustment that isn't
#   short-form or customer-sited sales
# - `energy_only_adjustment`: EIA's adjustment to energy-only sales, which tops up
#   retailers' energy-only sales to match what wires utilities report delivering
SALES_RECORD_TYPES = [
    "full_form",
    "behind_the_meter",
    "short_form",
    "customer_sited",
    "bundled_adjustment_remainder",
    "energy_only_adjustment",
]

# energy values from the EIA-861 operational data. Besides retail sales, energy
# furnished without charge (for example, street lighting) and energy consumed by the
# respondent without charge (for example, a water utility's pumping) are delivered over
# the grid
OPERATIONAL_DATA_COLUMNS = [
    "retail_sales_mwh",
    "furnished_without_charge_mwh",
    "consumed_by_respondent_without_charge_mwh",
    "total_energy_losses_mwh",
]

# the first year for which grid gross loss is calculated: the first year of annual
# international trade totals (from Form EIA-111) in EIA's Electric Power Monthly. The
# calculation also relies on EIA including the sales of customer-sited plants in its
# state-level sales adjustment in EIA-861, which starts in 2013.
EARLIEST_GRID_GROSS_LOSS_YEAR = 2016

# range of loss ratios (losses / retail sales) that is plausible, used to flag outliers
# in both the national ratios and individual utilities' loss rates. EIA's national
# ratio was between 4.4% and 7.8% from 2001 to 2024, and about 2% of the rates that
# short-form utilities reported when they filed the full form are above 20% (a few are
# thousands of times their retail sales)
PLAUSIBLE_LOSS_RATIO_RANGE = (0.0, 0.2)

# retail sales reported in the operational data and the sales table can differ by
# rounding, so differences smaller than this are ignored
RETAIL_SALES_TOLERANCE_MWH = 1.0

# the region of the national values, which are the sum of the interconnections' values
NATIONAL_REGION = "united_states"


def calculate_grid_gross_loss(
    year: int, plant_attributes: pd.DataFrame, eia930_interchange: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Calculates loss ratios and grid gross loss for each interconnection and the U.S.

    This is the coordinating function for calculating two loss ratios and two versions
    of grid gross loss for each region:
    - `eia_loss_ratio`: the ratio that EIA uses to estimate each state's losses in
      Table 10 (Supply and disposition of electricity) of its State Electricity
      Profiles, which eGRID uses to calculate grid gross loss. It divides the losses
      reported on EIA-861 by retail sales.
    - `egrid_grid_gross_loss`: eGRID's grid gross loss. It divides the same losses by
      the electricity supplied to the grid (net generation plus imports, minus direct
      use), which is the denominator eGRID takes from the State Electricity Profiles.
    - `loss_ratio`: the same ratio, adjusted in two ways. Utilities that file the short
      form (EIA-861S) are included in EIA's retail sales, but don't report losses, so
      losses are estimated for the short-form utilities that reported losses in an
      earlier full-form year, and the sales of the others are left out. Sales that
      don't travel over the grid are also left out: sales by behind-the-meter providers
      and customer-sited plants. Energy furnished or consumed without charge, which is
      also delivered over the grid, is added.
    - `grid_gross_loss`: the share of electricity entering the grid that is lost before
      it reaches an end user. It uses the same losses as `loss_ratio`, and divides them
      by the energy entering the grid: delivered energy, exports, losses and
      unaccounted electricity, which is net generation plus imports, minus
      self-supplied direct use (not counting electricity that plants bought from the
      grid) and customer-sited sales.

    The calculation is only supported from 2016, the first year of annual
    international trade totals (from Form EIA-111) in EIA's Electric Power Monthly.

    The calculation first reconciles the EIA-861 tables (sales, short-form sales,
    customer-sited sales and operational data) into one table with a record for each
    utility, which shows where each utility's sales and losses come from. Every
    record is then assigned to an interconnection (see `assign_interconnections`), and
    the losses, sales and supply are summed for each interconnection. The national
    values are the sum of the interconnections' values (see
    `aggregate_regions_to_national`), so the two are always consistent. The ratios are
    then calculated from these totals, for each interconnection and for the U.S.

    Args:
        year (int): the data year.
        plant_attributes (pd.DataFrame): the plant attributes table, with the columns
            `plant_id_eia` and `interconnection` (see
            `helpers.create_plant_attributes_table` and `load_plant_attributes`).
        eia930_interchange (pd.DataFrame): hourly EIA-930 interchange between each
            pair of BAs in the year, with start-of-hour timestamps (see
            `load_eia930_interchange`).

    Raises:
        UserWarning: if `year` is before `EARLIEST_GRID_GROSS_LOSS_YEAR`.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame]: the national values (one row) and each
            interconnection's values (one row each), with reported losses, retail sales,
            the electricity supplied to the grid and its components, exports,
            short-form sales and estimated short-form losses, the other components of
            delivered energy, both loss ratios and both versions of grid gross loss.
    """
    check_grid_gross_loss_year(year)

    reconciled_sales, operational_data, utility_losses = load_utility_losses(year)
    generation_fuel, state_fuel_increments, source_and_disposition = (
        load_grid_supply_data(year)
    )
    # international trade comes from EIA's Electric Power Monthly (Form EIA-111)
    download_data.download_eia_electric_power_monthly_trade()

    (
        utility_losses,
        generation_fuel,
        state_fuel_increments,
        source_and_disposition,
        trade,
    ) = assign_interconnections(
        year,
        reconciled_sales,
        operational_data,
        utility_losses,
        generation_fuel,
        state_fuel_increments,
        source_and_disposition,
        plant_attributes,
        eia930_interchange,
    )
    grid_supply = calculate_grid_supply(
        generation_fuel, state_fuel_increments, source_and_disposition, trade
    )
    interconnection_totals = calculate_region_totals(utility_losses, grid_supply)

    # the national values are the sum of the interconnections' values
    national_totals = aggregate_regions_to_national(interconnection_totals)

    ratio_columns = [
        "eia_loss_ratio",
        "egrid_grid_gross_loss",
        "loss_ratio",
        "grid_gross_loss",
    ]
    national_loss = calculate_loss_ratios(national_totals)
    check_loss_ratios_are_plausible(national_loss, ratio_columns)
    interconnection_loss = calculate_loss_ratios(interconnection_totals)
    check_loss_ratios_are_plausible(interconnection_loss, ratio_columns)

    return national_loss, interconnection_loss


def check_grid_gross_loss_year(year: int) -> None:
    """Checks that grid gross loss can be calculated for a year.

    Args:
        year (int): the data year.

    Raises:
        UserWarning: if `year` is before `EARLIEST_GRID_GROSS_LOSS_YEAR`.
    """
    if year < EARLIEST_GRID_GROSS_LOSS_YEAR:
        raise UserWarning(
            f"Grid gross loss is only calculated from {EARLIEST_GRID_GROSS_LOSS_YEAR}, "
            "the first year of annual international trade totals in EIA's Electric "
            f"Power Monthly, so it can't be calculated for {year}."
        )


def load_plant_attributes(year: int) -> pd.DataFrame:
    """Loads the plant attributes table that the data pipeline wrote for a year.

    Args:
        year (int): the data year.

    Raises:
        FileNotFoundError: if the data pipeline hasn't written the table for `year`,
            or wrote it before plants were assigned to interconnections.

    Returns:
        pd.DataFrame: the plant attributes table (see
            `helpers.create_plant_attributes_table`).
    """
    filepath = results_folder(f"{year}/plant_data/plant_static_attributes.csv")
    rerun_message = f"Run the data pipeline for {year} to create it."
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"{filepath} doesn't exist. {rerun_message}")
    plant_attributes = pd.read_csv(filepath)
    if "interconnection" not in plant_attributes.columns:
        raise FileNotFoundError(
            f"{filepath} has no interconnection column, since it was written before "
            f"plants were assigned to interconnections. {rerun_message}"
        )

    plant_attributes = apply_dtypes(plant_attributes)

    return plant_attributes


def load_eia930_interchange(year: int) -> pd.DataFrame:
    """Loads the hourly EIA-930 interchange between each pair of BAs in a year, as the
    data pipeline cleans it.

    From `earliest_hourly_data_year`, the data pipeline adjusts EIA-930's timestamps
    and reconciles its values (see `eia930.clean_930`), and this loads the reconciled
    interchange that it wrote. EIA-930 can't be reconciled before July 2018, when it
    started reporting generation by energy source, so for earlier years the interchange
    is loaded from PUDL and its timestamps are adjusted the same way, without
    reconciling it.

    Args:
        year (int): the data year.

    Raises:
        FileNotFoundError: if the data pipeline hasn't written the reconciled EIA-930
            data for `year`.

    Returns:
        pd.DataFrame: one row per pair of BAs and hour of `year`, with the columns
            `datetime_utc` (the start of the hour), `balancing_authority_code_eia`,
            `balancing_authority_code_adjacent_eia` and `interchange_mwh` (positive for
            exports from `balancing_authority_code_eia`).
    """
    if year >= earliest_hourly_data_year:
        eia930_folder = outputs_folder(f"{year}/eia930/")
        if not physics_reconciliation.eia930_tables_exist(eia930_folder, "reconciled"):
            raise FileNotFoundError(
                f"The reconciled EIA-930 data for {year} isn't in {eia930_folder}. Run "
                f"the data pipeline for {year} to create it."
            )
        interchange = physics_reconciliation.read_eia930_tables(
            eia930_folder, "reconciled"
        ).interchange
    else:
        interchange = eia930.manual_930_adjust(
            eia930.load_eia930_balance_data(year)
        ).interchange

    # the data includes the months before and after the year, which the reconciliation
    # uses
    interchange = interchange[interchange["datetime_utc"].dt.year == year]

    interchange = apply_dtypes(interchange)

    return interchange


def load_utility_losses(
    year: int,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Loads the EIA-861 tables and reconciles them into one table of each utility's
    sales and losses.

    Args:
        year (int): the data year.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]: the output of
            `reconcile_adjustment_sales`, the EIA-861 operational data for the year
            (with `state` and `nerc_region`), and the output of
            `combine_sales_and_losses`.
    """
    # load operational data for every year up to this one, because short-form
    # utilities' loss rates come from the last year they filed the full form
    operational_data = load_data.load_pudl_table(
        "core_eia861__yearly_operational_data_misc",
        year=earliest_data_year,
        end_year=year,
        columns=[
            "report_date",
            "utility_id_eia",
            "state",
            "nerc_region",
        ]
        + OPERATIONAL_DATA_COLUMNS,
    )
    # some utilities report under code 88888 "Name withheld". This is generally only a
    # couple of retail marketers in Texas, but check that there are no duplicate utility
    # rows for any other utility
    check_only_withheld_utilities_repeat(operational_data)
    # sum each utility's records in each year, keeping state and NERC region so that
    # the withheld utilities' records (which differ by NERC region) can later be mapped
    # to regions. Records are summed to one per utility where that's needed.
    operational_data = (
        operational_data.groupby(
            ["utility_id_eia", "report_date", "state", "nerc_region"], dropna=False
        )[OPERATIONAL_DATA_COLUMNS]
        .sum(min_count=1)
        .reset_index()
    )

    sales = load_data.load_pudl_table(
        "core_eia861__yearly_sales",
        year=year,
        columns=[
            "report_date",
            "utility_id_eia",
            "state",
            "balancing_authority_code_eia",
            "service_type",
            "customer_class",
            "entity_type",
            "sales_mwh",
        ],
    )
    short_form = load_data.load_pudl_table(
        "core_eia861__yearly_short_form",
        year=year,
        columns=[
            "report_date",
            "utility_id_eia",
            "state",
            "balancing_authority_code_eia",
            "sales_mwh",
        ],
    )

    # customer-sited sales aren't in PUDL, so they come from the raw EIA-861
    download_data.download_raw_eia861(year)
    customer_sited = load_data.load_raw_eia861_customer_sited_sales(year)

    reconciled_sales = reconcile_adjustment_sales(sales, short_form, customer_sited)
    loss_rates = calculate_most_recent_loss_rates(operational_data)
    operational_data = operational_data[operational_data["report_date"].dt.year == year]
    utility_losses = combine_sales_and_losses(
        reconciled_sales, operational_data, loss_rates
    )

    return reconciled_sales, operational_data, utility_losses


def load_grid_supply_data(year: int) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Loads plants' net generation, EIA's state-level estimates, and plants' sources
    and dispositions, which make up the supply to the grid.

    Args:
        year (int): the data year.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]: monthly net generation by plant
            and energy source (without Puerto Rico), the output of
            `load_data.load_raw_eia923_state_fuel_increments`, and the output of
            `load_data.load_raw_eia923_source_and_disposition`.
    """
    # EIA's state-level estimates and the sources and dispositions of nonutility plants
    # aren't in PUDL, so they come from the raw EIA-923. It's downloaded before loading
    # PUDL's generation, since from 2018 `load_pudl_table` replaces Puerto Rico's
    # generation with data from the raw EIA-923.
    download_data.download_raw_eia923(year)
    # net generation by plant comes from PUDL, which OGE supplements with Puerto Rico
    # plants. The EIA-861 tables only cover the 50 states and DC, so these are left out.
    generation_fuel = load_data.load_pudl_table(
        "out_eia923__monthly_generation_fuel_combined",
        year=year,
        columns=[
            "report_date",
            "plant_id_eia",
            "energy_source_code",
            "net_generation_mwh",
        ],
    )
    if year >= download_data.earliest_puerto_rico_data_year:
        puerto_rico_plants = load_data.load_raw_eia923_puerto_rico_generation_fuel(
            year
        )["plant_id_eia"]
        generation_fuel = generation_fuel[
            ~generation_fuel["plant_id_eia"].isin(puerto_rico_plants)
        ]
    state_fuel_increments = load_data.load_raw_eia923_state_fuel_increments(year)
    source_and_disposition = load_data.load_raw_eia923_source_and_disposition(year)

    return generation_fuel, state_fuel_increments, source_and_disposition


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


def reconcile_adjustment_sales(
    sales: pd.DataFrame, short_form: pd.DataFrame, customer_sited: pd.DataFrame
) -> pd.DataFrame:
    """Replaces EIA's bundled sales adjustment with the short-form utilities' and
    customer-sited plants' sales.

    EIA reports the sales of utilities that file the short form (EIA-861S) and the
    sales of customer-sited plants as part of a state-level adjustment record
    (utility 99999) in the sales table. This function replaces the bundled adjustment
    in each state and balancing authority with a record for each short-form utility
    and each customer-sited plant's utility, and keeps the rest of the adjustment as a
    remainder record, so that total sales don't change.

    Only retail sales (bundled and energy-only) are kept. Sales are summed over
    customer classes, because only total sales are needed.

    Args:
        sales (pd.DataFrame): EIA-861 sales to ultimate customers, with the columns
            `report_date`, `utility_id_eia`, `state`, `balancing_authority_code_eia`,
            `service_type`, `customer_class`, `entity_type` and `sales_mwh`.
        short_form (pd.DataFrame): EIA-861S short-form sales, with the columns
            `report_date`, `utility_id_eia`, `state`, `balancing_authority_code_eia`
            and `sales_mwh`.
        customer_sited (pd.DataFrame): sales by customer-sited plants, with the same
            columns as `short_form`.

    Returns:
        pd.DataFrame: retail sales with one record per year, utility, state, balancing
            authority, service type and `sales_record_type`.
    """
    # service types in the EIA-861 sales table that count as sales to ultimate customers.
    # Delivery-only service reports the same energy as energy-only service, from the wires
    # utility's side, so it is left out to avoid counting it twice (EIA's notes in the
    # sales file say to sum Parts A, B and D, but not Part C, for sales)
    retail_sales = sales[sales["service_type"].isin(["bundled", "energy"])]

    # behind-the-meter providers sell electricity from systems they own on their
    # customers' premises, which doesn't travel over the grid
    behind_the_meter_utilities = retail_sales.loc[
        retail_sales["entity_type"] == "Behind the Meter", "utility_id_eia"
    ].unique()

    # sum retail sales over customer classes (residential, commercial, etc) to get a total
    retail_sales = (
        retail_sales.groupby(
            [
                "report_date",
                "utility_id_eia",
                "state",
                "balancing_authority_code_eia",
                "service_type",
            ],
            dropna=False,
        )[["sales_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )

    # label behind-the-meter providers and the adjustment records, and every other
    # record as a full-form utility. EIA's state-level adjustment records in the EIA-861
    # sales table use 99999
    is_adjustment = retail_sales["utility_id_eia"] == 99999
    retail_sales["sales_record_type"] = "full_form"
    retail_sales.loc[
        retail_sales["utility_id_eia"].isin(behind_the_meter_utilities),
        "sales_record_type",
    ] = "behind_the_meter"
    retail_sales.loc[
        is_adjustment & (retail_sales["service_type"] == "bundled"),
        "sales_record_type",
    ] = "bundled_adjustment_remainder"
    retail_sales.loc[
        is_adjustment & (retail_sales["service_type"] == "energy"),
        "sales_record_type",
    ] = "energy_only_adjustment"

    # sum short-form and customer-sited sales by state and balancing authority
    group_columns = ["report_date", "state", "balancing_authority_code_eia"]
    short_form_totals = (
        short_form.groupby(group_columns, dropna=False)[["sales_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )
    short_form_totals = short_form_totals.rename(
        columns={"sales_mwh": "short_form_sales_mwh"}
    )
    customer_sited_totals = (
        customer_sited.groupby(group_columns, dropna=False)[["sales_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )
    customer_sited_totals = customer_sited_totals.rename(
        columns={"sales_mwh": "customer_sited_sales_mwh"}
    )

    # subtract short-form and customer-sited sales from the bundled adjustment in the
    # same state and balancing authority
    bundled_adjustment = retail_sales[
        retail_sales["sales_record_type"] == "bundled_adjustment_remainder"
    ]
    check_bundled_adjustment_sales_are_reported(bundled_adjustment)
    bundled_adjustment = bundled_adjustment.merge(
        short_form_totals, on=group_columns, how="outer", validate="1:1"
    )
    bundled_adjustment = bundled_adjustment.merge(
        customer_sited_totals, on=group_columns, how="outer", validate="1:1"
    )
    check_adjustment_covers_short_form_and_customer_sited_sales(bundled_adjustment)
    # a blank means there are no short-form utilities, customer-sited plants or
    # adjustment there
    bundled_adjustment["sales_mwh"] = (
        bundled_adjustment["sales_mwh"].fillna(0.0)
        - bundled_adjustment["short_form_sales_mwh"].fillna(0.0)
        - bundled_adjustment["customer_sited_sales_mwh"].fillna(0.0)
    )
    bundled_adjustment = bundled_adjustment.drop(
        columns=["short_form_sales_mwh", "customer_sited_sales_mwh"]
    )
    bundled_adjustment["utility_id_eia"] = 99999
    bundled_adjustment["service_type"] = "bundled"
    bundled_adjustment["sales_record_type"] = "bundled_adjustment_remainder"
    # remove records for zero sales
    bundled_adjustment = bundled_adjustment[bundled_adjustment["sales_mwh"] != 0.0]

    # some short-form utilities leave their sales blank (for example, a few small towns
    # and Alaska villages each year that don't report anything). Nothing is subtracted
    # from EIA's bundled adjustment for them, and they get no estimated losses.
    blank_short_form = short_form[short_form["sales_mwh"].isna()]
    if len(blank_short_form) > 0:
        logger.info(
            f"{len(blank_short_form)} short-form utility records have blank sales, so "
            "they have no estimated losses:\n"
            f"{blank_short_form.to_string(index=False)}"
        )

    # short-form utilities only provide bundled service
    short_form_sales = short_form.copy()[
        group_columns + ["utility_id_eia", "sales_mwh"]
    ]
    short_form_sales["service_type"] = "bundled"
    short_form_sales["sales_record_type"] = "short_form"

    # sum customer-sited sales by the plants' utility
    customer_sited_sales = (
        customer_sited.groupby(group_columns + ["utility_id_eia"], dropna=False)[
            ["sales_mwh"]
        ]
        .sum(min_count=1)
        .reset_index()
    )
    customer_sited_sales["service_type"] = "bundled"
    customer_sited_sales["sales_record_type"] = "customer_sited"

    # leave out empty tables (for example, short-form sales in 2019, when all utilities
    # filed the full form), because pandas is changing how it sets the dtypes of columns
    # concatenated with empty tables
    reconciled_sales = pd.concat(
        [
            df
            for df in [
                retail_sales[
                    retail_sales["sales_record_type"] != "bundled_adjustment_remainder"
                ],
                bundled_adjustment,
                short_form_sales,
                customer_sited_sales,
            ]
            if len(df) > 0
        ],
        ignore_index=True,
    )
    # columns that identify a record in the reconciled sales table
    reconciled_sales = reconciled_sales[
        [
            "report_date",
            "utility_id_eia",
            "state",
            "balancing_authority_code_eia",
            "service_type",
            "sales_record_type",
            "sales_mwh",
        ]
    ].sort_values(by=["utility_id_eia", "service_type", "sales_record_type"])

    reconciled_sales = apply_dtypes(reconciled_sales)

    return reconciled_sales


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
    bundled_adjustment: pd.DataFrame,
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
    """
    shortfall = (
        bundled_adjustment["short_form_sales_mwh"].fillna(0.0)
        + bundled_adjustment["customer_sited_sales_mwh"].fillna(0.0)
        - bundled_adjustment["sales_mwh"].fillna(0.0)
    )
    too_large = bundled_adjustment[shortfall > RETAIL_SALES_TOLERANCE_MWH]
    if len(too_large) > 0:
        logger.warning(
            "Short-form and customer-sited sales are larger than EIA's bundled "
            f"adjustment in {len(too_large)} states and balancing authorities:\n"
            f"{too_large.to_string(index=False)}"
        )


def calculate_most_recent_loss_rates(
    operational_data: pd.DataFrame,
) -> pd.DataFrame:
    """Calculates each utility's loss rate in its most recent full-form year.

    The loss rate is a utility's reported losses divided by its retail sales, from the
    most recent year in `operational_data` in which it reported both. Reported zero
    losses are used as a 0% rate, negative losses are clipped to zero, and years with
    blank losses are skipped.

    Args:
        operational_data (pd.DataFrame): EIA-861 operational data for all years up to
            the data year (later years must already be removed), with the columns
            `report_date`, `utility_id_eia`, `retail_sales_mwh` and
            `total_energy_losses_mwh`.

    Returns:
        pd.DataFrame: one record per utility, with the columns `utility_id_eia`,
            `full_form_report_year` and `loss_rate`.
    """
    # sum each utility's records in each year, since withheld utilities (88888) have
    # more than one record (one for each NERC region)
    rates = (
        operational_data.groupby(["utility_id_eia", "report_date"], dropna=False)[
            ["retail_sales_mwh", "total_energy_losses_mwh"]
        ]
        .sum(min_count=1)
        .reset_index()
    )

    # only years in which the utility reported losses and retail sales
    rates = rates[
        (rates["retail_sales_mwh"] > 0) & rates["total_energy_losses_mwh"].notna()
    ]
    rates["loss_rate"] = rates["total_energy_losses_mwh"] / rates["retail_sales_mwh"]
    # losses can't be negative
    rates["loss_rate"] = rates["loss_rate"].clip(lower=0)

    # keep each utility's most recent year
    rates = rates.sort_values("report_date")
    rates = rates.drop_duplicates(subset="utility_id_eia", keep="last")
    rates["full_form_report_year"] = rates["report_date"].dt.year
    rates = rates[["utility_id_eia", "full_form_report_year", "loss_rate"]]

    rates = apply_dtypes(rates)

    return rates


def combine_sales_and_losses(
    reconciled_sales: pd.DataFrame,
    operational_data: pd.DataFrame,
    loss_rates: pd.DataFrame,
) -> pd.DataFrame:
    """Combines each utility's retail sales and losses into one table.

    Full-form utilities use the losses they reported for the year. Short-form
    utilities, which don't report losses, get estimated losses: their sales times
    their loss rate from their most recent full-form year. Entities that report losses
    but have no retail sales (such as wholesale power marketers and transmission
    companies) are kept, because their losses count toward the national total.

    Args:
        reconciled_sales (pd.DataFrame): output of `reconcile_adjustment_sales`.
        operational_data (pd.DataFrame): EIA-861 operational data for the data year,
            with the columns `report_date`, `utility_id_eia` and
            `OPERATIONAL_DATA_COLUMNS`. A utility can have more than one record (for
            example, withheld utilities in more than one NERC region).
        loss_rates (pd.DataFrame): output of `calculate_most_recent_loss_rates`.

    Returns:
        pd.DataFrame: one record per utility and `sales_record_type`, with retail
            sales from the sales table (`sales_mwh`) and the operational data
            (`retail_sales_mwh`), energy furnished or consumed without charge,
            reported losses (`total_energy_losses_mwh`), and,
            for short-form utilities, `full_form_report_year`, `loss_rate` and
            `estimated_losses_mwh`.
    """
    # sum sales by utility
    utility_sales = (
        reconciled_sales.groupby(
            ["report_date", "utility_id_eia", "sales_record_type"], dropna=False
        )[["sales_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )

    # sum operational data by utility, since withheld utilities (88888) have more than
    # one record (one for each NERC region)
    utility_operations = (
        operational_data.groupby(["report_date", "utility_id_eia"], dropna=False)[
            OPERATIONAL_DATA_COLUMNS
        ]
        .sum(min_count=1)
        .reset_index()
    )

    # only full-form records (including behind-the-meter providers, which also file
    # the full form) get operational data. A customer-sited plant's utility can also
    # file the full form (for example, Tesla), and its losses shouldn't be counted twice.
    is_full_form = utility_sales["sales_record_type"].isin(
        ["full_form", "behind_the_meter"]
    )
    full_form_losses = utility_sales[is_full_form].merge(
        utility_operations,
        on=["report_date", "utility_id_eia"],
        how="outer",
        validate="1:1",
    )
    # entities in the operational data without retail sales filed the full form
    full_form_losses["sales_record_type"] = full_form_losses[
        "sales_record_type"
    ].fillna("full_form")
    check_retail_sales_match(full_form_losses)
    utility_losses = pd.concat(
        [full_form_losses, utility_sales[~is_full_form]], ignore_index=True
    )

    # estimate losses for short-form utilities from their most recent full-form rate
    utility_losses = utility_losses.merge(
        loss_rates, on="utility_id_eia", how="left", validate="m:1"
    )
    # full-form utilities use their reported losses, so they don't need a rate
    is_short_form = utility_losses["sales_record_type"] == "short_form"
    for column in ["full_form_report_year", "loss_rate"]:
        utility_losses[column] = utility_losses[column].where(is_short_form)
    # blank sales or a blank rate give blank losses
    utility_losses["estimated_losses_mwh"] = (
        utility_losses["sales_mwh"] * utility_losses["loss_rate"]
    )
    check_loss_ratios_are_plausible(
        utility_losses[is_short_form], ["loss_rate"], allow_blank=True
    )

    utility_losses = apply_dtypes(utility_losses)

    return utility_losses


def check_retail_sales_match(utility_losses: pd.DataFrame) -> None:
    """Warns if a full-form utility's retail sales differ between the EIA-861 sales
    table and the operational data.

    The operational data instructions say that retail sales should equal the total
    sales reported in the sales table (Parts A, B and D).

    Args:
        utility_losses (pd.DataFrame): sales and operational data by utility, with the
            columns `sales_record_type`, `sales_mwh` and `retail_sales_mwh`.
    """
    full_form = utility_losses[
        utility_losses["sales_record_type"].isin(["full_form", "behind_the_meter"])
    ]
    difference = full_form["retail_sales_mwh"].fillna(0.0) - full_form[
        "sales_mwh"
    ].fillna(0.0)
    mismatched = full_form[difference.abs() > RETAIL_SALES_TOLERANCE_MWH]
    if len(mismatched) > 0:
        logger.warning(
            f"Retail sales differ between the EIA-861 sales table and operational data "
            f"for {len(mismatched)} utilities (total difference "
            f"{difference.sum():,.0f} MWh):\n{mismatched.to_string(index=False)}"
        )


def calculate_grid_supply(
    generation_fuel: pd.DataFrame,
    state_fuel_increments: pd.DataFrame,
    source_and_disposition: pd.DataFrame,
    trade: pd.DataFrame,
) -> pd.DataFrame:
    """Calculates the components of the electricity supplied to the grid in each region
    of the 50 states and DC.

    This is the supply side of Table 10 (Supply and disposition of electricity) in
    EIA's State Electricity Profiles: net generation plus international imports, minus
    direct use (electricity that commercial and industrial plants generate and use
    themselves, which never enters the grid). The supply itself is calculated from
    these components in `calculate_loss_ratios`, after they are summed nationally. Net
    generation and direct use are calculated the same way as EIA, which reproduces
    EIA's national values exactly from 2016 to 2024 (except for net generation in 2021,
    which EIA published before a revision):

    - Net generation includes EIA's state-level estimates (plant ID 99999), which PUDL
      drops.
    - Plants report all of the electricity used by their manufacturing or service
      processes as direct use, including purchased electricity, so each plant's direct
      use is capped at its gross generation.

    It also calculates self-supplied direct use, which OGE uses for grid gross loss:
    each plant's reported direct use minus the electricity it bought from the grid
    (incoming electricity), capped at its gross generation. This is the part of direct
    use the plant generated itself. It is smaller than EIA's direct use for plants that
    buy electricity, and for batteries that report their charging energy as both
    incoming electricity and direct use. The adjusted supply to the grid subtracts
    self-supplied direct use instead of EIA's direct use.

    Puerto Rico and the other territories are left out, since the EIA-861 tables only
    include the 50 states and DC. Plants without a state in the sources and
    dispositions file (mostly in Puerto Rico) are also left out, as EIA does.

    Each region's imports from other regions (`interregional_imports_mwh`) are part of
    its supply.

    Args:
        generation_fuel (pd.DataFrame): monthly net generation by plant from PUDL's
            `out_eia923__monthly_generation_fuel_combined`, for the 50 states and DC
            only, with the columns `report_date`, `region` and `net_generation_mwh`.
        state_fuel_increments (pd.DataFrame): output of
            `load_data.load_raw_eia923_state_fuel_increments`, with a `region` column.
        source_and_disposition (pd.DataFrame): output of
            `load_data.load_raw_eia923_source_and_disposition`, with a `region` column.
        trade (pd.DataFrame): each region's imports and exports, with the columns
            `report_date`, `region`, `international_imports_mwh`,
            `interregional_imports_mwh`, `international_exports_mwh` and
            `interregional_exports_mwh`.

    Returns:
        pd.DataFrame: one row per `report_date` and `region` with
            `net_generation_mwh`, `international_imports_mwh`,
            `interregional_imports_mwh`, `direct_use_mwh`,
            `self_supplied_direct_use_mwh`, `international_exports_mwh` and
            `interregional_exports_mwh`.
    """
    group_columns = ["report_date", "region"]

    # keep the 50 states and DC. The sources and dispositions file leaves the state
    # blank for some plants (25 of the 33 in 2024 are in Puerto Rico), which EIA leaves
    # out of its totals.
    territories = ["PR", "GU", "VI", "AS", "MP"]
    state_fuel_increments = state_fuel_increments[
        state_fuel_increments["state"].notna()
        & ~state_fuel_increments["state"].isin(territories)
    ]
    source_and_disposition = source_and_disposition[
        source_and_disposition["state"].notna()
        & ~source_and_disposition["state"].isin(territories)
    ].copy()

    # reported direct use includes purchased electricity, so only count up to the
    # plant's gross generation, as EIA does. A plant with blank direct use or gross
    # generation adds nothing to the total.
    gross_generation = source_and_disposition["gross_generation_mwh"].clip(lower=0)
    reported_direct_use = source_and_disposition["direct_use_mwh"]
    source_and_disposition["direct_use_mwh"] = np.minimum(
        reported_direct_use, gross_generation
    )
    # the self-supplied part of direct use also leaves out the electricity the plant
    # bought from the grid. Without this, a battery that reports its charging energy as
    # both incoming electricity and direct use would have it subtracted twice, since
    # its net generation already nets out charging. A blank means the plant reported no
    # incoming electricity, so it bought none.
    purchased_electricity = source_and_disposition["incoming_electricity_mwh"].fillna(
        0.0
    )
    source_and_disposition["self_supplied_direct_use_mwh"] = np.minimum(
        (reported_direct_use - purchased_electricity).clip(lower=0), gross_generation
    )
    direct_use = (
        source_and_disposition.groupby(group_columns, dropna=False)[
            ["direct_use_mwh", "self_supplied_direct_use_mwh"]
        ]
        .sum(min_count=1)
        .reset_index()
    )

    # plants' net generation is monthly, so assign each month to its year
    generation_fuel = generation_fuel.copy()[group_columns + ["net_generation_mwh"]]
    generation_fuel["report_date"] = pd.to_datetime(
        generation_fuel["report_date"].dt.year, format="%Y"
    )
    # add EIA's state-level estimates to the plants' net generation
    net_generation = pd.concat(
        [
            generation_fuel,
            state_fuel_increments[group_columns + ["net_generation_mwh"]],
        ],
        ignore_index=True,
    )
    grid_supply = (
        net_generation.groupby(group_columns, dropna=False)[["net_generation_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )
    grid_supply = grid_supply.merge(
        trade, on=group_columns, how="outer", validate="1:1"
    )
    grid_supply = grid_supply.merge(
        direct_use, on=group_columns, how="outer", validate="1:1"
    )

    # a region is blank in a table when it has none of that table's values: no trade
    # across its borders, or no plants that report direct use. So these are known to
    # be zero.
    known_zero_columns = [
        "international_imports_mwh",
        "interregional_imports_mwh",
        "direct_use_mwh",
        "self_supplied_direct_use_mwh",
        "international_exports_mwh",
        "interregional_exports_mwh",
    ]
    grid_supply[known_zero_columns] = grid_supply[known_zero_columns].fillna(0.0)

    grid_supply = grid_supply[
        group_columns
        + [
            "net_generation_mwh",
            "international_imports_mwh",
            "interregional_imports_mwh",
            "direct_use_mwh",
            "self_supplied_direct_use_mwh",
            "international_exports_mwh",
            "interregional_exports_mwh",
        ]
    ]

    grid_supply = apply_dtypes(grid_supply)

    return grid_supply


def calculate_region_totals(
    utility_losses: pd.DataFrame, grid_supply: pd.DataFrame
) -> pd.DataFrame:
    """Sums each region's losses, sales and the other components of delivered energy,
    and adds the components of its supply to the grid.

    Every value is a sum, so the regions' totals can be added up to national totals
    (see `aggregate_regions_to_national`). The ratios are calculated from these totals
    in `calculate_loss_ratios`.

    Args:
        utility_losses (pd.DataFrame): output of
            `allocate_utility_losses_to_interconnections`.
        grid_supply (pd.DataFrame): output of `calculate_grid_supply`.

    Returns:
        pd.DataFrame: one row per `report_date` and `region` with the columns
            `total_energy_losses_mwh`, `sales_mwh`, `short_form_sales_mwh`,
            `short_form_losses_mwh`, `short_form_sales_without_loss_rate_mwh`,
            `behind_the_meter_sales_mwh`, `customer_sited_sales_mwh`,
            `furnished_without_charge_mwh`,
            `consumed_by_respondent_without_charge_mwh` and the columns of
            `grid_supply`.
    """
    group_columns = ["report_date", "region"]
    utility_losses = utility_losses.copy()
    is_short_form = utility_losses["sales_record_type"] == "short_form"
    utility_losses["short_form_sales_mwh"] = utility_losses["sales_mwh"].where(
        is_short_form
    )
    utility_losses["short_form_sales_without_loss_rate_mwh"] = utility_losses[
        "sales_mwh"
    ].where(is_short_form & utility_losses["loss_rate"].isna())
    utility_losses["behind_the_meter_sales_mwh"] = utility_losses["sales_mwh"].where(
        utility_losses["sales_record_type"] == "behind_the_meter"
    )
    utility_losses["customer_sited_sales_mwh"] = utility_losses["sales_mwh"].where(
        utility_losses["sales_record_type"] == "customer_sited"
    )
    check_sales_totals_are_not_all_blank(utility_losses, group_columns)

    totals = utility_losses.groupby(group_columns, dropna=False)[
        [
            "total_energy_losses_mwh",
            "sales_mwh",
            "short_form_sales_mwh",
            "estimated_losses_mwh",
            "short_form_sales_without_loss_rate_mwh",
            "behind_the_meter_sales_mwh",
            "customer_sited_sales_mwh",
            "furnished_without_charge_mwh",
            "consumed_by_respondent_without_charge_mwh",
        ]
    ].sum(min_count=1)
    totals = totals.rename(
        columns={"estimated_losses_mwh": "short_form_losses_mwh"}
    ).reset_index()
    # a blank total means there are no records of that kind (for example, no
    # short-form utilities in 2019, when all utilities filed the full form), so these
    # totals are known to be zero. `check_sales_totals_are_not_all_blank` makes sure
    # that a blank sales total doesn't come from records with blank sales instead.
    adjustment_columns = [
        "short_form_sales_mwh",
        "short_form_losses_mwh",
        "short_form_sales_without_loss_rate_mwh",
        "behind_the_meter_sales_mwh",
        "customer_sited_sales_mwh",
        "furnished_without_charge_mwh",
        "consumed_by_respondent_without_charge_mwh",
    ]
    totals[adjustment_columns] = totals[adjustment_columns].fillna(0.0)

    # a region that is only in the supply (for example, one with only international
    # trade) is kept, so that its supply isn't dropped
    totals = totals.merge(grid_supply, on=group_columns, how="outer", validate="1:1")

    totals = apply_dtypes(totals)

    return totals


def aggregate_regions_to_national(region_totals: pd.DataFrame) -> pd.DataFrame:
    """Sums the regions' totals to national totals.

    Records that couldn't be placed in a region (whose region is blank) are part of
    the national totals. The flows between regions are within the U.S., so nationally
    they are zero: every flow is one region's export and another region's import, so
    leaving both out keeps the national supply and disposition balanced.

    Args:
        region_totals (pd.DataFrame): output of `calculate_region_totals`.

    Returns:
        pd.DataFrame: one row per `report_date`, with `region` set to
            `NATIONAL_REGION` and the same columns as `region_totals`.
    """
    value_columns = [
        column
        for column in region_totals.columns
        if column not in ["report_date", "region"]
    ]
    national = (
        region_totals.groupby("report_date", dropna=False)[value_columns]
        .sum(min_count=1)
        .reset_index()
    )
    national.insert(1, "region", NATIONAL_REGION)
    # the flows between regions are within the U.S.
    national["interregional_imports_mwh"] = 0.0
    national["interregional_exports_mwh"] = 0.0
    national = national[region_totals.columns]

    national = apply_dtypes(national)

    return national


def calculate_loss_ratios(totals: pd.DataFrame) -> pd.DataFrame:
    """Calculates the supply to the grid, loss ratios and grid gross loss from each
    region's totals.

    - `eia_loss_ratio` divides all reported losses by all retail sales, including the
      sales of short-form utilities and EIA's adjustment records, as EIA does.
    - `egrid_grid_gross_loss` divides the same losses by the electricity supplied to
      the grid (net generation plus imports, minus direct use), which is eGRID's grid
      gross loss at the national level. In EIA's accounts, the supply equals retail
      sales, international exports, losses and electricity that EIA reports as
      "unaccounted" (`unaccounted_mwh`).
    - `loss_ratio` adds the estimated losses of short-form utilities to the numerator.
      It leaves the sales of short-form utilities without a loss rate out of the
      denominator, since nothing is known about their losses, and the sales of
      behind-the-meter providers and customer-sited plants, since they don't travel
      over the grid. It adds energy furnished without charge and consumed by the
      respondent without charge, which is delivered over the grid like retail sales.
      Full-form utilities that left their losses blank, and the rest of EIA's
      adjustment records, stay in the denominator.
    - `grid_gross_loss` divides the same losses by the energy entering the grid: the
      delivered energy in the adjusted ratio's denominator, international exports,
      the losses, and the rest of the supply to the grid, which isn't accounted for by
      any of these (`adjusted_unaccounted_mwh`). It starts from the adjusted supply to
      the grid, which subtracts only self-supplied direct use, rather than EIA's direct
      use, which includes some electricity that plants bought from the grid.
      Customer-sited sales are in net generation but never enter the grid, so they're
      left out of the supply. This makes the denominator equal to the adjusted supply
      to the grid minus customer-sited sales.

    A region's imports from other regions are part of its supply, and its exports to
    other regions are part of its disposition, like international imports and exports.

    Args:
        totals (pd.DataFrame): output of `calculate_region_totals` or
            `aggregate_regions_to_national`.

    Returns:
        pd.DataFrame: one row per `report_date` and `region` with the columns
            `total_energy_losses_mwh`, `sales_mwh`, `eia_loss_ratio`,
            `net_generation_mwh`, `international_imports_mwh`,
            `interregional_imports_mwh`, `direct_use_mwh`,
            `self_supplied_direct_use_mwh`, `grid_supply_mwh`,
            `adjusted_grid_supply_mwh`, `international_exports_mwh`,
            `interregional_exports_mwh`, `unaccounted_mwh`, `egrid_grid_gross_loss`,
            `short_form_sales_mwh`, `short_form_losses_mwh`,
            `short_form_sales_without_loss_rate_mwh`, `behind_the_meter_sales_mwh`,
            `customer_sited_sales_mwh`, `furnished_without_charge_mwh`,
            `consumed_by_respondent_without_charge_mwh`, `adjusted_losses_mwh`,
            `delivered_energy_mwh`, `loss_ratio`, `adjusted_unaccounted_mwh` and
            `grid_gross_loss`.
    """
    totals = totals.copy()
    totals["eia_loss_ratio"] = totals["total_energy_losses_mwh"] / totals["sales_mwh"]

    # direct use never enters the grid, so it's subtracted from the supply. A region's
    # imports from other regions enter its grid, like international imports.
    imports = totals["international_imports_mwh"] + totals["interregional_imports_mwh"]
    totals["grid_supply_mwh"] = (
        totals["net_generation_mwh"] + imports - totals["direct_use_mwh"]
    )
    # OGE's supply only subtracts the direct use that plants generated themselves
    totals["adjusted_grid_supply_mwh"] = (
        totals["net_generation_mwh"] + imports - totals["self_supplied_direct_use_mwh"]
    )

    # eGRID's grid gross loss divides losses by the electricity supplied to the grid.
    # On the disposition side, this supply is retail sales, exports, losses and the
    # electricity that isn't accounted for by any of these.
    totals["unaccounted_mwh"] = (
        totals["grid_supply_mwh"]
        - totals["sales_mwh"]
        - totals["international_exports_mwh"]
        - totals["interregional_exports_mwh"]
        - totals["total_energy_losses_mwh"]
    )
    totals["egrid_grid_gross_loss"] = (
        totals["total_energy_losses_mwh"] / totals["grid_supply_mwh"]
    )

    # add the estimated losses of short-form utilities to the reported losses
    totals["adjusted_losses_mwh"] = (
        totals["total_energy_losses_mwh"] + totals["short_form_losses_mwh"]
    )
    # energy delivered over the grid leaves out the sales of short-form utilities
    # without a loss rate (since nothing is known about their losses) and sales that
    # don't travel over the grid, and adds the other energy delivered over the grid
    totals["delivered_energy_mwh"] = (
        totals["sales_mwh"]
        - totals["short_form_sales_without_loss_rate_mwh"]
        - totals["behind_the_meter_sales_mwh"]
        - totals["customer_sited_sales_mwh"]
        + totals["furnished_without_charge_mwh"]
        + totals["consumed_by_respondent_without_charge_mwh"]
    )
    totals["loss_ratio"] = (
        totals["adjusted_losses_mwh"] / totals["delivered_energy_mwh"]
    )
    # the rest of the adjusted supply to the grid isn't delivered, exported or lost (as
    # far as utilities report). Customer-sited sales are in net generation, but they
    # never enter the grid, so they're left out of the supply.
    totals["adjusted_unaccounted_mwh"] = (
        totals["adjusted_grid_supply_mwh"]
        - totals["customer_sited_sales_mwh"]
        - totals["delivered_energy_mwh"]
        - totals["international_exports_mwh"]
        - totals["interregional_exports_mwh"]
        - totals["adjusted_losses_mwh"]
    )
    # grid gross loss is the share of the energy entering the grid that is lost. As in
    # eGRID's calculation, unaccounted electricity is treated as energy that entered the
    # grid but wasn't lost, so it's only added to the denominator.
    totals["grid_gross_loss"] = totals["adjusted_losses_mwh"] / (
        totals["delivered_energy_mwh"]
        + totals["international_exports_mwh"]
        + totals["interregional_exports_mwh"]
        + totals["adjusted_losses_mwh"]
        + totals["adjusted_unaccounted_mwh"]
    )

    column_order = [
        "report_date",
        "region",
        "total_energy_losses_mwh",
        "sales_mwh",
        "eia_loss_ratio",
        "net_generation_mwh",
        "international_imports_mwh",
        "interregional_imports_mwh",
        "direct_use_mwh",
        "self_supplied_direct_use_mwh",
        "grid_supply_mwh",
        "adjusted_grid_supply_mwh",
        "international_exports_mwh",
        "interregional_exports_mwh",
        "unaccounted_mwh",
        "egrid_grid_gross_loss",
        "short_form_sales_mwh",
        "short_form_losses_mwh",
        "short_form_sales_without_loss_rate_mwh",
        "behind_the_meter_sales_mwh",
        "customer_sited_sales_mwh",
        "furnished_without_charge_mwh",
        "consumed_by_respondent_without_charge_mwh",
        "adjusted_losses_mwh",
        "delivered_energy_mwh",
        "loss_ratio",
        "adjusted_unaccounted_mwh",
        "grid_gross_loss",
    ]
    totals = totals[column_order]

    totals = apply_dtypes(totals)

    return totals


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
            columns in `group_columns`, `sales_record_type`, `sales_mwh`, `loss_rate`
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
            is_short_form & utility_losses["loss_rate"].notna(),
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


def check_loss_ratios_are_plausible(
    df: pd.DataFrame, ratio_columns: list[str], allow_blank: bool = False
) -> None:
    """Warns about loss ratios that are outside the plausible range, or blank.

    Args:
        df (pd.DataFrame): table of loss ratios, such as national ratios by year or
            short-form utilities' loss rates.
        ratio_columns (list[str]): the loss ratio columns to check.
        allow_blank (bool, optional): whether blank ratios are expected, so they
            shouldn't be reported. Defaults to False.
    """
    low, high = PLAUSIBLE_LOSS_RATIO_RANGE
    for column in ratio_columns:
        implausible = df[column].notna() & ~df[column].between(low, high)
        if not allow_blank:
            implausible = implausible | df[column].isna()
        if implausible.any():
            blank_note = "" if allow_blank else " or blank"
            logger.warning(
                f"{implausible.sum()} records have a {column} outside the range "
                f"{low:.0%} to {high:.0%}{blank_note}:\n"
                f"{df[implausible].to_string(index=False)}"
            )


# INTERCONNECTIONS
#######################################################################################


def assign_interconnections(
    year: int,
    reconciled_sales: pd.DataFrame,
    operational_data: pd.DataFrame,
    utility_losses: pd.DataFrame,
    generation_fuel: pd.DataFrame,
    state_fuel_increments: pd.DataFrame,
    source_and_disposition: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    eia930_interchange: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Assigns every record of the grid gross loss calculation to an interconnection.

    This is the coordinating function for assigning each value in the national
    calculation to an interconnection (the Eastern, Western and ERCOT
    interconnections, the Alaska Railbelt, Southeast Alaska Power Agency and Alaska
    Juneau grids, and the grids of Hawaii's four main islands), so that the regions
    add up to the national values. Alaska's small isolated grids are grouped together.
    - Each utility's sales, losses and other operational data are split in proportion
      to its sales in each interconnection (see
      `allocate_utility_losses_to_interconnections`).
    - Plants' net generation and direct use go to the plant's interconnection in the
      plant attributes table (see `assign_plant_interconnection`). Plants that aren't
      in it are split in proportion to the net generation of the other plants in
      their state.
    - EIA's state-level estimates of net generation are split in proportion to the
      net generation of the state's plants that use the same fuel (see
      `allocate_state_fuel_increments`).
    - International trade (from Form EIA-111) is split by each interconnection's share
      of the interchange with Canada and Mexico in EIA-930, and the interchange between
      interconnections comes from EIA-930 (see `calculate_region_trade`).

    Args:
        year (int): the data year.
        reconciled_sales (pd.DataFrame): output of `reconcile_adjustment_sales`.
        operational_data (pd.DataFrame): EIA-861 operational data for the data year,
            with `state` and `nerc_region`.
        utility_losses (pd.DataFrame): output of `combine_sales_and_losses`.
        generation_fuel (pd.DataFrame): monthly net generation by plant.
        state_fuel_increments (pd.DataFrame): output of
            `load_data.load_raw_eia923_state_fuel_increments`.
        source_and_disposition (pd.DataFrame): output of
            `load_data.load_raw_eia923_source_and_disposition`.
        plant_attributes (pd.DataFrame): the plant attributes table, with the columns
            `plant_id_eia` and `interconnection`.
        eia930_interchange (pd.DataFrame): output of `load_eia930_interchange`.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
            `utility_losses`, `generation_fuel`, `state_fuel_increments` and
            `source_and_disposition` with a `region` column (split where needed), and
            each interconnection's trade, from `calculate_region_trade`.
    """
    # split each utility's sales and losses among the interconnections it serves
    utility_interconnection = load_data.load_utility_interconnection()
    utility_losses = allocate_utility_losses_to_interconnections(
        utility_losses, reconciled_sales, operational_data, utility_interconnection
    )

    # assign each plant to an interconnection. Plants that aren't in the plant
    # attributes table (for example, plants that OGE leaves out because they aren't
    # connected to the U.S. grid, but whose net generation EIA counts) are split by the
    # net generation of the other plants in their state.
    plants = pd.concat(
        [generation_fuel[["plant_id_eia"]], source_and_disposition[["plant_id_eia"]]],
        ignore_index=True,
    ).drop_duplicates()
    plant_interconnection = assign_plant_interconnection(plants, plant_attributes)
    generation_fuel = generation_fuel.merge(
        plant_interconnection, on="plant_id_eia", how="left", validate="m:1"
    )
    plant_state_shares = calculate_region_shares(
        generation_fuel[generation_fuel["region"].notna()],
        ["state"],
        "net_generation_mwh",
    )
    generation_fuel = split_by_region_shares(
        generation_fuel, plant_state_shares, ["state"], ["net_generation_mwh"]
    )
    # the sources and dispositions file has its own state for each plant
    source_and_disposition = source_and_disposition.merge(
        plant_interconnection[["plant_id_eia", "region"]],
        on="plant_id_eia",
        how="left",
        validate="m:1",
    )
    source_and_disposition = split_by_region_shares(
        source_and_disposition,
        plant_state_shares,
        ["state"],
        ["gross_generation_mwh", "incoming_electricity_mwh", "direct_use_mwh"],
    )
    state_fuel_increments = allocate_state_fuel_increments(
        state_fuel_increments, generation_fuel
    )

    # international trade comes from Form EIA-111, and the interchange between
    # interconnections from EIA-930
    international_trade = load_data.load_eia_international_trade(year, by_country=True)
    interchange = calculate_interconnection_interchange(eia930_interchange, year)
    trade = calculate_region_trade(international_trade, interchange)

    return (
        utility_losses,
        generation_fuel,
        state_fuel_increments,
        source_and_disposition,
        trade,
    )


def allocate_utility_losses_to_interconnections(
    utility_losses: pd.DataFrame,
    reconciled_sales: pd.DataFrame,
    operational_data: pd.DataFrame,
    utility_interconnection: pd.DataFrame,
) -> pd.DataFrame:
    """Splits each utility's sales and losses among the interconnections it serves.

    EIA-861 reports each utility's sales by state and BA, but its losses and other
    operational data only as one total for the utility. So each utility's sales are
    summed by interconnection (see `assign_interconnection`), and its operational data
    is split in proportion to its sales in each interconnection. Sales whose
    interconnection isn't known are split in proportion to all sales in their state.

    Entities that report losses but have no retail sales (such as wholesale power
    marketers, transmission companies and generation and transmission cooperatives)
    are placed the same way, by their NERC region instead of a BA: each NERC region
    lies within one interconnection.

    Args:
        utility_losses (pd.DataFrame): output of `combine_sales_and_losses`.
        reconciled_sales (pd.DataFrame): output of `reconcile_adjustment_sales`.
        operational_data (pd.DataFrame): EIA-861 operational data for the data year,
            with the columns `report_date`, `utility_id_eia`, `state` and
            `nerc_region`.
        utility_interconnection (pd.DataFrame): output of
            `load_data.load_utility_interconnection`.

    Raises:
        ValueError: if splitting the records changes the total of any value.

    Returns:
        pd.DataFrame: `utility_losses` with one record per utility, `sales_record_type`
            and `region` (its interconnection). `sales_mwh` is the utility's sales in
            the interconnection, and the other values are split in proportion to them.
    """
    utility_columns = ["report_date", "utility_id_eia", "sales_record_type"]
    value_columns = [
        "retail_sales_mwh",
        "furnished_without_charge_mwh",
        "consumed_by_respondent_without_charge_mwh",
        "total_energy_losses_mwh",
        "estimated_losses_mwh",
    ]

    # place each sales record in an interconnection, and split the rest by their
    # state's sales
    sales = assign_interconnection(
        reconciled_sales, utility_interconnection, "balancing_authority_code_eia"
    )
    state_shares = calculate_region_shares(
        sales[sales["region"].notna()], ["report_date", "state"], "sales_mwh"
    )
    sales = split_by_region_shares(
        sales, state_shares, ["report_date", "state"], ["sales_mwh"]
    )

    # each utility's sales in each interconnection, and their share of its sales
    region_sales = (
        sales.groupby(utility_columns + ["region"], dropna=False)[["sales_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )
    utility_shares = calculate_region_shares(sales, utility_columns, "sales_mwh")

    # split the records of utilities with sales by their sales. Their sales in each
    # interconnection are used directly, since the shares leave out negative sales
    # (which some of EIA's adjustment remainders have)
    split_losses = utility_losses.merge(
        utility_shares, on=utility_columns, how="left", validate="1:m"
    )
    has_sales = split_losses["region_share"].notna()
    with_sales = split_losses[has_sales].drop(columns="sales_mwh")
    with_sales = with_sales.merge(
        region_sales, on=utility_columns + ["region"], how="left", validate="1:1"
    )

    # place the records of entities without sales by their NERC region. Records whose
    # values are all blank or zero (for example, short-form utilities that left their
    # sales blank) have nothing to place, so they're left out.
    without_sales = split_losses[~has_sales].drop(columns=["region", "region_share"])
    has_values = (
        without_sales[["sales_mwh"] + value_columns].fillna(0.0).ne(0.0).any(axis=1)
    )
    without_sales = without_sales[has_values]
    entities = operational_data[
        operational_data["utility_id_eia"].isin(without_sales["utility_id_eia"])
    ]
    entities = assign_interconnection(entities, utility_interconnection, "nerc_region")
    # each record of a withheld utility (one for each NERC region) counts equally,
    # since its values are summed over its records
    entities["records"] = 1.0
    entities = split_by_region_shares(
        entities, state_shares, ["report_date", "state"], ["records"]
    )
    entity_shares = calculate_region_shares(
        entities, ["report_date", "utility_id_eia"], "records"
    )
    # an entity can have more than one record without sales, and more than one region
    without_sales = without_sales.merge(
        entity_shares, on=["report_date", "utility_id_eia"], how="left", validate="m:m"
    )
    # entities that aren't in the operational data have no location. Their values are
    # kept without a region, so that they're still counted.
    unplaced = without_sales["region_share"].isna()
    if unplaced.any():
        logger.warning(
            f"{unplaced.sum()} EIA-861 records without sales couldn't be placed in an "
            "interconnection:\n"
            f"{without_sales[unplaced].to_string(index=False)}"
        )
    without_sales["region_share"] = without_sales["region_share"].fillna(1.0)
    without_sales["sales_mwh"] = (
        without_sales["sales_mwh"] * without_sales["region_share"]
    )

    allocated = pd.concat(
        [df for df in [with_sales, without_sales] if len(df) > 0], ignore_index=True
    )
    allocated[value_columns] = allocated[value_columns].multiply(
        allocated["region_share"], axis=0
    )
    allocated = allocated.drop(columns="region_share")
    check_totals_are_unchanged(
        utility_losses,
        allocated,
        ["sales_mwh"] + value_columns,
        key_columns=utility_columns,
        tolerance=RETAIL_SALES_TOLERANCE_MWH,
    )

    allocated = apply_dtypes(allocated)

    return allocated


def assign_interconnection(
    records: pd.DataFrame,
    utility_interconnection: pd.DataFrame,
    location_column: str,
) -> pd.DataFrame:
    """Adds the interconnection of each EIA-861 record, from its BA or NERC region.

    Each BA and each NERC region lies within one interconnection. EIA-861 doesn't
    report a BA for most sales in Alaska and Hawaii, and Alaska and Hawaii aren't in a
    NERC region, so the interconnection of those records is found from the utility
    (see `load_data.load_utility_interconnection`). In Alaska, the utility is
    used for every record, since EIA-861 only reports BAs for two Railbelt utilities,
    and some utilities on isolated grids report one of them. Alaska utilities that
    aren't listed serve isolated grids. Other records
    without a known interconnection are left blank.

    Args:
        records (pd.DataFrame): EIA-861 records with the columns `utility_id_eia`,
            `state` and `location_column`.
        utility_interconnection (pd.DataFrame): output of
            `load_data.load_utility_interconnection`.
        location_column (str): "balancing_authority_code_eia" or "nerc_region".

    Raises:
        ValueError: if `location_column` isn't one of these.

    Returns:
        pd.DataFrame: `records` with an additional `region` column.
    """
    if location_column == "balancing_authority_code_eia":
        location_interconnection = load_data.load_ba_reference()[
            ["ba_code", "interconnection"]
        ].rename(columns={"ba_code": location_column})
    elif location_column == "nerc_region":
        location_interconnection = load_data.load_nerc_region_interconnection()[
            ["nerc_region", "interconnection"]
        ]
    else:
        raise ValueError(
            "location_column must be 'balancing_authority_code_eia' or "
            f"'nerc_region', not '{location_column}'."
        )
    records = records.merge(
        location_interconnection.rename(columns={"interconnection": "region"}),
        on=location_column,
        how="left",
        validate="m:1",
    )

    # the grid of each utility. The table has a record for each spelling of a utility's
    # name, so a utility can be listed more than once
    utility_region = utility_interconnection.copy()[
        ["utility_id_eia", "state", "interconnection"]
    ]
    utility_region = utility_region.drop_duplicates()
    utility_region = utility_region.rename(
        columns={"interconnection": "utility_region"}
    )

    # in Hawaii, use the utility's grid where the location doesn't give one
    records = records.merge(
        utility_region,
        on=["utility_id_eia", "state"],
        how="left",
        validate="m:1",
    )
    records["region"] = records["region"].fillna(records["utility_region"])
    # in Alaska, always use the utility's grid
    is_alaska = records["state"] == "AK"
    records.loc[is_alaska, "region"] = records.loc[is_alaska, "utility_region"].fillna(
        "alaska_isolated"
    )
    records = records.drop(columns="utility_region")

    return records


def calculate_region_shares(
    df: pd.DataFrame, key_columns: list[str], value_column: str
) -> pd.DataFrame:
    """Calculates the share of a value in each region, for each key.

    Negative values (for example, negative net generation or negative adjustment
    remainders) can't be split, so they're treated as zero. Keys whose values are all
    blank or zero have no shares.

    Args:
        df (pd.DataFrame): table with `key_columns`, `region` and `value_column`.
        key_columns (list[str]): the columns that identify each group to split.
        value_column (str): the column to split by.

    Returns:
        pd.DataFrame: one record per key and region, with the columns `key_columns`,
            `region` and `region_share`.
    """
    shares = (
        df.groupby(key_columns + ["region"], dropna=False)[[value_column]]
        .sum(min_count=1)
        .reset_index()
    )
    shares[value_column] = shares[value_column].clip(lower=0)
    # summing to zero for keys whose values are all blank is intended, since they then
    # have no shares
    key_totals = shares.groupby(key_columns, dropna=False)[value_column].transform(
        "sum"
    )
    shares["region_share"] = shares[value_column] / key_totals.where(key_totals > 0)
    shares = shares.loc[
        shares["region_share"].notna(), key_columns + ["region", "region_share"]
    ]

    return shares


def split_by_region_shares(
    df: pd.DataFrame,
    shares: pd.DataFrame,
    key_columns: list[str],
    value_columns: list[str],
) -> pd.DataFrame:
    """Splits records without a region among regions, using the shares for their key.

    Records whose key has no shares are left without a region, and logged.

    Args:
        df (pd.DataFrame): table with a `region` column, which is blank for records to
            be split, `key_columns` and `value_columns`.
        shares (pd.DataFrame): output of `calculate_region_shares` for `key_columns`.
        key_columns (list[str]): the columns to match records to shares on.
        value_columns (list[str]): the columns to split.

    Raises:
        ValueError: if splitting the records changes the total of any value for a key.

    Returns:
        pd.DataFrame: `df` with each record without a region replaced by one record for
            each region it is split among.
    """
    placed = df[df["region"].notna()]
    # records can repeat a key, and each key can have shares in more than one region
    unplaced = df[df["region"].isna()].drop(columns="region")
    unplaced = unplaced.merge(shares, on=key_columns, how="left", validate="m:m")

    no_shares = unplaced["region_share"].isna()
    if no_shares.any():
        logger.warning(
            f"{no_shares.sum()} records couldn't be placed in a region:\n"
            f"{unplaced[no_shares].to_string(index=False)}"
        )
    unplaced["region_share"] = unplaced["region_share"].fillna(1.0)
    unplaced[value_columns] = unplaced[value_columns].multiply(
        unplaced["region_share"], axis=0
    )
    unplaced = unplaced.drop(columns="region_share")

    # empty tables are left out of the concatenation, so they don't change the dtypes
    split = [d for d in [placed, unplaced] if len(d) > 0]
    if len(split) == 0:
        return df
    split = pd.concat(split, ignore_index=True)
    check_totals_are_unchanged(
        df,
        split,
        value_columns,
        key_columns=key_columns,
        tolerance=RETAIL_SALES_TOLERANCE_MWH,
    )

    return split


def assign_plant_interconnection(
    plants: pd.DataFrame, plant_attributes: pd.DataFrame
) -> pd.DataFrame:
    """Finds the interconnection of each plant for grid gross loss.

    Plants are assigned to the interconnection in the plant attributes table (see
    `helpers.add_plant_interconnection`), with two changes, so that each plant's
    generation is in the same region as the sales and losses of the utility that serves
    it:
    - Plants on Alaska's small isolated grids, which have no interconnection, are
      grouped as "alaska_isolated".
    - Plants on Molokai and Lanai, which have no interconnection, are in Maui's region,
      since Maui Electric serves both islands and reports their sales and losses
      together with Maui's.

    Plants that aren't in the plant attributes table are left without a region.

    Args:
        plants (pd.DataFrame): table with a `plant_id_eia` column.
        plant_attributes (pd.DataFrame): the plant attributes table, with the columns
            `plant_id_eia` and `interconnection`.

    Returns:
        pd.DataFrame: one record per plant, with the columns `plant_id_eia`, `state`
            and `region` (its interconnection).
    """
    # the plant attributes table leaves out some plants, so the state comes from PUDL
    plant_states = load_data.load_pudl_table(
        "core_eia__entity_plants", columns=["plant_id_eia", "state"]
    )
    plants = plants.merge(plant_states, on="plant_id_eia", how="left", validate="1:1")
    plants = plants.merge(
        plant_attributes[["plant_id_eia", "interconnection"]],
        on="plant_id_eia",
        how="left",
        indicator=True,
        validate="1:1",
    )

    # only plants in the plant attributes table are on the grids without an
    # interconnection. The others are placed by their state later.
    no_interconnection = (plants["_merge"] == "both") & plants["interconnection"].isna()
    plants.loc[no_interconnection & (plants["state"] == "AK"), "interconnection"] = (
        "alaska_isolated"
    )
    plants.loc[no_interconnection & (plants["state"] == "HI"), "interconnection"] = (
        "maui"
    )
    plants = plants.rename(columns={"interconnection": "region"})
    plants = plants[["plant_id_eia", "state", "region"]]

    plants = apply_dtypes(plants)

    return plants


def allocate_state_fuel_increments(
    state_fuel_increments: pd.DataFrame, generation_fuel: pd.DataFrame
) -> pd.DataFrame:
    """Splits EIA's state-level estimates of net generation among regions.

    EIA estimates the net generation of plants that didn't respond or whose data
    wasn't verified by state and fuel, without naming the plants. So each estimate is
    split in proportion to the net generation of the state's plants that use the same
    fuel in each region, or of all of the state's plants if none of them use that
    fuel. Splitting by fuel matters in states whose regions use very different fuels:
    in 2020, for example, almost all of Alaska's estimate was hydroelectric
    generation, which is mostly outside the Railbelt.

    Args:
        state_fuel_increments (pd.DataFrame): output of
            `load_data.load_raw_eia923_state_fuel_increments`.
        generation_fuel (pd.DataFrame): monthly net generation by plant, with the
            columns `report_date`, `state`, `energy_source_code`, `region` and
            `net_generation_mwh`.

    Returns:
        pd.DataFrame: `state_fuel_increments` with a `region` column and one record
            for each region that each estimate is split among.
    """
    state_columns = ["report_date", "state"]
    fuel_columns = state_columns + ["energy_source_code"]

    # the estimates are annual, so assign each month to its year
    generation = generation_fuel.copy()[fuel_columns + ["region", "net_generation_mwh"]]
    generation["report_date"] = pd.to_datetime(
        generation["report_date"].dt.year, format="%Y"
    )
    fuel_shares = calculate_region_shares(
        generation, fuel_columns, "net_generation_mwh"
    )
    state_shares = calculate_region_shares(
        generation, state_columns, "net_generation_mwh"
    )

    increments = state_fuel_increments.copy()
    increments["region"] = pd.Series(pd.NA, index=increments.index, dtype="string")
    # split each estimate by the state's plants that use the same fuel, if there are
    # any, and otherwise by all of the state's plants
    has_fuel_shares = (
        increments[fuel_columns]
        .merge(
            fuel_shares[fuel_columns].drop_duplicates(),
            on=fuel_columns,
            how="left",
            indicator=True,
            validate="m:1",
        )["_merge"]
        .eq("both")
        .to_numpy()
    )
    by_fuel = split_by_region_shares(
        increments[has_fuel_shares],
        fuel_shares,
        fuel_columns,
        ["net_generation_mwh"],
    )
    by_state = split_by_region_shares(
        increments[~has_fuel_shares],
        state_shares,
        state_columns,
        ["net_generation_mwh"],
    )
    increments = pd.concat(
        [df for df in [by_fuel, by_state] if len(df) > 0], ignore_index=True
    )

    increments = apply_dtypes(increments)

    return increments


def calculate_interconnection_interchange(
    interchange: pd.DataFrame, year: int
) -> pd.DataFrame:
    """Calculates the electricity that flowed between interconnections, and between
    each interconnection and Canada or Mexico, from EIA-930.

    EIA-930 reports each BA's hourly interchange with each neighboring BA (positive
    for exports). Each BA's interchange with BAs in other regions is summed by region
    in each hour, which gives each region's net exports to each other region. BAs
    outside the U.S. are in the "canada" or "mexico" region. Both regions report the
    flow between them, so the two reports are averaged (or the one report is used, if
    only one region reported it). The reconciled EIA-930 data makes the two reports
    match, but the data before 2019 isn't reconciled. Each hour's net flow is then
    summed over the year in each direction.

    Args:
        interchange (pd.DataFrame): output of `load_eia930_interchange`.
        year (int): the data year.

    Returns:
        pd.DataFrame: one record per pair of regions, with the columns `report_date`,
            `exporting_region`, `importing_region` and `interchange_mwh`.
    """
    interchange = interchange.rename(
        columns={"interchange_mwh": "interchange_reported_mwh"}
    )

    # the region of each BA: its interconnection, or the country of BAs outside the U.S.
    ba_reference = load_data.load_ba_reference()
    ba_region = ba_reference.set_index("ba_code")["interconnection"]
    foreign_bas = ba_reference.loc[ba_reference["us_ba"] == "No", "ba_code"]
    mexican_ba_codes = ["CEN", "CEN1", "CFE", "CFEN"]
    ba_region[foreign_bas] = np.where(
        foreign_bas.isin(mexican_ba_codes), "mexico", "canada"
    )
    interchange["region"] = interchange["balancing_authority_code_eia"].map(ba_region)
    interchange["adjacent_region"] = interchange[
        "balancing_authority_code_adjacent_eia"
    ].map(ba_region)
    unmapped = interchange["region"].isna() | interchange["adjacent_region"].isna()
    if unmapped.any():
        logger.warning(
            "The interchange of these EIA-930 BAs is left out, since they have no "
            "interconnection: "
            f"{sorted(set(interchange.loc[unmapped, 'balancing_authority_code_eia']))}"
        )
    # only flows between regions
    interchange = interchange[
        ~unmapped & (interchange["region"] != interchange["adjacent_region"])
    ]

    # each region's net exports to each other region in each hour, as its BAs report
    region_columns = ["datetime_utc", "region", "adjacent_region"]
    reported = (
        interchange.groupby(region_columns, dropna=False)[["interchange_reported_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )
    # the other region reports the same flow with the opposite sign
    reverse = reported.rename(
        columns={"region": "adjacent_region", "adjacent_region": "region"}
    )
    reverse["interchange_reported_mwh"] = -reverse["interchange_reported_mwh"]
    flows = reported.merge(
        reverse,
        on=region_columns,
        how="outer",
        suffixes=("", "_reverse"),
        validate="1:1",
    )
    # average the two reports, or use the one that exists. Each pair of regions has a
    # record in each direction, so the positive part is the flow in that direction.
    flows["interchange_mwh"] = (
        flows[["interchange_reported_mwh", "interchange_reported_mwh_reverse"]]
        .mean(axis=1)
        .clip(lower=0)
    )
    flows = flows.rename(
        columns={"region": "exporting_region", "adjacent_region": "importing_region"}
    )

    flows = (
        flows.groupby(["exporting_region", "importing_region"], dropna=False)[
            ["interchange_mwh"]
        ]
        .sum(min_count=1)
        .reset_index()
    )
    flows.insert(0, "report_date", pd.Timestamp(year=year, month=1, day=1))

    flows = apply_dtypes(flows)

    return flows


def calculate_region_trade(
    international_trade: pd.DataFrame, interchange: pd.DataFrame
) -> pd.DataFrame:
    """Calculates each region's imports and exports.

    International imports and exports come from Form EIA-111, which EIA collects from
    the owners of the facilities that cross the border, and which the national grid
    gross loss uses. Each country's imports and exports are split among regions in
    proportion to their flows with that country in EIA-930, which has the regions but
    isn't metered at the border. The imports and exports between regions come from
    EIA-930.

    Args:
        international_trade (pd.DataFrame): output of
            `load_data.load_eia_international_trade` with `by_country=True`.
        interchange (pd.DataFrame): output of `calculate_interconnection_interchange`.

    Returns:
        pd.DataFrame: one record per region with the columns `report_date`, `region`,
            `international_imports_mwh`, `interregional_imports_mwh`,
            `international_exports_mwh` and `interregional_exports_mwh`.
    """
    countries = international_trade["country"].unique()
    is_foreign_exporter = interchange["exporting_region"].isin(countries)
    is_foreign_importer = interchange["importing_region"].isin(countries)
    trade_columns = ["report_date", "region"]
    trade = []

    # split each country's imports and exports by EIA-930's flows with that country
    for direction, is_direction, country_column, region_column in [
        ("imports", is_foreign_exporter, "exporting_region", "importing_region"),
        ("exports", is_foreign_importer, "importing_region", "exporting_region"),
    ]:
        flows = interchange[is_direction].rename(
            columns={country_column: "country", region_column: "region"}
        )
        shares = calculate_region_shares(
            flows, ["report_date", "country"], "interchange_mwh"
        )
        totals = international_trade[
            ["report_date", "country", f"international_{direction}_mwh"]
        ].copy()
        totals["region"] = pd.Series(pd.NA, index=totals.index, dtype="string")
        totals = split_by_region_shares(
            totals,
            shares,
            ["report_date", "country"],
            [f"international_{direction}_mwh"],
        )
        trade.append(
            totals.groupby(trade_columns, dropna=False)[
                [f"international_{direction}_mwh"]
            ]
            .sum(min_count=1)
            .reset_index()
        )

    # the flows between regions
    interregional = interchange[~is_foreign_exporter & ~is_foreign_importer]
    for direction, region_column in [
        ("imports", "importing_region"),
        ("exports", "exporting_region"),
    ]:
        flows = interregional.rename(
            columns={
                region_column: "region",
                "interchange_mwh": f"interregional_{direction}_mwh",
            }
        )
        trade.append(
            flows.groupby(trade_columns, dropna=False)[
                [f"interregional_{direction}_mwh"]
            ]
            .sum(min_count=1)
            .reset_index()
        )

    region_trade = trade[0]
    for table in trade[1:]:
        region_trade = region_trade.merge(
            table, on=trade_columns, how="outer", validate="1:1"
        )
    region_trade = region_trade[
        trade_columns
        + [
            "international_imports_mwh",
            "interregional_imports_mwh",
            "international_exports_mwh",
            "interregional_exports_mwh",
        ]
    ]

    region_trade = apply_dtypes(region_trade)

    return region_trade
