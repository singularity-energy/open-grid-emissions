import numpy as np
import pandas as pd

import oge.download_data as download_data
import oge.load_data as load_data
from oge.column_checks import apply_dtypes
from oge.constants import earliest_data_year
from oge.logging_util import get_logger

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


def calculate_national_grid_gross_loss(year: int) -> pd.DataFrame:
    """Calculates national loss ratios and grid gross loss.

    This is the coordinating function for calculating two national loss ratios and
    two versions of grid gross loss:
    - `eia_loss_ratio`: the ratio that EIA uses to estimate each state's losses in
      Table 10 (Supply and disposition of electricity) of its State Electricity
      Profiles, which eGRID uses to calculate grid gross loss. It divides the losses
      reported on EIA-861 by retail sales.
    - `egrid_grid_gross_loss`: eGRID's grid gross loss, calculated nationally. It
      divides the same losses by the electricity supplied to the grid (net generation
      plus international imports, minus direct use), which is the denominator eGRID
      takes from the State Electricity Profiles.
    - `loss_ratio`: the same ratio, adjusted in two ways. Utilities that file the short
      form (EIA-861S) are included in EIA's retail sales, but don't report losses, so
      losses are estimated for the short-form utilities that reported losses in an
      earlier full-form year, and the sales of the others are left out. Sales that
      don't travel over the grid are also left out: sales by behind-the-meter providers
      and customer-sited plants. Energy furnished or consumed without charge, which is
      also delivered over the grid, is added.
    - `grid_gross_loss`: the share of electricity entering the grid that is lost before
      it reaches an end user. It uses the same losses as `loss_ratio`, and divides them
      by the energy entering the grid: delivered energy, international exports, losses
      and unaccounted electricity, which is net generation plus international imports,
      minus self-supplied direct use (not counting electricity that plants bought from
      the grid) and customer-sited sales.

    The calculation is only supported from 2016, the first year of annual
    international trade totals (from Form EIA-111) in EIA's Electric Power Monthly.

    The calculation first reconciles the EIA-861 tables (sales, short-form sales,
    customer-sited sales and operational data) into one table with a record for each
    utility, which shows where each utility's sales and losses come from.

    Args:
        year (int): the data year.

    Raises:
        UserWarning: if `year` is before `EARLIEST_GRID_GROSS_LOSS_YEAR`.

    Returns:
        pd.DataFrame: one row for the year, with reported losses, retail sales,
            the electricity supplied to the grid and its components, international
            exports, short-form sales and estimated short-form losses, the other
            components of delivered energy, both loss ratios and both versions of grid
            gross loss.
    """
    if year < EARLIEST_GRID_GROSS_LOSS_YEAR:
        raise UserWarning(
            f"Grid gross loss is only calculated from {EARLIEST_GRID_GROSS_LOSS_YEAR}, "
            "the first year of annual international trade totals in EIA's Electric "
            f"Power Monthly, so it can't be calculated for {year}."
        )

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
    utility_losses = combine_sales_and_losses(
        reconciled_sales,
        operational_data[operational_data["report_date"].dt.year == year],
        loss_rates,
    )

    # the supply to the grid: international trade comes from EIA's Electric Power
    # Monthly (Form EIA-111)
    download_data.download_eia_electric_power_monthly_trade()
    international_trade = load_data.load_eia_international_trade(year)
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
        columns=["report_date", "plant_id_eia", "net_generation_mwh"],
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
    grid_supply = calculate_grid_supply(
        generation_fuel,
        state_fuel_increments,
        source_and_disposition,
        international_trade,
    )

    loss_ratio = calculate_loss_ratios(utility_losses, grid_supply)
    check_loss_ratios_are_plausible(
        loss_ratio,
        ["eia_loss_ratio", "egrid_grid_gross_loss", "loss_ratio", "grid_gross_loss"],
    )

    return loss_ratio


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
    international_trade: pd.DataFrame,
) -> pd.DataFrame:
    """Calculates the electricity supplied to the grid in the 50 states and DC.

    This is the supply side of Table 10 (Supply and disposition of electricity) in
    EIA's State Electricity Profiles: net generation plus international imports, minus
    direct use (electricity that commercial and industrial plants generate and use
    themselves, which never enters the grid). Net generation and direct use are
    calculated the same way as EIA, which reproduces EIA's national values exactly from
    2016 to 2024 (except for net generation in 2021, which EIA published before a
    revision):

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

    Args:
        generation_fuel (pd.DataFrame): monthly net generation by plant from PUDL's
            `out_eia923__monthly_generation_fuel_combined`, for the 50 states and DC
            only, with the columns `report_date` and `net_generation_mwh`.
        state_fuel_increments (pd.DataFrame): output of
            `load_data.load_raw_eia923_state_fuel_increments`.
        source_and_disposition (pd.DataFrame): output of
            `load_data.load_raw_eia923_source_and_disposition`.
        international_trade (pd.DataFrame): output of
            `load_data.load_eia_international_trade`.

    Returns:
        pd.DataFrame: one row per `report_date` with `net_generation_mwh`,
            `international_imports_mwh`, `direct_use_mwh`,
            `self_supplied_direct_use_mwh`, `grid_supply_mwh`,
            `adjusted_grid_supply_mwh` and `international_exports_mwh`.
    """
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
        source_and_disposition.groupby("report_date", dropna=False)[
            ["direct_use_mwh", "self_supplied_direct_use_mwh"]
        ]
        .sum(min_count=1)
        .reset_index()
    )

    # plants' net generation is monthly, so assign each month to its year
    generation_fuel = generation_fuel.copy()[["report_date", "net_generation_mwh"]]
    generation_fuel["report_date"] = pd.to_datetime(
        generation_fuel["report_date"].dt.year, format="%Y"
    )
    # add EIA's state-level estimates to the plants' net generation
    net_generation = pd.concat(
        [
            generation_fuel,
            state_fuel_increments[["report_date", "net_generation_mwh"]],
        ],
        ignore_index=True,
    )
    grid_supply = (
        net_generation.groupby("report_date", dropna=False)[["net_generation_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )
    grid_supply = grid_supply.merge(
        international_trade, on="report_date", how="outer", validate="1:1"
    )
    grid_supply = grid_supply.merge(
        direct_use, on="report_date", how="outer", validate="1:1"
    )

    # direct use never enters the grid, so it's subtracted from the supply
    grid_supply["grid_supply_mwh"] = (
        grid_supply["net_generation_mwh"]
        + grid_supply["international_imports_mwh"]
        - grid_supply["direct_use_mwh"]
    )
    # OGE's supply only subtracts the direct use that plants generated themselves
    grid_supply["adjusted_grid_supply_mwh"] = (
        grid_supply["net_generation_mwh"]
        + grid_supply["international_imports_mwh"]
        - grid_supply["self_supplied_direct_use_mwh"]
    )

    grid_supply = grid_supply[
        [
            "report_date",
            "net_generation_mwh",
            "international_imports_mwh",
            "direct_use_mwh",
            "self_supplied_direct_use_mwh",
            "grid_supply_mwh",
            "adjusted_grid_supply_mwh",
            "international_exports_mwh",
        ]
    ]

    grid_supply = apply_dtypes(grid_supply)

    return grid_supply


def calculate_loss_ratios(
    utility_losses: pd.DataFrame, grid_supply: pd.DataFrame
) -> pd.DataFrame:
    """Calculates the national loss ratios and grid gross loss.

    - `eia_loss_ratio` divides all reported losses by all retail sales, including the
      sales of short-form utilities and EIA's adjustment records, as EIA does.
    - `egrid_grid_gross_loss` divides the same losses by the electricity supplied to
      the grid, which is eGRID's grid gross loss at the national level. In EIA's
      accounts, the supply equals retail sales, international exports, losses and
      electricity that EIA reports as "unaccounted" (`unaccounted_mwh`).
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

    Args:
        utility_losses (pd.DataFrame): output of `combine_sales_and_losses`.
        grid_supply (pd.DataFrame): output of `calculate_grid_supply`, with one row
            per `report_date`.

    Returns:
        pd.DataFrame: one row per `report_date` with the columns
            `total_energy_losses_mwh`, `sales_mwh`, `eia_loss_ratio`,
            `net_generation_mwh`, `international_imports_mwh`, `direct_use_mwh`,
            `self_supplied_direct_use_mwh`, `grid_supply_mwh`,
            `adjusted_grid_supply_mwh`, `international_exports_mwh`,
            `unaccounted_mwh`, `egrid_grid_gross_loss`,
            `short_form_sales_mwh`, `short_form_losses_mwh`,
            `short_form_sales_without_loss_rate_mwh`, `behind_the_meter_sales_mwh`,
            `customer_sited_sales_mwh`, `furnished_without_charge_mwh`,
            `consumed_by_respondent_without_charge_mwh`, `adjusted_losses_mwh`,
            `delivered_energy_mwh`, `loss_ratio`, `adjusted_unaccounted_mwh` and
            `grid_gross_loss`.
    """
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
    check_sales_totals_are_not_all_blank(utility_losses, ["report_date"])

    totals = utility_losses.groupby("report_date", dropna=False)[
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

    totals["eia_loss_ratio"] = totals["total_energy_losses_mwh"] / totals["sales_mwh"]

    # eGRID's grid gross loss divides losses by the electricity supplied to the grid.
    # On the disposition side, this supply is retail sales, international exports,
    # losses and the electricity that isn't accounted for by any of these
    totals = totals.merge(grid_supply, on="report_date", how="left", validate="1:1")
    totals["unaccounted_mwh"] = (
        totals["grid_supply_mwh"]
        - totals["sales_mwh"]
        - totals["international_exports_mwh"]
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
        - totals["adjusted_losses_mwh"]
    )
    # grid gross loss is the share of the energy entering the grid that is lost. As in
    # eGRID's calculation, unaccounted electricity is treated as energy that entered the
    # grid but wasn't lost, so it's only added to the denominator.
    totals["grid_gross_loss"] = totals["adjusted_losses_mwh"] / (
        totals["delivered_energy_mwh"]
        + totals["international_exports_mwh"]
        + totals["adjusted_losses_mwh"]
        + totals["adjusted_unaccounted_mwh"]
    )

    column_order = [
        "report_date",
        "total_energy_losses_mwh",
        "sales_mwh",
        "eia_loss_ratio",
        "net_generation_mwh",
        "international_imports_mwh",
        "direct_use_mwh",
        "self_supplied_direct_use_mwh",
        "grid_supply_mwh",
        "adjusted_grid_supply_mwh",
        "international_exports_mwh",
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
