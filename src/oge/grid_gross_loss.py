import pandas as pd

import oge.load_data as load_data
from oge.column_checks import apply_dtypes
from oge.logging_util import get_logger

logger = get_logger(__name__)

# range of loss ratios (losses / retail sales) that is plausible, used to flag outliers.
# EIA's national ratio was between 4.4% and 7.8% from 2001 to 2024
PLAUSIBLE_LOSS_RATIO_RANGE = (0.0, 0.2)


def calculate_national_loss_ratio(year: int) -> pd.DataFrame:
    """Calculates the national ratio of electricity losses to retail sales.

    This is the coordinating function for calculating the national loss ratio that EIA
    uses to estimate each state's losses in Table 10 (Supply and disposition of
    electricity) of its State Electricity Profiles, which eGRID uses to calculate grid
    gross loss (`eia_loss_ratio`). EIA multiplies each state's retail sales by this
    ratio, so it allocates all reported national losses to states in proportion to
    their sales.

    Args:
        year (int): the data year.

    Returns:
        pd.DataFrame: one row for the year, with the total losses reported on EIA-861,
            total retail sales, and their ratio.
    """
    operational_data = load_data.load_pudl_table(
        "core_eia861__yearly_operational_data_misc",
        year=year,
        columns=["report_date", "utility_id_eia", "total_energy_losses_mwh"],
    )
    sales = load_data.load_pudl_table(
        "core_eia861__yearly_sales",
        year=year,
        columns=["report_date", "utility_id_eia", "service_type", "sales_mwh"],
    )

    loss_ratio = calculate_loss_ratios(operational_data, sales)
    check_loss_ratios_are_plausible(loss_ratio, ["eia_loss_ratio"])

    return loss_ratio


def calculate_loss_ratios(
    operational_data: pd.DataFrame, sales: pd.DataFrame
) -> pd.DataFrame:
    """Calculates EIA's national loss ratio.

    `eia_loss_ratio` divides all reported losses by all retail sales, as EIA does:
    - Losses are summed over every record in the EIA-861 operational data, with no
      filter on state or entity type. This includes entities without retail customers
      (such as wholesale power marketers and transmission companies), respondents
      headquartered in Canada, and records with no state.
    - Retail sales include bundled and energy-only sales, and EIA's state-level
      adjustment records (utility 99999), which include the sales of utilities that
      file the short form (EIA-861S) and don't report losses. Delivery-only sales are
      left out, since they report the same electricity as energy-only sales, from the
      wires utility's side.

    Args:
        operational_data (pd.DataFrame): EIA-861 operational data, with the columns
            `report_date` and `total_energy_losses_mwh`.
        sales (pd.DataFrame): EIA-861 sales to ultimate customers, with the columns
            `report_date`, `service_type` and `sales_mwh`.

    Returns:
        pd.DataFrame: one row per `report_date` with the columns
            `total_energy_losses_mwh`, `sales_mwh` and `eia_loss_ratio`.
    """
    # sum losses over every operational data record
    losses = (
        operational_data.groupby("report_date", dropna=False)[
            ["total_energy_losses_mwh"]
        ]
        .sum(min_count=1)
        .reset_index()
    )

    # sum retail sales. EIA's notes in the sales file say to sum Parts A, B and D
    # (bundled and energy-only service), but not Part C (delivery-only service), which
    # reports the same electricity as Part B
    retail_sales = sales[sales["service_type"].isin(["bundled", "energy"])]
    retail_sales = (
        retail_sales.groupby("report_date", dropna=False)[["sales_mwh"]]
        .sum(min_count=1)
        .reset_index()
    )

    # a year with losses but no sales (or the reverse) gets a blank ratio
    totals = losses.merge(retail_sales, on="report_date", how="outer", validate="1:1")
    totals["eia_loss_ratio"] = totals["total_energy_losses_mwh"] / totals["sales_mwh"]

    totals = totals[
        ["report_date", "total_energy_losses_mwh", "sales_mwh", "eia_loss_ratio"]
    ]

    totals = apply_dtypes(totals)

    return totals


def check_loss_ratios_are_plausible(df: pd.DataFrame, ratio_columns: list[str]) -> None:
    """Warns about loss ratios that are outside the plausible range, or blank.

    Args:
        df (pd.DataFrame): table of loss ratios, such as national ratios by year.
        ratio_columns (list[str]): the loss ratio columns to check.
    """
    low, high = PLAUSIBLE_LOSS_RATIO_RANGE
    for column in ratio_columns:
        implausible = df[column].isna() | ~df[column].between(low, high)
        if implausible.any():
            logger.warning(
                f"{implausible.sum()} records have a {column} outside the range "
                f"{low:.0%} to {high:.0%} or blank:\n"
                f"{df[implausible].to_string(index=False)}"
            )
