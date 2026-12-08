import numpy as np
import pandas as pd

import oge.download_data as download_data
import oge.load_data as load_data
from oge.column_checks import apply_dtypes
from oge.logging_util import get_logger

logger = get_logger(__name__)

# the first year for which grid gross loss is calculated: the first year of annual
# international trade totals (from Form EIA-111) in EIA's Electric Power Monthly
EARLIEST_GRID_GROSS_LOSS_YEAR = 2016

# range of loss ratios (losses / retail sales) that is plausible, used to flag outliers.
# EIA's national ratio was between 4.4% and 7.8% from 2001 to 2024
PLAUSIBLE_LOSS_RATIO_RANGE = (0.0, 0.2)


def calculate_national_grid_gross_loss(year: int) -> pd.DataFrame:
    """Calculates the national loss ratio and grid gross loss.

    This is the coordinating function for calculating:
    - `eia_loss_ratio`: the ratio that EIA uses to estimate each state's losses in
      Table 10 (Supply and disposition of electricity) of its State Electricity
      Profiles, which eGRID uses to calculate grid gross loss. It divides the losses
      reported on EIA-861 by retail sales.
    - `egrid_grid_gross_loss`: eGRID's grid gross loss, calculated nationally. It
      divides the same losses by the electricity supplied to the grid (net generation
      plus international imports, minus direct use), which is the denominator eGRID
      takes from the State Electricity Profiles.

    The calculation is only supported from 2016, the first year of annual
    international trade totals (from Form EIA-111) in EIA's Electric Power Monthly.

    Args:
        year (int): the data year.

    Raises:
        UserWarning: if `year` is before `EARLIEST_GRID_GROSS_LOSS_YEAR`.

    Returns:
        pd.DataFrame: one row for the year, with reported losses, retail sales, the
            electricity supplied to the grid and its components, international
            exports, unaccounted electricity, the loss ratio and grid gross loss.
    """
    if year < EARLIEST_GRID_GROSS_LOSS_YEAR:
        raise UserWarning(
            f"Grid gross loss is only calculated from {EARLIEST_GRID_GROSS_LOSS_YEAR}, "
            "the first year of annual international trade totals in EIA's Electric "
            f"Power Monthly, so it can't be calculated for {year}."
        )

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

    loss_ratio = calculate_loss_ratios(operational_data, sales, grid_supply)
    check_loss_ratios_are_plausible(
        loss_ratio, ["eia_loss_ratio", "egrid_grid_gross_loss"]
    )

    return loss_ratio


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
            `international_imports_mwh`, `direct_use_mwh`, `grid_supply_mwh` and
            `international_exports_mwh`.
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
    source_and_disposition["direct_use_mwh"] = np.minimum(
        source_and_disposition["direct_use_mwh"],
        source_and_disposition["gross_generation_mwh"].clip(lower=0),
    )
    direct_use = (
        source_and_disposition.groupby("report_date", dropna=False)[["direct_use_mwh"]]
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

    grid_supply = grid_supply[
        [
            "report_date",
            "net_generation_mwh",
            "international_imports_mwh",
            "direct_use_mwh",
            "grid_supply_mwh",
            "international_exports_mwh",
        ]
    ]

    grid_supply = apply_dtypes(grid_supply)

    return grid_supply


def calculate_loss_ratios(
    operational_data: pd.DataFrame, sales: pd.DataFrame, grid_supply: pd.DataFrame
) -> pd.DataFrame:
    """Calculates EIA's national loss ratio and eGRID's grid gross loss.

    - `eia_loss_ratio` divides all reported losses by all retail sales, as EIA does.
      Losses are summed over every record in the EIA-861 operational data, with no
      filter on state or entity type. This includes entities without retail customers
      (such as wholesale power marketers and transmission companies), respondents
      headquartered in Canada, and records with no state. Retail sales include bundled
      and energy-only sales, and EIA's state-level adjustment records (utility 99999),
      which include the sales of utilities that file the short form (EIA-861S) and
      don't report losses. Delivery-only sales are left out, since they report the
      same electricity as energy-only sales, from the wires utility's side.
    - `egrid_grid_gross_loss` divides the same losses by the electricity supplied to
      the grid, which is eGRID's grid gross loss at the national level. In EIA's
      accounts, the supply equals retail sales, international exports, losses and
      electricity that EIA reports as "unaccounted" (`unaccounted_mwh`).

    Args:
        operational_data (pd.DataFrame): EIA-861 operational data, with the columns
            `report_date` and `total_energy_losses_mwh`.
        sales (pd.DataFrame): EIA-861 sales to ultimate customers, with the columns
            `report_date`, `service_type` and `sales_mwh`.
        grid_supply (pd.DataFrame): output of `calculate_grid_supply`, with one row
            per `report_date`.

    Returns:
        pd.DataFrame: one row per `report_date` with the columns
            `total_energy_losses_mwh`, `sales_mwh`, `eia_loss_ratio`,
            `net_generation_mwh`, `international_imports_mwh`, `direct_use_mwh`,
            `grid_supply_mwh`, `international_exports_mwh`, `unaccounted_mwh` and
            `egrid_grid_gross_loss`.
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

    totals = totals[
        [
            "report_date",
            "total_energy_losses_mwh",
            "sales_mwh",
            "eia_loss_ratio",
            "net_generation_mwh",
            "international_imports_mwh",
            "direct_use_mwh",
            "grid_supply_mwh",
            "international_exports_mwh",
            "unaccounted_mwh",
            "egrid_grid_gross_loss",
        ]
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
