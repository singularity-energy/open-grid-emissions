"""Compares OGE's results with EPA's eGRID data file.

eGRID's published values are calculated with eGRID's own methods and inputs, which
differ from OGE's. So each comparison recalculates eGRID's values with eGRID's method
from the same source data that OGE uses, to check that OGE's data reproduces eGRID, and
to show how much of any difference between OGE and eGRID comes from the methods.
`compare_results_to_egrid` runs every comparison and writes them to the data quality
metrics.
"""

import os

import numpy as np
import pandas as pd

import oge.load_data as load_data
import oge.output_data as output_data
from oge.column_checks import apply_dtypes
from oge.filepaths import downloads_folder, results_folder
from oge.grid_gross_loss import (
    EARLIEST_GRID_GROSS_LOSS_YEAR,
    NATIONAL_REGION,
    keep_states_and_dc,
)
from oge.logging_util import get_logger

logger = get_logger(__name__)

# the values on eGRID's grid gross loss sheet, in the order of its columns
GRID_GROSS_LOSS_VALUES = [
    "losses_mwh",
    "total_disposition_mwh",
    "direct_use_mwh",
    "grid_gross_loss",
]

# the name of eGRID's national region
EGRID_NATIONAL_REGION = "U.S."


def compare_results_to_egrid(year: int, path_prefix: str, skip_outputs: bool = False):
    """This is the coordinating function for comparing OGE's results with eGRID's data
    file, and writing each comparison to the data quality metrics.

    Each comparison reads OGE's results files for the year, like
    `output_egrid_file.write_egrid_files`, so nothing is compared when outputs are
    skipped. Only national grid gross loss is compared for now, from
    `EARLIEST_GRID_GROSS_LOSS_YEAR`. Years without an eGRID data file (for example,
    years that eGRID hasn't published yet) are skipped, rather than stopping the
    pipeline.

    Args:
        year (int): the data year.
        path_prefix (str): the year's folder in the results directory, e.g. "2024/".
        skip_outputs (bool, optional): if True, nothing is compared or written.
            Defaults to False.
    """
    if skip_outputs:
        return
    if not os.path.exists(downloads_folder(f"egrid/egrid{year}_data.xlsx")):
        logger.info(
            f"There's no eGRID data file for {year}, so OGE's results aren't compared "
            "with eGRID."
        )
        return

    if year >= EARLIEST_GRID_GROSS_LOSS_YEAR:
        grid_gross_loss = pd.read_csv(
            results_folder(f"{path_prefix}grid_gross_loss/grid_gross_loss.csv")
        )
        grid_gross_loss = apply_dtypes(grid_gross_loss)
        output_data.output_data_quality_metrics(
            compare_grid_gross_loss_to_egrid(year, grid_gross_loss),
            "grid_gross_loss_egrid_comparison",
            path_prefix,
            skip_outputs,
        )


def compare_grid_gross_loss_to_egrid(
    year: int, grid_gross_loss: pd.DataFrame
) -> pd.DataFrame:
    """This is the coordinating function for comparing OGE's data with eGRID's national
    grid gross loss.

    eGRID calculates grid gross loss from EIA's State Electricity Profiles as estimated
    losses / (total disposition without exports − direct use). Nationally, this is the
    losses reported on EIA-861, divided by net generation plus international imports,
    minus EIA's direct use. This recalculates eGRID's grid gross loss with that formula
    from the same data that OGE uses, and compares each of its inputs with the values
    eGRID published. Only the national value is compared, since eGRID divides states
    between interconnections differently from OGE.

    Args:
        year (int): the data year.
        grid_gross_loss (pd.DataFrame): OGE's grid gross loss results, written by
            `output_data.write_grid_gross_loss_results`.

    Returns:
        pd.DataFrame: one row per value on eGRID's grid gross loss sheet (see
            `GRID_GROSS_LOSS_VALUES`), with the columns `report_date`, `value`,
            `egrid_value` (published by eGRID), `recalculated_value` (eGRID's method
            applied to OGE's data), `difference` and `percent_difference`.
    """
    egrid_loss = load_data.load_egrid_grid_gross_loss(year)
    egrid_loss = egrid_loss[egrid_loss["region"] == EGRID_NATIONAL_REGION]
    national_grid_gross_loss = grid_gross_loss[
        grid_gross_loss["region"] == NATIONAL_REGION
    ]

    source_and_disposition = load_data.load_raw_eia923_source_and_disposition(year)
    direct_use = calculate_eia_direct_use(source_and_disposition)
    recalculated_loss = calculate_egrid_grid_gross_loss(
        national_grid_gross_loss, direct_use
    )

    comparison = compare_values(egrid_loss, recalculated_loss, GRID_GROSS_LOSS_VALUES)
    comparison.insert(0, "report_date", pd.Timestamp(year=year, month=1, day=1))

    return comparison


def calculate_eia_direct_use(source_and_disposition: pd.DataFrame) -> float:
    """Calculates the national direct use of the 50 states and DC, as EIA does in Table
    10 (Supply and disposition of electricity) of its State Electricity Profiles.

    Plants report all of the electricity used by their manufacturing or service
    processes as direct use, including electricity they bought from the grid, so EIA
    caps each plant's direct use at its gross generation. This reproduces EIA's
    national direct use exactly from 2016 to 2024. OGE's grid gross loss only subtracts
    the direct use that plants generate themselves (see
    `grid_gross_loss.calculate_grid_supply`).

    Args:
        source_and_disposition (pd.DataFrame): output of
            `load_data.load_raw_eia923_source_and_disposition`.

    Returns:
        float: national direct use in MWh.
    """
    source_and_disposition = keep_states_and_dc(source_and_disposition)
    # a plant with blank direct use or gross generation adds nothing to the total
    gross_generation = source_and_disposition["gross_generation_mwh"].clip(lower=0)
    direct_use = np.minimum(source_and_disposition["direct_use_mwh"], gross_generation)

    return direct_use.sum(min_count=1)


def calculate_egrid_grid_gross_loss(
    national_grid_gross_loss: pd.DataFrame, direct_use: float
) -> pd.DataFrame:
    """Calculates eGRID's national grid gross loss and its inputs from OGE's data.

    eGRID's estimated losses are each state's retail sales times EIA's national ratio
    of reported losses to retail sales, which add up to the reported losses
    nationally. Its total disposition without exports is, nationally, net generation
    plus international imports, since net interstate exports add up to zero.

    Args:
        national_grid_gross_loss (pd.DataFrame): the national row of OGE's grid gross
            loss results.
        direct_use (float): output of `calculate_eia_direct_use`.

    Returns:
        pd.DataFrame: one row with the columns of `GRID_GROSS_LOSS_VALUES`.
    """
    national = national_grid_gross_loss.iloc[0]
    # OGE's losses add the estimated losses of short-form utilities to the losses
    # reported on EIA-861, which are the only losses eGRID's method uses
    losses = national["losses_mwh"] - national["short_form_losses_mwh"]
    total_disposition = (
        national["net_generation_mwh"] + national["international_imports_mwh"]
    )

    return pd.DataFrame(
        {
            "losses_mwh": [losses],
            "total_disposition_mwh": [total_disposition],
            "direct_use_mwh": [direct_use],
            "grid_gross_loss": [losses / (total_disposition - direct_use)],
        }
    )


def compare_values(
    egrid_values: pd.DataFrame, recalculated_values: pd.DataFrame, values: list[str]
) -> pd.DataFrame:
    """Compares values published by eGRID with the same values recalculated from OGE's
    data.

    Args:
        egrid_values (pd.DataFrame): one row of values published by eGRID.
        recalculated_values (pd.DataFrame): one row of the same values, recalculated.
        values (list[str]): the columns to compare.

    Returns:
        pd.DataFrame: one row per value, with the columns `value`, `egrid_value`,
            `recalculated_value`, `difference` (recalculated minus eGRID) and
            `percent_difference` (the difference as a percentage of eGRID's value).
    """
    comparison = pd.DataFrame(
        {
            "value": values,
            "egrid_value": egrid_values[values].iloc[0].to_numpy(dtype=float),
            "recalculated_value": recalculated_values[values]
            .iloc[0]
            .to_numpy(dtype=float),
        }
    )
    comparison["difference"] = (
        comparison["recalculated_value"] - comparison["egrid_value"]
    )
    comparison["percent_difference"] = (
        comparison["difference"] / comparison["egrid_value"] * 100
    )

    return comparison
