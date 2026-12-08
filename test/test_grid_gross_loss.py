import logging

import numpy as np
import pandas as pd
import pytest

import oge.grid_gross_loss as grid_gross_loss


@pytest.fixture
def operational_data():
    """EIA-861 operational data for two years.

    In 2023, a utility with retail customers reports 40 MWh of losses, a wholesale
    marketer with no retail customers reports 10 MWh, a respondent headquartered in
    Canada reports 5 MWh, and a record with no state reports 5 MWh, for 60 MWh in total.
    Another utility leaves its losses blank. In 2024, every utility leaves its losses
    blank.
    """
    return pd.DataFrame(
        {
            "report_date": pd.to_datetime(["2023-01-01"] * 5 + ["2024-01-01"] * 2),
            "utility_id_eia": [1, 2, 3, 4, 5, 1, 5],
            "state": ["NY", "NY", "CN", None, "NY", "NY", "NY"],
            "total_energy_losses_mwh": [40.0, 10.0, 5.0, 5.0, np.nan, np.nan, np.nan],
        }
    )


@pytest.fixture
def sales():
    """EIA-861 sales to ultimate customers for two years.

    In 2023, there are 600 MWh of bundled sales (including 100 MWh from EIA's
    adjustment records, utility 99999) and 400 MWh of energy-only sales, for 1,000 MWh
    of retail sales. Delivery-only sales of 400 MWh repeat the energy-only sales from
    the wires utility's side, so any total that includes them will be obviously wrong.
    2024 has 500 MWh of bundled sales.
    """
    return pd.DataFrame(
        {
            "report_date": pd.to_datetime(["2023-01-01"] * 4 + ["2024-01-01"]),
            "utility_id_eia": [1, 99999, 6, 1, 1],
            "state": ["NY", "NY", "NY", "NY", "NY"],
            "service_type": ["bundled", "bundled", "energy", "delivery", "bundled"],
            "sales_mwh": [500.0, 100.0, 400.0, 400.0, 500.0],
        }
    )


def test_calculate_loss_ratios_matches_eia_definition(operational_data, sales):
    """EIA's ratio should divide all reported losses by bundled and energy-only sales.

    This is how EIA calculates the national loss ratio that it applies to every state
    in its State Electricity Profiles:
    - Losses include every operational data record, including entities without retail
      customers, respondents headquartered in Canada, and records with no state.
    - Sales include EIA's adjustment records (utility 99999), but not delivery-only
      sales, which would count energy-only sales twice.
    """
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales)
    result_2023 = result[result["report_date"] == "2023-01-01"].iloc[0]

    # losses from all four records that reported them
    assert result_2023["total_energy_losses_mwh"] == 60.0
    # bundled (including utility 99999) and energy-only sales, but not delivery-only
    assert result_2023["sales_mwh"] == 1000.0
    assert result_2023["eia_loss_ratio"] == pytest.approx(0.06)


def test_calculate_loss_ratios_keeps_blank_losses_blank(operational_data, sales):
    """A year in which no utility reports losses should have blank losses and ratio.

    Treating blank losses as zero would give a loss ratio of 0%, which would look like
    a real value.
    """
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales)
    result_2024 = result[result["report_date"] == "2024-01-01"].iloc[0]

    assert pd.isna(result_2024["total_energy_losses_mwh"])
    assert result_2024["sales_mwh"] == 500.0
    assert pd.isna(result_2024["eia_loss_ratio"])


def test_calculate_loss_ratios_returns_one_row_per_year(operational_data, sales):
    """The result should have one row per year, with the expected columns."""
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales)

    assert list(result.columns) == [
        "report_date",
        "total_energy_losses_mwh",
        "sales_mwh",
        "eia_loss_ratio",
    ]
    assert list(result["report_date"]) == list(
        pd.to_datetime(["2023-01-01", "2024-01-01"])
    )


def test_check_loss_ratios_are_plausible_warns_about_blank_ratio(
    operational_data, sales, caplog
):
    """A blank ratio should be listed in a warning, so that a problem in the input data
    doesn't go unnoticed.

    In 2024 no utility reports losses, so the ratio is blank.
    """
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales)

    with caplog.at_level(logging.WARNING):
        grid_gross_loss.check_loss_ratios_are_plausible(result, ["eia_loss_ratio"])

    assert "1 records have a eia_loss_ratio outside the range" in caplog.text


def test_check_loss_ratios_are_plausible_warns_about_out_of_range_ratios(caplog):
    """Ratios below 0% or above 20% should be listed in a warning, and ratios inside
    the range, including exactly 0% and 20%, shouldn't be.

    Each ratio is in a different year, so the warning's table shows which ones were
    flagged:
    - 2016 (−1%) and 2020 (25%) are outside the range
    - 2017 (0%) and 2019 (20%) are on the bounds, which are inclusive
    - 2018 (6%) is a typical value
    """
    ratios = pd.DataFrame(
        {
            "report_date": pd.to_datetime(
                ["2016-01-01", "2017-01-01", "2018-01-01", "2019-01-01", "2020-01-01"]
            ),
            "eia_loss_ratio": [-0.01, 0.0, 0.06, 0.2, 0.25],
        }
    )

    with caplog.at_level(logging.WARNING):
        grid_gross_loss.check_loss_ratios_are_plausible(ratios, ["eia_loss_ratio"])

    # only the negative and above-20% ratios are counted
    assert "2 records have a eia_loss_ratio outside the range" in caplog.text
    # and listed
    assert "2016-01-01" in caplog.text
    assert "2020-01-01" in caplog.text
    # the ratios on the bounds and inside the range aren't listed
    for year in ["2017", "2018", "2019"]:
        assert f"{year}-01-01" not in caplog.text


def test_check_loss_ratios_are_plausible_accepts_bounds(caplog):
    """Ratios of exactly 0% and 20% are inside the plausible range, so they shouldn't
    cause a warning at all.
    """
    ratios = pd.DataFrame(
        {
            "report_date": pd.to_datetime(["2017-01-01", "2019-01-01"]),
            "eia_loss_ratio": [0.0, 0.2],
        }
    )

    with caplog.at_level(logging.WARNING):
        grid_gross_loss.check_loss_ratios_are_plausible(ratios, ["eia_loss_ratio"])

    assert "outside the range" not in caplog.text
