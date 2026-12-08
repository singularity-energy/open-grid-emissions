import logging

import numpy as np
import pandas as pd
import pytest

import oge.grid_gross_loss as grid_gross_loss
from oge.column_checks import apply_dtypes

REPORT_DATE = pd.Timestamp("2023-01-01")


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


@pytest.fixture
def grid_supply():
    """The supply to the grid in two years.

    In 2023, net generation is 1,200 MWh, imports are 50 MWh and direct use is 100 MWh,
    so the supply to the grid is 1,150 MWh, and 30 MWh is exported. In 2024, the supply
    is 600 MWh, with no trade or direct use.
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "report_date": pd.to_datetime(["2023-01-01", "2024-01-01"]),
                "net_generation_mwh": [1200.0, 600.0],
                "international_imports_mwh": [50.0, 0.0],
                "direct_use_mwh": [100.0, 0.0],
                "grid_supply_mwh": [1150.0, 600.0],
                "international_exports_mwh": [30.0, 0.0],
            }
        )
    )


def test_calculate_loss_ratios_matches_eia_definition(
    operational_data, sales, grid_supply
):
    """EIA's ratio should divide all reported losses by bundled and energy-only sales.

    This is how EIA calculates the national loss ratio that it applies to every state
    in its State Electricity Profiles:
    - Losses include every operational data record, including entities without retail
      customers, respondents headquartered in Canada, and records with no state.
    - Sales include EIA's adjustment records (utility 99999), but not delivery-only
      sales, which would count energy-only sales twice.
    """
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales, grid_supply)
    result_2023 = result[result["report_date"] == "2023-01-01"].iloc[0]

    # losses from all four records that reported them
    assert result_2023["total_energy_losses_mwh"] == 60.0
    # bundled (including utility 99999) and energy-only sales, but not delivery-only
    assert result_2023["sales_mwh"] == 1000.0
    assert result_2023["eia_loss_ratio"] == pytest.approx(0.06)


def test_calculate_loss_ratios_keeps_blank_losses_blank(
    operational_data, sales, grid_supply
):
    """A year in which no utility reports losses should have blank losses, ratio and
    grid gross loss.

    Treating blank losses as zero would give a loss ratio of 0%, which would look like
    a real value.
    """
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales, grid_supply)
    result_2024 = result[result["report_date"] == "2024-01-01"].iloc[0]

    assert pd.isna(result_2024["total_energy_losses_mwh"])
    assert result_2024["sales_mwh"] == 500.0
    assert pd.isna(result_2024["eia_loss_ratio"])
    assert pd.isna(result_2024["egrid_grid_gross_loss"])


def test_calculate_loss_ratios_calculates_egrid_grid_gross_loss(
    operational_data, sales, grid_supply
):
    """eGRID's grid gross loss should divide reported losses by the supply to the grid,
    and unaccounted electricity should be the rest of the supply after retail sales,
    exports and losses.
    """
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales, grid_supply)
    result_2023 = result[result["report_date"] == "2023-01-01"].iloc[0]

    # losses / (net generation + imports - direct use)
    assert result_2023["egrid_grid_gross_loss"] == pytest.approx(60.0 / 1150.0)
    # supply - retail sales - exports - losses
    assert result_2023["unaccounted_mwh"] == pytest.approx(
        1150.0 - 1000.0 - 30.0 - 60.0
    )


def test_calculate_loss_ratios_returns_one_row_per_year(
    operational_data, sales, grid_supply
):
    """The result should have one row per year, with the expected columns."""
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales, grid_supply)

    assert list(result.columns) == [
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
    assert list(result["report_date"]) == list(
        pd.to_datetime(["2023-01-01", "2024-01-01"])
    )


def test_check_loss_ratios_are_plausible_warns_about_blank_ratio(
    operational_data, sales, grid_supply, caplog
):
    """A blank ratio should be listed in a warning, so that a problem in the input data
    doesn't go unnoticed.

    In 2024 no utility reports losses, so the ratio is blank.
    """
    result = grid_gross_loss.calculate_loss_ratios(operational_data, sales, grid_supply)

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


@pytest.fixture
def generation_fuel():
    """Monthly net generation by plant from PUDL in 2023: plant 1 generates 400 MWh in
    January and 600 MWh in December, and plant 2 uses 10 MWh more than it generates
    in June (for example, a battery).
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "report_date": pd.to_datetime(
                    ["2023-01-01", "2023-12-01", "2023-06-01"]
                ),
                "plant_id_eia": [1, 1, 2],
                "net_generation_mwh": [400.0, 600.0, -10.0],
            }
        )
    )


@pytest.fixture
def state_fuel_increments():
    """EIA's state-level estimates of net generation in 2023 (plant 99999 in the raw
    EIA-923): 50 MWh in TX, and a row without a state, which should be left out.
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 2,
                "state": ["TX", np.nan],
                "net_generation_mwh": [50.0, 20.0],
            }
        )
    )


@pytest.fixture
def source_and_disposition():
    """Raw EIA-923 sources and dispositions of nonutility plants in 2023.

    - Plant 10 generates 300 MWh and reports 500 MWh of direct use, which includes
      purchased electricity, so only 300 MWh counts.
    - Plant 11 generates 300 MWh and reports 100 MWh of direct use, which all counts.
    - Plant 12 reports direct use but no gross generation, so it adds nothing.
    - Plant 13 in Puerto Rico should be left out.
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 4,
                "plant_id_eia": [10, 11, 12, 13],
                "state": ["OH", "OH", "OH", "PR"],
                "gross_generation_mwh": [300.0, 300.0, np.nan, 100.0],
                "direct_use_mwh": [500.0, 100.0, 20.0, 50.0],
            }
        )
    )


def test_calculate_grid_supply(
    generation_fuel, state_fuel_increments, source_and_disposition
):
    """The supply to the grid should be net generation plus imports minus direct use,
    calculated the same way as EIA's State Electricity Profiles.

    - Net generation adds EIA's state-level estimate to the plants' monthly net
      generation, summed over the year (400 + 600 − 10 + 50).
    - Each plant's direct use is capped at its gross generation (300 + 100).
    - Records without a state, or in Puerto Rico, are left out.
    """
    trade = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE],
                "international_exports_mwh": [30.0],
                "international_imports_mwh": [70.0],
            }
        )
    )
    result = grid_gross_loss.calculate_grid_supply(
        generation_fuel, state_fuel_increments, source_and_disposition, trade
    ).iloc[0]

    assert result["report_date"] == REPORT_DATE
    assert result["net_generation_mwh"] == pytest.approx(1040.0)
    assert result["direct_use_mwh"] == pytest.approx(400.0)
    assert result["international_imports_mwh"] == pytest.approx(70.0)
    assert result["international_exports_mwh"] == pytest.approx(30.0)
    assert result["grid_supply_mwh"] == pytest.approx(1040.0 + 70.0 - 400.0)


def test_calculate_national_grid_gross_loss_rejects_early_years():
    """Years before 2016 should be rejected, because EIA's Electric Power Monthly only
    has annual international trade totals from 2016.
    """
    with pytest.raises(UserWarning):
        grid_gross_loss.calculate_national_grid_gross_loss(2015)


def test_calculate_national_grid_gross_loss_downloads_raw_eia923_first(monkeypatch):
    """The raw EIA-923 should be downloaded before PUDL's generation is loaded.

    From 2018, `load_pudl_table` replaces Puerto Rico's generation with data from the
    raw EIA-923, so loading the generation first fails with a FileNotFoundError if that
    year's raw files haven't been downloaded yet. The downloads and loaders are
    replaced with stubs that record the order of the calls, and the calculation stops
    once the generation is loaded.
    """
    calls = []

    class StopCalculation(Exception):
        """Stops the calculation once the generation is loaded."""

    def load_pudl_table(table_name, **kwargs):
        calls.append(table_name)
        if table_name == "out_eia923__monthly_generation_fuel_combined":
            raise StopCalculation
        return pd.DataFrame()

    monkeypatch.setattr(grid_gross_loss.load_data, "load_pudl_table", load_pudl_table)
    monkeypatch.setattr(
        grid_gross_loss.load_data,
        "load_eia_international_trade",
        lambda year: pd.DataFrame(),
    )
    monkeypatch.setattr(
        grid_gross_loss.download_data,
        "download_eia_electric_power_monthly_trade",
        lambda: None,
    )
    monkeypatch.setattr(
        grid_gross_loss.download_data,
        "download_raw_eia923",
        lambda year: calls.append("download_raw_eia923"),
    )

    with pytest.raises(StopCalculation):
        grid_gross_loss.calculate_national_grid_gross_loss(2024)

    assert calls.index("download_raw_eia923") < calls.index(
        "out_eia923__monthly_generation_fuel_combined"
    )
