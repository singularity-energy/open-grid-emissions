import logging

import numpy as np
import pandas as pd
import pytest

from oge.validation import (
    check_adjustment_covers_short_form_and_customer_sited_sales,
    check_for_capacity_factors_above_one,
    check_for_cems_units_with_generation_but_no_fuel,
    check_loss_ratios_are_plausible,
    check_only_withheld_utilities_repeat,
    check_retail_sales_match,
    check_totals_are_unchanged,
    check_unaccounted_electricity_is_not_blank,
    hourly_profile_source_metric,
    identify_reporting_frequency,
)
import oge.validation as validation

DATA_METRICS = [
    "net_generation_mwh",
    "co2_mass_lb",
    "co2_mass_lb_for_electricity",
    "nox_mass_lb",
    "nox_mass_lb_for_electricity",
    "so2_mass_lb",
    "so2_mass_lb_for_electricity",
]


def test_hourly_profile_source_metric_keeps_method_names():
    """Profile methods should keep their full names, in the order of the methods,
    including those that aren't in the order (which go last)."""
    cems = pd.DataFrame({"plant_id_eia": [1], **{c: [1.0] for c in DATA_METRICS}})
    no_partial_cems = cems.iloc[0:0]
    shaped_eia_data = pd.DataFrame(
        {
            "ba_code": "CISO",
            "profile_method": [
                "flat_negative_generation",
                "net_load_proxy",
                "a_new_method",
                "residual_profile",
            ],
            **{c: 1.0 for c in DATA_METRICS},
        }
    )
    plant_attributes = pd.DataFrame({"plant_id_eia": [1], "ba_code": ["CISO"]})

    result = hourly_profile_source_metric(
        cems, no_partial_cems, no_partial_cems, shaped_eia_data, plant_attributes
    )

    expected = [
        "cems_reported",
        "eia_shaped_residual_profile",
        "eia_shaped_net_load_proxy",
        "eia_shaped_flat_negative_generation",
        "eia_shaped_a_new_method",
    ]
    for ba_code in ["CISO", "US Total"]:
        methods = result.loc[result["ba_code"] == ba_code, "profile_method"]
        assert methods.to_list() == expected
    assert result["net_generation_mwh"].to_list() == [0.2] * 10


def test_summarize_cems_measurement_quality_maps_mats_codes():
    """MATS startup and shutdown values count as measured, and manually calculated
    values count as imputed."""
    from oge.validation import summarize_cems_measurement_quality

    cems = pd.DataFrame(
        {
            "co2_mass_lb": [1.0, 1.0, 1.0],
            "co2_mass_measurement_code": ["Measured", "Measured", "Substitute"],
            "nox_mass_lb": [1.0, 1.0, 1.0],
            "nox_mass_measurement_code": ["Measured", "LME", "Measured"],
            "so2_mass_lb": [1.0, 1.0, 1.0],
            "so2_mass_measurement_code": ["Measured", "Measured", "Measured"],
            "hg_mass_lb": [0.6, 0.2, 0.2],
            "hg_mass_measurement_code": [
                "Measured",
                "Startup or Shutdown",
                "Manually Calculated",
            ],
        }
    )

    result = summarize_cems_measurement_quality(cems).set_index("index")

    assert result.loc["Measured", "hg_mass_lb"] == 0.8
    assert result.loc["Imputed", "hg_mass_lb"] == 0.2


def test_check_for_capacity_factors_above_one(caplog):
    """Plants with a capacity factor greater than 1 should be listed in a warning, since
    they point to missing capacity or net generation that is too high, while plants at
    or below 1 and plants without a capacity factor should not be listed.
    """
    df = pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 3, 4],
            "plant_name_eia": ["Testing Solar", "Peaker", "Baseload", "No Capacity"],
            "capacity_mw": [10.0, 100.0, 100.0, None],
            "net_generation_mwh": [200_000.0, 1000.0, 878_400.0, 10.0],
            "capacity_factor": [2.28, 0.0011, 1.0, None],
        }
    )
    with caplog.at_level("WARNING"):
        above_one = check_for_capacity_factors_above_one(df)
    assert above_one["plant_id_eia"].tolist() == [1]
    assert "1 plants with a capacity factor greater than 1" in caplog.text
    assert "Testing Solar" in caplog.text


def test_missing_rates_with_positive_generation_are_flagged(caplog):
    """A blank emission rate should be flagged where net generation is positive, but
    not where net generation is zero or negative.

    Generated rates are expected to be blank where there are emissions but no positive
    net generation, so the missing-values check skips them. A blank rate with positive
    net generation still points to a problem, e.g. a mass dropped when aggregating
    plants into a region or fleet. The rows are:

    - positive generation with a rate: not flagged
    - positive generation with a blank rate: flagged
    - negative generation with a blank rate: not flagged
    - zero generation with a blank rate: not flagged
    """
    rate = "generated_co2_rate_lb_per_mwh_for_electricity"
    df = pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 3, 4],
            "net_generation_mwh": [10.0, 10.0, -5.0, 0.0],
            rate: [2.0, np.nan, np.nan, np.nan],
        }
    )

    with caplog.at_level("WARNING"):
        # a rate column not in the data is skipped
        missing = validation.test_for_missing_rates_with_positive_generation(
            df, [rate, "generated_nox_rate_lb_per_mwh_for_electricity"]
        )

    # only the plant with positive generation and a blank rate is flagged
    assert missing["plant_id_eia"].tolist() == [2]
    assert f"1 records with positive net generation where {rate} is missing" in (
        caplog.text
    )


def test_check_for_cems_units_with_generation_but_no_fuel():
    """Unit-months with gross generation but zero or blank fuel in every hour should be
    flagged, since their fuel and emissions are missing from CEMS.

    Units like Healy 2 and Sunnyside 1 leave heat input blank in every operating hour.
    The test sets up one unit per case, over two hours of January:
    - unit 1: generation, blank fuel in every hour (flagged).
    - unit 2: generation, zero fuel in every hour (flagged).
    - unit 3: generation, but zero fuel in only one hour, as during a start-up (not
      flagged).
    - unit 4: no generation and no fuel, so it may not have operated (not flagged).
    - unit 5: generation and fuel (not flagged).
    """
    cems = pd.DataFrame(
        {
            "plant_id_eia": 1,
            "emissions_unit_id_epa": ["1", "1", "2", "2", "3", "3", "4", "4", "5", "5"],
            "report_date": pd.Timestamp("2025-01-01"),
            "gross_generation_mwh": [10, 20, 10, 20, 10, 20, 0, np.nan, 10, 20],
            "fuel_consumed_mmbtu": [
                np.nan,
                np.nan,
                0,
                0,
                0,
                200,
                0,
                np.nan,
                100,
                200,
            ],
        }
    )

    flagged = check_for_cems_units_with_generation_but_no_fuel(cems)

    assert flagged["emissions_unit_id_epa"].tolist() == ["1", "2"]
    # the monthly gross generation of each flagged unit is reported
    assert flagged["gross_generation_mwh"].tolist() == [30, 30]


@pytest.fixture
def records_to_split():
    """Two utilities' sales, before they are split among regions: utility 1 sells 100
    MWh and utility 2 sells 50 MWh, and utility 2's losses are blank.
    """
    return pd.DataFrame(
        {
            "utility_id_eia": [1, 2],
            "sales_mwh": [100.0, 50.0],
            "losses_mwh": [5.0, np.nan],
        }
    )


def test_check_totals_are_unchanged_passes_split(records_to_split):
    """Splitting records into parts should pass, for the whole table and for each key,
    and blank values that stay blank (or become zero) don't count as a change.
    """
    split = pd.DataFrame(
        {
            "utility_id_eia": [1, 1, 2],
            "sales_mwh": [60.0, 40.0, 50.0],
            "losses_mwh": [3.0, 2.0, 0.0],
        }
    )
    columns = ["sales_mwh", "losses_mwh"]

    # neither call raises
    check_totals_are_unchanged(records_to_split, split, columns)
    check_totals_are_unchanged(
        records_to_split, split, columns, key_columns=["utility_id_eia"]
    )


def test_check_totals_are_unchanged_catches_changes(records_to_split):
    """A step that loses values, or moves them from one key to another, should raise.

    - Dropping part of utility 1's sales changes the total of the whole table.
    - Moving 10 MWh of sales from utility 1 to utility 2 keeps the total of the whole
      table, so it's only caught when the totals are compared for each utility.
    - A difference within the tolerance is ignored.
    """
    lost = records_to_split.assign(sales_mwh=[90.0, 50.0])
    moved = records_to_split.assign(sales_mwh=[90.0, 60.0])
    rounded = records_to_split.assign(sales_mwh=[100.4, 50.0])

    with pytest.raises(ValueError, match="totals"):
        check_totals_are_unchanged(records_to_split, lost, ["sales_mwh"])
    # moving values between keys keeps the total of the whole table
    check_totals_are_unchanged(records_to_split, moved, ["sales_mwh"])
    with pytest.raises(ValueError, match="totals"):
        check_totals_are_unchanged(
            records_to_split, moved, ["sales_mwh"], key_columns=["utility_id_eia"]
        )
    # a difference smaller than the tolerance is ignored
    check_totals_are_unchanged(
        records_to_split,
        rounded,
        ["sales_mwh"],
        key_columns=["utility_id_eia"],
        tolerance=1.0,
    )


def test_check_only_withheld_utilities_repeat():
    """Only withheld utilities (88888) should be allowed more than one record a year.

    Grid gross loss sums operational data records by utility and year, so a repeated
    record for any other utility could combine data that shouldn't be combined, and
    should raise an error.
    """
    report_date = pd.Timestamp("2023-01-01")
    operational_data = pd.DataFrame(
        {
            "utility_id_eia": [1, 88888, 88888],
            "report_date": [report_date] * 3,
        }
    )
    # two records for utility 88888 are allowed
    check_only_withheld_utilities_repeat(operational_data)

    # a second record for utility 1 isn't
    repeated = pd.concat([operational_data, operational_data.iloc[[0]]])
    with pytest.raises(ValueError, match="more than one EIA-861 operational data"):
        check_only_withheld_utilities_repeat(repeated)


def test_check_retail_sales_match(caplog):
    """Full-form utilities whose retail sales differ between the EIA-861 sales table
    and the operational data by more than the tolerance should be listed in a warning.

    - Utility 1 differs by 0.5 MWh, which is within the 1 MWh tolerance.
    - Utility 2 differs by 100 MWh, so it's listed.
    - Utility 3 is a short-form utility, which has no operational data, so it isn't
      checked.
    """
    utility_losses = pd.DataFrame(
        {
            "utility_id_eia": [1, 2, 3],
            "sales_record_type": ["full_form", "full_form", "short_form"],
            "sales_mwh": [500.0, 400.0, 300.0],
            "retail_sales_mwh": [500.5, 500.0, np.nan],
        }
    )

    with caplog.at_level(logging.WARNING):
        check_retail_sales_match(utility_losses, tolerance_mwh=1.0)

    assert "for 1 utilities (total difference 100 MWh)" in caplog.text


def test_check_adjustment_covers_short_form_and_customer_sited_sales(caplog):
    """A state and BA whose short-form and customer-sited sales are larger than EIA's
    bundled adjustment by more than the tolerance should be listed in a warning, since
    the adjustment includes those sales.

    - TX's adjustment (1,000 MWh) covers its short-form and customer-sited sales.
    - OH's adjustment is 0.5 MWh smaller than its sales, which is within the 1 MWh
      tolerance.
    - CA's adjustment is 100 MWh smaller than its sales, so it's listed.
    """
    bundled_adjustment = pd.DataFrame(
        {
            "state": ["TX", "OH", "CA"],
            "sales_mwh": [1000.0, 99.5, 200.0],
            "short_form_sales_mwh": [600.0, 100.0, 250.0],
            "customer_sited_sales_mwh": [np.nan, np.nan, 50.0],
        }
    )

    with caplog.at_level(logging.WARNING):
        check_adjustment_covers_short_form_and_customer_sited_sales(
            bundled_adjustment, tolerance_mwh=1.0
        )

    assert "in 1 states and balancing authorities" in caplog.text
    assert "CA" in caplog.text


def test_check_unaccounted_electricity_is_not_blank(caplog):
    """A region with blank unaccounted electricity should be listed in a warning.

    Grid gross loss is calculated from the supply to the grid, so it isn't blank when a
    part of the disposition is missing, and this warning is the only sign of it.
    """
    grid_gross_loss = pd.DataFrame(
        {
            "report_date": pd.to_datetime(["2024-01-01", "2024-01-01"]),
            "region": ["eastern", "western"],
            "unaccounted_mwh": [100.0, np.nan],
            "grid_gross_loss": [0.05, 0.04],
        }
    )

    with caplog.at_level(logging.WARNING):
        check_unaccounted_electricity_is_not_blank(grid_gross_loss)
    # only the western region, whose unaccounted electricity is blank, is listed
    assert "1 regions have blank unaccounted electricity" in caplog.text
    assert "western" in caplog.text
    assert "eastern" not in caplog.text

    caplog.clear()
    with caplog.at_level(logging.WARNING):
        check_unaccounted_electricity_is_not_blank(grid_gross_loss.iloc[[0]])
    # nothing is listed when every region has a value
    assert "unaccounted" not in caplog.text


def test_check_loss_ratios_are_plausible_warns_about_blank_ratio(caplog):
    """A blank ratio should be listed in a warning, so that a problem in the input data
    doesn't go unnoticed, unless blank ratios are allowed.

    Blank ratios are allowed for short-form utilities' loss rates, since some of them
    have never reported losses.
    """
    ratios = pd.DataFrame(
        {
            "report_date": pd.to_datetime(["2023-01-01", "2024-01-01"]),
            "loss_ratio": [0.06, np.nan],
        }
    )

    with caplog.at_level(logging.WARNING):
        check_loss_ratios_are_plausible(ratios, ["loss_ratio"])
    # the blank 2024 ratio is listed
    assert "1 records have a loss_ratio outside the range 0% to 20% or blank" in (
        caplog.text
    )
    assert "2024-01-01" in caplog.text

    caplog.clear()
    with caplog.at_level(logging.WARNING):
        check_loss_ratios_are_plausible(ratios, ["loss_ratio"], allow_blank=True)
    # it isn't when blank ratios are allowed
    assert "outside the range" not in caplog.text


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
            "loss_ratio": [-0.01, 0.0, 0.06, 0.2, 0.25],
        }
    )

    with caplog.at_level(logging.WARNING):
        check_loss_ratios_are_plausible(ratios, ["loss_ratio"])

    # only the negative and above-20% ratios are counted
    assert "2 records have a loss_ratio outside the range" in caplog.text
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
            "loss_ratio": [0.0, 0.2],
        }
    )

    with caplog.at_level(logging.WARNING):
        check_loss_ratios_are_plausible(ratios, ["loss_ratio"])

    assert "outside the range" not in caplog.text


@pytest.fixture
def reporting_frequency_codes(monkeypatch):
    """EIA-923 generation and fuel records with reporting frequency codes, returned
    in place of the PUDL table: plant 1 reports annually, plant 2 reports monthly on
    both the monthly ("M") and annual ("AM") forms, plant 3 has one annual and one
    monthly record, and plant 4 has no code, as in years before 2018.
    """
    codes = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2, 2, 3, 3, 4],
            "reporting_frequency_code_prime_mover_energy_source": [
                "A",
                "A",
                "M",
                "AM",
                "A",
                "M",
                pd.NA,
            ],
        }
    )
    monkeypatch.setattr(
        validation.load_data, "load_pudl_table", lambda *args, **kwargs: codes
    )


def test_identify_reporting_frequency_labels_each_plant(reporting_frequency_codes):
    """Each plant should get one data resolution, so the data keeps its number of
    rows, and plants without a reporting frequency code should be assumed to report
    monthly, following PUDL's EIA-923 allocation.

    - "AM" counts as monthly, because those respondents report monthly values.
    - A plant whose records have different frequencies is labeled "multiple".
    - Plants with no code, or missing from the EIA-923 table, are "assumed_monthly".
    """
    df = pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 2, 3, 4, 5],
            "net_generation_mwh": [10.0, 20.0, 30.0, 40.0, 50.0, 60.0],
        }
    )

    result = identify_reporting_frequency(df, 2024)

    assert result["eia_data_resolution"].tolist() == [
        "annual",
        "monthly",
        "monthly",
        "multiple",
        "assumed_monthly",
        "assumed_monthly",
    ]
    # the data itself is unchanged
    pd.testing.assert_frame_equal(result[df.columns], df)
