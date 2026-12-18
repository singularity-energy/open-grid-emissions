import logging

import numpy as np
import pandas as pd
import pytest

import oge.grid_gross_loss as grid_gross_loss
from oge.column_checks import apply_dtypes

REPORT_DATE = pd.Timestamp("2023-01-01")


@pytest.fixture
def sales():
    """EIA-861 sales to ultimate customers in 2023, split by customer class.

    - Utility 1 (a full-form utility) sells 500 MWh bundled in MN/MISO, split between
      residential (300) and commercial (200). The `other` customer class is blank, as
      it always is in PUDL.
    - Utility 2 (a retail marketer) sells 400 MWh energy-only in MN/MISO, and
      utility 3 (a wires utility) delivers the same 400 MWh. Any sales total that
      includes delivery-only sales will be too high by 400 MWh.
    - Utility 5 (a behind-the-meter provider, such as a rooftop solar company) sells
      100 MWh bundled in MN/MISO.
    - EIA's bundled adjustment (utility 99999) is 7,000 MWh in MN/MISO and 50 MWh in
      ND/MISO, and its energy-only adjustment is 30 MWh in MN/MISO.
    """
    records = [
        (1, "MN", "MISO", "bundled", "residential", "Investor Owned", 300.0),
        (1, "MN", "MISO", "bundled", "commercial", "Investor Owned", 200.0),
        (1, "MN", "MISO", "bundled", "other", "Investor Owned", np.nan),
        (2, "MN", "MISO", "energy", "residential", "Retail Power Marketer", 400.0),
        (3, "MN", "MISO", "delivery", "residential", "Investor Owned", 400.0),
        (5, "MN", "MISO", "bundled", "residential", "Behind the Meter", 100.0),
        (99999, "MN", "MISO", "bundled", "residential", None, 4000.0),
        (99999, "MN", "MISO", "bundled", "commercial", None, 3000.0),
        (99999, "ND", "MISO", "bundled", "residential", None, 50.0),
        (99999, "MN", "MISO", "energy", "industrial", None, 30.0),
    ]
    sales = pd.DataFrame(
        records,
        columns=[
            "utility_id_eia",
            "state",
            "balancing_authority_code_eia",
            "service_type",
            "customer_class",
            "entity_type",
            "sales_mwh",
        ],
    )
    sales["report_date"] = REPORT_DATE
    return sales


@pytest.fixture
def short_form():
    """EIA-861S short-form sales in 2023 for utilities 10 to 17, all in MN/MISO.

    Together they sell 6,500 MWh, which fits in EIA's 7,000 MWh bundled adjustment in
    MN/MISO, leaving a 500 MWh remainder. Utility 13 sells 500 MWh, utility 15 leaves
    its sales blank, and the others sell 1,000 MWh each.
    """
    return pd.DataFrame(
        {
            "report_date": [REPORT_DATE] * 8,
            "utility_id_eia": [10, 11, 12, 13, 14, 15, 16, 17],
            "state": ["MN"] * 8,
            "balancing_authority_code_eia": ["MISO"] * 8,
            "sales_mwh": [
                1000.0,
                1000.0,
                1000.0,
                500.0,
                1000.0,
                np.nan,
                1000.0,
                1000.0,
            ],
        }
    )


@pytest.fixture
def customer_sited():
    """Sales by customer-sited plants in 2023, in MN/MISO.

    Utility 1, which also files the full form (like Tesla), owns a customer-sited plant
    that sells 200 MWh, and utility 20 owns one that sells 100 MWh. With the short-form
    utilities (6,500 MWh), they leave a 200 MWh remainder of EIA's 7,000 MWh bundled
    adjustment in MN/MISO.
    """
    return pd.DataFrame(
        {
            "report_date": [REPORT_DATE] * 2,
            "plant_id_eia": [100, 200],
            "utility_id_eia": [1, 20],
            "state": ["MN"] * 2,
            "balancing_authority_code_eia": ["MISO"] * 2,
            "sales_mwh": [200.0, 100.0],
        }
    )


# customer-sited sales before 2013, when they aren't separated from EIA's adjustment
NO_CUSTOMER_SITED = apply_dtypes(
    pd.DataFrame(
        columns=[
            "report_date",
            "utility_id_eia",
            "state",
            "balancing_authority_code_eia",
            "sales_mwh",
        ]
    )
)


@pytest.fixture
def operational_data():
    """EIA-861 operational data from 2011 to 2023, with one record per utility and year.

    In 2023, the data year:
    - Utility 1 reports 500 MWh of retail sales and 40 MWh of losses, and furnishes
      10 MWh and consumes 20 MWh without charge. Every other utility leaves these two
      columns blank.
    - Utility 2 (a retail marketer) reports 400 MWh of retail sales and leaves its
      losses blank.
    - Utility 4 (a wholesale marketer with no retail sales) reports 10 MWh of losses.
    - Utility 5 (a behind-the-meter provider) reports 100 MWh of retail sales and
      leaves its losses blank.

    The short-form utilities (10 to 17) filed the full form in earlier years:
    - Utility 10 reported a 6% loss rate in 2011 and left its losses blank in 2019.
    - Utility 11 reported 8% in 2011 and 5% in 2019.
    - Utility 12 reported an implausible 50% in 2019.
    - Utility 13 never filed the full form.
    - Utility 14 reported 4% in 2019.
    - Utility 15 reported 5% in 2019.
    - Utility 16 reported 3% in 2011 and negative losses in 2019.
    - Utility 17 reported 5% in 2011 and zero losses in 2019.
    """
    records = [
        (1, "2023-01-01", 500.0, 40.0),
        (2, "2023-01-01", 400.0, np.nan),
        (4, "2023-01-01", np.nan, 10.0),
        (5, "2023-01-01", 100.0, np.nan),
        (10, "2011-01-01", 100.0, 6.0),
        (10, "2019-01-01", 100.0, np.nan),
        (11, "2011-01-01", 100.0, 8.0),
        (11, "2019-01-01", 100.0, 5.0),
        (12, "2019-01-01", 100.0, 50.0),
        (14, "2019-01-01", 100.0, 4.0),
        (15, "2019-01-01", 100.0, 5.0),
        (16, "2011-01-01", 100.0, 3.0),
        (16, "2019-01-01", 100.0, -2.0),
        (17, "2011-01-01", 100.0, 5.0),
        (17, "2019-01-01", 100.0, 0.0),
    ]
    operational_data = pd.DataFrame(
        records,
        columns=[
            "utility_id_eia",
            "report_date",
            "retail_sales_mwh",
            "total_energy_losses_mwh",
        ],
    )
    operational_data["report_date"] = pd.to_datetime(operational_data["report_date"])
    operational_data["furnished_without_charge_mwh"] = np.nan
    operational_data["consumed_by_respondent_without_charge_mwh"] = np.nan
    is_utility_1 = operational_data["utility_id_eia"] == 1
    operational_data.loc[is_utility_1, "furnished_without_charge_mwh"] = 10.0
    operational_data.loc[is_utility_1, "consumed_by_respondent_without_charge_mwh"] = (
        20.0
    )
    return operational_data


def combine(sales, short_form, operational_data, customer_sited=NO_CUSTOMER_SITED):
    """Runs the reconciliation steps of `calculate_national_grid_gross_loss` for 2023."""
    reconciled_sales = grid_gross_loss.reconcile_adjustment_sales(
        sales, short_form, customer_sited
    )
    loss_rates = grid_gross_loss.calculate_most_recent_loss_rates(operational_data)
    return grid_gross_loss.combine_sales_and_losses(
        reconciled_sales,
        operational_data[operational_data["report_date"] == REPORT_DATE],
        loss_rates,
    )


def test_check_only_withheld_utilities_repeat(operational_data):
    """Only withheld utilities (88888) should be allowed more than one record a year.

    Records are summed by utility and year, so a repeated record for any other utility
    could combine data that shouldn't be combined, and should raise an error.
    """
    withheld = pd.DataFrame(
        {
            "utility_id_eia": [88888, 88888],
            "report_date": [REPORT_DATE, REPORT_DATE],
            "retail_sales_mwh": [100.0, 200.0],
            "total_energy_losses_mwh": [np.nan, np.nan],
        }
    )
    operational_data = pd.concat([operational_data, withheld], ignore_index=True)
    # two records for utility 88888 are allowed
    grid_gross_loss.check_only_withheld_utilities_repeat(operational_data)

    # a second record for utility 1 isn't
    repeated = pd.concat(
        [operational_data, operational_data[operational_data["utility_id_eia"] == 1]],
        ignore_index=True,
    )
    with pytest.raises(ValueError, match="more than one EIA-861 operational data"):
        grid_gross_loss.check_only_withheld_utilities_repeat(repeated)


def test_withheld_utility_records_are_summed(sales, short_form, operational_data):
    """Withheld utilities (88888) can have one operational data record for each NERC
    region, and these should be summed wherever one record per utility is needed.

    The records stay separate in the operational data (so they can be mapped to
    regions later), but the loss rate and the combined sales and losses table should
    each have one record for utility 88888.
    """
    withheld = pd.DataFrame(
        {
            "utility_id_eia": [88888, 88888],
            "report_date": [REPORT_DATE, REPORT_DATE],
            "state": ["TX", "TX"],
            "nerc_region": ["TRE", "UNK"],
            "retail_sales_mwh": [100.0, 200.0],
            "total_energy_losses_mwh": [5.0, np.nan],
        }
    )
    operational_data = pd.concat([operational_data, withheld], ignore_index=True)
    withheld_sales = pd.DataFrame(
        {
            "report_date": [REPORT_DATE],
            "utility_id_eia": [88888],
            "state": ["TX"],
            "balancing_authority_code_eia": ["ERCO"],
            "service_type": ["bundled"],
            "customer_class": ["residential"],
            "sales_mwh": [300.0],
        }
    )
    sales = pd.concat([sales, withheld_sales], ignore_index=True)

    loss_rates = grid_gross_loss.calculate_most_recent_loss_rates(operational_data)
    loss_rates = loss_rates.set_index("utility_id_eia")
    # 5 MWh of losses on 300 MWh of retail sales
    assert loss_rates.loc[88888, "loss_rate"] == pytest.approx(5.0 / 300.0)

    result = combine(sales, short_form, operational_data)
    withheld_result = result[result["utility_id_eia"] == 88888]
    assert len(withheld_result) == 1
    assert withheld_result["retail_sales_mwh"].iloc[0] == 300.0
    assert withheld_result["total_energy_losses_mwh"].iloc[0] == 5.0
    assert withheld_result["sales_mwh"].iloc[0] == 300.0


def test_reconcile_adjustment_sales_replaces_bundled_adjustment(
    sales, short_form, customer_sited
):
    """Short-form utilities and customer-sited plants should replace EIA's bundled
    adjustment in the same state and balancing authority, with the rest kept as a
    remainder record.

    - Sales are summed over customer classes, and delivery-only sales are dropped.
    - Behind-the-meter providers are labeled as such.
    - In MN/MISO, the short-form utilities (6,500 MWh) and customer-sited plants
      (300 MWh) leave a remainder of 200 MWh.
    - In ND/MISO, there are no short-form utilities or customer-sited plants, so the
      whole adjustment is a remainder.
    - Total retail sales don't change.
    """
    result = grid_gross_loss.reconcile_adjustment_sales(
        sales, short_form, customer_sited
    )
    result = result.set_index(["utility_id_eia", "state", "sales_record_type"])

    # utility 1's customer classes are summed
    assert result.loc[(1, "MN", "full_form"), "sales_mwh"] == 500.0
    # utility 3's delivery-only sales are dropped
    assert 3 not in result.index.get_level_values("utility_id_eia")
    # utility 5 is a behind-the-meter provider
    assert result.loc[(5, "MN", "behind_the_meter"), "sales_mwh"] == 100.0
    # short-form utilities replace the bundled adjustment
    assert result.loc[(10, "MN", "short_form"), "sales_mwh"] == 1000.0
    assert result.loc[(13, "MN", "short_form"), "sales_mwh"] == 500.0
    # customer-sited plants are kept under their utility, separately from its own
    # sales
    assert result.loc[(1, "MN", "customer_sited"), "sales_mwh"] == 200.0
    assert result.loc[(20, "MN", "customer_sited"), "sales_mwh"] == 100.0
    # 7,000 - 6,500 - 300
    remainder = (99999, "MN", "bundled_adjustment_remainder")
    assert result.loc[remainder, "sales_mwh"] == 200.0
    remainder = (99999, "ND", "bundled_adjustment_remainder")
    assert result.loc[remainder, "sales_mwh"] == 50.0
    # the energy-only adjustment is kept as its own record
    assert result.loc[(99999, "MN", "energy_only_adjustment"), "sales_mwh"] == 30.0
    # bundled (500 + 100 + 7,050) and energy-only (400 + 30) sales
    assert result["sales_mwh"].sum() == pytest.approx(8080.0)


def test_reconcile_adjustment_sales_warns_if_parts_exceed_adjustment(
    sales, short_form, customer_sited, caplog
):
    """Short-form and customer-sited sales larger than EIA's bundled adjustment should
    be reported, because the adjustment should include all of them.
    """
    sales.loc[sales["utility_id_eia"] == 99999, "sales_mwh"] = 1.0
    with caplog.at_level(logging.WARNING):
        grid_gross_loss.reconcile_adjustment_sales(sales, short_form, customer_sited)

    assert "customer-sited sales are larger than EIA's bundled adjustment" in (
        caplog.text
    )


def test_reconcile_adjustment_sales_rejects_blank_bundled_adjustment(
    sales, short_form, customer_sited
):
    """A bundled adjustment record with blank sales should raise an error, rather than
    be treated as zero, which would make its remainder cancel out the short-form and
    customer-sited sales in its state and balancing authority.
    """
    is_nd_adjustment = (sales["utility_id_eia"] == 99999) & (sales["state"] == "ND")
    sales.loc[is_nd_adjustment, "sales_mwh"] = np.nan

    with pytest.raises(ValueError, match="bundled adjustment has blank sales"):
        grid_gross_loss.reconcile_adjustment_sales(sales, short_form, customer_sited)


def test_reconcile_adjustment_sales_logs_blank_short_form_sales(
    sales, short_form, customer_sited, caplog
):
    """Short-form utilities that leave their sales blank (utility 15) should be listed
    in the log, since they get no estimated losses, but shouldn't stop the
    calculation.
    """
    with caplog.at_level(logging.INFO):
        grid_gross_loss.reconcile_adjustment_sales(sales, short_form, customer_sited)

    assert "1 short-form utility records have blank sales" in caplog.text


def test_calculate_most_recent_loss_rates(operational_data):
    """Each utility's loss rate should come from its most recent year with reported
    losses.

    - Years with blank losses are skipped, so utility 10 uses its 2011 rate.
    - The most recent year is used when there are several, so utility 11 uses 2019.
    - Reported zero losses are a real 0% rate, so utility 17 uses its 2019 rate.
    - Negative losses are clipped to zero, so utility 16 gets a 0% rate in 2019.
    - Utility 13 never reported losses, so it has no rate.
    """
    result = grid_gross_loss.calculate_most_recent_loss_rates(operational_data)
    result = result.set_index("utility_id_eia")

    assert result.loc[10, "full_form_report_year"] == 2011
    assert result.loc[10, "loss_rate"] == pytest.approx(0.06)
    assert result.loc[11, "full_form_report_year"] == 2019
    assert result.loc[11, "loss_rate"] == pytest.approx(0.05)
    assert result.loc[14, "full_form_report_year"] == 2019
    assert result.loc[14, "loss_rate"] == pytest.approx(0.04)
    assert result.loc[17, "full_form_report_year"] == 2019
    assert result.loc[17, "loss_rate"] == 0.0
    assert result.loc[16, "full_form_report_year"] == 2019
    assert result.loc[16, "loss_rate"] == 0.0
    assert 13 not in result.index
    # utility 1's rate comes from the data year
    assert result.loc[1, "full_form_report_year"] == 2023
    assert result.loc[1, "loss_rate"] == pytest.approx(0.08)


def test_combine_sales_and_losses_estimates_short_form_losses(
    sales, short_form, operational_data
):
    """Short-form utilities should get estimated losses from their carried-forward
    rate, and full-form utilities should keep their reported losses.

    - Utility 13 never reported losses, so its rate and losses are blank.
    - Utility 15's short-form sales are blank, so its losses are blank.
    - Utility 4 (a wholesale marketer) has losses but no retail sales, and is kept.
    """
    result = combine(sales, short_form, operational_data)
    result = result.set_index("utility_id_eia")

    assert result.loc[10, "estimated_losses_mwh"] == pytest.approx(60.0)
    assert result.loc[12, "estimated_losses_mwh"] == pytest.approx(500.0)
    assert result.loc[17, "estimated_losses_mwh"] == 0.0
    assert pd.isna(result.loc[13, "loss_rate"])
    assert pd.isna(result.loc[13, "estimated_losses_mwh"])
    assert pd.isna(result.loc[15, "estimated_losses_mwh"])
    # full-form utilities use their reported losses, not a rate
    assert result.loc[1, "total_energy_losses_mwh"] == 40.0
    assert pd.isna(result.loc[1, "loss_rate"])
    assert pd.isna(result.loc[1, "estimated_losses_mwh"])
    # the wholesale marketer is kept, as a full-form entity
    assert result.loc[4, "total_energy_losses_mwh"] == 10.0
    assert result.loc[4, "sales_record_type"] == "full_form"


def test_combine_sales_and_losses_counts_customer_sited_utility_once(
    sales, short_form, operational_data, customer_sited
):
    """A utility that files the full form and also owns a customer-sited plant should
    have its reported losses counted once, on its full-form record.
    """
    result = combine(sales, short_form, operational_data, customer_sited)
    utility_1 = result[result["utility_id_eia"] == 1].set_index("sales_record_type")

    assert utility_1.loc["full_form", "total_energy_losses_mwh"] == 40.0
    assert pd.isna(utility_1.loc["customer_sited", "total_energy_losses_mwh"])
    assert result["total_energy_losses_mwh"].sum() == 50.0


def test_combine_sales_and_losses_keeps_behind_the_meter_operational_data(
    sales, short_form, operational_data
):
    """A behind-the-meter provider files the full form, so its operational data should
    be attached to its behind-the-meter record, and its retail sales should be
    checked like any other full-form utility's.
    """
    result = combine(sales, short_form, operational_data).set_index("utility_id_eia")

    assert result.loc[5, "sales_record_type"] == "behind_the_meter"
    assert result.loc[5, "sales_mwh"] == 100.0
    assert result.loc[5, "retail_sales_mwh"] == 100.0


def test_combine_sales_and_losses_warns_about_implausible_rates(
    sales, short_form, operational_data, caplog
):
    """A very high carried-forward rate should be used as reported, with a warning.

    High rates aren't capped, but they can add a lot of estimated losses for a small
    utility, so they should be visible in the logs.
    """
    with caplog.at_level(logging.WARNING):
        combine(sales, short_form, operational_data)

    # only utility 12 is outside the plausible range (blank rates aren't reported)
    assert "1 records have a loss_rate outside the range 0% to 20%" in caplog.text


def test_combine_sales_and_losses_warns_about_retail_sales_mismatch(
    sales, short_form, operational_data, caplog
):
    """A full-form utility whose retail sales differ between the sales table and the
    operational data should be reported.
    """
    is_utility_1 = operational_data["utility_id_eia"] == 1
    operational_data.loc[is_utility_1, "retail_sales_mwh"] = 600.0
    with caplog.at_level(logging.WARNING):
        combine(sales, short_form, operational_data)

    assert "Retail sales differ" in caplog.text
    assert "for 1 utilities" in caplog.text


def grid_supply(
    net_generation_mwh=9000.0,
    international_imports_mwh=200.0,
    direct_use_mwh=100.0,
    self_supplied_direct_use_mwh=60.0,
    international_exports_mwh=100.0,
):
    """Builds the grid supply table that `calculate_loss_ratios` expects.

    Args:
        net_generation_mwh (float, optional): net generation in the year.
        international_imports_mwh (float, optional): imports in the year.
        direct_use_mwh (float, optional): direct use in the year, as EIA calculates it.
        self_supplied_direct_use_mwh (float, optional): the part of direct use that
            plants generated themselves.
        international_exports_mwh (float, optional): exports in the year.

    Returns:
        pd.DataFrame: one row for 2023, with the supply to the grid and the adjusted
            supply to the grid calculated from the other values.
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE],
                "net_generation_mwh": [net_generation_mwh],
                "international_imports_mwh": [international_imports_mwh],
                "direct_use_mwh": [direct_use_mwh],
                "self_supplied_direct_use_mwh": [self_supplied_direct_use_mwh],
                "grid_supply_mwh": [
                    net_generation_mwh + international_imports_mwh - direct_use_mwh
                ],
                "adjusted_grid_supply_mwh": [
                    net_generation_mwh
                    + international_imports_mwh
                    - self_supplied_direct_use_mwh
                ],
                "international_exports_mwh": [international_exports_mwh],
            }
        )
    )


def test_check_loss_ratios_are_plausible_warns_about_blank_ratio(caplog):
    """A blank ratio should be listed in a warning, so that a problem in the input data
    doesn't go unnoticed, unless blank ratios are allowed.

    Blank ratios are allowed for short-form utilities' loss rates, since some of them
    have never reported losses.
    """
    ratios = pd.DataFrame(
        {
            "report_date": pd.to_datetime(["2023-01-01", "2024-01-01"]),
            "eia_loss_ratio": [0.06, np.nan],
        }
    )

    with caplog.at_level(logging.WARNING):
        grid_gross_loss.check_loss_ratios_are_plausible(ratios, ["eia_loss_ratio"])
    # the blank 2024 ratio is listed
    assert "1 records have a eia_loss_ratio outside the range 0% to 20% or blank" in (
        caplog.text
    )
    assert "2024-01-01" in caplog.text

    caplog.clear()
    with caplog.at_level(logging.WARNING):
        grid_gross_loss.check_loss_ratios_are_plausible(
            ratios, ["eia_loss_ratio"], allow_blank=True
        )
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

    - Plant 10, an industrial plant, generates 300 MWh, buys 250 MWh from the grid and
      reports 500 MWh of direct use, which includes the purchased electricity. EIA's
      direct use counts 300 MWh (capped at gross generation), and self-supplied direct
      use counts the 250 MWh it didn't buy.
    - Plant 11 generates 300 MWh and reports 100 MWh of direct use and no incoming
      electricity, so all of it counts in both.
    - Plant 12 reports direct use but no gross generation, so it adds nothing.
    - Plant 13 in Puerto Rico should be left out.
    - Plant 14, a battery, discharges 90 MWh and reports its 100 MWh of charging as
      both incoming electricity and direct use. EIA's direct use counts 90 MWh, but
      none of it is self-supplied.
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 5,
                "plant_id_eia": [10, 11, 12, 13, 14],
                "state": ["OH", "OH", "OH", "PR", "CA"],
                "gross_generation_mwh": [300.0, 300.0, np.nan, 100.0, 90.0],
                "incoming_electricity_mwh": [250.0, np.nan, 0.0, 0.0, 100.0],
                "direct_use_mwh": [500.0, 100.0, 20.0, 50.0, 100.0],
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
    - EIA's direct use caps each plant's direct use at its gross generation (300 +
      100 + 90).
    - Self-supplied direct use also leaves out the electricity each plant bought from
      the grid (250 + 100 + 0), so the battery's charging isn't subtracted twice. The
      adjusted supply to the grid subtracts it instead of EIA's direct use.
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
    assert result["direct_use_mwh"] == pytest.approx(490.0)
    assert result["self_supplied_direct_use_mwh"] == pytest.approx(350.0)
    assert result["international_imports_mwh"] == pytest.approx(70.0)
    assert result["international_exports_mwh"] == pytest.approx(30.0)
    # the supply to the grid uses EIA's direct use
    assert result["grid_supply_mwh"] == pytest.approx(1040.0 + 70.0 - 490.0)
    # the adjusted supply to the grid uses self-supplied direct use
    assert result["adjusted_grid_supply_mwh"] == pytest.approx(1040.0 + 70.0 - 350.0)


def test_calculate_loss_ratios(sales, short_form, operational_data, customer_sited):
    """Both national ratios and both versions of grid gross loss should be calculated
    from the utility table and the supply to the grid.

    - EIA's ratio divides reported losses (40 + 10) by all retail sales: utility 1
      (500), utility 2 (400), the behind-the-meter provider (100), the short-form
      utilities (6,500), the customer-sited plants (300), the adjustment remainders
      (200 + 50) and the energy-only adjustment (30), for 8,080 MWh.
    - The adjusted ratio adds short-form utilities' estimated losses (60 + 50 + 500 +
      40 + 0 + 0), and leaves out the sales of utility 13 (500 MWh), which has no loss
      rate, and of the behind-the-meter provider (100 MWh) and customer-sited plants
      (300 MWh), which don't travel over the grid. It adds utility 1's energy
      furnished (10 MWh) and consumed (20 MWh) without charge, which is delivered
      over the grid. Utility 2, which left its losses blank, stays in the
      denominator.
    - eGRID's grid gross loss divides reported losses by the supply to the grid: net
      generation (9,000) plus imports (200) minus direct use (100). The rest of the
      supply after retail sales, exports (100) and losses is unaccounted.
    - Grid gross loss divides the adjusted losses by the energy entering the grid: the
      adjusted supply to the grid (net generation plus imports, minus self-supplied
      direct use of 60) minus customer-sited sales (300), which is the delivered
      energy, exports, adjusted losses and adjusted unaccounted electricity.
    """
    utility_losses = combine(sales, short_form, operational_data, customer_sited)
    result = grid_gross_loss.calculate_loss_ratios(utility_losses, grid_supply()).iloc[
        0
    ]

    assert result["total_energy_losses_mwh"] == 50.0
    assert result["sales_mwh"] == 8080.0
    assert result["eia_loss_ratio"] == pytest.approx(50.0 / 8080.0)
    assert result["grid_supply_mwh"] == pytest.approx(9100.0)
    assert result["international_exports_mwh"] == 100.0
    # unaccounted is the supply minus retail sales, exports and losses
    assert result["unaccounted_mwh"] == pytest.approx(9100.0 - 8080.0 - 100.0 - 50.0)
    # eGRID's grid gross loss is losses / supply
    assert result["egrid_grid_gross_loss"] == pytest.approx(50.0 / 9100.0)
    assert result["short_form_sales_mwh"] == 6500.0
    assert result["short_form_losses_mwh"] == pytest.approx(650.0)
    assert result["short_form_sales_without_loss_rate_mwh"] == 500.0
    assert result["behind_the_meter_sales_mwh"] == 100.0
    assert result["customer_sited_sales_mwh"] == 300.0
    assert result["furnished_without_charge_mwh"] == 10.0
    assert result["consumed_by_respondent_without_charge_mwh"] == 20.0
    assert result["adjusted_losses_mwh"] == pytest.approx(50.0 + 650.0)
    assert result["delivered_energy_mwh"] == pytest.approx(
        8080.0 - 500.0 - 100.0 - 300.0 + 10.0 + 20.0
    )
    assert result["loss_ratio"] == pytest.approx(700.0 / 7210.0)
    # adjusted unaccounted is the adjusted supply, minus customer-sited sales,
    # delivered energy, exports and adjusted losses
    assert result["adjusted_unaccounted_mwh"] == pytest.approx(
        9000.0 + 200.0 - 60.0 - 300.0 - 7210.0 - 100.0 - 700.0
    )
    # grid gross loss is losses / (adjusted supply - customer-sited sales)
    assert result["grid_gross_loss"] == pytest.approx(
        700.0 / (9000.0 + 200.0 - 60.0 - 300.0)
    )


def test_calculate_loss_ratios_without_short_form_utilities(
    sales, short_form, operational_data
):
    """In a year without short-form utilities, behind-the-meter providers, separate
    customer-sited sales (for example, 2012) or energy furnished or consumed without
    charge, these totals should be zero rather than blank, so the adjusted ratio
    equals EIA's ratio.
    """
    sales = sales[sales["utility_id_eia"] != 5]
    operational_data["furnished_without_charge_mwh"] = np.nan
    operational_data["consumed_by_respondent_without_charge_mwh"] = np.nan
    utility_losses = combine(sales, short_form.iloc[0:0], operational_data)
    result = grid_gross_loss.calculate_loss_ratios(utility_losses, grid_supply()).iloc[
        0
    ]

    for column in [
        "short_form_sales_mwh",
        "short_form_losses_mwh",
        "short_form_sales_without_loss_rate_mwh",
        "behind_the_meter_sales_mwh",
        "customer_sited_sales_mwh",
        "furnished_without_charge_mwh",
        "consumed_by_respondent_without_charge_mwh",
    ]:
        assert result[column] == 0.0
    assert result["loss_ratio"] == pytest.approx(result["eia_loss_ratio"])


@pytest.mark.parametrize(
    "kind, blank_utilities",
    [
        # every short-form utility (10 to 17)
        ("short-form sales", [10, 11, 12, 13, 14, 15, 16, 17]),
        # every short-form utility with a loss rate, which leaves only utility 13
        ("short-form estimated losses", [10, 11, 12, 14, 15, 16, 17]),
        # the two customer-sited plants' utilities
        ("customer-sited sales", [1, 20]),
    ],
)
def test_calculate_loss_ratios_rejects_all_blank_sales(
    sales, short_form, operational_data, customer_sited, kind, blank_utilities
):
    """If every record of a kind of sales is blank, its total should raise an error
    rather than be filled with zero, since the total is unknown rather than zero.
    Individual blank records, such as utility 15's short-form sales, are fine (see
    `test_calculate_loss_ratios`).
    """
    short_form.loc[short_form["utility_id_eia"].isin(blank_utilities), "sales_mwh"] = (
        np.nan
    )
    customer_sited.loc[
        customer_sited["utility_id_eia"].isin(blank_utilities), "sales_mwh"
    ] = np.nan
    utility_losses = combine(sales, short_form, operational_data, customer_sited)

    with pytest.raises(ValueError, match=f"Every record of {kind} is blank"):
        grid_gross_loss.calculate_loss_ratios(utility_losses, grid_supply())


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

    def load_pudl_table(table_name, columns, **kwargs):
        calls.append(table_name)
        if table_name == "out_eia923__monthly_generation_fuel_combined":
            raise StopCalculation
        # an empty table with the requested columns
        return apply_dtypes(pd.DataFrame(columns=columns))

    monkeypatch.setattr(grid_gross_loss.load_data, "load_pudl_table", load_pudl_table)
    # the EIA-861 tables are combined before the supply is loaded
    monkeypatch.setattr(
        grid_gross_loss.download_data, "download_raw_eia861", lambda year: None
    )
    monkeypatch.setattr(
        grid_gross_loss.load_data,
        "load_raw_eia861_customer_sited_sales",
        lambda year: pd.DataFrame(),
    )
    for function in [
        "reconcile_adjustment_sales",
        "calculate_most_recent_loss_rates",
        "combine_sales_and_losses",
    ]:
        monkeypatch.setattr(
            grid_gross_loss, function, lambda *args, **kwargs: pd.DataFrame()
        )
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
