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
      columns blank. Its total sources (570 MWh) are the sum of these.
    - Utility 2 (a retail marketer) reports 400 MWh of retail sales and leaves its
      losses blank.
    - Utility 4 (a wholesale marketer with no retail sales) reports 10 MWh of losses,
      on 1,000 MWh of total sources.
    - Utility 5 (a behind-the-meter provider) reports 100 MWh of retail sales and
      leaves its losses blank.

    The short-form utilities (10 to 17) filed the full form in earlier years. Their
    loss rates below are their losses divided by their retail sales, and their total
    sources are their retail sales plus their losses, except for utility 12:
    - Utility 10 reported a 6% loss rate in 2011 and left its losses blank in 2019.
    - Utility 11 reported 8% in 2011 and 5% in 2019.
    - Utility 12 reported 50% in 2019, but sold most of its 1,000 MWh of total sources
      for resale, so its losses are only 5% of its sources.
    - Utility 13 never filed the full form.
    - Utility 14 reported 4% in 2019.
    - Utility 15 reported 5% in 2019.
    - Utility 16 reported 3% in 2011 and negative losses in 2019.
    - Utility 17 reported 5% in 2011 and zero losses in 2019.
    """
    records = [
        (1, "2023-01-01", 500.0, 40.0, 570.0),
        (2, "2023-01-01", 400.0, np.nan, 400.0),
        (4, "2023-01-01", np.nan, 10.0, 1000.0),
        (5, "2023-01-01", 100.0, np.nan, 100.0),
        (10, "2011-01-01", 100.0, 6.0, 106.0),
        (10, "2019-01-01", 100.0, np.nan, 100.0),
        (11, "2011-01-01", 100.0, 8.0, 108.0),
        (11, "2019-01-01", 100.0, 5.0, 105.0),
        (12, "2019-01-01", 100.0, 50.0, 1000.0),
        (14, "2019-01-01", 100.0, 4.0, 104.0),
        (15, "2019-01-01", 100.0, 5.0, 105.0),
        (16, "2011-01-01", 100.0, 3.0, 103.0),
        (16, "2019-01-01", 100.0, -2.0, 98.0),
        (17, "2011-01-01", 100.0, 5.0, 105.0),
        (17, "2019-01-01", 100.0, 0.0, 100.0),
    ]
    operational_data = pd.DataFrame(
        records,
        columns=[
            "utility_id_eia",
            "report_date",
            "retail_sales_mwh",
            "total_energy_losses_mwh",
            "total_sources_mwh",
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


def test_withheld_utility_records_are_summed(sales, short_form, operational_data):
    """Withheld utilities (88888) can have one operational data record for each NERC
    interconnection, and these should be summed wherever one record per utility is
    needed.

    The records stay separate in the operational data (so they can be mapped to
    interconnections later), but the loss rate and the combined sales and losses table
    should each have one record for utility 88888.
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
    assert loss_rates.loc[88888, "sales_loss_rate"] == pytest.approx(5.0 / 300.0)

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
    """Each utility's loss rates should come from its most recent year with reported
    losses.

    - Years with blank losses are skipped, so utility 10 uses its 2011 rate.
    - The most recent year is used when there are several, so utility 11 uses 2019.
    - Reported zero losses are a real 0% rate, so utility 17 uses its 2019 rate.
    - Negative losses are clipped to zero, so utility 16 gets a 0% rate in 2019.
    - Utility 13 never reported losses, so it has no rate.
    - The supply loss rate comes from the same year as the sales loss rate, and is
      lower for a utility that sells most of its sources for resale (utility 12).
    """
    result = grid_gross_loss.calculate_most_recent_loss_rates(operational_data)
    result = result.set_index("utility_id_eia")

    assert result.loc[10, "full_form_report_year"] == 2011
    assert result.loc[10, "sales_loss_rate"] == pytest.approx(0.06)
    assert result.loc[11, "full_form_report_year"] == 2019
    assert result.loc[11, "sales_loss_rate"] == pytest.approx(0.05)
    assert result.loc[14, "full_form_report_year"] == 2019
    assert result.loc[14, "sales_loss_rate"] == pytest.approx(0.04)
    assert result.loc[17, "full_form_report_year"] == 2019
    assert result.loc[17, "sales_loss_rate"] == 0.0
    assert result.loc[16, "full_form_report_year"] == 2019
    assert result.loc[16, "sales_loss_rate"] == 0.0
    assert result.loc[16, "supply_loss_rate"] == 0.0
    assert 13 not in result.index
    # the supply loss rate divides the same losses by total sources
    assert result.loc[11, "supply_loss_rate"] == pytest.approx(5.0 / 105.0)
    assert result.loc[12, "sales_loss_rate"] == pytest.approx(0.5)
    assert result.loc[12, "supply_loss_rate"] == pytest.approx(0.05)
    # utility 1's rate comes from the data year
    assert result.loc[1, "full_form_report_year"] == 2023
    assert result.loc[1, "sales_loss_rate"] == pytest.approx(0.08)
    assert result.loc[1, "supply_loss_rate"] == pytest.approx(40.0 / 570.0)


def test_calculate_loss_rates(operational_data):
    """Each utility's losses should be divided by its retail sales and by its total
    sources in each year, with a blank rate when the denominator isn't positive.

    Unlike `calculate_most_recent_loss_rates`, every year is kept and negative losses
    aren't clipped, so that the checks of full-form utilities see the losses as
    reported.
    """
    result = grid_gross_loss.calculate_loss_rates(operational_data)
    result = result.set_index(["utility_id_eia", "report_date"])

    utility_1 = result.loc[(1, REPORT_DATE)]
    assert utility_1["sales_loss_rate"] == pytest.approx(40.0 / 500.0)
    assert utility_1["supply_loss_rate"] == pytest.approx(40.0 / 570.0)
    # utility 4 has no retail sales, so only its supply loss rate has a value
    utility_4 = result.loc[(4, REPORT_DATE)]
    assert pd.isna(utility_4["sales_loss_rate"])
    assert utility_4["supply_loss_rate"] == pytest.approx(0.01)
    # utility 16's negative losses in 2019 are kept
    utility_16 = result.loc[(16, pd.Timestamp("2019-01-01"))]
    assert utility_16["supply_loss_rate"] == pytest.approx(-2.0 / 98.0)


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
    assert pd.isna(result.loc[13, "sales_loss_rate"])
    assert pd.isna(result.loc[13, "estimated_losses_mwh"])
    assert pd.isna(result.loc[15, "estimated_losses_mwh"])
    # full-form utilities use their reported losses, not a rate
    assert result.loc[1, "total_energy_losses_mwh"] == 40.0
    assert pd.isna(result.loc[1, "sales_loss_rate"])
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


def test_combine_sales_and_losses_warns_about_implausible_short_form_rates(
    sales, short_form, operational_data, caplog
):
    """A short-form utility whose losses were an implausible share of its total sources
    should be reported in a warning, but its rate should still be used.

    High rates aren't capped, but they can add a lot of estimated losses for a small
    utility, so they should be visible in the logs. Rates are checked against total
    sources rather than retail sales, so that a utility that sells most of its sources
    for resale isn't reported: utility 12's losses are 50% of its retail sales, but
    only 5% of its sources.
    """
    with caplog.at_level(logging.WARNING):
        combine(sales, short_form, operational_data)
    # no short-form utility is reported
    assert "short-form utilities have a supply_loss_rate" not in caplog.text

    # utility 12's losses become a third of its sources
    is_utility_12 = operational_data["utility_id_eia"] == 12
    operational_data.loc[is_utility_12, "total_sources_mwh"] = 150.0
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        result = combine(sales, short_form, operational_data)
    assert (
        "1 short-form utilities have a supply_loss_rate outside the range 0% to 20%"
        in caplog.text
    )
    # the rate is still used to estimate utility 12's losses
    utility_12 = result[result["utility_id_eia"] == 12].iloc[0]
    assert utility_12["estimated_losses_mwh"] == pytest.approx(
        utility_12["sales_mwh"] * 0.5
    )


def test_combine_sales_and_losses_warns_about_implausible_full_form_losses(
    sales, short_form, operational_data, caplog
):
    """A full-form utility whose reported losses are an implausible share of its total
    sources should be reported in a warning, so that reporting errors in the losses
    that go into grid gross loss are visible.
    """
    with caplog.at_level(logging.WARNING):
        combine(sales, short_form, operational_data)
    # no full-form utility is reported (utility 1's losses are 7% of its sources)
    assert "full-form utilities have a supply_loss_rate" not in caplog.text

    # utility 1's 40 MWh of losses become 40% of its sources
    is_utility_1 = operational_data["utility_id_eia"] == 1
    operational_data.loc[is_utility_1, "total_sources_mwh"] = 100.0
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        combine(sales, short_form, operational_data)
    assert (
        "1 full-form utilities have a supply_loss_rate outside the range 0% to 20%"
        in caplog.text
    )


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
    self_supplied_direct_use_mwh=60.0,
    international_exports_mwh=100.0,
    interregional_imports_mwh=0.0,
    interregional_exports_mwh=0.0,
    interconnection="eastern",
):
    """Builds the grid supply table that `calculate_interconnection_totals` expects.

    Args:
        net_generation_mwh (float, optional): net generation in the year.
        international_imports_mwh (float, optional): imports in the year.
        self_supplied_direct_use_mwh (float, optional): the part of direct use that
            plants generated themselves.
        international_exports_mwh (float, optional): exports in the year.
        interregional_imports_mwh (float, optional): imports from other
            interconnections in the year, which are zero nationally.
        interregional_exports_mwh (float, optional): exports to other
            interconnections in the year, which are zero nationally.
        interconnection (str, optional): the interconnection.

    Returns:
        pd.DataFrame: one row for 2023, with the components of the supply to the grid.
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE],
                "interconnection": [interconnection],
                "net_generation_mwh": [net_generation_mwh],
                "international_imports_mwh": [international_imports_mwh],
                "interregional_imports_mwh": [interregional_imports_mwh],
                "self_supplied_direct_use_mwh": [self_supplied_direct_use_mwh],
                "international_exports_mwh": [international_exports_mwh],
                "interregional_exports_mwh": [interregional_exports_mwh],
            }
        )
    )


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

    EIA's direct use is tested in `test_egrid_comparison.py`.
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
    """The components of the supply to the grid (net generation, imports and
    self-supplied direct use) should be calculated from the plants' data.

    - Net generation adds EIA's state-level estimate to the plants' monthly net
      generation, summed over the year (400 + 600 − 10 + 50), as EIA's State
      Electricity Profiles do.
    - Self-supplied direct use leaves out the electricity each plant bought from the
      grid, and is capped at its gross generation (250 + 100 + 0), so the battery's
      charging isn't subtracted twice.
    - Records without a state, or in Puerto Rico, are left out.
    """
    eastern = "eastern"
    trade = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE],
                "interconnection": [eastern],
                "international_exports_mwh": [30.0],
                "international_imports_mwh": [70.0],
                "interregional_imports_mwh": [0.0],
                "interregional_exports_mwh": [0.0],
            }
        )
    )
    result = grid_gross_loss.calculate_grid_supply(
        generation_fuel.assign(interconnection=eastern),
        state_fuel_increments.assign(interconnection=eastern),
        source_and_disposition.assign(interconnection=eastern),
        trade,
    ).iloc[0]

    assert result["report_date"] == REPORT_DATE
    assert result["interconnection"] == eastern
    assert result["net_generation_mwh"] == pytest.approx(1040.0)
    assert result["self_supplied_direct_use_mwh"] == pytest.approx(350.0)
    assert result["international_imports_mwh"] == pytest.approx(70.0)
    assert result["international_exports_mwh"] == pytest.approx(30.0)
    assert result["interregional_imports_mwh"] == 0.0
    assert result["interregional_exports_mwh"] == 0.0


def calculate_grid_gross_loss_from_totals(
    utility_losses: pd.DataFrame, supply: pd.DataFrame
) -> pd.Series:
    """Calculates grid gross loss for the only interconnection in the utility and
    supply tables.

    Args:
        utility_losses (pd.DataFrame): the utility table, with an `interconnection`
            column.
        supply (pd.DataFrame): output of `grid_supply`.

    Returns:
        pd.Series: the interconnection's row of
            `calculate_grid_gross_loss_from_totals`, with its name in `region`.
    """
    totals = grid_gross_loss.calculate_interconnection_totals(utility_losses, supply)
    totals = totals.rename(columns={"interconnection": "region"})
    return grid_gross_loss.calculate_grid_gross_loss_from_totals(totals).iloc[0]


def test_calculate_grid_gross_loss_from_totals(
    sales, short_form, operational_data, customer_sited
):
    """The supply to the grid, losses, delivered energy, unaccounted electricity and
    grid gross loss should be calculated from the utility table and the supply to the
    grid.

    - Reported losses are 40 + 10, and retail sales are utility 1 (500), utility 2
      (400), the behind-the-meter provider (100), the short-form utilities (6,500), the
      customer-sited plants (300), the adjustment remainders (200 + 50) and the
      energy-only adjustment (30), for 8,080 MWh.
    - Losses add short-form utilities' estimated losses (60 + 50 + 500 + 40 + 0 + 0) to
      reported losses.
    - Delivered energy leaves out the sales of utility 13 (500 MWh), which has no loss
      rate, and of the behind-the-meter provider (100 MWh) and customer-sited plants
      (300 MWh), which don't travel over the grid. It adds utility 1's energy furnished
      (10 MWh) and consumed (20 MWh) without charge, which is delivered over the grid.
      Utility 2, which left its losses blank, is still included.
    - Grid gross loss divides the losses by the energy entering the grid: the supply to
      the grid (net generation plus imports, minus self-supplied direct use of 60)
      minus customer-sited sales (300), which is the delivered energy, exports, losses
      and unaccounted electricity.
    """
    utility_losses = combine(sales, short_form, operational_data, customer_sited)
    utility_losses["interconnection"] = "eastern"
    result = calculate_grid_gross_loss_from_totals(utility_losses, grid_supply())

    assert result["total_energy_losses_mwh"] == 50.0
    assert result["sales_mwh"] == 8080.0
    # the supply subtracts self-supplied direct use
    assert result["grid_supply_mwh"] == pytest.approx(9140.0)
    assert result["international_exports_mwh"] == 100.0
    assert result["short_form_sales_mwh"] == 6500.0
    assert result["short_form_losses_mwh"] == pytest.approx(650.0)
    assert result["short_form_sales_without_loss_rate_mwh"] == 500.0
    assert result["behind_the_meter_sales_mwh"] == 100.0
    assert result["customer_sited_sales_mwh"] == 300.0
    assert result["furnished_without_charge_mwh"] == 10.0
    assert result["consumed_by_respondent_without_charge_mwh"] == 20.0
    assert result["losses_mwh"] == pytest.approx(50.0 + 650.0)
    assert result["delivered_energy_mwh"] == pytest.approx(
        8080.0 - 500.0 - 100.0 - 300.0 + 10.0 + 20.0
    )
    # unaccounted is the supply, minus customer-sited sales, delivered energy, exports
    # and losses
    assert result["unaccounted_mwh"] == pytest.approx(
        9000.0 + 200.0 - 60.0 - 300.0 - 7210.0 - 100.0 - 700.0
    )
    # grid gross loss is losses / (supply - customer-sited sales)
    assert result["grid_gross_loss"] == pytest.approx(
        700.0 / (9000.0 + 200.0 - 60.0 - 300.0)
    )
    # which is the same as dividing by the disposition, as eGRID frames it
    disposition = (
        result["delivered_energy_mwh"]
        + result["international_exports_mwh"]
        + result["interregional_exports_mwh"]
        + result["losses_mwh"]
        + result["unaccounted_mwh"]
    )
    assert result["grid_gross_loss"] == pytest.approx(
        result["losses_mwh"] / disposition
    )


def test_calculate_grid_gross_loss_from_totals_without_short_form_utilities(
    sales, short_form, operational_data
):
    """In a year without short-form utilities, behind-the-meter providers, separate
    customer-sited sales (for example, 2012) or energy furnished or consumed without
    charge, these totals should be zero rather than blank, so losses are the reported
    losses and delivered energy is retail sales.
    """
    sales = sales[sales["utility_id_eia"] != 5]
    operational_data["furnished_without_charge_mwh"] = np.nan
    operational_data["consumed_by_respondent_without_charge_mwh"] = np.nan
    utility_losses = combine(sales, short_form.iloc[0:0], operational_data)
    utility_losses["interconnection"] = "eastern"
    result = calculate_grid_gross_loss_from_totals(utility_losses, grid_supply())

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
    assert result["losses_mwh"] == result["total_energy_losses_mwh"]
    assert result["delivered_energy_mwh"] == result["sales_mwh"]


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
def test_calculate_interconnection_totals_rejects_all_blank_sales(
    sales, short_form, operational_data, customer_sited, kind, blank_utilities
):
    """If every record of a kind of sales is blank, its total should raise an error
    rather than be filled with zero, since the total is unknown rather than zero.
    Individual blank records, such as utility 15's short-form sales, are fine (see
    `test_calculate_grid_gross_loss_from_totals`).
    """
    short_form.loc[short_form["utility_id_eia"].isin(blank_utilities), "sales_mwh"] = (
        np.nan
    )
    customer_sited.loc[
        customer_sited["utility_id_eia"].isin(blank_utilities), "sales_mwh"
    ] = np.nan
    utility_losses = combine(sales, short_form, operational_data, customer_sited)
    utility_losses["interconnection"] = "eastern"

    with pytest.raises(ValueError, match=f"Every record of {kind} is blank"):
        grid_gross_loss.calculate_interconnection_totals(utility_losses, grid_supply())


def test_calculate_grid_gross_loss_rejects_early_years():
    """Years before 2016 should be rejected before any data is loaded, because EIA's
    Electric Power Monthly only has annual international trade totals from 2016.
    """
    with pytest.raises(UserWarning):
        grid_gross_loss.calculate_grid_gross_loss(2015, pd.DataFrame(), pd.DataFrame())


def test_calculate_grid_supply_by_interconnection(
    generation_fuel, source_and_disposition
):
    """The components of the supply should be calculated for each interconnection.

    Plant 1 (1,000 MWh) and plant 10 (an industrial plant with 250 MWh of
    self-supplied direct use) are in the Eastern interconnection, and
    plant 2 (−10 MWh) is in the Western interconnection, which has no plants that
    report direct use and no international trade. Those blanks should be zeros, so
    that the Western supply isn't blank.
    """
    generation_fuel["interconnection"] = np.where(
        generation_fuel["plant_id_eia"] == 1, "eastern", "western"
    )
    source_and_disposition = source_and_disposition[
        source_and_disposition["plant_id_eia"] == 10
    ].copy()
    source_and_disposition["interconnection"] = "eastern"
    state_fuel_increments = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE],
                "state": ["MN"],
                "interconnection": ["eastern"],
                "net_generation_mwh": [50.0],
            }
        )
    )
    trade = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 2,
                "interconnection": ["eastern", "western"],
                "international_imports_mwh": [70.0, np.nan],
                "interregional_imports_mwh": [20.0, np.nan],
                "international_exports_mwh": [np.nan, np.nan],
                "interregional_exports_mwh": [np.nan, 20.0],
            }
        )
    )
    result = grid_gross_loss.calculate_grid_supply(
        generation_fuel, state_fuel_increments, source_and_disposition, trade
    ).set_index("interconnection")

    eastern = result.loc["eastern"]
    assert eastern["net_generation_mwh"] == pytest.approx(1050.0)
    assert eastern["interregional_imports_mwh"] == pytest.approx(20.0)
    assert eastern["self_supplied_direct_use_mwh"] == pytest.approx(250.0)
    western = result.loc["western"]
    # no direct use or international trade in the Western interconnection is zero
    for column in [
        "international_imports_mwh",
        "interregional_imports_mwh",
        "self_supplied_direct_use_mwh",
        "international_exports_mwh",
    ]:
        assert western[column] == 0.0
    assert western["interregional_exports_mwh"] == 20.0
    assert western["net_generation_mwh"] == pytest.approx(-10.0)


def test_calculate_grid_gross_loss_from_totals_by_interconnection(
    sales, short_form, operational_data
):
    """For an interconnection, imports from other interconnections should be part of its
    supply, and exports to other interconnections should be part of the disposition, so
    they're subtracted from unaccounted electricity.

    All of the utilities are in the Eastern interconnection, which imports 50 MWh from
    other interconnections and exports 40 MWh to them.
    """
    utility_losses = combine(sales, short_form, operational_data)
    utility_losses["interconnection"] = "eastern"
    supply = grid_supply(
        interregional_imports_mwh=50.0,
        interregional_exports_mwh=40.0,
        interconnection="eastern",
    )
    result = calculate_grid_gross_loss_from_totals(utility_losses, supply)

    assert result["region"] == "eastern"
    supply = 9000.0 + 200.0 + 50.0 - 60.0
    assert result["grid_supply_mwh"] == pytest.approx(supply)
    # unaccounted electricity subtracts exports to other interconnections too
    assert result["unaccounted_mwh"] == pytest.approx(
        supply - result["delivered_energy_mwh"] - 100.0 - 40.0 - result["losses_mwh"]
    )
    # the denominator is still the supply (with imports from other interconnections)
    assert result["grid_gross_loss"] == pytest.approx(result["losses_mwh"] / supply)


def test_aggregate_interconnections_to_national(sales, short_form, operational_data):
    """The national values should be the sum of the interconnections' values, with the
    flows between interconnections left out, and national grid gross loss should be
    calculated from those sums rather than from the interconnections' grid gross loss.

    The same utilities are in the Eastern and Western interconnections. The Western
    interconnection has less net generation (5,000 MWh) and exports 40 MWh to the
    Eastern interconnection. A third copy of the Eastern values has no interconnection,
    like records that couldn't be placed, and should still be counted nationally.
    - Every value is summed, so national sales are three times the Eastern sales.
    - The flow between interconnections is within the U.S., so it's zero nationally, and
      the national supply is the interconnections' supply minus the 40 MWh that one
      interconnection imports from the other.
    - Unaccounted electricity balances the supply and disposition, so the national value
      is the sum of the interconnections' values: the flow is one interconnection's
      import and the other interconnection's export, which cancel out.
    """
    utility_losses = combine(sales, short_form, operational_data)
    eastern = grid_gross_loss.calculate_interconnection_totals(
        utility_losses.assign(interconnection="eastern"),
        grid_supply(interconnection="eastern", interregional_imports_mwh=40.0),
    )
    western = grid_gross_loss.calculate_interconnection_totals(
        utility_losses.assign(interconnection="western"),
        grid_supply(
            interconnection="western",
            net_generation_mwh=5000.0,
            interregional_exports_mwh=40.0,
        ),
    )
    unplaced = apply_dtypes(
        eastern.assign(interconnection=pd.NA, interregional_imports_mwh=0.0)
    )
    interconnection_totals = pd.concat([eastern, western, unplaced], ignore_index=True)
    interconnections = grid_gross_loss.calculate_grid_gross_loss_from_totals(
        interconnection_totals.rename(columns={"interconnection": "region"})
    )

    national_totals = grid_gross_loss.aggregate_interconnections_to_national(
        interconnection_totals
    )
    national = grid_gross_loss.calculate_grid_gross_loss_from_totals(national_totals)

    assert len(national) == 1
    result = national.iloc[0]
    assert result["region"] == grid_gross_loss.NATIONAL_REGION
    # every value is summed, including the records without an interconnection
    assert result["sales_mwh"] == pytest.approx(3 * eastern["sales_mwh"].iloc[0])
    assert result["net_generation_mwh"] == pytest.approx(9000.0 + 5000.0 + 9000.0)
    # the flow between interconnections is left out nationally
    assert result["interregional_imports_mwh"] == 0.0
    assert result["interregional_exports_mwh"] == 0.0
    national_supply = interconnections["grid_supply_mwh"].sum() - 40.0
    assert result["grid_supply_mwh"] == pytest.approx(national_supply)
    # unaccounted electricity adds up, since the flow cancels out
    assert result["unaccounted_mwh"] == pytest.approx(
        interconnections["unaccounted_mwh"].sum()
    )
    # grid gross loss is calculated from the national totals
    assert result["grid_gross_loss"] == pytest.approx(
        interconnections["losses_mwh"].sum()
        / (national_supply - interconnections["customer_sited_sales_mwh"].sum())
    )


@pytest.fixture
def utility_interconnection():
    """The grids of a few Alaska and Hawaii utilities: Chugach Electric (3522) on the
    Railbelt, Alaska Energy Authority (42889) on the Railbelt, and Maui Electric (11843)
    on Maui. Chugach is listed under two spellings of its name, as in the reference
    table, so a utility listed more than once must not duplicate records.
    """
    return apply_dtypes(
        pd.DataFrame(
            {
                "utility_id_eia": [3522, 3522, 42889, 11843],
                "utility_name_eia": [
                    "Chugach Electric Assn Inc",
                    "Chugach Electric Association",
                    "Alaska Energy Authority",
                    "Maui Electric Co Ltd",
                ],
                "state": ["AK", "AK", "AK", "HI"],
                "interconnection": [
                    "alaska_railbelt",
                    "alaska_railbelt",
                    "alaska_railbelt",
                    "maui",
                ],
            }
        )
    )


def test_assign_interconnection_by_ba(utility_interconnection):
    """Each sales record should get the interconnection of its BA, or, in Alaska and
    Hawaii, of its utility.

    - Records in MISO and CISO get the Eastern and Western interconnections.
    - A record whose BA isn't known (outside Alaska and Hawaii) stays blank, to be
      split by its state's sales later.
    - In Hawaii, a behind-the-meter provider in HECO's BA gets Oahu from the BA, Maui
      Electric's sales without a BA get Maui from the utility, and another utility
      without a BA stays blank.
    - In Alaska, the utility is always used: Chugach's sales without a BA are on the
      Railbelt, and a small utility on an isolated grid that reports a Railbelt BA
      (as the City of Larsen Bay, on Kodiak Island, does) is on an isolated grid.
    """
    records = [
        (1, "MN", "MISO"),
        (2, "CA", "CISO"),
        (3, "TX", "UNK"),
        (57313, "HI", "HECO"),
        (11843, "HI", "UNK"),
        (59647, "HI", "UNK"),
        (3522, "AK", "UNK"),
        (10716, "AK", "AMPL"),
    ]
    reconciled_sales = apply_dtypes(
        pd.DataFrame(
            records,
            columns=["utility_id_eia", "state", "balancing_authority_code_eia"],
        )
    )

    result = grid_gross_loss.assign_interconnection(
        reconciled_sales, utility_interconnection, "balancing_authority_code_eia"
    ).set_index("utility_id_eia")["interconnection"]

    assert result[1] == "eastern"
    assert result[2] == "western"
    assert pd.isna(result[3])
    assert result[57313] == "oahu"
    assert result[11843] == "maui"
    assert pd.isna(result[59647])
    assert result[3522] == "alaska_railbelt"
    assert result[10716] == "alaska_isolated"


def test_assign_interconnection_by_nerc_region(utility_interconnection):
    """Entities without sales should get the interconnection of their NERC region, or,
    in Alaska and Hawaii (which have no NERC region), of the utility.

    - An entity in MRO is in the Eastern interconnection, and one in WECC is in the
      Western interconnection.
    - An entity with an unknown NERC region stays blank, to be split by its state's
      sales later.
    - Alaska Energy Authority is on the Railbelt, and an Alaska entity that isn't in
      the utility table is on an isolated grid.
    """
    records = [
        (4, "MN", "MRO"),
        (6, "SD", "WECC"),
        (7, "SD", "UNK"),
        (42889, "AK", "ASCC"),
        (99, "AK", "ASCC"),
    ]
    operational_data = apply_dtypes(
        pd.DataFrame(records, columns=["utility_id_eia", "state", "nerc_region"])
    )

    result = grid_gross_loss.assign_interconnection(
        operational_data, utility_interconnection, "nerc_region"
    ).set_index("utility_id_eia")["interconnection"]

    assert result[4] == "eastern"
    assert result[6] == "western"
    assert pd.isna(result[7])
    assert result[42889] == "alaska_railbelt"
    assert result[99] == "alaska_isolated"


def test_assign_interconnection_rejects_other_locations(utility_interconnection):
    """Only BAs and NERC regions can place EIA-861 records in an interconnection."""
    records = pd.DataFrame({"utility_id_eia": [1], "state": ["MN"]})
    with pytest.raises(ValueError, match="location_column"):
        grid_gross_loss.assign_interconnection(
            records, utility_interconnection, "state"
        )


def test_calculate_interconnection_shares():
    """Each key's shares should be its values in each interconnection divided by its
    total, with negative values counted as zero, and a key whose values are all blank
    should have no shares.

    Key A has 300 MWh in the Eastern interconnection, 100 MWh in the Western
    interconnection and −50 MWh in ERCOT. Key B's only value is blank.
    """
    df = pd.DataFrame(
        {
            "key": ["A", "A", "A", "A", "B"],
            "interconnection": ["eastern", "eastern", "western", "ercot", "eastern"],
            "value": [200.0, 100.0, 100.0, -50.0, np.nan],
        }
    )
    shares = grid_gross_loss.calculate_interconnection_shares(df, ["key"], "value")
    shares = shares.set_index(["key", "interconnection"])["interconnection_share"]

    assert shares[("A", "eastern")] == pytest.approx(0.75)
    assert shares[("A", "western")] == pytest.approx(0.25)
    # negative values count as zero
    assert shares[("A", "ercot")] == 0.0
    # a key without any values has no shares
    assert "B" not in shares.index.get_level_values("key")


def test_split_by_interconnection_shares(caplog):
    """Records without an interconnection should be split by the shares for their key,
    records whose key has no shares should keep a blank interconnection (and be logged),
    and records that already have an interconnection should be unchanged.

    SD is split 75/25 between the Eastern and Western interconnections, and ND has no
    shares.
    """
    df = pd.DataFrame(
        {
            "state": ["SD", "SD", "ND", "MN"],
            "fuel": ["NG", "WND", "NG", "NG"],
            "interconnection": [pd.NA, pd.NA, pd.NA, "eastern"],
            "mwh": [40.0, 20.0, 10.0, 5.0],
        }
    )
    state_shares = pd.DataFrame(
        {
            "state": ["SD", "SD"],
            "interconnection": ["eastern", "western"],
            "interconnection_share": [0.75, 0.25],
        }
    )
    with caplog.at_level(logging.WARNING):
        result = grid_gross_loss.split_by_interconnection_shares(
            df, state_shares, ["state"], ["mwh"]
        )
    result = result.set_index(["state", "fuel", "interconnection"], drop=False)["mwh"]

    assert result[("SD", "NG", "eastern")] == pytest.approx(30.0)
    assert result[("SD", "NG", "western")] == pytest.approx(10.0)
    assert result[("SD", "WND", "eastern")] == pytest.approx(15.0)
    assert result[("SD", "WND", "western")] == pytest.approx(5.0)
    # records that already have an interconnection are unchanged
    assert result[("MN", "NG", "eastern")] == 5.0
    # ND has no shares, so it keeps its value without an interconnection
    north_dakota = result.xs("ND", level="state")
    assert len(north_dakota) == 1
    assert north_dakota.iloc[0] == 10.0
    assert "couldn't be placed in an interconnection" in caplog.text


def test_allocate_utility_losses_to_interconnections(utility_interconnection):
    """Each utility's sales and losses should be split among interconnections by its
    sales, entities without sales should be placed by their NERC region, and no total
    should change.

    South Dakota is split between the Eastern (SWPP) and Western (WACM)
    interconnections, and Minnesota is in the Eastern interconnection.
    - Utility 1 sells 300 MWh in SWPP and 100 MWh in WACM, so its losses (40 MWh)
      and energy furnished without charge (4 MWh) are split 75/25.
    - EIA's adjustment remainder (99999) is −10 MWh in SWPP, 50 MWh in SD without a
      known BA, and 20 MWh in MN. The 50 MWh is split by SD's sales (290 MWh
      Eastern, 100 MWh Western), and the remainder's sales in each interconnection
      are used directly, including the negative sales.
    - Utility 4 has no sales and is in MRO, so its 10 MWh of losses are Eastern.
    - Utility 6 has no sales and is in SD, which is split between interconnections,
      but its NERC region (WECC) is Western.
    - Utility 7 has no sales and is in SD with an unknown NERC region, so its 6 MWh of
      losses are split by SD's sales.
    - Utility 8 has no sales and two records in the operational data, one in WECC and
      one in MRO (as withheld utilities do), so its 12 MWh of losses are split evenly.
    - Alaska Energy Authority (42889) has no sales and is on the Railbelt.
    - Short-form utility 15 left its sales blank, so it has nothing to place.
    """
    sales_records = [
        (1, "full_form", "SD", "SWPP", 300.0),
        (1, "full_form", "SD", "WACM", 100.0),
        (99999, "bundled_adjustment_remainder", "SD", "SWPP", -10.0),
        (99999, "bundled_adjustment_remainder", "SD", "UNK", 50.0),
        (99999, "bundled_adjustment_remainder", "MN", "MISO", 20.0),
        (15, "short_form", "MN", "MISO", np.nan),
    ]
    reconciled_sales = pd.DataFrame(
        sales_records,
        columns=[
            "utility_id_eia",
            "sales_record_type",
            "state",
            "balancing_authority_code_eia",
            "sales_mwh",
        ],
    )
    reconciled_sales["report_date"] = REPORT_DATE
    reconciled_sales["service_type"] = "bundled"
    reconciled_sales = apply_dtypes(reconciled_sales)

    loss_records = [
        (1, "full_form", 400.0, 400.0, 4.0, 40.0, np.nan),
        (99999, "bundled_adjustment_remainder", 60.0, np.nan, np.nan, np.nan, np.nan),
        (4, "full_form", np.nan, np.nan, np.nan, 10.0, np.nan),
        (6, "full_form", np.nan, np.nan, np.nan, 8.0, np.nan),
        (7, "full_form", np.nan, np.nan, np.nan, 6.0, np.nan),
        (8, "full_form", np.nan, np.nan, np.nan, 12.0, np.nan),
        (42889, "full_form", np.nan, np.nan, np.nan, 2.0, np.nan),
        (15, "short_form", np.nan, np.nan, np.nan, np.nan, np.nan),
    ]
    utility_losses = pd.DataFrame(
        loss_records,
        columns=[
            "utility_id_eia",
            "sales_record_type",
            "sales_mwh",
            "retail_sales_mwh",
            "furnished_without_charge_mwh",
            "total_energy_losses_mwh",
            "estimated_losses_mwh",
        ],
    )
    utility_losses["report_date"] = REPORT_DATE
    utility_losses["consumed_by_respondent_without_charge_mwh"] = np.nan
    utility_losses["full_form_report_year"] = pd.NA
    utility_losses["sales_loss_rate"] = np.nan
    utility_losses = apply_dtypes(utility_losses)

    operational_data = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 7,
                "utility_id_eia": [1, 4, 6, 7, 8, 8, 42889],
                "state": ["SD", "MN", "SD", "SD", "SD", "SD", "AK"],
                "nerc_region": ["MRO", "MRO", "WECC", "UNK", "WECC", "MRO", "ASCC"],
            }
        )
    )

    result = grid_gross_loss.allocate_utility_losses_to_interconnections(
        utility_losses, reconciled_sales, operational_data, utility_interconnection
    )
    values = result.set_index(["utility_id_eia", "interconnection"])

    # utility 1's operational data is split by its sales
    assert values.loc[(1, "eastern"), "sales_mwh"] == 300.0
    assert values.loc[(1, "western"), "sales_mwh"] == 100.0
    assert values.loc[(1, "eastern"), "total_energy_losses_mwh"] == pytest.approx(30.0)
    assert values.loc[(1, "western"), "total_energy_losses_mwh"] == pytest.approx(10.0)
    assert values.loc[(1, "western"), "furnished_without_charge_mwh"] == pytest.approx(
        1.0
    )
    # the adjustment remainder's sales without a BA are split by SD's sales, and its
    # sales in each interconnection keep their sign
    south_dakota_eastern = 290.0 / 390.0
    assert values.loc[(99999, "eastern"), "sales_mwh"] == pytest.approx(
        -10.0 + 50.0 * south_dakota_eastern + 20.0
    )
    assert values.loc[(99999, "western"), "sales_mwh"] == pytest.approx(
        50.0 * (1 - south_dakota_eastern)
    )
    # entities without sales are placed by NERC region, then by state sales
    assert values.loc[(4, "eastern"), "total_energy_losses_mwh"] == 10.0
    assert values.loc[(6, "western"), "total_energy_losses_mwh"] == 8.0
    assert values.loc[(7, "eastern"), "total_energy_losses_mwh"] == pytest.approx(
        6.0 * south_dakota_eastern
    )
    assert values.loc[(8, "eastern"), "total_energy_losses_mwh"] == pytest.approx(6.0)
    assert values.loc[(8, "western"), "total_energy_losses_mwh"] == pytest.approx(6.0)
    assert values.loc[(42889, "alaska_railbelt"), "total_energy_losses_mwh"] == 2.0
    # a record without any values is left out
    assert 15 not in result["utility_id_eia"].to_numpy()
    # no total changes
    for column in ["sales_mwh", "total_energy_losses_mwh"]:
        assert result[column].sum() == pytest.approx(utility_losses[column].sum())


def test_assign_interconnections_assigns_plants(monkeypatch):
    """Plants should get their interconnection from the plant attributes table, with the
    grid gross loss groupings for plants that have no interconnection, and plants that
    aren't in the plant attributes table should be left out, like the rest of OGE's
    data.

    - Plant 1 (TX) is in ERCOT and plant 2 (AK) on the Railbelt.
    - Plant 3 (AK) has no interconnection, so it's on one of Alaska's small isolated
      grids.
    - Plant 4 (HI) has no interconnection, so it's on Molokai or Lanai, in Maui's
      interconnection, since Maui Electric reports their sales and losses with Maui's.
    - Plant 5 (TX) isn't in the plant attributes table (for example, a plant that
      isn't connected to the U.S. grid), so its generation and direct use are left
      out.

    The utility and trade steps are replaced with stubs, since they're tested
    separately.
    """
    for function in [
        "allocate_utility_losses_to_interconnections",
        "aggregate_eia930_interchange",
        "calculate_interconnection_trade",
    ]:
        monkeypatch.setattr(grid_gross_loss, function, lambda *args: args[0])
    monkeypatch.setattr(
        grid_gross_loss.load_data, "load_utility_interconnection", lambda: None
    )
    monkeypatch.setattr(
        grid_gross_loss.load_data,
        "load_eia_international_trade",
        lambda year, by_country: pd.DataFrame(),
    )
    plant_attributes = apply_dtypes(
        pd.DataFrame(
            {
                "plant_id_eia": [1, 2, 3, 4],
                "state": ["TX", "AK", "AK", "HI"],
                "interconnection": ["ercot", "alaska_railbelt", np.nan, np.nan],
            }
        )
    )
    generation_fuel = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 5,
                "plant_id_eia": [1, 2, 3, 4, 5],
                "energy_source_code": ["NG"] * 5,
                "net_generation_mwh": [100.0, 200.0, 30.0, 4.0, 500.0],
            }
        )
    )
    source_and_disposition = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 2,
                "plant_id_eia": [1, 5],
                "state": ["TX", "TX"],
                "gross_generation_mwh": [100.0, 500.0],
                "incoming_electricity_mwh": [0.0, 0.0],
                "direct_use_mwh": [10.0, 50.0],
            }
        )
    )
    state_fuel_increments = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE],
                "state": ["TX"],
                "energy_source_code": ["NG"],
                "net_generation_mwh": [20.0],
            }
        )
    )

    _, generation_fuel, state_fuel_increments, source_and_disposition, _ = (
        grid_gross_loss.assign_interconnections(
            2023,
            pd.DataFrame(),
            pd.DataFrame(),
            pd.DataFrame(),
            generation_fuel,
            state_fuel_increments,
            source_and_disposition,
            plant_attributes,
            pd.DataFrame(),
        )
    )

    interconnections = generation_fuel.set_index("plant_id_eia")["interconnection"]
    assert interconnections.to_dict() == {
        1: "ercot",
        2: "alaska_railbelt",
        3: "alaska_isolated",
        4: "maui",
    }
    # the plant that isn't in the plant attributes table is left out
    assert list(source_and_disposition["plant_id_eia"]) == [1]
    assert source_and_disposition["interconnection"].iloc[0] == "ercot"
    # Texas's estimate goes to its only remaining natural gas plant's interconnection
    assert list(state_fuel_increments["interconnection"]) == ["ercot"]


def test_allocate_state_fuel_increments(caplog):
    """EIA's state-level estimates should be split by the annual net generation of the
    state's plants in each interconnection that use the same fuel, or, for a fuel no
    plant in the state uses, by all of the state's plants.

    Splitting by fuel keeps an estimate with the plants it most likely belongs to: in
    2020, almost all of Alaska's estimate was hydro, which is mostly outside the
    Railbelt.
    - South Dakota's natural gas plants generate 300 MWh in the Eastern
      interconnection (in two months) and 100 MWh in the Western interconnection, and
      a Western solar plant generates 200 MWh, so the state's plants are split 50/50.
    - No plant in South Dakota uses water (hydro), so that estimate is split 50/50.
    - No plant in North Dakota reports net generation, so its estimate keeps a blank
      interconnection, and is logged.
    """
    generation_fuel = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": pd.to_datetime(
                    ["2023-01-01", "2023-02-01", "2023-01-01", "2023-01-01"]
                ),
                "plant_id_eia": [1, 1, 2, 3],
                "state": ["SD"] * 4,
                "energy_source_code": ["NG", "NG", "NG", "SUN"],
                "interconnection": ["eastern", "eastern", "western", "western"],
                "net_generation_mwh": [100.0, 200.0, 100.0, 200.0],
            }
        )
    )
    state_fuel_increments = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 3,
                "state": ["SD", "SD", "ND"],
                "energy_source_code": ["NG", "WAT", "NG"],
                "net_generation_mwh": [40.0, 60.0, 5.0],
            }
        )
    )
    with caplog.at_level(logging.WARNING):
        result = grid_gross_loss.allocate_state_fuel_increments(
            state_fuel_increments, generation_fuel
        )
    values = result.set_index(["state", "energy_source_code", "interconnection"])[
        "net_generation_mwh"
    ]

    # natural gas is split by the state's natural gas plants
    assert values[("SD", "NG", "eastern")] == pytest.approx(30.0)
    assert values[("SD", "NG", "western")] == pytest.approx(10.0)
    # no plant uses water, so all of the state's plants are used
    assert values[("SD", "WAT", "eastern")] == pytest.approx(30.0)
    assert values[("SD", "WAT", "western")] == pytest.approx(30.0)
    # North Dakota's estimate can't be placed, but it's still counted
    north_dakota = result[result["state"] == "ND"]
    assert north_dakota["interconnection"].isna().all()
    assert north_dakota["net_generation_mwh"].sum() == 5.0
    assert "couldn't be placed in an interconnection" in caplog.text
    # no total changes
    assert result["net_generation_mwh"].sum() == pytest.approx(105.0)


def test_aggregate_eia930_interchange():
    """Flows between regions should be netted in each hour, averaging the two regions'
    reports of the same flow, and summed over the year in each direction.

    - In the first hour of 2023, SWPP (Eastern) reports exporting 100 MWh to WACM
      (Western), and WACM reports importing 80 MWh, so 90 MWh flows from the Eastern
      to the Western interconnection.
    - In the second hour, only SWPP reports, importing 20 MWh from WACM.
    - In the third hour, SWPP reports exporting 50 MWh to WACM and importing 30 MWh
      from PSCO (Western), so 20 MWh flows from the Eastern to the Western
      interconnection. The flows between BAs in opposite directions cancel out.
    - ERCOT reports importing 30 MWh from CEN (in Mexico), and BPAT (Western) reports
      exporting 40 MWh to BCHA (in Canada).
    - The flow between MISO and PJM is within the Eastern interconnection, so it's
      left out.
    """
    first_hour = pd.Timestamp("2023-01-01 00:00", tz="UTC")
    second_hour = pd.Timestamp("2023-01-01 01:00", tz="UTC")
    third_hour = pd.Timestamp("2023-01-01 02:00", tz="UTC")
    records = [
        (first_hour, "SWPP", "WACM", 100.0),
        (first_hour, "WACM", "SWPP", -80.0),
        (second_hour, "SWPP", "WACM", -20.0),
        (third_hour, "SWPP", "WACM", 50.0),
        (third_hour, "SWPP", "PSCO", -30.0),
        (first_hour, "ERCO", "CEN", -30.0),
        (first_hour, "BPAT", "BCHA", 40.0),
        (first_hour, "MISO", "PJM", 500.0),
    ]
    interchange = pd.DataFrame(
        records,
        columns=[
            "datetime_utc",
            "balancing_authority_code_eia",
            "balancing_authority_code_adjacent_eia",
            "interchange_mwh",
        ],
    )
    result = grid_gross_loss.aggregate_eia930_interchange(interchange, 2023)
    flows = result.set_index(["exporting_region", "importing_region"])[
        "interchange_mwh"
    ]

    assert flows[("eastern", "western")] == pytest.approx(90.0 + 20.0)
    assert flows[("western", "eastern")] == pytest.approx(20.0)
    assert flows[("mexico", "ercot")] == pytest.approx(30.0)
    assert flows[("western", "canada")] == pytest.approx(40.0)
    # flows within a region aren't counted
    assert not (result["exporting_region"] == result["importing_region"]).any()
    assert (result["report_date"] == REPORT_DATE).all()


def test_calculate_interconnection_trade(caplog):
    """Each country's imports and exports (from Form EIA-111) should be split by the
    interconnections' flows with that country in EIA-930, and the flows between
    interconnections should be summed by importing and exporting interconnection.

    - Canada exports 100 MWh to the U.S., and EIA-930 shows 30 MWh flowing from Canada
      to the Eastern interconnection and 10 MWh to the Western interconnection.
    - The U.S. exports 10 MWh to Canada, all from the Eastern interconnection.
    - Mexico exports 6 MWh to ERCOT. The U.S. exports 4 MWh to Mexico, but EIA-930 shows
      no flows to Mexico, so they can't be placed and are kept without an
      interconnection.
    - 90 MWh flows from the Eastern to the Western interconnection, and 20 MWh back.
    """
    international_trade = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 2,
                "country": ["canada", "mexico"],
                "international_imports_mwh": [100.0, 6.0],
                "international_exports_mwh": [10.0, 4.0],
            }
        )
    )
    interchange = apply_dtypes(
        pd.DataFrame(
            {
                "report_date": [REPORT_DATE] * 6,
                "exporting_region": [
                    "canada",
                    "canada",
                    "eastern",
                    "mexico",
                    "eastern",
                    "western",
                ],
                "importing_region": [
                    "eastern",
                    "western",
                    "canada",
                    "ercot",
                    "western",
                    "eastern",
                ],
                "interchange_mwh": [30.0, 10.0, 5.0, 2.0, 90.0, 20.0],
            }
        )
    )
    with caplog.at_level(logging.WARNING):
        result = grid_gross_loss.calculate_interconnection_trade(
            international_trade, interchange
        )

    trade = result.set_index("interconnection")
    assert trade.loc["eastern", "international_imports_mwh"] == pytest.approx(75.0)
    assert trade.loc["western", "international_imports_mwh"] == pytest.approx(25.0)
    assert trade.loc["ercot", "international_imports_mwh"] == pytest.approx(6.0)
    assert trade.loc["eastern", "international_exports_mwh"] == pytest.approx(10.0)
    assert trade.loc["eastern", "interregional_exports_mwh"] == 90.0
    assert trade.loc["eastern", "interregional_imports_mwh"] == 20.0
    assert trade.loc["western", "interregional_imports_mwh"] == 90.0
    assert trade.loc["western", "interregional_exports_mwh"] == 20.0
    # exports to Mexico can't be placed, so they're kept without an interconnection
    unplaced = result[result["interconnection"].isna()]
    assert unplaced["international_exports_mwh"].sum() == pytest.approx(4.0)
    assert "couldn't be placed in an interconnection" in caplog.text
    # the national totals don't change
    assert result["international_imports_mwh"].sum() == pytest.approx(106.0)
    assert result["international_exports_mwh"].sum() == pytest.approx(14.0)
