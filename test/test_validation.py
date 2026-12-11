import numpy as np
import pandas as pd
import pytest

from oge.validation import (
    check_cems_fuel_matches_eia,
    check_for_capacity_factors_above_one,
    hourly_profile_source_metric,
)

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


def test_check_cems_fuel_matches_eia_flags_subplants_missing_cems_fuel():
    """Subplants that use CEMS data but report much less fuel to CEMS than to EIA-923
    over the year should be flagged, unless their plant's CEMS fuel matches EIA-923.

    This catches CEMS units that report zero fuel for most of the year, which are not
    filled with EIA-923 data. Plant 1 has:
    - subplant 1: zero CEMS fuel in February and March, so it reports a third of its
      EIA-923 fuel (flagged).
    - subplant 2: CEMS matches EIA-923 (not flagged).
    - subplant 3: missing 5% of its fuel, which is a common difference between CEMS
      and EIA-923 (not flagged).
    - subplant 4: no CEMS fuel, but already filled with EIA-923 data as a partial CEMS
      subplant, so it is not compared (not flagged).

    Plant 2 is like Hawthorn (2079): subplant 1 has no CEMS fuel, but its fuel is
    reported to CEMS by a unit in subplant 2, so the plant totals match (not flagged).
    """
    jan, feb, mar = (pd.Timestamp(f"2025-0{month}-01") for month in [1, 2, 3])
    cems = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1, 1, 1, 2, 2],
            "subplant_id": [1, 1, 1, 2, 3, 4, 1, 2],
            "report_date": [jan, feb, mar, jan, jan, jan, jan, jan],
            "fuel_consumed_mmbtu": [1e6, 0, 0, 2e6, 1e6, np.nan, 0, 3.2e6],
        }
    )
    eia923_allocated = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1, 1, 1, 2, 2],
            "subplant_id": [1, 1, 1, 2, 3, 4, 1, 2],
            "report_date": [jan, feb, mar, jan, jan, jan, jan, jan],
            "fuel_consumed_mmbtu": [1e6, 1e6, 1e6, 2e6, 1.05e6, 5e5, 2e6, 1.2e6],
            "hourly_data_source": ["cems"] * 5
            + ["partial_cems_subplant"]
            + ["cems"] * 2,
        }
    )

    flagged = check_cems_fuel_matches_eia(cems, eia923_allocated)

    assert flagged[["plant_id_eia", "subplant_id"]].values.tolist() == [[1, 1]]
    flagged = flagged.iloc[0]
    assert flagged["fuel_consumed_mmbtu_cems"] == 1e6
    assert flagged["fuel_consumed_mmbtu_eia"] == 3e6
    assert flagged["cems_to_eia_ratio"] == pytest.approx(1 / 3)
    # plant totals only include the subplant-months that use CEMS data
    assert flagged["plant_fuel_consumed_mmbtu_cems"] == 4e6
    assert flagged["plant_fuel_consumed_mmbtu_eia"] == 6.05e6


def test_check_cems_fuel_matches_eia_includes_cems_only_subplants_in_plant_fuel():
    """A subplant should not be flagged when its missing fuel is reported to CEMS by a
    subplant that has no EIA-923 data, since the plant's CEMS and EIA-923 fuel match.

    The plant's CEMS fuel must include subplant-months that are only in CEMS, but not
    subplant-months replaced by EIA-923 data. Plant 1 has:
    - subplant 1: 2M MMBtu in EIA-923, but only 0.1M in CEMS.
    - subplant 2: 1.9M MMBtu in CEMS, without EIA-923 data, so the plant totals match
      (subplant 1 is not flagged).

    Plant 2 has the same subplants 1 and 2, plus subplant 3, a partial CEMS subplant
    with 1.9M MMBtu in CEMS that is replaced by EIA-923 data. Subplant 2 has no CEMS
    fuel, so plant 2 is missing fuel in CEMS (subplant 1 is flagged), and the CEMS fuel
    of subplant 3 must not hide it.
    """
    jan = pd.Timestamp("2025-01-01")
    cems = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2, 2, 2],
            "subplant_id": [1, 2, 1, 2, 3],
            "report_date": jan,
            "fuel_consumed_mmbtu": [1e5, 1.9e6, 1e5, 0, 1.9e6],
        }
    )
    eia923_allocated = pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 2],
            "subplant_id": [1, 1, 3],
            "report_date": jan,
            "fuel_consumed_mmbtu": [2e6, 2e6, 1.9e6],
            "hourly_data_source": ["cems", "cems", "partial_cems_subplant"],
        }
    )

    flagged = check_cems_fuel_matches_eia(cems, eia923_allocated)

    # only plant 2 is missing fuel in CEMS
    assert flagged[["plant_id_eia", "subplant_id"]].values.tolist() == [[2, 1]]
    flagged = flagged.iloc[0]
    # the CEMS-only subplant 2 is included, and the partial CEMS subplant 3 is not
    assert flagged["plant_fuel_consumed_mmbtu_cems"] == 1e5
    assert flagged["plant_fuel_consumed_mmbtu_eia"] == 2e6
