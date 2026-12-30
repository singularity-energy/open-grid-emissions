import numpy as np
import pandas as pd
import pytest

import oge.gross_to_net_generation as gtn


def make_gtn_conversions(rows: list[dict]) -> pd.DataFrame:
    """Builds a table shaped like the output of
    `calculate_gross_to_net_conversion_factors`, with one month per subplant.

    Each row starts from a plausible 100 MW subplant at plant 1 whose factors all pass
    the filters (ratio 0.9, heat rate 10 mmbtu/MWh, hourly gross generation well below
    capacity), and the values in `rows` override those defaults.
    """
    defaults = {
        "plant_id_eia": 1,
        "subplant_id": 1,
        "report_date": pd.Timestamp("2024-01-01"),
        "data_source": "both",
        "gross_generation_mwh": 1000.0,
        "net_generation_mwh": 900.0,
        "minimum_gross_generation_mwh": 0.0,
        "maximum_gross_generation_mwh": 90.0,
        "capacity_mw": 100.0,
        "annual_plant_heat_rate_mmbtu_per_mwh": 10.0,
        "annual_subplant_ratio": 0.9,
        "annual_plant_ratio": 0.9,
        "annual_fleet_ratio": 0.95,
        "annual_subplant_shift_mw": -0.1,
        "annual_plant_shift_mw": -0.1,
        "default_gtn_ratio": 0.97,
    }
    df = pd.DataFrame([{**defaults, **row} for row in rows])
    df["data_source"] = pd.Categorical(
        df["data_source"], categories=["cems_only", "eia_only", "both"]
    )
    return df


def get_subplant(factors: pd.DataFrame, subplant_id: int) -> pd.Series:
    """Returns the single filtered row of a subplant."""
    subplant = factors[factors["subplant_id"] == subplant_id]
    assert len(subplant) == 1
    return subplant.iloc[0]


def test_filter_gtn_conversion_factors_uses_plant_ratio_with_plausible_heat_rate():
    """When every plant-specific factor is filtered out, the plant ratio should be used
    anyway if the plant's implied heat rate is plausible.

    The scenario follows Otsego (55799): CEMS gross generation is already above
    nameplate capacity, so its ratio of 1.27 and its positive shift factors are
    removed for pushing net generation further above capacity. Its implied heat rate
    (9.4 mmbtu/MWh) is plausible, so its EIA-923 net generation should be matched
    rather than replaced by a fleet ratio that trusts CEMS gross generation.
    """
    conversions = make_gtn_conversions(
        [
            {
                "maximum_gross_generation_mwh": 28.0,
                "capacity_mw": 21.2,
                "annual_subplant_ratio": 1.27,
                "annual_plant_ratio": 1.27,
                "annual_subplant_shift_mw": 2.2,
                "annual_plant_shift_mw": 2.2,
                "annual_plant_heat_rate_mmbtu_per_mwh": 9.4,
            }
        ]
    )

    factors = gtn.filter_gtn_conversion_factors(conversions)
    subplant = get_subplant(factors, 1)

    # the subplant ratio is still removed, but the plant ratio is used
    assert np.isnan(subplant["annual_subplant_ratio"])
    assert subplant["annual_plant_ratio"] == 1.27


@pytest.mark.parametrize("heat_rate", [1.9, 250.0, np.nan])
def test_filter_gtn_conversion_factors_falls_back_with_implausible_heat_rate(
    heat_rate,
):
    """When every plant-specific factor is filtered out and the plant's implied heat
    rate is implausible or missing, the plant should fall back to fleet or default
    ratios.

    The scenario follows Anderson (7336), where EIA-923 reports about six times the
    CEMS gross generation, which implies a heat rate of 1.9 mmbtu/MWh, and its ratio
    and shift factors would push net generation far above capacity. The other heat
    rates check the upper bound and a plant whose heat rate can't be calculated.
    """
    conversions = make_gtn_conversions(
        [
            {
                "maximum_gross_generation_mwh": 100.0,
                "annual_subplant_ratio": 6.18,
                "annual_plant_ratio": 6.18,
                "annual_subplant_shift_mw": 32.0,
                "annual_plant_shift_mw": 32.0,
                "annual_plant_heat_rate_mmbtu_per_mwh": heat_rate,
            }
        ]
    )

    factors = gtn.filter_gtn_conversion_factors(conversions)
    subplant = get_subplant(factors, 1)

    # none of the plant-specific methods are left
    for method in [
        "annual_subplant_ratio",
        "annual_plant_ratio",
        "annual_subplant_shift_mw",
        "annual_plant_shift_mw",
    ]:
        assert np.isnan(subplant[method])
    # the fleet ratio is still available as the fallback
    assert subplant["annual_fleet_ratio"] == 0.95


def test_filter_gtn_conversion_factors_keeps_other_factors_with_plausible_heat_rate():
    """A plant that still has a plant-specific factor after filtering should keep using
    it, even if its plant ratio was filtered out and its heat rate is plausible.

    The plant ratio is only used in place of fleet or default ratios, so that plants
    that already match EIA-923 (here through a shift factor, after their ratio of 0.45
    is removed for being below 0.5) keep the same method and hourly profile.
    """
    conversions = make_gtn_conversions(
        [
            {
                "annual_subplant_ratio": 0.45,
                "annual_plant_ratio": 0.45,
                "annual_subplant_shift_mw": -1.0,
                "annual_plant_shift_mw": -1.0,
                "annual_plant_heat_rate_mmbtu_per_mwh": 11.0,
            }
        ]
    )

    factors = gtn.filter_gtn_conversion_factors(conversions)
    subplant = get_subplant(factors, 1)

    # the shift factor is still used, and the plant ratio is not brought back
    assert np.isnan(subplant["annual_plant_ratio"])
    assert subplant["annual_subplant_shift_mw"] == -1.0
