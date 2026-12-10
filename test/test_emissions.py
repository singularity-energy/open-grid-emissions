import numpy as np
import pytest
import pandas as pd

import oge.emissions as emissions


@pytest.fixture
def df_co2_ch4_no2():
    df = pd.DataFrame(
        {
            "co2_mass_lb": [1.0, 2.0],
            "ch4_mass_lb": [3.0, 6.0],
            "n2o_mass_lb": [0.5, 0.2],
            "co2_mass_lb_adjusted": [1.0, 2.0],
            "ch4_mass_lb_adjusted": [3.0, 6.0],
            "n2o_mass_lb_adjusted": [0.5, 0.2],
            "co2_mass_lb_for_electricity": [1.0, 2.0],
            "ch4_mass_lb_for_electricity": [3.0, 6.0],
            "n2o_mass_lb_for_electricity": [0.5, 0.2],
        }
    )
    return df


def test_co2e_AR6_100(df_co2_ch4_no2):
    """Compute CO2-eq using the AR6 20-year GWP factors."""
    df = emissions.calculate_co2e_mass(
        df_co2_ch4_no2, 2021, gwp_horizon=100, ar5_climate_carbon_feedback=False
    )

    assert (
        "co2e_mass_lb" in df.columns
        and "co2e_mass_lb_adjusted" in df.columns
        and "co2e_mass_lb_for_electricity" in df.columns
    )


def test_co2e_AR6_20(df_co2_ch4_no2):
    """Compute CO2-eq using the AR6 20-year GWP factors."""
    df = emissions.calculate_co2e_mass(
        df_co2_ch4_no2, 2021, gwp_horizon=20, ar5_climate_carbon_feedback=False
    )

    assert (
        "co2e_mass_lb" in df.columns
        and "co2e_mass_lb_adjusted" in df.columns
        and "co2e_mass_lb_for_electricity" in df.columns
    )


def test_co2e_AR5_20(df_co2_ch4_no2):
    """Compute CO2-eq using the AR5 20-year GWP factors."""
    df = emissions.calculate_co2e_mass(
        df_co2_ch4_no2, 2020, gwp_horizon=20, ar5_climate_carbon_feedback=False
    )

    assert (
        "co2e_mass_lb" in df.columns
        and "co2e_mass_lb_adjusted" in df.columns
        and "co2e_mass_lb_for_electricity" in df.columns
    )


def test_co2e_AR5f_100(df_co2_ch4_no2):
    """Compute CO2-eq using the AR5 100-year GWP factors, and include CCF."""
    df = emissions.calculate_co2e_mass(
        df_co2_ch4_no2, 2020, gwp_horizon=100, ar5_climate_carbon_feedback=True
    )
    assert (
        "co2e_mass_lb" in df.columns
        and "co2e_mass_lb_adjusted" in df.columns
        and "co2e_mass_lb_for_electricity" in df.columns
    )


def test_co2e_SAR_100(df_co2_ch4_no2):
    """Compute CO2-eq using the SAR 100-year GWP factors."""
    df = emissions.calculate_co2e_mass(df_co2_ch4_no2, 2014, gwp_horizon=100)

    assert (
        "co2e_mass_lb" in df.columns
        and "co2e_mass_lb_adjusted" in df.columns
        and "co2e_mass_lb_for_electricity" in df.columns
    )


def test_adjust_emissions_for_biomass_cems():
    """Each hourly CEMS row is reduced by its subplant-month's biomass fraction, and
    rows without a fraction fall back to the primary fuel of the unit."""
    subplant_emission_factors = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 3],
            "subplant_id": [1, 1, 2, 1],
            "report_date": pd.to_datetime(
                ["2024-01-01", "2024-02-01", "2024-01-01", "2024-01-01"]
            ),
            "biomass_co2_fraction": [0.25, 0.0, 1.0, np.nan],
        }
    )
    cems = pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 1, 1, 3, 1, 2],
            "subplant_id": [1, 1, 2, 1, 1, 1, 2],
            "report_date": pd.to_datetime(
                [
                    "2024-01-01",
                    "2024-01-01",
                    "2024-01-01",
                    "2024-02-01",
                    "2024-01-01",
                    "2024-01-01",
                    "2024-01-01",
                ]
            ),
            "energy_source_code": ["NG", "WDS", "NG", "WDS", "MSB", "NG", "NG"],
            "co2_mass_lb": [100.0, 100.0, 100.0, 100.0, 100.0, 200.0, 100.0],
        },
        index=[10, 3, 7, 0, 25, 4, 12],
    )

    result = emissions.adjust_emissions_for_biomass(
        cems, subplant_emission_factors=subplant_emission_factors
    )

    expected = pd.Series(
        [
            75.0,  # fraction of 0.25
            0.0,  # no fraction, so the biomass primary fuel is used
            0.0,  # fraction of 1, even though the primary fuel is not biomass
            100.0,  # fraction of 0, even though the primary fuel is biomass
            0.0,  # undefined fraction, so the biomass primary fuel is used
            150.0,  # same subplant-month as the first row, in a different hour
            100.0,  # no fraction, so the fossil primary fuel is used
        ],
        index=[10, 3, 7, 0, 25, 4, 12],
        name="co2_mass_lb_adjusted",
    )
    pd.testing.assert_series_equal(result["co2_mass_lb_adjusted"], expected)


@pytest.fixture
def chp_factors():
    """Subplant-month data modeled on the University of Washington Power Plant (54809)
    in 2023 (plant 1, subplant 1), including a startup fuel with no generation in a
    month when the subplant generated and a month with negative generation and some
    thermal output, plus a non-CHP subplant at the same plant
    (plant 1, subplant 2), a non-CHP plant (plant 2), a plant with missing
    generation and reported thermal output (plant 3), and a plant with missing total
    fuel (plant 4).

    Returns the input data and the table returned by
    `calculate_electric_allocation_factor`."""
    df = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1, 2, 3, 1, 2, 1, 1, 1, 4],
            "subplant_id": [1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1],
            "report_date": pd.to_datetime(
                [
                    "2023-01-01",
                    "2023-02-01",
                    "2023-09-01",
                    "2023-11-01",
                    "2023-01-01",
                    "2023-01-01",
                    "2023-03-01",
                    "2023-02-01",
                    "2023-01-01",
                    "2023-11-01",
                    "2023-12-01",
                    "2023-01-01",
                ]
            ),
            "energy_source_code": ["NG"] * 9 + ["DFO", "NG", "NG"],
            "fuel_consumed_mmbtu": [
                163542.0,
                150040.0,
                30768.0,
                56214.0,
                100.0,
                315.0,
                57819.0,
                100.0,
                100.0,
                50.0,
                100.0,
                None,
            ],
            "fuel_consumed_for_electricity_mmbtu": [
                163542.0,
                150040.0,
                30768.0,
                788.0,
                100.0,
                291.0,
                57819.0,
                100.0,
                100.0,
                50.0,
                90.0,
                50.0,
            ],
            "net_generation_mwh": [
                0.0,
                -5.0,
                2.0,
                478.0,
                0.0,
                None,
                None,
                None,
                0.0,
                0.0,
                -5.0,
                10.0,
            ],
        }
    )
    return df, emissions.calculate_electric_allocation_factor(df)


@pytest.fixture
def eaf_table(chp_factors):
    """The table of electric allocation factors from `chp_factors`, indexed like the
    input data so that each test can refer to the same rows as the input."""
    df, table = chp_factors
    keys = ["plant_id_eia", "subplant_id", "report_date", "energy_source_code"]
    table = df[keys].merge(table, how="left", on=keys, validate="1:1")
    return table


@pytest.fixture
def df_chp(eaf_table):
    """The electric allocation factor of each row of the input data of
    `chp_factors`."""
    return eaf_table


def test_eaf_chp_zero_generation(df_chp):
    """At a CHP subplant, zero or negative generation with no reported thermal output
    allocates nothing to electricity."""
    assert (df_chp.loc[[0, 1], "electric_allocation_factor"] == 0).all()


def test_eaf_chp_negative_generation_with_thermal_output(df_chp):
    """At a CHP subplant, negative generation allocates nothing to electricity even when
    some thermal output is reported, where the formula would otherwise give one."""
    assert df_chp.loc[10, "electric_allocation_factor"] == 0


def test_eaf_chp_positive_generation(df_chp):
    """At a CHP subplant, positive generation uses the eGRID formula."""
    assert df_chp.loc[2, "electric_allocation_factor"] == 1
    assert df_chp.loc[3, "electric_allocation_factor"] == pytest.approx(
        478 * 3.412 / (478 * 3.412 + 0.6 * (56214 - 788)), rel=1e-4
    )


def test_eaf_chp_zero_generation_on_one_fuel(df_chp):
    """At a CHP subplant, a fuel with zero generation in a month when another fuel
    generated electricity keeps all of its emissions for electricity."""
    assert df_chp.loc[9, "electric_allocation_factor"] == 1


def test_eaf_non_chp_zero_generation(df_chp):
    """At a subplant that is not CHP, zero or missing generation allocates everything to
    electricity, even if another subplant at the same plant is CHP."""
    assert (df_chp.loc[[4, 7, 8], "electric_allocation_factor"] == 1).all()


def test_eaf_missing_generation(df_chp):
    """When generation is missing, the reported fraction of fuel for electricity is
    used, including at a CHP subplant that reports no thermal output that month."""
    assert df_chp.loc[5, "electric_allocation_factor"] == pytest.approx(
        291 / 315, rel=1e-4
    )
    assert df_chp.loc[6, "electric_allocation_factor"] == 1


def test_eaf_method_records_the_rule_that_set_each_factor(eaf_table):
    """Each factor's eaf_method should name the last rule that set it, since later
    rules overwrite earlier ones:
    - the formula, where generation and thermal output give a factor
    - the reported fuel ratio, where generation is missing
    - zero at a CHP subplant with no positive generation, overwriting the formula
    - the default of one, where no rule gives a factor (including a non-CHP subplant
      with zero generation and a fuel with zero generation in a month when another
      fuel generated)
    """
    expected = {
        0: "3_chp_no_generation",
        1: "3_chp_no_generation",
        2: "1_formula",
        3: "1_formula",
        4: "4_default",
        5: "2_reported_fuel_ratio",
        6: "2_reported_fuel_ratio",
        7: "2_reported_fuel_ratio",
        8: "4_default",
        9: "4_default",
        10: "3_chp_no_generation",
        11: "4_default",
    }
    assert eaf_table["eaf_method"].to_dict() == expected


def test_eaf_table_keeps_inputs_before_fuel_for_electricity_is_overwritten(
    eaf_table,
):
    """The table should keep the reported fuel for electricity, not the allocated
    value, so the thermal output in the table can be recalculated from it."""
    assert eaf_table.loc[3, "fuel_consumed_for_electricity_mmbtu"] == 788
    assert eaf_table.loc[3, "gross_thermal_output_for_heating_mmbtu"] == pytest.approx(
        0.8 * (56214 - 788)
    )
    assert eaf_table.loc[3, "useful_thermal_output_mmbtu"] == pytest.approx(
        0.75 * 0.8 * (56214 - 788)
    )


def test_eaf_table_thermal_output_blank_when_fuel_missing(eaf_table):
    """Thermal outputs should stay blank, not zero, when total fuel is missing, so a
    missing value is not reported as a plant with no thermal output."""
    assert pd.isna(eaf_table.loc[11, "gross_thermal_output_for_heating_mmbtu"])
    assert pd.isna(eaf_table.loc[11, "useful_thermal_output_mmbtu"])


@pytest.fixture
def factor_table():
    """A table of electric allocation factors shaped like the output of
    `calculate_electric_allocation_factor`:
    - plant 1, subplant 1 burns gas and oil with different factors in January, and
      has no fuel in February
    - plant 1, subplant 2 is not CHP, and its negative thermal output should still be
      kept with the rest of the CHP plant
    - plant 2 has a factor of one in every row
    """
    return pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1, 2],
            "subplant_id": [1, 1, 1, 2, 1],
            "report_date": pd.to_datetime(
                ["2023-01-01", "2023-01-01", "2023-02-01", "2023-01-01", "2023-01-01"]
            ),
            "energy_source_code": ["NG", "DFO", "NG", "NG", "NG"],
            "fuel_consumed_mmbtu": [100.0, 50.0, 0.0, 50.0, 10.0],
            "fuel_consumed_for_electricity_mmbtu": [40.0, 50.0, 0.0, 60.0, 10.0],
            "net_generation_mwh": [10.0, 5.0, 0.0, 5.0, 1.0],
            "gross_thermal_output_for_heating_mmbtu": [48.0, 0.0, 0.0, -8.0, 0.0],
            "useful_thermal_output_mmbtu": [36.0, 0.0, 0.0, -6.0, 0.0],
            "electric_allocation_factor": [0.5, 1.0, 1.0, 1.0, 1.0],
            "eaf_method": ["1_formula"] * 5,
        }
    )


def test_select_chp_plants_keeps_every_row_of_chp_plants(factor_table):
    """Only plants with a factor below one should be kept, with every one of their
    rows, because eGRID's plant useful thermal output also counts subplants that are
    not CHP (like plant 1's subplant 2, whose negative thermal output would be lost by
    a filter on CHP subplants)."""
    factors = emissions.select_chp_plants(factor_table)
    # plant 2 never has a factor below one
    assert set(factors["plant_id_eia"]) == {1}
    # every row of plant 1 is kept
    assert len(factors) == 4


def test_cems_factors_are_fuel_weighted_eia923_factors(factor_table):
    """Each CEMS subplant-month should get the EIA-923 factors of the subplant-month
    averaged across fuels, weighted by fuel consumed, so that CEMS and the allocated
    EIA-923 data have the same fraction of fuel for electricity."""
    cems = pd.DataFrame(
        {
            "plant_id_eia": [1, 1],
            "subplant_id": [1, 1],
            "report_date": pd.to_datetime(["2023-01-01", "2023-01-01"]),
        }
    )
    factors = emissions.calculate_cems_electric_allocation_factors(cems, factor_table)
    # one row per subplant-month: (100 * 0.5 + 50 * 1) / 150
    assert len(factors) == 1
    assert factors.loc[0, "electric_allocation_factor"] == pytest.approx(100 / 150)


def test_cems_factors_fall_back_to_plant_then_one(factor_table):
    """A CEMS subplant-month should get the EIA-923 plant-month factor when EIA-923
    has no data for its subplant, a factor of one when the EIA-923 subplant-month has
    zero fuel, and a factor of one when the plant has no EIA-923 data at all."""
    cems = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 3],
            "subplant_id": [3, 1, 1],
            "report_date": pd.to_datetime(["2023-01-01", "2023-02-01", "2023-01-01"]),
        }
    )
    factors = emissions.calculate_cems_electric_allocation_factors(cems, factor_table)
    factors = factors.set_index(["plant_id_eia", "subplant_id", "report_date"])
    eaf = factors["electric_allocation_factor"]
    # subplant 3 is not in EIA-923, so plant 1's January factor is used:
    # (100 * 0.5 + 50 * 1 + 50 * 1) / 200
    assert eaf[(1, 3, pd.Timestamp("2023-01-01"))] == pytest.approx(150 / 200)
    # subplant 1 has zero fuel in February
    assert eaf[(1, 1, pd.Timestamp("2023-02-01"))] == 1
    # plant 3 is not in EIA-923
    assert eaf[(3, 1, pd.Timestamp("2023-01-01"))] == 1


def test_adjust_fuel_and_emissions_for_chp_allocates_each_column():
    """Fuel for electricity and every emissions column, with and without the biomass
    adjustment, should be multiplied by the factor of the row's subplant-month, and
    the factor column should not be left in the data."""
    df = pd.DataFrame(
        {
            "plant_id_eia": [1, 1],
            "subplant_id": [1, 1],
            "report_date": pd.to_datetime(["2023-01-01", "2023-02-01"]),
            "fuel_consumed_mmbtu": [100.0, 100.0],
            "co2_mass_lb": [10.0, 10.0],
            "co2_mass_lb_adjusted": [8.0, 8.0],
            "hg_mass_lb": [1.0, 1.0],
        }
    )
    factors = pd.DataFrame(
        {
            "plant_id_eia": [1, 1],
            "subplant_id": [1, 1],
            "report_date": pd.to_datetime(["2023-01-01", "2023-02-01"]),
            "electric_allocation_factor": [0.5, 1.0],
        }
    )
    df = emissions.adjust_fuel_and_emissions_for_chp(df, factors)
    assert df["fuel_consumed_for_electricity_mmbtu"].to_list() == [50.0, 100.0]
    assert df["co2_mass_lb_for_electricity"].to_list() == [5.0, 10.0]
    assert df["co2_mass_lb_for_electricity_adjusted"].to_list() == [4.0, 8.0]
    assert df["hg_mass_lb_for_electricity"].to_list() == [0.5, 1.0]
    assert "electric_allocation_factor" not in df.columns


def test_load_generator_boiler_firing_type_fills_gaps_with_campd(monkeypatch):
    """CAMPD unit types should only fill the boiler designs that EIA-860 does not
    report, and add a design for each boiler of generators that have no boilers in
    EIA-860, only using the crosswalk mappings that are valid in the year."""
    eia_boilers = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1],
            "boiler_id": ["A", "B", "C", "D"],
            "wet_dry_bottom": ["none", "none", "dry", "none"],
            "boiler_firing_type": ["none", "wall_fired", "stoker", "none"],
        }
    )
    campd_units = pd.DataFrame(
        {
            "plant_id_epa": [1] * 12,
            "emissions_unit_id_epa": [str(unit) for unit in range(1, 13)],
            "plant_id_eia": [1] * 12,
            "boiler_firing_type": [
                "tangential_firing",
                "wall_fired",
                "wall_fired",
                "cyclone_firing",
                "stoker",
                "fluidized_bed_firing",
                "stoker",
                pd.NA,
                "fluidized_bed_firing",
                "fluidized_bed_firing",
                "wall_fired",
                "wall_fired",
            ],
            "wet_dry_bottom": [
                "dry" if unit in [2] else pd.NA for unit in range(1, 13)
            ],
        }
    )
    campd_units.loc[2, "wet_dry_bottom"] = "wet"
    crosswalk = pd.DataFrame(
        {
            "plant_id_epa": [1] * 13,
            "emissions_unit_id_epa": [str(unit) for unit in range(1, 13)] + ["9"],
            "plant_id_eia": [1] * 13,
            "boiler_id": ["A", "B", "C", "D", "D"] + [pd.NA] * 8,
            "generator_id": ["1", "2", "3", "4", "4", "5", "1", "6"]
            + ["7", "7", "8", "9", "7"],
            "start_year": pd.array([pd.NA] * 10 + [2025, pd.NA, pd.NA], dtype="Int32"),
            "end_year": pd.array([pd.NA] * 11 + [2023, pd.NA], dtype="Int32"),
        }
    )
    boiler_generator_assn = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1],
            "boiler_id": ["A", "B", "C", "D"],
            "generator_id": ["1", "2", "3", "4"],
        }
    )
    monkeypatch.setattr(emissions, "load_boiler_firing_type", lambda year: eia_boilers)
    monkeypatch.setattr(
        emissions.load_data, "load_campd_facility", lambda year: campd_units
    )
    monkeypatch.setattr(
        emissions.load_data, "load_epa_eia_crosswalk", lambda year: crosswalk
    )
    monkeypatch.setattr(
        emissions.load_data,
        "load_pudl_table",
        lambda *args, **kwargs: boiler_generator_assn,
    )

    firing_type = emissions.load_generator_boiler_firing_type(2024).set_index(
        "generator_id"
    )

    # missing firing type filled, and bottom type left as none
    assert firing_type.loc["1", "boiler_firing_type"] == "tangential_firing"
    assert firing_type.loc["1", "wet_dry_bottom"] == "none"
    # missing bottom type filled
    assert firing_type.loc["2", "wet_dry_bottom"] == "dry"
    # values reported in EIA-860 are kept
    assert firing_type.loc["3", "boiler_firing_type"] == "stoker"
    assert firing_type.loc["3", "wet_dry_bottom"] == "dry"
    # boilers whose CAMPD units disagree are not filled
    assert firing_type.loc["4", "boiler_firing_type"] == "none"
    # generators without EIA-860 boilers get the CAMPD design
    assert firing_type.loc["5", "boiler_firing_type"] == "fluidized_bed_firing"
    assert firing_type.loc["5", "wet_dry_bottom"] == "none"
    # units that are not boilers are not used
    assert "6" not in firing_type.index
    # each boiler of a generator without EIA-860 boilers is kept, even if they have the
    # same design, and repeated crosswalk links are only kept once
    assert firing_type.loc["7", "boiler_id"].tolist() == ["9", "10"]
    assert (firing_type.loc["7", "boiler_firing_type"] == "fluidized_bed_firing").all()
    # mappings that start after or end before the year are not used
    assert "8" not in firing_type.index
    assert "9" not in firing_type.index
    assert len(firing_type) == 7
