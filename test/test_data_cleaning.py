from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest

import oge.data_cleaning as data_cleaning
import oge.helpers as helpers
import oge.impute_hourly_profiles as impute_hourly_profiles


@pytest.fixture
def plant_timezone_lookup():
    """A fake `core_eia__entity_plants` table with a single Eastern-timezone plant."""
    return pd.DataFrame({"plant_id_eia": [99999], "timezone": ["America/New_York"]})


def test_complete_hourly_timeseries_reindexes_wrong_grid(plant_timezone_lookup):
    """A group with the correct row count but the wrong hours (e.g. shaped onto its
    BA's local year instead of its own) should be corrected, not skipped.

    This reproduces the "8761 hours" bug: a plant is shaped onto its BA's (US/Central)
    local year, but the plant's own timezone is America/New_York. Before the fix, the
    repair step was gated on row count, so a group that already had 8760 rows (just the
    wrong 8760) would be skipped and silently pass validation.
    """
    year = 2025
    central_grid = helpers.create_local_year_timestamps(year, "US/Central")
    df = pd.DataFrame(
        {
            "plant_id_eia": 99999,
            "datetime_utc": central_grid["datetime_utc"],
            "net_generation_mwh": 1.0,
        }
    )
    assert len(df) == 8760

    with patch.object(
        data_cleaning.load_data, "load_pudl_table", return_value=plant_timezone_lookup
    ):
        result = data_cleaning.complete_hourly_timeseries(
            df,
            year,
            group_cols=["plant_id_eia"],
            columns_to_fill_with_zero=["net_generation_mwh"],
        )

    eastern_grid = helpers.create_local_year_timestamps(year, "America/New_York")
    assert len(result) == 8760
    assert result["datetime_utc"].nunique() == 8760
    assert set(result["datetime_utc"]) == set(eastern_grid["datetime_utc"])
    assert result["net_generation_mwh"].isna().sum() == 0


def test_complete_hourly_timeseries_already_correct_grid_is_unchanged(
    plant_timezone_lookup,
):
    """A group already on its own correct local-year grid should come back unchanged,
    even though the function no longer skips groups based on row count."""
    year = 2025
    eastern_grid = helpers.create_local_year_timestamps(year, "America/New_York")
    df = pd.DataFrame(
        {
            "plant_id_eia": 99999,
            "datetime_utc": eastern_grid["datetime_utc"],
            "net_generation_mwh": 1.0,
        }
    )

    with patch.object(
        data_cleaning.load_data, "load_pudl_table", return_value=plant_timezone_lookup
    ):
        result = data_cleaning.complete_hourly_timeseries(
            df,
            year,
            group_cols=["plant_id_eia"],
            columns_to_fill_with_zero=["net_generation_mwh"],
        )

    assert len(result) == 8760
    assert set(result["datetime_utc"]) == set(eastern_grid["datetime_utc"])
    assert (result["net_generation_mwh"] == 1.0).all()


def test_filter_to_ba_local_year_drops_union_of_timezones():
    """Reproduces the power-sector "8761 hours" bug: a ba (e.g. SOCO) has real CEMS
    data from plants in two different physical timezones (Central and Eastern), each
    already completed onto its own local year (unchanged, via complete_hourly_
    timeseries). Summing them together to the ba level spans the union of both local
    years -- one extra hour -- unless the result is filtered down to the ba's own
    native local year.
    """
    year = 2025
    central_grid = helpers.create_local_year_timestamps(year, "US/Central")
    eastern_grid = helpers.create_local_year_timestamps(year, "America/New_York")

    # plant 1 (physically Central) and plant 2 (physically Eastern), both assigned
    # to SOCO, each already completed onto its own local year
    fleet_data = pd.concat(
        [
            pd.DataFrame(
                {
                    "ba_code": "SOCO",
                    "datetime_utc": central_grid["datetime_utc"],
                    "net_generation_mwh": 1.0,
                }
            ),
            pd.DataFrame(
                {
                    "ba_code": "SOCO",
                    "datetime_utc": eastern_grid["datetime_utc"],
                    "net_generation_mwh": 1.0,
                }
            ),
        ],
        ignore_index=True,
    )
    fleet_data = (
        fleet_data.groupby(["ba_code", "datetime_utc"], dropna=False)[
            "net_generation_mwh"
        ]
        .sum()
        .reset_index()
    )
    assert len(fleet_data) == 8761  # the union of both local years

    ba_timezone_lookup = pd.DataFrame(
        {"ba_code": ["SOCO"], "timezone_local": ["US/Central"]}
    )
    with patch.object(
        data_cleaning.load_data, "load_ba_reference", return_value=ba_timezone_lookup
    ):
        result = data_cleaning.filter_to_ba_local_year(fleet_data, year)

    assert len(result) == 8760
    assert set(result["datetime_utc"]) == set(central_grid["datetime_utc"])
    # the eastern-only edge hour is dropped, but every hour on soco's own local
    # year keeps its real (summed) value, including the eastern plant's overlap
    assert (result["net_generation_mwh"] > 0).all()


def test_add_generators_for_missing_cems_subplants_adds_all_subplant_generators():
    # subplant 1 reports to CEMS through unit GT1, which is linked to generators CT1
    # and CT2, but steam turbine ST1 in the same subplant is not linked to a CEMS unit
    subplant_crosswalk = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1],
            "emissions_unit_id_epa": ["GT1", "GT1", np.nan],
            "generator_id": ["CT1", "CT2", "ST1"],
            "subplant_id": [1, 1, 1],
        }
    )
    primary_fuel_manual = pd.DataFrame(
        columns=["plant_id_eia", "subplant_id", "year", "notes"]
    )
    cems_ids = pd.DataFrame({"plant_id_eia": [1], "emissions_unit_id_epa": ["GT1"]})
    generators = pd.DataFrame(
        {
            "report_date": pd.to_datetime(["2024-01-01"] * 3),
            "plant_id_eia": [1, 1, 1],
            "generator_id": ["CT1", "CT2", "ST1"],
            "energy_source_code_1": ["NG", "NG", "NG"],
        }
    )
    # the subplant does not have any generators in the EIA-923 data
    gen_fuel_allocated = pd.DataFrame(
        {
            "plant_id_eia": [2],
            "subplant_id": [1],
            "generator_id": ["A"],
            "energy_source_code": ["SUN"],
        }
    )

    def read_csv(path, *args, **kwargs):
        if "subplant_crosswalk" in str(path):
            return subplant_crosswalk
        return primary_fuel_manual

    with (
        patch.object(data_cleaning.pd, "read_csv", side_effect=read_csv),
        patch.object(
            data_cleaning, "remove_plants", side_effect=lambda df, *a, **k: df
        ),
        patch.object(data_cleaning.load_data, "load_cems_ids", return_value=cems_ids),
        patch.object(
            data_cleaning.load_data, "load_pudl_table", return_value=generators
        ),
    ):
        result = data_cleaning.add_generators_for_missing_cems_subplants(
            gen_fuel_allocated, 2024
        )

    added = result[result["plant_id_eia"] == 1]
    assert sorted(added["generator_id"]) == ["CT1", "CT2", "ST1"]
    assert (added["subplant_id"] == 1).all()


def test_fill_emissions_for_non_emitting_resources():
    df = pd.DataFrame(
        {
            "energy_source_code": ["SUN", "NG", "NG", "NG", "SUN"],
            "fuel_consumed_mmbtu": [100.0, 0.0, np.nan, 50.0, np.nan],
            "net_generation_mwh": [10.0, -1.0, np.nan, 5.0, np.nan],
            "nox_mass_lb": [np.nan, np.nan, np.nan, 2.0, np.nan],
            "so2_mass_lb": [np.nan, np.nan, np.nan, np.nan, np.nan],
        }
    )

    result = data_cleaning.fill_emissions_for_non_emitting_resources(df)

    # clean fuels and resources that did not consume fuel have zero emissions
    assert (result.loc[0, ["nox_mass_lb", "so2_mass_lb"]] == 0).all()
    assert (result.loc[1, ["nox_mass_lb", "so2_mass_lb"]] == 0).all()
    # emissions stay missing when fuel consumption data is missing, even for clean fuels
    assert result.loc[2, ["nox_mass_lb", "so2_mass_lb"]].isna().all()
    assert result.loc[4, ["nox_mass_lb", "so2_mass_lb"]].isna().all()
    # reported values are not changed, and other missing values are not filled
    assert result.loc[3, "nox_mass_lb"] == 2
    assert np.isnan(result.loc[3, "so2_mass_lb"])
    # data columns that are not emissions are not filled
    assert np.isnan(result.loc[2, "net_generation_mwh"])


def test_remove_generators_without_data():
    df = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2, 2],
            "generator_id": ["A", "A", "B", "B"],
            "report_date": pd.to_datetime(["2024-01-01", "2024-02-01"] * 2),
            "net_generation_mwh": [10.0, np.nan, np.nan, np.nan],
            "fuel_consumed_mmbtu": [np.nan, np.nan, np.nan, np.nan],
            "fuel_consumed_for_electricity_mmbtu": [np.nan, np.nan, np.nan, np.nan],
        }
    )

    result = data_cleaning.remove_generators_without_data(df)

    # generator B does not report any data, so it is removed. Generator A reports data
    # in one month, so both of its months are kept
    assert result["generator_id"].unique().tolist() == ["A"]
    assert len(result) == 2


def test_identify_generator_primary_fuel_breaks_ties_with_esc_1():
    """A generator's primary fuel should be the fuel it consumes the most of for
    electricity, with ties broken by its EIA-860 `energy_source_code_1`.

    Combined cycle steam turbines don't consume fuel themselves (their fuel is reported
    for the combustion turbines), so every energy source code they list has zero fuel.
    Without a tiebreaker, these generators were assigned an arbitrary fuel, e.g. Martin
    (plant 6043) generator 8 was labeled SUN instead of NG. The test data covers:
    - plant 1, ST: a steam turbine with zero fuel for NG, SUN, and DFO, which should be
      assigned its `energy_source_code_1` (NG),
    - plant 1, CT: a generator that consumes fuel, which should be assigned the fuel it
      consumes the most of (NG), even though its `energy_source_code_1` is SUN,
    - plant 2, X: a tie where no fuel matches `energy_source_code_1`, which should be
      broken alphabetically (OG before WO), and
    - plant 2, Y: a tie where `energy_source_code_1` is missing, which should also be
      broken alphabetically.
    """
    gen_fuel_allocated = pd.DataFrame(
        {
            "plant_id_eia": [1] * 6 + [2] * 4,
            "subplant_id": [1] * 10,
            "generator_id": ["ST"] * 3 + ["CT"] * 3 + ["X"] * 2 + ["Y"] * 2,
            "energy_source_code": ["NG", "SUN", "DFO"] * 2 + ["WO", "OG", "NG", "SUN"],
            "fuel_consumed_for_electricity_mmbtu": [
                0.0,
                0.0,
                0.0,
                100.0,
                0.0,
                5.0,
                0.0,
                0.0,
                0.0,
                0.0,
            ],
        }
    )
    gen_esc_1 = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2],
            "generator_id": ["ST", "CT", "X"],
            "energy_source_code_1": ["NG", "SUN", "NG"],
        }
    )

    with patch.object(
        data_cleaning.load_data, "load_pudl_table", return_value=gen_esc_1
    ):
        result = data_cleaning.identify_generator_primary_fuel(
            gen_fuel_allocated, 2023
        ).set_index(["plant_id_eia", "generator_id"])["energy_source_code"]

    assert result[(1, "ST")] == "NG"
    assert result[(1, "CT")] == "NG"
    assert result[(2, "X")] == "OG"
    assert result[(2, "Y")] == "NG"
    # one row per generator
    assert len(result) == 4


def test_assign_fuel_category_to_esc_expanded_eia930_categories():
    """Resources should get the expanded EIA-930 category of the energy source that
    EIA-930 now reports them in, using their prime mover and plant storage category
    where the energy source code isn't enough.

    The expanded category decides which EIA-930 series shapes a resource once its BA
    reports the new energy sources:
        - pumped storage and conventional hydro both report WAT, and are told apart by
          prime mover
        - batteries and other storage both report MWH, and are told apart by prime
          mover; compressed air storage that burns gas keeps its fuel's category
        - solar and wind at plants with hybrid or co-located storage are reported with
          integrated battery storage
    """
    resources = pd.DataFrame(
        [
            ("WAT", "PS", None, "pumped_storage"),
            ("WAT", "HY", None, "hydro"),
            ("MWH", "BA", "standalone", "battery_storage"),
            ("MWH", "FW", "standalone", "other_energy_storage"),
            ("MWH", "CE", "standalone", "other_energy_storage"),
            ("NG", "CE", "hybrid", "natural_gas"),
            ("GEO", "ST", None, "geothermal"),
            ("SUN", "PV", "hybrid", "solar_w_integrated_battery_storage"),
            ("SUN", "PV", "co_located", "solar_w_integrated_battery_storage"),
            ("SUN", "PV", "standalone", "solar"),
            ("SUN", "PV", None, "solar"),
            ("WND", "WT", "hybrid", "wind_w_integrated_battery_storage"),
            ("NG", "CT", "co_located", "natural_gas"),
        ],
        columns=[
            "energy_source_code",
            "prime_mover_code",
            "plant_storage_category",
            "expected",
        ],
    )

    result = helpers.assign_fuel_category_to_esc(
        resources, fuel_category_names=["fuel_category_eia930_expanded"]
    )

    assert result["fuel_category_eia930_expanded"].to_list() == (
        result["expected"].to_list()
    )


def test_identify_partial_cems_plants_keeps_battery_storage_as_eia():
    """At a plant where some subplants report to CEMS, other fossil subplants should
    be shaped with the plant's CEMS data, but battery storage should keep the EIA
    source, since it isn't operated like the plant's combustion units.

    Plant 1 has a gas turbine that reports to CEMS, another gas turbine that doesn't,
    and a battery (e.g. Moss Landing or DeCordova).
    """
    all_data = pd.DataFrame(
        {
            "plant_id_eia": 1,
            "subplant_id": [1, 2, 3],
            "generator_id": ["GT1", "GT2", "BAT"],
            "report_date": pd.Timestamp("2025-01-01"),
            "hourly_data_source": ["cems", "eia", "eia"],
            "plant_primary_fuel": "NG",
            "subplant_primary_fuel": ["NG", "NG", "MWH"],
        }
    )

    result = data_cleaning.identify_partial_cems_plants(all_data)

    assert result.set_index("generator_id")["hourly_data_source"].to_dict() == {
        "GT1": "cems",
        "GT2": "partial_cems_plant",
        "BAT": "eia",
    }


def test_identify_partial_cems_subplants_uses_eia_for_generation_only_units():
    """Subplant-months with a unit that reports generation but no fuel to CEMS should
    use EIA-923 data (shaped with CEMS).

    Units like Healy 2 and Sunnyside 1 leave heat input and emissions blank in every
    operating hour. Before this fix, their subplant-months were labelled "cems", so
    their EIA-923 fuel and emissions were dropped and the subplants showed zero CO2.

    Each subplant has a single unit unless noted:
    - subplant 1: generation but blank fuel in CEMS, fuel in EIA-923 (Healy 2).
    - subplant 2: generation but zero fuel in CEMS, and no fuel in EIA-923 either. It
      still uses EIA-923 data, which keeps its fuel at zero.
    - subplant 3: two units, one idle (no generation or fuel) and one that reports
      less fuel than EIA-923. An idle unit is not missing data, so this stays "cems".
    - subplant 4: two units, one generation-only and one with fuel (a partial-year or
      one-unit version of subplant 1).
    - subplant 5: a normal unit with fuel in CEMS.
    """
    jan = pd.Timestamp("2025-01-01")
    cems = pd.DataFrame(
        {
            "plant_id_eia": 1,
            "subplant_id": [1, 1, 2, 3, 3, 4, 4, 5],
            "emissions_unit_id_epa": ["1", "1", "2", "3A", "3B", "4A", "4B", "5"],
            "report_date": jan,
            "gross_generation_mwh": [100, 50, 100, np.nan, 100, 100, 100, 100],
            "fuel_consumed_mmbtu": [np.nan, np.nan, 0, np.nan, 500, np.nan, 1000, 1000],
        }
    )
    eia923_allocated = pd.DataFrame(
        {
            "plant_id_eia": 1,
            "subplant_id": [1, 2, 3, 4, 5],
            "report_date": jan,
            "fuel_consumed_mmbtu": [1500, 0, 1000, 2000, 1000],
        }
    )
    units_in_subplant = pd.DataFrame(
        {
            "plant_id_eia": 1,
            "subplant_id": [1, 2, 3, 4, 5],
            "units_in_subplant": [1, 1, 2, 2, 1],
        }
    )

    with patch.object(
        data_cleaning,
        "count_total_units_in_subplant",
        return_value=units_in_subplant,
    ):
        result = data_cleaning.identify_partial_cems_subplants(
            2025, cems, eia923_allocated
        )

    assert result.set_index("subplant_id")["hourly_data_source"].to_dict() == {
        1: "partial_cems_subplant",
        2: "partial_cems_subplant",
        3: "cems",
        4: "partial_cems_subplant",
        5: "cems",
    }


def test_generation_only_units_use_eia_fuel_shaped_with_cems_generation():
    """The EIA-923 fuel of a subplant with a generation-only unit should be added to
    the plant, following the unit's CEMS gross generation profile.

    This runs source identification and shaping together, as in the pipeline. The
    plant has two single-unit subplants: subplant 1 only reports generation to CEMS
    (Healy 2), and subplant 2 reports fuel normally. Since subplant 1 has no CEMS fuel
    profile, its EIA-923 fuel has to be shaped with its CEMS gross generation.
    """
    hours = pd.date_range("2025-01-01", periods=2, freq="h", tz="UTC")
    jan = pd.Timestamp("2025-01-01")
    # one unit per subplant, so the unit data is also the subplant data
    cems = pd.DataFrame(
        {
            "plant_id_eia": 1,
            "subplant_id": [1, 1, 2, 2],
            "emissions_unit_id_epa": ["1", "1", "2", "2"],
            "report_date": jan,
            "datetime_utc": list(hours) * 2,
            "gross_generation_mwh": [100.0, 300.0, 200.0, 200.0],
            "fuel_consumed_mmbtu": [np.nan, np.nan, 1e6, 1e6],
            "hg_mass_lb": np.nan,
        }
    )
    eia923_allocated = pd.DataFrame(
        {
            "plant_id_eia": 1,
            "subplant_id": [1, 2],
            "generator_id": ["1", "2"],
            "report_date": jan,
            "plant_primary_fuel": "SUB",
            "subplant_primary_fuel": "SUB",
            "net_generation_mwh": [360.0, 360.0],
            "fuel_consumed_mmbtu": [2e6, 2e6],
            "fuel_consumed_for_electricity_mmbtu": [2e6, 2e6],
            "co2_mass_lb": [4e8, 4e8],
        }
    )
    for column in impute_hourly_profiles.DATA_COLUMNS:
        if column not in eia923_allocated.columns:
            eia923_allocated[column] = 0.0
    units_in_subplant = pd.DataFrame(
        {"plant_id_eia": 1, "subplant_id": [1, 2], "units_in_subplant": 1}
    )

    with patch.object(
        data_cleaning,
        "count_total_units_in_subplant",
        return_value=units_in_subplant,
    ):
        eia923_allocated = data_cleaning.identify_hourly_data_source(
            eia923_allocated, cems, 2025
        )
    remaining_cems, shaped = impute_hourly_profiles.shape_partial_cems_subplants(
        cems.drop(columns="emissions_unit_id_epa"), eia923_allocated, 2025
    )

    sources = eia923_allocated.set_index("subplant_id")["hourly_data_source"].to_dict()
    assert sources == {1: "partial_cems_subplant", 2: "cems"}
    plant_fuel = pd.concat([remaining_cems, shaped])["fuel_consumed_mmbtu"].sum(
        min_count=1
    )
    # subplant 1's EIA fuel is added to subplant 2's CEMS fuel
    assert plant_fuel == pytest.approx(4e6)
    # subplant 1's EIA fuel follows its CEMS generation profile (25%, 75%)
    np.testing.assert_allclose(shaped["fuel_consumed_mmbtu"], [5e5, 1.5e6])
    # subplant 1's EIA net generation also follows its CEMS generation profile
    np.testing.assert_allclose(shaped["net_generation_mwh"], [90, 270])


def test_calculate_subplant_efs_biomass_co2_fraction():
    """The biomass fraction is the share of each subplant-month's CO2 (not fuel) that
    comes from biomass, rounded to 4 decimals to remove floating-point error, and is
    undefined when the subplant-month has no CO2."""
    gen_fuel_allocated = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1, 2, 3],
            "subplant_id": [1, 1, 1, 2, 1, 1],
            "report_date": pd.to_datetime(
                [
                    "2024-01-01",
                    "2024-01-01",
                    "2024-02-01",
                    "2024-01-01",
                    "2024-01-01",
                    "2024-01-01",
                ]
            ),
            "fuel_consumed_mmbtu": [100.0, 100.0, 100.0, 100.0, 0.0, 100.0],
            # natural gas and wood co-fired in January, gas only in February, wood only
            # at subplant 2, no fuel at plant 2, and fuel without CO2 at plant 3
            "co2_mass_lb": [11700.0, 20900.0, 11700.0, 20900.0, 0.0, 0.0],
            "co2_mass_lb_adjusted": [11700.0, 0.0, 11700.0, 0.0, 0.0, 0.0],
        }
    )
    for pollutant in ["ch4", "n2o", "co2e", "nox", "so2"]:
        gen_fuel_allocated[f"{pollutant}_mass_lb"] = 1.0

    result = data_cleaning.calculate_subplant_efs(gen_fuel_allocated).set_index(
        ["plant_id_eia", "subplant_id", "report_date"]
    )["biomass_co2_fraction"]

    assert result[(1, 1, pd.Timestamp("2024-01-01"))] == pytest.approx(
        round(20900 / (11700 + 20900), 4)
    )
    assert result[(1, 1, pd.Timestamp("2024-02-01"))] == 0
    assert result[(1, 2, pd.Timestamp("2024-01-01"))] == 1
    # subplant-months without fuel are dropped
    assert 2 not in result.index.get_level_values("plant_id_eia")
    assert np.isnan(result[(3, 1, pd.Timestamp("2024-01-01"))])


def test_add_missing_location_uses_municipio_as_puerto_rico_city():
    """Puerto Rico plants should use their municipio (reported as the county) as the
    city.

    Puerto Rico has no incorporated cities, so the Census lookup never returns one.
    The test sets up one Puerto Rico plant with a county, one without, and one plant in
    another state, and checks that:
    - a plant whose county is known gets it as its city
    - a plant whose county is missing gets the county found from its coordinates as
      both its county and city
    - plants in other states are unchanged
    """
    plants = pd.DataFrame(
        {
            "plant_id_eia": [61082, 61147, 1],
            "latitude": [17.95, 18.0, 33.46],
            "longitude": [-66.15, -66.76, -87.36],
            "state": ["PR", "PR", "AL"],
            "county": pd.array(["Guayama", pd.NA, "Tuscaloosa"], dtype="string"),
            "city": pd.array([pd.NA, pd.NA, "Tuscaloosa"], dtype="string"),
        }
    )
    # Puerto Rico has no incorporated places, so the lookup finds no city
    with patch.object(
        helpers,
        "search_location_from_coordinates",
        return_value=("PR", "Guayanilla", pd.NA),
    ):
        plants = helpers.add_missing_location(plants)

    # the missing county is filled from the coordinates
    assert plants["county"].tolist() == ["Guayama", "Guayanilla", "Tuscaloosa"]
    # both Puerto Rico plants use their municipio as the city
    assert plants["city"].tolist() == ["Guayama", "Guayanilla", "Tuscaloosa"]


def test_remove_incomplete_hg_data():
    """Hg is only kept for subplants that report to MATS and for months without fuel
    that is not reported in CEMS, and is zero in hours without fuel consumption."""
    jan, feb = pd.Timestamp("2024-01-01"), pd.Timestamp("2024-02-01")
    cems = pd.DataFrame(
        [
            # a missing operating hour stays missing, and an hour without fuel is
            # set to zero
            [1, 1, "A", jan, 100, 0.01],
            [1, 1, "A", jan, 100, np.nan],
            [1, 1, "A", jan, np.nan, np.nan],
            # the same applies in a month when the unit didn't report any Hg
            [1, 1, "A", feb, 100, np.nan],
            [1, 1, "A", feb, np.nan, np.nan],
            # a unit that never reports Hg stays missing, even without fuel
            [1, 2, "G", jan, 50, np.nan],
            [1, 2, "G", jan, np.nan, np.nan],
            # some of the subplant's fuel in January is not reported in CEMS
            [2, 1, "B", jan, 100, 0.02],
            [2, 1, "B", feb, 100, 0.03],
        ],
        columns=[
            "plant_id_eia",
            "subplant_id",
            "emissions_unit_id_epa",
            "report_date",
            "fuel_consumed_mmbtu",
            "hg_mass_lb",
        ],
    )
    eia923_allocated = pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 2],
            "subplant_id": [1, 1, 1],
            "report_date": [jan, jan, feb],
            "fuel_consumed_mmbtu": [300, 50, 100],
            "hourly_data_source": ["cems", "partial_cems_subplant", "cems"],
        }
    )

    result = data_cleaning.remove_incomplete_hg_data(cems, eia923_allocated)

    expected = [0.01, np.nan, 0, np.nan, 0, np.nan, np.nan, np.nan, 0.03]
    np.testing.assert_array_equal(result["hg_mass_lb"].to_numpy(), expected)


def test_aggregate_cems_to_subplant_only_sums_complete_hg():
    """Subplant-hour Hg is missing if any unit that consumed fuel has no Hg, or if no
    unit reported Hg."""
    hours = pd.date_range("2024-01-01", periods=4, freq="h", tz="UTC")
    cems = pd.DataFrame(
        {
            "plant_id_eia": [1] * 8 + [1],
            "subplant_id": [1] * 8 + [2],
            "emissions_unit_id_epa": ["A", "B"] * 4 + ["C"],
            "datetime_utc": list(hours.repeat(2)) + [hours[0]],
            "report_date": pd.Timestamp("2024-01-01"),
            "fuel_consumed_mmbtu": [10, 10, 10, 10, 0, np.nan, 0, 0, 10],
            "hg_mass_lb": [0.1, 0.2, 0.1, np.nan, 0, 0, np.nan, np.nan, np.nan],
        }
    )
    for column in [
        "gross_generation_mwh",
        "co2_mass_lb",
        "ch4_mass_lb",
        "n2o_mass_lb",
        "nox_mass_lb",
        "so2_mass_lb",
        "co2_mass_lb_adjusted",
        "ch4_mass_lb_adjusted",
        "n2o_mass_lb_adjusted",
        "nox_mass_lb_adjusted",
        "so2_mass_lb_adjusted",
    ]:
        cems[column] = 1.0

    result = data_cleaning.aggregate_cems_to_subplant(cems)

    assert "missing_hg" not in result.columns
    np.testing.assert_allclose(
        result["hg_mass_lb"].to_numpy(), [0.3, np.nan, 0, np.nan, np.nan]
    )
    assert result["fuel_consumed_mmbtu"].tolist() == [20, 20, 0, 0, 10]


@pytest.fixture
def plant_6559_allocated() -> pd.DataFrame:
    """Allocated EIA-923 data for plant 6559 in 2025, with the double-counted GT/NG row
    allocated to generator GT8 over two months, and another plant with a generator also
    called GT8, which should never be removed.
    """
    return pd.DataFrame(
        {
            "report_date": pd.to_datetime(
                ["2025-01-01", "2025-02-01", "2025-01-01", "2025-01-01"]
            ),
            "plant_id_eia": [6559, 6559, 6559, 1],
            "generator_id": ["GT8", "GT8", "10", "GT8"],
            "net_generation_mwh": [443_000.0, 443_676.0, 323_802.0, 50.0],
            "fuel_consumed_mmbtu": [3_300_000.0, 3_357_791.0, 3_327_876.0, 500.0],
        }
    )


def test_remove_double_counted_data_for_plant_6559(plant_6559_allocated, caplog):
    """Plant 6559's GT8 data should be removed in 2025 while it still matches the values
    that double count the plant's total, and the other generators and plants kept.
    """
    with caplog.at_level("WARNING"):
        corrected = data_cleaning.remove_double_counted_data_for_plant_6559(
            plant_6559_allocated, 2025
        )
    # both months of plant 6559's GT8 are removed
    assert corrected[["plant_id_eia", "generator_id"]].values.tolist() == [
        [6559, "10"],
        [1, "GT8"],
    ]
    # no warning that the data may have been corrected upstream
    assert caplog.text == ""


def test_remove_double_counted_data_for_plant_6559_other_year(plant_6559_allocated):
    """The data should not change in years other than 2025, which are not affected."""
    corrected = data_cleaning.remove_double_counted_data_for_plant_6559(
        plant_6559_allocated, 2024
    )
    pd.testing.assert_frame_equal(corrected, plant_6559_allocated)


@pytest.mark.parametrize("corrected_generation_mwh", [12_000.0, None])
def test_remove_double_counted_data_for_plant_6559_corrected_upstream(
    plant_6559_allocated, caplog, corrected_generation_mwh
):
    """When GT8's data no longer matches the double-counted values, it should be kept
    and a warning logged, so we know that EIA may have corrected the data and the
    correction can be removed.

    The scenarios are a corrected value, and missing data (e.g. if EIA removes the row).
    """
    is_gt8 = (plant_6559_allocated["plant_id_eia"] == 6559) & (
        plant_6559_allocated["generator_id"] == "GT8"
    )
    plant_6559_allocated.loc[is_gt8, "net_generation_mwh"] = corrected_generation_mwh
    with caplog.at_level("WARNING"):
        corrected = data_cleaning.remove_double_counted_data_for_plant_6559(
            plant_6559_allocated, 2025
        )
    pd.testing.assert_frame_equal(corrected, plant_6559_allocated)
    assert "EIA may have corrected the data" in caplog.text


@pytest.mark.parametrize(
    "year, frontera_kept",
    [(2015, True), (2016, False), (2023, False), (2024, True)],
)
def test_remove_non_grid_connected_plants_uses_excluded_years(year, frontera_kept):
    """A plant in `plants_not_connected_to_grid.csv` should only be removed in the
    years the table lists for it.

    Frontera (55098) sold its output into Mexico from 2016 to 2023 and is connected to
    ERCOT before and after. Zuni (478) has no years listed, so it is removed in every
    year, and plants with an 88XXXX id are always removed.
    """
    df = pd.DataFrame({"plant_id_eia": [55098, 478, 3, 880001]})

    result = data_cleaning.remove_non_grid_connected_plants(df, year)

    # Frontera is kept only outside 2016-2023
    assert (55098 in result["plant_id_eia"].values) == frontera_kept
    # a plant with no listed years is removed in every year
    assert 478 not in result["plant_id_eia"].values
    # an ordinary plant is kept
    assert 3 in result["plant_id_eia"].values
    # 88XXXX plants are removed
    assert 880001 not in result["plant_id_eia"].values


def test_remove_non_grid_connected_plants_keeps_manually_matched_units():
    """CEMS units that the EPA-EIA crosswalk marks "Manual CAMD Excluded" should be
    removed, unless `epa_eia_crosswalk_manual.csv` matches them to an EIA generator.

    CAMD also uses the flag for grid-connected units it did not match, such as
    Okeechobee (60345) unit OCEC1A, which the manual crosswalk matches to generator 1A.
    Plant 99999 is a made-up plant with one excluded unit and one matched unit.
    """
    epa_crosswalk = pd.DataFrame(
        {
            "plant_id_epa": [60345, 99999, 99999],
            "plant_id_eia": [60345, 99999, 99999],
            "emissions_unit_id_epa": ["OCEC1A", "1", "2"],
            "epa_match_type": [
                "Manual CAMD Excluded",
                "Manual CAMD Excluded",
                "3_1_Generator (generators) match on plant and gen IDs",
            ],
        }
    )
    cems = pd.DataFrame(
        {
            "plant_id_eia": [60345, 99999, 99999],
            "emissions_unit_id_epa": ["OCEC1A", "1", "2"],
            "fuel_consumed_mmbtu": [100.0, 50.0, 25.0],
        }
    )

    with patch.object(
        data_cleaning.load_data,
        "load_epa_eia_crosswalk_from_raw",
        return_value=epa_crosswalk,
    ):
        result = data_cleaning.remove_non_grid_connected_plants(cems, 2025)

    kept_units = set(zip(result["plant_id_eia"], result["emissions_unit_id_epa"]))
    # the excluded unit that the manual crosswalk matches is kept
    assert (60345, "OCEC1A") in kept_units
    # the excluded unit with no manual match is removed
    assert (99999, "1") not in kept_units
    # a unit that CAMD matched is kept
    assert (99999, "2") in kept_units
    # no helper columns are left behind
    assert list(result.columns) == list(cems.columns)
