import numpy as np
import openpyxl
from openpyxl.utils import get_column_letter
import pandas as pd
import pytest

import oge.egrid_schema as egrid_schema
import oge.egrid_workbook as egrid_workbook
import oge.load_data as load_data
import oge.output_egrid_file as output_egrid_file
from oge.column_checks import DATA_COLUMNS, HG_DATA_COLUMNS
from oge.egrid_schema import (
    EGRID_CATEGORIES,
    EGRID_SHEETS,
    get_egrid_columns,
    replace_units,
)
from oge.filepaths import reference_table_folder

# number of columns in each sheet of the eGRID2023 U.S. units and metric files, plus
# OGE's subplant sheet
US_COLUMN_COUNTS = {
    "UNT": 33,
    "GEN": 17,
    "SUBP": 136,
    "PLNT": 150,
    "ST": 169,
    "BA": 169,
    "SRL": 169,
    "NRL": 169,
    "US": 167,
    "GGL": 6,
}
METRIC_COLUMN_COUNTS = {
    "UNT": 33,
    "GEN": 19,
    "SUBP": 172,
    "PLNT": 187,
    "ST": 255,
    "BA": 255,
    "SRL": 255,
    "NRL": 255,
    "US": 253,
    "GGL": 9,
}


def headers(columns):
    """Returns the header of each column, keyed by its code."""
    return {code: header for code, header, _ in columns}


@pytest.mark.parametrize("sheet", EGRID_SHEETS)
@pytest.mark.parametrize("metric", [False, True])
def test_column_counts_and_unique_codes(sheet, metric):
    columns = get_egrid_columns(sheet, 2023, metric=metric)
    expected = (METRIC_COLUMN_COUNTS if metric else US_COLUMN_COUNTS)[sheet]
    assert len(columns) == expected
    codes = [code for code, _, _ in columns]
    assert len(set(codes)) == len(codes)


def test_sequence_number_code_uses_data_year():
    assert get_egrid_columns("PLNT", 2025)[0] == (
        "SEQPLT25",
        "Plant file sequence number",
        None,
    )
    assert get_egrid_columns("UNT", 2023)[0][0] == "SEQUNT23"


def test_regional_sheets_share_data_columns():
    us = get_egrid_columns("US", 2023)
    assert us[:3] == [
        ("YEAR", "Data year", None),
        ("USNAMEPCAP", "U.S. nameplate capacity (MW)", None),
        ("USHTIAN", "U.S. annual heat input from combustion (MMBtu)", 1),
    ]
    ba = headers(get_egrid_columns("BA", 2023))
    assert ba["BACODE"] == "Balancing authority code"
    assert ba["BANGENAN"] == "BA annual net generation (MWh)"
    srl = headers(get_egrid_columns("SRL", 2023))
    assert srl["SRCO2RTA"] == (
        "eGRID subregion annual CO2 total output emission rate (lb/MWh)"
    )


def test_metric_columns_convert_units_and_add_gj_columns():
    metric = get_egrid_columns("BA", 2023, metric=True)
    codes = [code for code, _, _ in metric]
    headers_by_code = headers(metric)
    # columns in MWh keep their units and are followed by a column in GJ
    assert codes[codes.index("BANGENAN") + 1] == "BANGENAN2"
    assert headers_by_code["BANGENAN"] == "BA annual net generation (MWh)"
    assert headers_by_code["BANGENAN2"] == "BA annual net generation (GJ)"
    # rates per MWh are converted to kg and followed by a rate per GJ
    assert (
        headers_by_code["BANOXRTA"]
        == "BA annual NOx total output emission rate (kg/MWh)"
    )
    assert (
        headers_by_code["BANOXRTA2"]
        == "BA annual NOx total output emission rate (kg/GJ)"
    )
    # other units are converted without adding a column
    assert headers_by_code["BACO2AN"] == "BA annual CO2 emissions (metric tons)"
    assert headers_by_code["BAHTIAN"] == "BA annual heat input from combustion (GJ)"
    assert headers_by_code["BANOXRA"] == "BA annual NOx input emission rate (kg/GJ)"
    assert headers_by_code["BAHGAN"] == "BA annual Hg emissions (kg)"
    assert "BAHTIAN2" not in headers_by_code
    # units without a metric equivalent are unchanged
    assert headers_by_code["BANAMEPCAP"] == "BA nameplate capacity (MW)"
    assert headers_by_code["BACLPR"] == "BA coal generation percent (resource mix)"


def test_headers_fix_egrid_inconsistencies():
    plant = headers(get_egrid_columns("PLNT", 2023))
    state = headers(get_egrid_columns("ST", 2023))
    # the other unknown/purchased total is labeled renewable in eGRID's plant sheet
    # and nonrenewable in its regional sheets
    assert plant["PLGENATO"] == (
        "Plant annual total nonrenewables other unknown/purchased net generation (MWh)"
    )
    assert state["STGENATO"] == (
        "State annual total nonrenewables other unknown/purchased net generation (MWh)"
    )
    assert state["STNBNOX"] == (
        "State annual NOx nonbaseload output emission rate (lb/MWh)"
    )
    assert plant["CHPCO2E"] == (
        "Plant annual CO2 equivalent emissions CHP adjustment value (tons)"
    )
    assert EGRID_CATEGORIES[14].endswith("per MMBtu)")


def test_replace_units_only_replaces_listed_units():
    units = {"MWh": "GJ"}
    assert replace_units("Direct use (MWh)", units) == "Direct use (GJ)"
    assert replace_units("Total disposition (MWh) without exports", units) == (
        "Total disposition (GJ) without exports"
    )
    assert replace_units("coal percent (resource mix)", units) == (
        "coal percent (resource mix)"
    )
    assert replace_units("nameplate capacity (MW)", units) == (
        "nameplate capacity (MW)"
    )


@pytest.mark.parametrize("sheet", EGRID_SHEETS)
@pytest.mark.parametrize("metric", [False, True])
def test_each_category_is_one_block_of_columns(sheet, metric):
    categories = [category for _, _, category in get_egrid_columns(sheet, 2023, metric)]
    assert set(categories) - {None} <= set(EGRID_CATEGORIES)
    blocks = [
        category
        for i, category in enumerate(categories)
        if category is not None and (i == 0 or categories[i - 1] != category)
    ]
    assert len(blocks) == len(set(blocks))


def test_categories_by_sheet():
    def category_counts(sheet):
        counts = {}
        for _, _, category in get_egrid_columns(sheet, 2023):
            counts[category] = counts.get(category, 0) + 1
        return counts

    assert category_counts("UNT") == {None: 19, 2: 14}
    assert category_counts("GEN") == {None: 15, 1: 2}
    # the subplant sheet has the plant sheet's data columns, without the plant's
    # nonbaseload generation
    assert category_counts("SUBP") == {
        None: 24,
        1: 14,
        2: 22,
        3: 16,
        4: 8,
        5: 8,
        6: 8,
        7: 11,
        8: 4,
        9: 3,
        10: 11,
        11: 4,
        12: 3,
    }
    assert category_counts("PLNT") == {
        None: 37,
        1: 15,
        2: 22,
        3: 16,
        4: 8,
        5: 8,
        6: 8,
        7: 11,
        8: 4,
        9: 3,
        10: 11,
        11: 4,
        12: 3,
    }
    assert category_counts("BA") == {
        None: 4,
        1: 15,
        4: 8,
        5: 8,
        6: 8,
        7: 11,
        8: 4,
        9: 3,
        10: 11,
        11: 4,
        12: 3,
        13: 30,
        14: 30,
        15: 8,
        16: 11,
        17: 11,
    }
    assert category_counts("GGL") == {None: 6}


def test_gj_columns_have_the_category_of_their_column():
    metric = get_egrid_columns("PLNT", 2023, metric=True)
    categories = {code: category for code, _, category in metric}
    assert categories["PLNGENAN"] == categories["PLNGENAN2"] == 1
    assert categories["PLGENACL"] == categories["PLGENACL2"] == 7


@pytest.fixture
def results(tmp_path, monkeypatch):
    """Writes small 2024 annual results and intermediate outputs for two plants in two
    BAs to temporary results and outputs folders.

    Plant 1 (BA1) burns gas and plant 2 (BA2) is solar. BA2 has no coal or other
    generation. Subplant attributes have OGE's fuel category, which the workbook
    doesn't use, and the primary fuel that eGRID's fuel category comes from. Plant 1 has two CEMS units: unit 1 reports Hg in one of its two hours
    and unit 2 does not report Hg. Plant 1 has one generator (GT1) and plant 2 has one
    (PV1), which retired in 2024. The CAMPD facility file and EIA-860 tables are
    replaced by small tables: plant 2 is missing its county from OGE's attributes, so it
    comes from EIA-860.

    Unit 1 has a boiler with its own ID, venting through an operating 200 ft stack and a
    taller retired stack. Unit 2's ID is not a boiler ID, but its generator's heat
    recovery boiler (HRSG) vents through a 150 ft standby stack, which unit 1's
    generator also reaches.

    Both CEMS units and GT1 are in plant 1's gas subplant (1), whose January data come
    from CEMS and June data from EIA-923, so GT1 is not a unit of its own on the unit
    sheet. Plant 2's PV1 is in a subplant without CAMPD units, so it is. Plant 1's
    solar subplant (2) has no units or generators. EIA-923 reports less generation for
    the gas subplant than OGE's results, while the solar subplants match EIA-923.
    """
    monkeypatch.setattr(
        output_egrid_file, "results_folder", lambda rel="": str(tmp_path / rel)
    )
    monkeypatch.setattr(
        output_egrid_file,
        "outputs_folder",
        lambda rel="": str(tmp_path / "outputs" / rel),
    )
    monkeypatch.setattr(
        output_egrid_file,
        "load_campd_facility",
        lambda year: pd.DataFrame(
            {
                "plant_id_eia": [1, 1],
                "emissions_unit_id_epa": ["1", "2"],
                "operating_status_epa": ["Operating", "Operating (Retired 06/30/2024)"],
                "program_code_epa": ["ARP, CSOSG2", "ARP"],
                "unit_type_epa": ["Combined cycle", "Combustion turbine"],
                "so2_controls_epa": [pd.NA, pd.NA],
                "nox_controls_epa": [
                    "Water Injection (Retired Jun 01, 2024)|"
                    "Selective Catalytic Reduction",
                    "Low NOx Burner Technology (Dry Bottom only)",
                ],
                "hg_controls_epa": [pd.NA, "Halogenated PAC Sorbent Injection"],
                "commercial_operation_date_epa": pd.to_datetime(
                    ["2001-06-01", "1975-01-01"]
                ),
            }
        ),
    )
    pudl_tables = {
        # GT1 has two boilers in EIA-860's associations, a third that PUDL inferred,
        # and a fourth that EIA-860's boiler data doesn't have. Only the first two are
        # counted. PV1 has no boilers
        "core_eia860__assn_boiler_generator": pd.DataFrame(
            {
                "plant_id_eia": [1, 1, 1, 1],
                "generator_id": ["GT1", "GT1", "GT1", "GT1"],
                "boiler_id": ["B1", "B2", "B3", "GT1"],
                "bga_source": ["eia860_org", "eia860_org", "string_assn", "eia860_org"],
            }
        ),
        "core_eia860__scd_boilers": pd.DataFrame(
            {
                "plant_id_eia": [1, 1, 1, 1],
                "boiler_id": ["B1", "B2", "B3", "GT1"],
                "boiler_status": ["OP", "RE", "OP", None],
            }
        ),
        "core_eia860__scd_generators": pd.DataFrame(
            {
                "plant_id_eia": [1, 2],
                "generator_id": ["GT1", "PV1"],
                "operational_status_code": ["op", "RE"],
                "energy_source_code_1": ["NG", "SUN"],
                "capacity_mw": [100.0, 50.0],
            }
        ),
        "core_eia__entity_plants": pd.DataFrame(
            {
                "plant_id_eia": [1, 2],
                "plant_name_eia": ["Gas Plant EIA", "Solar Plant EIA"],
                "state": ["TX", "AZ"],
                "county": ["Travis EIA", "Pima"],
                "latitude": [30.5, 32.5],
                "longitude": [-97.5, -111.5],
                "state_id_fips": ["48", "04"],
                "county_id_fips": ["48453", "04019"],
            }
        ),
        "core_eia860__scd_plants": pd.DataFrame(
            {
                "plant_id_eia": [1, 2],
                "transmission_distribution_owner_name": ["Wires Co", "Wires Co"],
                "transmission_distribution_owner_id": [10, 10],
                "utility_id_eia": [20, 21],
                "sector_id_eia": [2, 1],
            }
        ),
        "core_pudl__codes_subdivisions": pd.DataFrame(
            {
                "country_code": ["USA", "USA", "CAN"],
                "subdivision_code": ["TX", "AZ", "AB"],
                "state_id_fips": ["48", "04", pd.NA],
            }
        ),
        "core_eia__entity_utilities": pd.DataFrame(
            {"utility_id_eia": [20, 21], "utility_name_eia": ["Gas Co", "Solar Co"]}
        ),
        "core_eia860__assn_boiler_stack_flue": pd.DataFrame(
            {
                "plant_id_eia": [1, 1, 1],
                "boiler_id": ["1", "1", "HRSG"],
                "stack_flue_id_eia": ["S1", "S1OLD", "S2"],
            }
        ),
    }
    monkeypatch.setattr(
        output_egrid_file,
        "load_raw_eia860_stack_heights",
        lambda year: pd.DataFrame(
            {
                "plant_id_eia": [1, 1, 1],
                "stack_flue_id_eia": ["S1", "S1OLD", "S2"],
                "operational_status_code": ["OP", "RE", "SB"],
                "stack_height_ft": [200.0, 300.0, 150.0],
            }
        ),
    )
    monkeypatch.setattr(
        output_egrid_file,
        "load_unit_to_boiler_associations",
        lambda year: pd.DataFrame(
            {
                "plant_id_eia": [1, 1, 1],
                "emissions_unit_id_epa": ["1", "1", "2"],
                "boiler_id": ["1", "HRSG", "HRSG"],
            }
        ),
    )
    monkeypatch.setattr(
        output_egrid_file,
        "load_pudl_table",
        lambda table, year=None, columns=None: pudl_tables[table],
    )
    plant_folder = tmp_path / "2024/plant_data"
    (plant_folder / "annual/us_units").mkdir(parents=True)
    plant_data = pd.DataFrame(
        {
            "plant_id_eia": [1, 2],
            "plant_name_eia": ["Gas Plant", "Solar Plant"],
            "ba_code": ["BA1", "BA2"],
            "state": ["TX", "AZ"],
            "county": ["Travis", None],
            "capacity_mw": [100.0, 50.0],
            # the gas plant's capacity factor is low, so it is fully nonbaseload, and
            # solar plants have no nonbaseload factor
            "capacity_factor": [0.0011, 0.0011],
            "nonbaseload_factor": [1.0, np.nan],
            "net_generation_mwh": [1000.0, 500.0],
            "fuel_consumed_mmbtu": [12000.0, 0.0],
            "fuel_consumed_for_electricity_mmbtu": [10000.0, 0.0],
            "co2_mass_lb": [2_000_000.0, 0.0],
            "co2_mass_lb_adjusted": [1_500_000.0, 0.0],
            "co2_mass_lb_for_electricity_adjusted": [1_000_000.0, 0.0],
            "co2e_mass_lb_for_electricity_adjusted": [1_100_000.0, 0.0],
            "generated_co2_rate_lb_per_mwh_for_electricity_adjusted": [1000.0, 0.0],
        }
    )
    # OGE's other data columns are zero, and Hg is incomplete for the year
    for column in DATA_COLUMNS:
        if column not in plant_data:
            plant_data[column] = 0.0
    for column in HG_DATA_COLUMNS:
        plant_data[column] = np.nan
    plant_data.to_csv(plant_folder / "annual/us_units/plant_data.csv", index=False)
    plant_data[["plant_id_eia", "plant_name_eia", "ba_code", "state"]].assign(
        latitude=[30.0, 32.0],
        longitude=[-97.0, -111.0],
        plant_primary_fuel=["NG", "SUN"],
        fuel_category=["natural_gas", "solar"],
        nerc_region=["TRE", "WECC"],
        egrid_subregion=["ERCT", "AZNM"],
    ).to_csv(plant_folder / "plant_static_attributes.csv", index=False)
    # monthly subplant data: plant 1 has a gas subplant that runs in January and June
    # and a solar subplant that runs in June, and plant 2 is solar
    (plant_folder / "monthly/us_units").mkdir(parents=True)
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 2],
            "subplant_id": [1, 1, 2, 1],
            "report_date": ["2024-01-01", "2024-06-01", "2024-06-01", "2024-06-01"],
            "fuel_consumed_mmbtu": [7000.0, 5000.0, 100.0, 1000.0],
            "fuel_consumed_for_electricity_mmbtu": [6000.0, 4000.0, 100.0, 1000.0],
            "net_generation_mwh": [600.0, 400.0, 30.0, 500.0],
            "nox_mass_lb": [20.0, 10.0, 0.0, 0.0],
            "nox_mass_lb_adjusted": [20.0, 10.0, 0.0, 0.0],
            "nox_mass_lb_for_electricity_adjusted": [16.0, 8.0, 0.0, 0.0],
            "so2_mass_lb": [0.0] * 4,
            "co2_mass_lb": [8000.0, 6000.0, 0.0, 0.0],
            "ch4_mass_lb": [1.0, 1.0, 0.0, 0.0],
            "n2o_mass_lb": [0.1, 0.1, 0.0, 0.0],
            "co2e_mass_lb": [8100.0, 6100.0, 0.0, 0.0],
            "hg_mass_lb": [0.5, None, None, None],
            "co2_mass_lb_for_electricity_adjusted": [6000.0, 4000.0, 0.0, 0.0],
        }
    ).assign(
        so2_mass_lb_for_electricity_adjusted=0.0,
        ch4_mass_lb_for_electricity_adjusted=0.0,
        n2o_mass_lb_for_electricity_adjusted=0.0,
        co2e_mass_lb_for_electricity_adjusted=0.0,
    ).to_csv(plant_folder / "monthly/us_units/subplant_data.csv", index=False)
    # annual subplant data, which the subplant and plant sheets sum. Generation, heat
    # input and NOx are the sums of the monthly data, while the gas subplant's CO2 is
    # larger, so its tons and adjustments are easy to read. Its Hg is blank, since
    # its June Hg is missing
    subplant_data = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2],
            "subplant_id": [1, 2, 1],
            "net_generation_mwh": [1000.0, 30.0, 500.0],
            "fuel_consumed_mmbtu": [12000.0, 100.0, 1000.0],
            "fuel_consumed_for_electricity_mmbtu": [10000.0, 100.0, 1000.0],
            "co2_mass_lb": [2_000_000.0, 0.0, 0.0],
            "co2_mass_lb_adjusted": [1_500_000.0, 0.0, 0.0],
            "co2_mass_lb_for_electricity_adjusted": [1_000_000.0, 0.0, 0.0],
            "co2e_mass_lb_for_electricity_adjusted": [1_100_000.0, 0.0, 0.0],
            "nox_mass_lb": [30.0, 0.0, 0.0],
            "nox_mass_lb_adjusted": [30.0, 0.0, 0.0],
            "nox_mass_lb_for_electricity_adjusted": [24.0, 0.0, 0.0],
        }
    )
    for column in DATA_COLUMNS:
        if column not in subplant_data:
            subplant_data[column] = 0.0
    for column in HG_DATA_COLUMNS:
        subplant_data[column] = np.nan
    subplant_data.to_csv(
        plant_folder / "annual/us_units/subplant_data.csv", index=False
    )
    # the gas subplant's January data is from CEMS, converted to net generation with
    # its own EIA-923 data, and its June data from EIA
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 2],
            "subplant_id": [1, 1, 2, 1],
            "report_date": ["2024-01-01", "2024-06-01", "2024-06-01", "2024-06-01"],
            "data_source": ["CEMS", "EIA", "EIA", "EIA"],
            "net_generation_method": ["1_annual_subplant_ratio", None, None, None],
        }
    ).to_csv(plant_folder / "plant_metadata.csv", index=False)
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2],
            "subplant_id": [1, 2, 1],
            "subplant_primary_fuel": ["NG", "SUN", "SUN"],
            "fuel_category": ["natural_gas", "solar", "solar"],
            "subplant_primary_prime_mover_code": ["CT", "PV", "PV"],
            "capacity_mw": [100.0, 20.0, 50.0],
        }
    ).to_csv(plant_folder / "subplant_attributes.csv", index=False)
    outputs_folder = tmp_path / "outputs/2024"
    outputs_folder.mkdir(parents=True)
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1],
            "emissions_unit_id_epa": ["1", "1", "2", "2"],
            "subplant_id": [1, 1, 1, 1],
            "report_date": ["2024-01-01", "2024-06-01", "2024-06-01", "2024-10-01"],
            "energy_source_code": ["NG"] * 4,
            "operating_time_hours": [1.0, 0.5, 1.0, 0.0],
            "fuel_consumed_mmbtu": [100.0, 50.0, 80.0, None],
            "nox_mass_lb": [10.0, 10.0, 4.0, None],
            "so2_mass_lb": [None, None, 2.0, None],
            "co2_mass_lb": [4000.0, 2000.0, 1000.0, None],
            "hg_mass_lb": [0.25, None, None, None],
            "nox_mass_measurement_code": ["Measured", "Substitute", "Measured", None],
            "so2_mass_measurement_code": ["Measured"] * 4,
            "co2_mass_measurement_code": ["Measured", "Measured", "Imputed", None],
            "hg_mass_measurement_code": ["Measured", "Unavailable", None, None],
        }
    ).to_csv(outputs_folder / "cems_cleaned_2024.csv.zip", index=False)
    # EIA-923 data allocated to generators: GT1's January data came from CEMS
    pd.DataFrame(
        {
            "report_date": ["2024-01-01", "2024-06-01", "2024-01-01"],
            "plant_id_eia": [1, 1, 2],
            "generator_id": ["GT1", "GT1", "PV1"],
            "subplant_id": [1, 1, 1],
            "prime_mover_code": ["GT", "GT", "PV"],
            "hourly_data_source": ["cems", "eia", "eia"],
            "net_generation_mwh": [600.0, 400.0, 500.0],
            "fuel_consumed_mmbtu": [7000.0, 5000.0, 0.0],
            "nox_mass_lb": [20.0, 10.0, 0.0],
            "so2_mass_lb": [0.0, 0.0, 0.0],
            "co2_mass_lb": [8000.0, 6000.0, 0.0],
        }
    ).to_csv(outputs_folder / "eia923_allocated_2024.csv.zip", index=False)
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2],
            "emissions_unit_id_epa": ["1", "2", None],
            "generator_id": ["GT1", "GT1", "PV1"],
            "subplant_id": [1, 1, 1],
            "generator_operating_date": ["2001-06-01", "2001-06-01", "2015-03-01"],
            "generator_retirement_date": [None, None, "2024-09-30"],
        }
    ).to_csv(outputs_folder / "subplant_crosswalk_2024.csv.zip", index=False)
    # EIA-923 data by subplant and energy source: plant 1's gas subplant burned a
    # little coal in January
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 2],
            "subplant_id": [1, 1, 2, 1],
            "report_date": ["2024-01-01", "2024-01-01", "2024-06-01", "2024-06-01"],
            "energy_source_code": ["NG", "BIT", "SUN", "SUN"],
            "net_generation_mwh": [590.0, 10.0, 30.0, 500.0],
            "fuel_consumed_mmbtu": [6900.0, 100.0, 100.0, 1000.0],
        }
    ).to_csv(outputs_folder / "subplant_eia923_2024.csv.zip", index=False)
    # electric allocation factors of CHP plants: plant 1's second subplant is not CHP
    # and has a negative thermal output, and plant 2 is in the file but is not flagged
    # as CHP in the results
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2],
            "subplant_id": [1, 2, 1],
            "report_date": ["2024-01-01", "2024-06-01", "2024-06-01"],
            "energy_source_code": ["NG", "NG", "SUN"],
            "gross_thermal_output_for_heating_mmbtu": [1000.0, -100.0, 50.0],
        }
    ).to_csv(outputs_folder / "electric_allocation_factors_2024.csv.zip", index=False)
    # grid gross loss results for two interconnections, the U.S., and records that
    # couldn't be placed in an interconnection
    (tmp_path / "2024/grid_gross_loss").mkdir(parents=True)
    pd.DataFrame(
        {
            "report_date": ["2024-01-01"] * 4,
            "region": ["maui", "eastern", np.nan, "united_states"],
            "net_generation_mwh": [1000.0, 9000.0, 100.0, 10100.0],
            "international_imports_mwh": [0.0, 200.0, 0.0, 200.0],
            "interregional_imports_mwh": [0.0, 50.0, 0.0, 0.0],
            "self_supplied_direct_use_mwh": [10.0, 60.0, 0.0, 70.0],
            "customer_sited_sales_mwh": [40.0, 190.0, 0.0, 230.0],
            "losses_mwh": [45.0, 400.0, 5.0, 450.0],
            "grid_gross_loss": [45.0 / 950.0, 400.0 / 9000.0, 0.05, 450.0 / 10000.0],
        }
    ).to_csv(tmp_path / "2024/grid_gross_loss/grid_gross_loss.csv", index=False)
    return tmp_path


def test_plant_table(results):
    """The plant sheet should sum each plant's subplants, with plant attributes from
    OGE's plant results. Plant 1 is its gas subplant plus a solar subplant with 30 MWh
    and 100 MMBtu of solar thermal heat input.
    """
    plants = output_egrid_file.build_plant_table(2024, "2024/")
    # plants are sorted by state and numbered in that order
    assert list(plants["PNAME"]) == ["Solar Plant", "Gas Plant"]
    assert list(plants["SEQPLT24"]) == [1, 2]
    assert list(plants["YEAR"]) == [2024, 2024]
    gas = plants.set_index("ORISPL").loc[1]
    # masses in tons are converted from lb, and masses in lbs are not
    assert gas["PLCO2AN"] == 500.0
    assert gas["UNCO2"] == 1000.0
    # the output rate divides the gas subplant's CO2 by both subplants' generation
    assert gas["PLCO2RTA"] == pytest.approx(1_000_000 / 1030)
    assert gas["PLHTIANT"] == 10100.0
    assert gas["UNHTIT"] == 12100.0
    assert gas["LAT"] == 30.0
    assert gas["PLPRMFL"] == "NG"
    assert gas["PLCO2EQA"] == 550.0


def test_plant_ozone_season_and_combustion_heat_input(results):
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    # combustion heat input leaves out plant 1's solar subplant
    assert plants.loc[1, "PLHTIAN"] == 10000.0
    assert plants.loc[1, "UNHTI"] == 12000.0
    # the ozone season is May to September
    assert plants.loc[1, "PLHTIOZ"] == 4000.0
    assert plants.loc[1, "PLHTIOZT"] == 4100.0
    assert plants.loc[1, "UNHTIOZ"] == 5000.0
    assert plants.loc[1, "UNHTIOZT"] == 5100.0
    assert plants.loc[1, "PLNGENOZ"] == 430.0
    assert plants.loc[1, "PLNOXOZ"] == 0.004
    assert plants.loc[1, "UNNOXOZ"] == 0.005
    # plants without combustion subplants have no combustion heat input
    assert plants.loc[2, "PLHTIAN"] == 0
    assert plants.loc[2, "PLHTIOZT"] == 1000.0


def test_plant_generation_by_fuel(results):
    """Each plant's generation by fuel should split its subplants' net generation among
    the fuels they generated from in EIA-923, so the plant sheet shows the fuels each
    plant actually used, while the regional sheets group the same subplants by primary
    fuel.

    Plant 1's gas subplant generated 10 of its 600 MWh in January from coal in EIA-923,
    and has no EIA-923 data in June, so its June generation is assigned to its primary
    fuel.
    """
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    assert plants.loc[1, "PLGENAGS"] == 990.0
    assert plants.loc[1, "PLGENASO"] == 30.0
    assert plants.loc[1, "PLGENACL"] == 10.0
    assert plants.loc[1, "PLGENATN"] == 1000.0
    assert plants.loc[1, "PLGENATR"] == 30.0
    assert plants.loc[1, "PLGENATH"] == 30.0
    assert plants.loc[1, "PLGENACY"] == 1000.0
    assert plants.loc[1, "PLGENACN"] == 30.0
    assert plants.loc[2, "PLGENASO"] == 500.0
    assert plants.loc[2, "PLGENACY"] == 0


def test_generation_by_fuel_splits_eia923_fuels(results):
    """Each subplant-month's net generation should be split by the shares of its EIA-923
    net generation from each eGRID fuel category, and assigned to its primary fuel's
    category where EIA-923 can't split it.

    The split keeps OGE's net generation, which can come from CEMS and differ from
    EIA-923's, while counting secondary fuels in their own fuel groups, as eGRID does.

    - Subplant 1 generated from gas, coal and municipal solid waste in EIA-923, so its
      OGE generation is split by their shares, and all of it is combustion.
    - Subplant 2's EIA-923 fuels have opposite signs, and subplant 3's EIA-923 total is
      negative, so neither is split.
    - Subplant 4 has no EIA-923 data and blank net generation, which stays blank only
      in its primary fuel's groups.
    """
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1, 1, 1],
            "subplant_id": [1, 1, 1, 2, 2, 3],
            "report_date": ["2024-01-01"] * 6,
            "energy_source_code": ["NG", "BIT", "MSW", "NG", "SUN", "NG"],
            "net_generation_mwh": [50.0, 25.0, 25.0, -5.0, 20.0, -10.0],
        }
    ).to_csv(results / "outputs/2024/subplant_eia923_2024.csv.zip", index=False)
    subplants = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1],
            "subplant_id": [1, 2, 3, 4],
            "report_date": pd.to_datetime(["2024-01-01"] * 4),
            "net_generation_mwh": [200.0, 50.0, -10.0, np.nan],
            output_egrid_file.EGRID_FUEL_CATEGORY: ["gas", "solar", "gas", "gas"],
        }
    )
    split = output_egrid_file.split_by_eia923_fuel(
        subplants,
        output_egrid_file.calculate_eia923_fuel_shares(
            "2024/", 2024, "net_generation_mwh"
        ),
        "net_generation_mwh",
        output_egrid_file.GENERATION_BY_FUEL_COLUMNS,
    )
    split = split.set_index("subplant_id")
    # subplant 1's OGE generation is split by its EIA-923 shares
    assert split.loc[1, "net_generation_mwh_gas"] == 100.0
    assert split.loc[1, "net_generation_mwh_coal"] == 50.0
    assert split.loc[1, "net_generation_mwh_biomass"] == 50.0
    assert split.loc[1, "net_generation_mwh_combustion"] == 200.0
    assert split.loc[1, "net_generation_mwh_renewable"] == 50.0
    # subplants 2 and 3 are assigned to their primary fuel
    assert split.loc[2, "net_generation_mwh_solar"] == 50.0
    assert split.loc[2, "net_generation_mwh_gas"] == 0
    assert split.loc[3, "net_generation_mwh_gas"] == -10.0
    # subplant 4's blank generation is blank in its groups and zero in the others
    assert pd.isna(split.loc[4, "net_generation_mwh_gas"])
    assert pd.isna(split.loc[4, "net_generation_mwh_combustion"])
    assert split.loc[4, "net_generation_mwh_coal"] == 0
    # the split keeps each subplant's net generation
    fuels = [
        f"net_generation_mwh_{fuel}" for fuel in output_egrid_file.EGRID_FUEL_CATEGORIES
    ]
    assert split.loc[[1, 2, 3], fuels].sum(axis=1).tolist() == [200.0, 50.0, -10.0]


def test_generation_by_fuel_checks_negative_energy_sources(results):
    """A subplant-month with a negative energy source should not be split, even where a
    positive energy source of the same eGRID fuel category cancels it out.

    Shares are checked for negative values before the energy sources are summed by
    fuel category. Otherwise, a coal subplant with BIT +50, SUB -10 and NG +10 MWh
    would sum to coal +40 and gas +10, with no negative category, and be split 80/20
    instead of being assigned to its primary fuel.
    """
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1],
            "subplant_id": [1, 1, 1],
            "report_date": ["2024-01-01"] * 3,
            "energy_source_code": ["BIT", "SUB", "NG"],
            "net_generation_mwh": [50.0, -10.0, 10.0],
        }
    ).to_csv(results / "outputs/2024/subplant_eia923_2024.csv.zip", index=False)
    shares = output_egrid_file.calculate_eia923_fuel_shares(
        "2024/", 2024, "net_generation_mwh"
    )
    # the subplant-month has no shares
    assert shares.empty
    subplants = pd.DataFrame(
        {
            "plant_id_eia": [1],
            "subplant_id": [1],
            "report_date": pd.to_datetime(["2024-01-01"]),
            "net_generation_mwh": [100.0],
            output_egrid_file.EGRID_FUEL_CATEGORY: ["coal"],
        }
    )
    split = output_egrid_file.split_by_eia923_fuel(
        subplants,
        shares,
        "net_generation_mwh",
        output_egrid_file.GENERATION_BY_FUEL_COLUMNS,
    )
    # all of the subplant's generation is assigned to its primary fuel
    assert split.loc[0, "net_generation_mwh_coal"] == 100.0
    assert split.loc[0, "net_generation_mwh_gas"] == 0


@pytest.fixture
def solar_thermal_results(results):
    """The results fixture with plant 2's solar subplant changed to a solar thermal
    plant with gas backup, like Ivanpah.

    In EIA-923, the subplant burned gas for 60% of its June fuel consumed (EIA-923
    reports solar thermal's heat equivalent as fuel consumed) and generated 10% of its
    June net generation from gas. Its primary fuel is still solar.
    """
    path = results / "outputs/2024/subplant_eia923_2024.csv.zip"
    eia923 = pd.read_csv(path)
    eia923 = pd.concat(
        [
            eia923[eia923["plant_id_eia"] == 1],
            pd.DataFrame(
                {
                    "plant_id_eia": [2, 2],
                    "subplant_id": [1, 1],
                    "report_date": ["2024-06-01"] * 2,
                    "energy_source_code": ["NG", "SUN"],
                    "net_generation_mwh": [50.0, 450.0],
                    "fuel_consumed_mmbtu": [600.0, 400.0],
                }
            ),
        ]
    )
    eia923.to_csv(path, index=False)
    return results


def test_plant_combustion_heat_input_splits_eia923_fuels(solar_thermal_results):
    """Each plant's combustion heat input should split its subplants' heat input by the
    fuels they consumed in EIA-923, on the same basis as the plant's combustion
    generation, so that the plant's heat rate and input rates describe the fuels it
    burned.

    Before the split, plant 2's solar thermal subplant had no combustion heat input or
    generation, because its primary fuel is solar. The regional sheets still group it
    with solar, since they describe fleets.
    """
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    # 60% of the subplant's 1000 MMBtu of heat input is combustion, all in June
    assert plants.loc[2, "PLHTIAN"] == pytest.approx(600.0)
    assert plants.loc[2, "PLHTIOZ"] == pytest.approx(600.0)
    assert plants.loc[2, "PLHTIOZT"] == 1000.0
    # 10% of its 500 MWh is gas, which is combustion generation
    assert plants.loc[2, "PLGENAGS"] == pytest.approx(50.0)
    assert plants.loc[2, "PLGENASO"] == pytest.approx(450.0)
    assert plants.loc[2, "PLGENACY"] == pytest.approx(50.0)
    # the heat rate divides combustion heat input by combustion generation, in Btu/kWh
    assert plants.loc[2, "PLHTRT"] == pytest.approx(600.0 * 1000 / 50.0)
    # plant 1's fuels are all combustion, so its combustion heat input doesn't change
    assert plants.loc[1, "PLHTIAN"] == 10000.0
    # the regional sheets group the subplant with solar
    states = output_egrid_file.build_region_table(2024, "2024/", "ST")
    states = states.set_index("PSTATABB")
    assert states.loc["AZ", "STHTIAN"] == 0
    assert states.loc["AZ", "STGENASO"] == 500.0


def test_plant_cems_heat_input_is_combustion(solar_thermal_results):
    """Heat input measured by CEMS should all count as combustion heat input, rather
    than being split by EIA-923's fuel consumed.

    CEMS only measures the fuel burned in combustion units, while EIA-923 also reports
    solar thermal's heat equivalent as fuel consumed. Splitting Ivanpah's CEMS heat
    input, which is all gas, by EIA-923's shares kept only 17% of it, and made its CO2
    input rate about five times the gas emission factor.
    """
    path = solar_thermal_results / "2024/plant_data/plant_metadata.csv"
    metadata = pd.read_csv(path)
    metadata.loc[metadata["plant_id_eia"] == 2, "data_source"] = "CEMS"
    metadata.to_csv(path, index=False)
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    assert plants.loc[2, "PLHTIAN"] == 1000.0
    assert plants.loc[2, "PLHTIOZ"] == 1000.0
    # generation is still split by EIA-923's net generation
    assert plants.loc[2, "PLGENACY"] == pytest.approx(50.0)


def test_fuel_groups_use_egrid_fuel_categories():
    """eGRID's fuel groups should be made of eGRID's fuel categories, the
    fuel_category_egrid of each energy source code in energy_source_groups.csv.

    - Every eGRID fuel category is in exactly one of eGRID's eleven fuels, so no
      generation is counted twice or left out of the generation by fuel.
    - Nonrenewable and renewable, and combustion and noncombustion, together cover every
      category except other unknown/purchased fuel, as in eGRID.
    """
    groups = output_egrid_file.EGRID_FUEL_GROUPS
    fuels = ["coal", "oil", "gas", "nuclear", "hydro", "biomass", "wind", "solar"]
    fuels += ["geothermal", "other_fossil", "other"]
    categories = [category for fuel in fuels for category in groups[fuel]]
    assert len(categories) == len(set(categories))
    energy_source_groups = pd.read_csv(
        reference_table_folder("energy_source_groups.csv")
    )
    assert set(categories) == set(
        energy_source_groups[output_egrid_file.EGRID_FUEL_CATEGORY].dropna()
    )
    assert sorted(groups["nonrenewable"] + groups["renewable"] + groups["other"]) == (
        sorted(categories)
    )
    assert sorted(
        groups["combustion"] + groups["noncombustion"] + groups["other"]
    ) == sorted(categories)
    # every plant fuel category code is one of eGRID's fuels
    assert set(output_egrid_file.PLANT_FUEL_CATEGORIES) == set(fuels)


def test_subplant_fuel_categories_follow_egrid(results):
    """Each subplant should get eGRID's fuel category of its primary fuel, not OGE's
    fuel category.

    The subplants are set up with the fuels where the two differ: butane is
    petroleum in OGE and gas in eGRID, blast furnace gas is natural gas in OGE and other
    fossil in eGRID, municipal solid waste is waste in OGE and biomass in eGRID, and
    batteries and pumped storage are storage in OGE, but other unknown/purchased fuel
    and hydro in eGRID.
    """
    pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 1, 1],
            "subplant_id": [1, 2, 3, 4, 5],
            "subplant_primary_fuel": ["BU", "BFG", "MSW", "MWH", "WAT"],
            "fuel_category": [
                "petroleum",
                "natural_gas",
                "waste",
                "storage",
                "storage",
            ],
            "subplant_primary_prime_mover_code": ["GT", "ST", "ST", "BA", "PS"],
        }
    ).to_csv(results / "2024/plant_data/subplant_attributes.csv", index=False)
    subplants = output_egrid_file.load_subplant_fuel_categories("2024/")
    assert subplants[output_egrid_file.EGRID_FUEL_CATEGORY].tolist() == [
        "gas",
        "other_fossil",
        "biomass",
        "other",
        "hydro",
    ]
    # the prime mover is kept, for the pumped storage flag
    assert subplants["subplant_primary_prime_mover_code"].tolist()[-1] == "PS"


def test_plant_attributes_use_oge_then_eia860(results):
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    # OGE's attributes are used where OGE has them, and EIA-860's otherwise
    assert plants.loc[1, "PNAME"] == "Gas Plant"
    assert plants.loc[1, "CNTYNAME"] == "Travis"
    assert plants.loc[2, "CNTYNAME"] == "Pima"
    assert plants.loc[1, "OPRNAME"] == "Wires Co"
    assert plants.loc[1, "UTLSRVID"] == 20
    assert plants.loc[1, "UTLSRVNM"] == "Gas Co"
    assert plants.loc[1, "SECTOR"] == "IPP Non-CHP"
    assert plants.loc[2, "SECTOR"] == "Electric Utility"
    assert plants.loc[1, "NERC"] == "TRE"
    # the eGRID subregion comes from OGE's plant attributes, with eGRID's name
    assert plants.loc[1, "SUBRGN"] == "ERCT"
    assert plants.loc[2, "SRNAME"] == "WECC Southwest"
    assert plants.loc[1, "FIPSST"] == "48"
    assert plants.loc[1, "FIPSCNTY"] == "453"


def test_unit_table(results):
    """The unit sheet should have each CEMS unit's annual and ozone season totals from
    OGE's cleaned CEMS data, with its attributes from the CAMPD facility file, its
    stack height from EIA-860 and its CEMS measurement codes as sources.
    """
    units = output_egrid_file.build_unit_table(2024, "2024/")
    # units are sorted by state, so plant 2's generator (AZ) comes first, and a
    # plant's units are sorted by ID. GT1 is in the CEMS units' subplant, so it isn't
    # a unit of its own
    assert list(units["UNITID"]) == ["PV1", "1", "2"]
    assert list(units["SEQUNT24"]) == [1, 2, 3]
    units = units[units["CAPDFLAG"] == "Yes"].set_index("UNITID")
    assert list(units.index) == ["1", "2"]
    assert list(units["PNAME"]) == ["Gas Plant", "Gas Plant"]
    assert units.loc["1", "ORISPL"] == 1
    assert units.loc["1", "FUELU1"] == "NG"
    # operating hours count the hours with any operation
    assert units.loc["1", "HRSOP"] == 2
    assert units.loc["2", "HRSOP"] == 1
    # each unit has one generator in the subplant crosswalk
    assert list(units["NUMGEN"]) == [1, 1]
    assert units.loc["1", "HTIAN"] == 150.0
    # the ozone season is May to September
    assert units.loc["1", "HTIOZ"] == 50.0
    assert units.loc["1", "NOXOZ"] == 0.005
    assert units.loc["2", "HTIOZ"] == 80.0
    # masses are converted from lb to tons
    assert units.loc["1", "CO2AN"] == 3.0
    assert units.loc["1", "NOXAN"] == 0.01
    # Hg is the sum of the hours with Hg, and is blank for units without Hg
    assert units.loc["1", "HGAN"] == 0.25
    assert pd.isna(units.loc["2", "HGAN"])
    # pollutants that a unit does not report are blank
    assert pd.isna(units.loc["1", "SO2AN"])
    assert units.loc["2", "SO2AN"] == 0.001
    # unit attributes come from the CAMPD facility file, as eGRID codes
    assert units.loc["1", "PRGCODE"] == "ARP, CSOSG2"
    assert units.loc["1", "UNTOPST"] == "OP"
    assert units.loc["2", "UNTOPST"] == "OP"
    assert units.loc["1", "BOTFIRTY"] == "CC"
    # the prime mover follows from the CAMPD unit type, as in eGRID
    assert units.loc["1", "PRMVR"] == "CT"
    assert units.loc["2", "PRMVR"] == "GT"
    assert units.loc["1", "NOXCTLDV"] == "H2O,SCR"
    assert units.loc["2", "NOXCTLDV"] == "LNB"
    assert pd.isna(units.loc["1", "SO2CTLDV"])
    assert pd.isna(units.loc["1", "HGCTLDV"])
    assert units.loc["2", "HGCTLDV"] == "Yes"
    assert units.loc["1", "UNTYRONL"] == 2001
    # the stack height is the tallest operating stack of the boiler with the unit's ID,
    # leaving out the retired stack and the generator's other boiler
    assert units.loc["1", "STACKHT"] == 200.0
    # a unit without a boiler of its own ID gets the stacks of its generator's boilers
    assert units.loc["2", "STACKHT"] == 150.0
    # sources are the measurement codes, from the one covering the most emissions
    assert units.loc["1", "CO2SRC"] == "Measured"
    assert units.loc["2", "CO2SRC"] == "Imputed"
    assert units.loc["1", "NOXANSRC"] == "Measured; Substitute"
    assert units.loc["1", "NOXOZSRC"] == "Substitute"
    assert units.loc["1", "HGSRC"] == "Measured"
    assert pd.isna(units.loc["2", "HGSRC"])
    assert units.loc["1", "HTIANSRC"] == "EPA/CAPD"
    assert units.loc["2", "SO2SRC"] == "Measured"


def test_unit_table_eia_generators(results):
    """The unit sheet should have a row for each generator that is not in a subplant
    with CAMPD units, with its annual EIA-923 data, as eGRID has for units that don't
    report to CAMPD. A generator in a subplant with CAMPD units has no row, since its
    data are on those units' rows.
    """
    units = output_egrid_file.build_unit_table(2024, "2024/").set_index("UNITID")
    # GT1 shares plant 1's gas subplant with the CEMS units, while PV1's subplant has
    # no CAMPD units
    assert "GT1" not in units.index
    assert units.loc["PV1", "ORISPL"] == 2
    assert pd.isna(units.loc["PV1", "CAPDFLAG"])
    # the CEMS units move to a subplant of their own, so GT1 is a unit of its own
    path = results / "outputs/2024/cems_cleaned_2024.csv.zip"
    cems = pd.read_csv(path, dtype={"emissions_unit_id_epa": "str"})
    cems.assign(subplant_id=3).to_csv(path, index=False)
    units = output_egrid_file.build_unit_table(2024, "2024/").set_index("UNITID")
    generators = units.loc[["GT1", "PV1"]]
    # generators do not report to CAMPD, and each unit is one generator
    assert generators["CAPDFLAG"].isna().all()
    assert list(generators["NUMGEN"]) == [1, 1]
    assert units.loc["GT1", "ORISPL"] == 1
    assert units.loc["GT1", "PRMVR"] == "GT"
    # GT1 has all of its annual EIA-923 data, and its June data in the ozone season
    assert units.loc["GT1", "HTIAN"] == 12000.0
    assert units.loc["GT1", "HTIOZ"] == 5000.0
    assert units.loc["GT1", "NOXAN"] == 0.015
    assert units.loc["GT1", "NOXOZ"] == 0.005
    assert units.loc["GT1", "CO2AN"] == 7.0
    assert units.loc["GT1", "SO2AN"] == 0.0
    # the sources of positive values are EIA, and zeros have no source
    assert units.loc["GT1", "HTIANSRC"] == "EIA"
    assert units.loc["GT1", "CO2SRC"] == "EIA"
    assert pd.isna(units.loc["GT1", "SO2SRC"])
    assert pd.isna(units.loc["PV1", "HTIANSRC"])
    # attributes come from EIA-860 and the subplant crosswalk, and CEMS-only columns
    # are blank
    assert units.loc["GT1", "FUELU1"] == "NG"
    assert units.loc["GT1", "UNTOPST"] == "OP"
    assert units.loc["PV1", "UNTOPST"] == "RE"
    assert units.loc["GT1", "UNTYRONL"] == 2001
    assert generators[["HRSOP", "HGAN", "PRGCODE", "STACKHT"]].isna().all().all()
    # PV1 retired in September and has no ozone season data from EIA-923, so its
    # ozone season heat input is zero
    assert units.loc["PV1", "HTIOZ"] == 0


def test_unit_table_idle_units_have_zeros(results):
    """A CEMS unit that did not operate in any hour of the year should have zero annual
    heat input and emissions, like its ozone season totals, rather than blanks. Its Hg
    stays blank, since Hg is blank for units that do not report it.
    """
    path = results / "outputs/2024/cems_cleaned_2024.csv.zip"
    cems = pd.read_csv(path, dtype={"emissions_unit_id_epa": "str"})
    # unit 3 reported hours without operating or data
    idle = cems.iloc[[0]].assign(
        emissions_unit_id_epa="3",
        operating_time_hours=0.0,
        fuel_consumed_mmbtu=np.nan,
        nox_mass_lb=np.nan,
        so2_mass_lb=np.nan,
        co2_mass_lb=np.nan,
        hg_mass_lb=np.nan,
    )
    pd.concat([cems, idle]).to_csv(path, index=False)
    units = output_egrid_file.build_unit_table(2024, "2024/").set_index("UNITID")
    assert units.loc["3", "HRSOP"] == 0
    assert units.loc["3", ["HTIAN", "NOXAN", "SO2AN", "CO2AN"]].tolist() == [0] * 4
    assert units.loc["3", ["HTIOZ", "NOXOZ"]].tolist() == [0, 0]
    assert pd.isna(units.loc["3", "HGAN"])
    # zeros have no source
    assert pd.isna(units.loc["3", "HTIANSRC"])


def test_unit_stack_heights_from_generators_must_agree(monkeypatch):
    """A unit found only through its generators' boilers should get a stack height only
    when all of those boilers have the same height, where each boiler's height is that
    of its tallest operating stack.

    Combined cycle turbines are linked to every boiler of their block, so a unit whose
    boilers have different heights can't be matched to its own stack. A boiler with a
    main and a bypass stack has a known height, the taller one, as it does when a unit
    has a boiler of its own ID. In the test data:

    - unit CT1 reaches two HRSGs whose stacks are both 150 ft, so it gets 150 ft.
    - unit CT3 reaches two HRSGs with 120 ft and 160 ft stacks, so it is blank.
    - unit CT4 reaches an HRSG with a 90 ft stack and one whose only stack is retired,
      so it gets 90 ft.
    - unit CT5 reaches two HRSGs that each have a 100 ft and a 150 ft stack, so both
      boilers are 150 ft and it gets 150 ft.
    """
    monkeypatch.setattr(
        output_egrid_file,
        "load_raw_eia860_stack_heights",
        lambda year: pd.DataFrame(
            {
                "plant_id_eia": [1, 1, 2, 2, 3, 3, 4, 4, 4, 4],
                "stack_flue_id_eia": [
                    "S1",
                    "S2",
                    "S3",
                    "S4",
                    "S5",
                    "S6",
                    "S7",
                    "S8",
                    "S9",
                    "S10",
                ],
                "operational_status_code": ["OP"] * 5 + ["RE"] + ["OP"] * 4,
                "stack_height_ft": [
                    150.0,
                    150.0,
                    120.0,
                    160.0,
                    90.0,
                    300.0,
                    100.0,
                    150.0,
                    100.0,
                    150.0,
                ],
            }
        ),
    )
    monkeypatch.setattr(
        output_egrid_file,
        "load_pudl_table",
        lambda table, year=None, columns=None: pd.DataFrame(
            {
                "plant_id_eia": [1, 1, 2, 2, 3, 3, 4, 4, 4, 4],
                "boiler_id": [
                    "HRSG1",
                    "HRSG2",
                    "HRSG3",
                    "HRSG4",
                    "HRSG5",
                    "HRSG6",
                    "HRSG7",
                    "HRSG7",
                    "HRSG8",
                    "HRSG8",
                ],
                "stack_flue_id_eia": [
                    "S1",
                    "S2",
                    "S3",
                    "S4",
                    "S5",
                    "S6",
                    "S7",
                    "S8",
                    "S9",
                    "S10",
                ],
            }
        ),
    )
    monkeypatch.setattr(
        output_egrid_file,
        "load_unit_to_boiler_associations",
        lambda year: pd.DataFrame(
            {
                "plant_id_eia": [1, 1, 2, 2, 3, 3, 4, 4],
                "emissions_unit_id_epa": [
                    "CT1",
                    "CT1",
                    "CT3",
                    "CT3",
                    "CT4",
                    "CT4",
                    "CT5",
                    "CT5",
                ],
                "boiler_id": [
                    "HRSG1",
                    "HRSG2",
                    "HRSG3",
                    "HRSG4",
                    "HRSG5",
                    "HRSG6",
                    "HRSG7",
                    "HRSG8",
                ],
            }
        ),
    )

    heights = output_egrid_file.load_unit_stack_heights(2024).set_index(
        "emissions_unit_id_epa"
    )["stack_height_ft"]

    # both of CT1's boilers have 150 ft stacks
    assert heights["CT1"] == 150.0
    # CT3's boilers have stacks of different heights, so it has no stack height
    assert "CT3" not in heights.index
    # the retired stack is left out before comparing heights
    assert heights["CT4"] == 90.0
    # each boiler is the height of its taller stack, so CT5's boilers agree
    assert heights["CT5"] == 150.0


def test_translate_campd_values():
    values = pd.Series(
        ["Wet Lime FGD|Wet Limestone (Began Jan 01, 2024)", None, "New control"]
    )
    translated = output_egrid_file.translate_campd_values(
        values, output_egrid_file.CAMPD_SO2_CONTROL_CODES
    )
    assert translated[0] == "WL,WLS"
    assert pd.isna(translated[1])
    # values without a code are kept as they are
    assert translated[2] == "New control"


def test_plant_derived_attributes(results):
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    assert plants.loc[1, "PLFUELCT"] == "GAS"
    assert plants.loc[2, "PLFUELCT"] == "SOLAR"
    # neither BA is an ISO or RTO, and neither plant has pumped storage
    assert plants["ISORTO"].isna().all()
    assert plants["PSFLAG"].isna().all()
    # plant 1 burned some coal, although its subplants' primary fuels are gas and solar
    assert plants.loc[1, "COALFLAG"] == "Yes"
    assert pd.isna(plants.loc[2, "COALFLAG"])
    # the capacity and nonbaseload factors come from OGE's annual plant results, and
    # nonbaseload generation is the plant's generation times its factor
    assert plants.loc[1, "CAPFAC"] == 0.0011
    assert plants.loc[1, "NBFACTOR"] == 1.0
    assert plants.loc[1, "PLNGENNB"] == 1030.0
    assert pd.isna(plants.loc[2, "NBFACTOR"])
    assert pd.isna(plants.loc[2, "PLNGENNB"])
    # the heat rate divides combustion heat input by combustion generation, and is
    # blank for the solar plant
    assert plants.loc[1, "PLHTRT"] == pytest.approx(10_000 * 1000 / 1000)
    assert pd.isna(plants.loc[2, "PLHTRT"])


def test_plant_pumped_storage_flag(results):
    path = results / "2024/plant_data/subplant_attributes.csv"
    subplants = pd.read_csv(path)
    # plant 1's second subplant is pumped storage
    subplants.loc[
        (subplants["plant_id_eia"] == 1) & (subplants["subplant_id"] == 2),
        "subplant_primary_prime_mover_code",
    ] = "PS"
    subplants.to_csv(path, index=False)
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    assert plants.loc[1, "PSFLAG"] == "Yes"
    assert pd.isna(plants.loc[2, "PSFLAG"])


def test_generator_table(results):
    """The generator sheet should have each generator's annual and ozone season net
    generation from OGE's allocated EIA-923 data, with its attributes from EIA-860 and
    the subplant crosswalk, its boilers in EIA-860 and its generation source.
    """
    generators = output_egrid_file.build_generator_table(2024, "2024/")
    # generators are sorted by state, so plant 2 (AZ) comes first
    assert list(generators["GENID"]) == ["PV1", "GT1"]
    assert list(generators["SEQGEN24"]) == [1, 2]
    generators = generators.set_index("GENID")
    assert generators.loc["GT1", "ORISPL"] == 1
    assert generators.loc["GT1", "PNAME"] == "Gas Plant"
    assert generators.loc["GT1", "PSTATABB"] == "TX"
    assert generators.loc["GT1", "PRMVR"] == "GT"
    assert generators.loc["GT1", "SUBPID"] == 1
    assert generators.loc["GT1", "GENNTAN"] == 1000.0
    assert generators.loc["GT1", "GENNTOZ"] == 400.0
    assert generators.loc["PV1", "GENNTOZ"] == 0
    assert generators.loc["GT1", "GENYRONL"] == 2001
    assert pd.isna(generators.loc["GT1", "GENYRRET"])
    assert generators.loc["PV1", "GENYRRET"] == 2024
    # generator attributes come from EIA-860
    assert generators.loc["GT1", "GENSTAT"] == "OP"
    assert generators.loc["PV1", "GENSTAT"] == "RE"
    assert generators.loc["GT1", "FUELG1"] == "NG"
    assert generators.loc["PV1", "NAMEPCAP"] == 50.0
    # boilers are counted from EIA-860's associations only, without boilers that
    # EIA-860 doesn't report, and are blank for generators without boilers
    assert generators.loc["GT1", "NUMBLR"] == 2
    assert pd.isna(generators.loc["PV1", "NUMBLR"])
    # all generation is EIA-923's generation and fuel data, allocated to generators
    assert (
        generators["GENERSRC"] == "Distributed from EIA-923 Generation and Fuel"
    ).all()
    # capacity factors use the 8,784 hours of 2024, a leap year
    assert generators.loc["GT1", "CFACT"] == pytest.approx(1000 / (100 * 8784))


def test_subplant_table(results):
    """The subplant sheet should have one row for each subplant in OGE's results, with
    the subplant's own attributes and the plant sheet's data columns calculated from
    the subplant's data.

    Checks:
    - rows are sorted by state, plant and subplant, and numbered.
    - attributes come from OGE's subplant attributes, with eGRID's fuel categories.
    - generation is split by the subplant's EIA-923 fuels, as on the plant sheet.
    - sources list the subplant-months' sources, and the net generation source says
      whether the subplant's net generation matches EIA-923.
    - CHP values, rates and the heat rate are calculated as on the plant sheet.
    """
    subplants = output_egrid_file.build_subplant_table(2024, "2024/")
    assert list(subplants["ORISPL"]) == [2, 1, 1]
    assert list(subplants["SUBPID"]) == [1, 1, 2]
    assert list(subplants["SEQSUBP24"]) == [1, 2, 3]
    subplants = subplants.set_index(["ORISPL", "SUBPID"])
    gas, solar = (1, 1), (1, 2)
    assert subplants.loc[gas, "PNAME"] == "Gas Plant"
    assert subplants.loc[gas, "PRMVR"] == "CT"
    assert subplants.loc[gas, "SPPRMFL"] == "NG"
    assert subplants.loc[gas, "SPFUELCT"] == "GAS"
    assert subplants.loc[solar, "SPFUELCT"] == "SOLAR"
    assert subplants.loc[gas, "NAMEPCAP"] == 100.0
    assert subplants.loc[gas, "CAPFAC"] == pytest.approx(1000 / (100 * 8784))
    # the gas subplant burned a little coal in January
    assert subplants.loc[gas, "COALFLAG"] == "Yes"
    assert pd.isna(subplants.loc[solar, "COALFLAG"])
    # annual values come from OGE's annual subplant data, and masses are in tons
    assert subplants.loc[gas, "SPNGENAN"] == 1000.0
    assert subplants.loc[gas, "SPHTIAN"] == 10000.0
    assert subplants.loc[gas, "UNHTIT"] == 12000.0
    assert subplants.loc[gas, "SPCO2AN"] == 500.0
    # the ozone season is June's data
    assert subplants.loc[gas, "SPNGENOZ"] == 400.0
    # January's generation is split by EIA-923 fuel, and June's is the primary fuel
    assert subplants.loc[gas, "SPGENACL"] == pytest.approx(10.0)
    assert subplants.loc[gas, "SPGENAGS"] == pytest.approx(990.0)
    # the gas subplant's January data come from CEMS and its June data from EIA
    assert subplants.loc[gas, "UNHTISRC"] == "EPA/CAPD; EIA"
    assert subplants.loc[solar, "UNHTISRC"] == "EIA"
    # EIA-923 reports 600 MWh for the gas subplant, so its net generation does not
    # match EIA-923, while the solar subplants match it
    assert subplants.loc[gas, "SPGENSRC"] == "EPA/CAPD; EIA"
    assert subplants.loc[solar, "SPGENSRC"] == "EIA"
    assert subplants.loc[(2, 1), "SPGENSRC"] == "EIA"
    # the gas subplant is CHP, with the thermal output of its allocation factors
    assert subplants.loc[gas, "CHPFLAG"] == "Yes"
    assert subplants.loc[gas, "USETHRMO"] == 1000.0
    assert subplants.loc[gas, "ELCALLOC"] == pytest.approx(10000 / 12000)
    assert pd.isna(subplants.loc[solar, "CHPFLAG"])
    # rates and the heat rate use the subplant's own values
    assert subplants.loc[gas, "SPCO2RTA"] == pytest.approx(1_000_000 / 1000)
    assert subplants.loc[gas, "SPHTRT"] == pytest.approx(10000 * 1000 / 1000)
    assert pd.isna(subplants.loc[solar, "SPHTRT"])
    assert subplants.loc[solar, "SPSOPR"] == 1.0


def test_plant_sheet_sums_subplant_sheet(results):
    """The plant sheet's generation, heat input and emissions should equal the sums of
    its subplants on the subplant sheet, since the plant sheet is built from the same
    subplant values.
    """
    tables = output_egrid_file.build_egrid_tables(2024, "2024/")
    pairs = {
        "SPNGENAN": "PLNGENAN",
        "SPHTIAN": "PLHTIAN",
        "SPCO2AN": "PLCO2AN",
        "SPNOXOZ": "PLNOXOZ",
        "SPGENAGS": "PLGENAGS",
        "UNHTIT": "UNHTIT",
        "BIOCO2": "BIOCO2",
    }
    sums = tables["SUBP"].groupby("ORISPL")[list(pairs)].sum(min_count=1)
    plants = tables["PLNT"].set_index("ORISPL").loc[sums.index]
    for subplant_code, plant_code in pairs.items():
        assert sums[subplant_code].tolist() == pytest.approx(
            plants[plant_code].tolist()
        ), plant_code


def test_plant_hg_ignores_subplants_without_fuel():
    """A plant's Hg should be blank only where a subplant that consumed fuel has blank
    Hg, as in OGE's plant results, so that a solar subplant without Hg doesn't blank
    the Hg of the plant's coal subplant.

    Plant 1 has a coal subplant with Hg and a solar subplant without fuel or Hg.
    Plant 2 has a coal subplant with Hg and a gas subplant that consumed fuel but has
    no Hg. Plant 3 has only a solar subplant, with blank fuel and Hg.
    """
    subplants = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2, 2, 3],
            "subplant_id": [1, 2, 1, 2, 1],
            "fuel_consumed_mmbtu": [1000.0, 0.0, 1000.0, 500.0, np.nan],
            "hg_mass_lb": [2.0, np.nan, 2.0, np.nan, np.nan],
            "hg_mass_lb_for_electricity": [1.5, np.nan, 1.5, np.nan, np.nan],
            "coal_flag": ["Yes", None, "Yes", None, None],
            "pumped_storage_flag": [None] * 5,
            "nox_mass_lb_source": ["CEMS", "EIA", "CEMS", "EIA", "EIA"],
        }
    )
    plants = output_egrid_file.sum_subplants_to_plants(subplants).set_index(
        "plant_id_eia"
    )
    # the solar subplant consumed no fuel, so plant 1's Hg is its coal subplant's
    assert plants.loc[1, ["hg_mass_lb", "hg_mass_lb_for_electricity"]].tolist() == [
        2.0,
        1.5,
    ]
    # the gas subplant consumed fuel without Hg, so plant 2's Hg is incomplete
    assert plants.loc[2, ["hg_mass_lb", "hg_mass_lb_for_electricity"]].isna().all()
    # a plant with no Hg anywhere stays blank rather than zero
    assert plants.loc[3, ["hg_mass_lb", "hg_mass_lb_for_electricity"]].isna().all()


def test_plant_counts_sum_subplant_sheet():
    """The plant sheet's unit and generator counts and CAPD flag should be summed from
    the subplant sheet, like its data columns, so that the plant and subplant sheets
    agree.

    Plant 1's subplant 1 has a CAMPD unit and a generator. Its subplant 2 has an idle
    CAMPD unit and a generator, but no row on the subplant sheet, since it has no data
    in OGE's subplant results. Plant 2's only subplant is an idle CAMPD unit without a
    subplant row, so plant 2 has no row on the subplant or plant sheets.
    """
    tables = {
        "UNT": pd.DataFrame(
            {
                "ORISPL": [1, 1, 1, 2],
                "SUBPID": [1, 2, 2, 1],
                "UNITID": ["1", "2", "GT2", "1"],
                "CAPDFLAG": ["Yes", "Yes", None, "Yes"],
            }
        ),
        "GEN": pd.DataFrame(
            {
                "ORISPL": [1, 1, 2],
                "SUBPID": [1, 2, 1],
                "GENID": ["ST1", "GT2", "ST1"],
            }
        ),
        "SUBP": pd.DataFrame({"ORISPL": [1], "SUBPID": [1]}),
        "PLNT": pd.DataFrame({"ORISPL": [1]}),
    }
    tables = output_egrid_file.add_unit_and_generator_counts(tables)
    subplant = tables["SUBP"].iloc[0]
    plant = tables["PLNT"].iloc[0]
    # the subplant lists and counts its own unit and generator
    assert subplant[["UNITIDS", "GENIDS", "NUMUNT", "NUMGEN", "CAPDFLAG"]].tolist() == [
        "1",
        "ST1",
        1,
        1,
        "Yes",
    ]
    # the plant leaves out the units and generator of subplant 2
    assert plant[["NUMUNT", "NUMGEN", "CAPDFLAG"]].tolist() == [1, 1, "Yes"]
    # plant 2 is not added to the plant sheet
    assert tables["PLNT"]["ORISPL"].tolist() == [1]


def test_plant_capd_flag_follows_subplants():
    """A plant whose only CAMPD units are in subplants without a row on the subplant
    sheet should not be flagged as reporting to CAMPD, since none of the subplants
    that make up its values are.
    """
    tables = {
        "UNT": pd.DataFrame(
            {
                "ORISPL": [1, 1],
                "SUBPID": [1, 2],
                "UNITID": ["PV1", "1"],
                "CAPDFLAG": [None, "Yes"],
            }
        ),
        "GEN": pd.DataFrame({"ORISPL": [1], "SUBPID": [1], "GENID": ["PV1"]}),
        "SUBP": pd.DataFrame({"ORISPL": [1], "SUBPID": [1]}),
        "PLNT": pd.DataFrame({"ORISPL": [1]}),
    }
    tables = output_egrid_file.add_unit_and_generator_counts(tables)
    assert pd.isna(tables["SUBP"].loc[0, "CAPDFLAG"])
    assert pd.isna(tables["PLNT"].loc[0, "CAPDFLAG"])
    assert tables["PLNT"].loc[0, "NUMUNT"] == 1


def test_subplant_net_generation_source_from_cems_only(results):
    """A subplant whose net generation only comes from CEMS gross generation and
    ratios that do not use the plant's EIA-923 data (gross-to-net methods 5 to 7)
    should have "EPA/CAPD" as its net generation source.
    """
    path = results / "2024/plant_data/plant_metadata.csv"
    metadata = pd.read_csv(path)
    gas = (metadata["plant_id_eia"] == 1) & (metadata["subplant_id"] == 1)
    metadata.loc[gas, "data_source"] = "CEMS"
    metadata.loc[gas, "net_generation_method"] = "5_annual_fleet_ratio"
    metadata.to_csv(path, index=False)
    subplants = output_egrid_file.build_subplant_table(2024, "2024/").set_index(
        ["ORISPL", "SUBPID"]
    )
    assert subplants.loc[(1, 1), "SPGENSRC"] == "EPA/CAPD"
    assert subplants.loc[(1, 2), "SPGENSRC"] == "EIA"


def test_region_tables(results):
    """The BA and U.S. sheets should sum OGE's monthly subplant results by each plant's
    BA, split into eGRID's fuel categories, the same way the state sheet sums them by
    state.

    - Each BA sums the subplants of its plants, by the eGRID fuel category of their
      primary fuel, so a subplant's secondary fuels are not split out as they are on
      the plant sheet.
    - Combustion heat input sums only the combustion fuel categories.
    - The ozone season sums May to September.
    - Rates by fuel type divide each fuel group's emissions by its generation or heat
      input, and are blank where a BA has none of the fuel group.
    - The U.S. sheet sums every BA and has no BA columns.
    """
    ba = output_egrid_file.build_region_table(2024, "2024/", "BA").set_index("BACODE")
    assert ba.index.tolist() == ["BA1", "BA2"]
    assert ba.loc["BA1", "BANGENAN"] == 1030.0
    assert ba.loc["BA1", "BACO2AN"] == 5.0
    # generation by fuel groups subplants by primary fuel, so BA1's gas subplant's
    # EIA-923 coal counts as gas
    assert ba.loc["BA1", "BAGENAGS"] == 1000.0
    assert ba.loc["BA1", "BAGENASO"] == 30.0
    # BA1 has no coal-fleet or other generation, and BA2 only has solar
    assert ba.loc["BA1", "BAGENACL"] == 0
    assert ba.loc["BA1", "BAGENAOP"] == 0
    assert ba.loc["BA2", "BAGENASO"] == 500.0
    assert ba.loc["BA2", "BAGENAGS"] == 0
    # combustion heat input sums the combustion fuel categories, and BA2 has none
    assert ba.loc["BA1", "BAHTIAN"] == 10000.0
    assert ba.loc["BA1", "BAHTIANT"] == 10100.0
    assert ba.loc["BA2", "BAHTIAN"] == 0
    # the ozone season sums May to September of the monthly data
    assert ba.loc["BA1", "BANGENOZ"] == 430.0
    assert ba.loc["BA1", "BAHTIOZT"] == 4100.0
    assert ba.loc["BA1", "BAHTIOZ"] == 4000.0
    # the grouped generation columns sum their fuel categories
    assert ba.loc["BA1", "BAGENATN"] == 1000.0
    assert ba.loc["BA1", "BAGENACY"] == 1000.0
    assert ba.loc["BA1", "BAGENATR"] == 30.0
    assert ba.loc["BA2", "BAGENACN"] == 500.0
    # rates by fuel type divide each fuel group's emissions by its generation or heat
    # input
    assert ba.loc["BA1", "BAGCO2RT"] == pytest.approx(10_000 / 1000)
    assert ba.loc["BA1", "BAGCO2R"] == pytest.approx(10_000 / 10_000)
    assert ba.loc["BA1", "BAFSC2RT"] == pytest.approx(10_000 / 1000)
    # rates are blank where a BA has none of the fuel group
    assert pd.isna(ba.loc["BA1", "BACCO2RT"])
    assert pd.isna(ba.loc["BA2", "BAFSC2RT"])
    us = output_egrid_file.build_region_table(2024, "2024/", "US")
    assert len(us) == 1
    assert us.loc[0, "USNGENAN"] == 1530.0
    assert us.loc[0, "USGENASO"] == 530.0
    assert "BACODE" not in us


def test_region_tables_keep_plants_without_ba(results):
    """Plants without a BA should be in the "NA" BA and in the U.S. sheet, as they are in
    OGE's power sector results.

    `helpers.assign_ba_code_to_plant` gives plants without a BA the code "NA", which
    pandas reads as blank by default. If it did, these plants would be left out of the
    BA and U.S. sheets, and the sheets' totals would no longer match OGE's power sector
    results. Here the solar plant has no BA.
    """
    attributes_path = results / "2024/plant_data/plant_static_attributes.csv"
    attributes = pd.read_csv(attributes_path)
    attributes.loc[attributes["plant_id_eia"] == 2, "ba_code"] = "NA"
    attributes.to_csv(attributes_path, index=False)
    ba = output_egrid_file.build_region_table(2024, "2024/", "BA").set_index("BACODE")
    # the solar plant is in the "NA" BA
    assert ba.index.tolist() == ["BA1", "NA"]
    assert ba.loc["NA", "BANGENAN"] == 500.0
    # the U.S. sheet still sums every plant
    us = output_egrid_file.build_region_table(2024, "2024/", "US")
    assert us.loc[0, "USNGENAN"] == 1530.0


def test_region_tables_use_egrid_fuel_categories(results):
    """The regional sheets should split generation by eGRID's fuel categories, while
    their totals stay the same as OGE's.

    Plant 1's gas subplant is given blast furnace gas as its primary fuel and EIA-923
    fuel, which OGE counts as natural gas and eGRID as other fossil, and its solar
    subplant becomes a battery, which OGE counts as storage and eGRID as other
    unknown/purchased fuel.
    """
    path = results / "2024/plant_data/subplant_attributes.csv"
    subplants = pd.read_csv(path)
    subplants["subplant_primary_fuel"] = ["BFG", "MWH", "SUN"]
    subplants["subplant_primary_prime_mover_code"] = ["ST", "BA", "PV"]
    subplants.to_csv(path, index=False)
    path = results / "outputs/2024/subplant_eia923_2024.csv.zip"
    eia923 = pd.read_csv(path)
    eia923["energy_source_code"] = ["BFG", "BFG", "MWH", "SUN"]
    eia923.to_csv(path, index=False)
    ba = output_egrid_file.build_region_table(2024, "2024/", "BA").set_index("BACODE")
    # the totals don't change
    assert ba.loc["BA1", "BANGENAN"] == 1030.0
    assert ba.loc["BA1", "BAHTIANT"] == 10100.0
    # generation moves to other fossil and other, and other fossil is combustion
    assert ba.loc["BA1", "BAGENAGS"] == 0
    assert ba.loc["BA1", "BAGENAOF"] == 1000.0
    assert ba.loc["BA1", "BAGENAOP"] == 30.0
    assert ba.loc["BA1", "BAGENASO"] == 0
    assert ba.loc["BA1", "BAHTIAN"] == 10000.0
    states = output_egrid_file.build_region_table(2024, "2024/", "ST")
    states = states.set_index("PSTATABB")
    assert states.loc["TX", "STGENAOF"] == 1000.0
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    assert plants.loc[1, "PLGENAOF"] == 1000.0
    assert plants.loc[1, "PLGENAOP"] == 30.0


def test_plant_fuel_category_follows_egrid(results):
    """Each plant's fuel category (PLFUELCT) should be eGRID's category of the plant's
    primary fuel, e.g. GAS for a plant whose primary fuel is butane, which OGE counts as
    petroleum.
    """
    path = results / "2024/plant_data/plant_static_attributes.csv"
    attributes = pd.read_csv(path)
    attributes["plant_primary_fuel"] = ["BU", "SUN"]
    attributes["fuel_category"] = ["petroleum", "solar"]
    attributes.to_csv(path, index=False)
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    assert plants.loc[1, "PLFUELCT"] == "GAS"
    assert plants.loc[2, "PLFUELCT"] == "SOLAR"


def test_state_table(results):
    states = output_egrid_file.build_region_table(2024, "2024/", "ST")
    # states are sorted by abbreviation, with their FIPS codes
    assert list(states["PSTATABB"]) == ["AZ", "TX"]
    assert list(states["FIPSST"]) == ["04", "48"]
    assert list(states["YEAR"]) == [2024, 2024]
    states = states.set_index("PSTATABB")
    # each state sums the subplants of its plants, by the subplants' fuel categories
    assert states.loc["TX", "STNGENAN"] == 1030.0
    assert states.loc["TX", "STGENAGS"] == 1000.0
    assert states.loc["TX", "STGENASO"] == 30.0
    assert states.loc["AZ", "STGENASO"] == 500.0
    # Texas has no coal fleet, and Arizona has no combustion heat input
    assert states.loc["TX", "STGENACL"] == 0
    assert states.loc["AZ", "STHTIAN"] == 0
    assert states.loc["TX", "STHTIAN"] == 10000.0
    assert states.loc["TX", "STHTIANT"] == 10100.0
    # the ozone season sums May to September
    assert states.loc["TX", "STNGENOZ"] == 430.0
    assert states.loc["TX", "STNOXOZ"] == 8.0 / 2000
    # masses are in tons, and rates use the state's totals and fuel groups
    assert states.loc["TX", "STCO2AN"] == 5.0
    assert states.loc["TX", "STCO2RTA"] == pytest.approx(10_000 / 1030)
    assert states.loc["TX", "STGCO2RT"] == pytest.approx(10.0)
    assert pd.isna(states.loc["AZ", "STGCO2RT"])
    assert states.loc["AZ", "STCO2RTA"] == 0


def test_build_region_table_nerc_regions(results):
    """The NERC region sheet should sum OGE's subplant results by each plant's NERC
    region in the plant static attributes, the same way the state sheet sums them by
    state.

    - Regions are sorted by acronym and have eGRID's names, and no state FIPS code.
    - Generation, fuel groups, masses in tons and ozone season values are summed from
      the subplants of each region's plants.
    """
    regions = output_egrid_file.build_region_table(2024, "2024/", "NRL")
    assert list(regions["NERC"]) == ["TRE", "WECC"]
    assert list(regions["NERCNAME"]) == [
        "Texas Regional Entity",
        "Western Electricity Coordinating Council",
    ]
    assert "FIPSST" not in regions
    regions = regions.set_index("NERC")
    assert regions.loc["TRE", "NRNGENAN"] == 1030.0
    assert regions.loc["TRE", "NRGENAGS"] == 1000.0
    assert regions.loc["WECC", "NRGENASO"] == 500.0
    assert regions.loc["TRE", "NRCO2AN"] == 5.0
    assert regions.loc["TRE", "NRNOXOZ"] == 8.0 / 2000


def test_build_region_table_egrid_subregions(results):
    """The eGRID subregion sheet should sum OGE's subplant results by each plant's eGRID
    subregion in the plant static attributes, the same way the NERC region sheet sums
    them by NERC region.

    - Subregions are sorted by acronym and have eGRID's names.
    - Generation, fuel groups, masses in tons and ozone season values are summed from
      the subplants of each subregion's plants.
    """
    regions = output_egrid_file.build_region_table(2024, "2024/", "SRL")
    assert list(regions["SUBRGN"]) == ["AZNM", "ERCT"]
    assert list(regions["SRNAME"]) == ["WECC Southwest", "ERCOT All"]
    regions = regions.set_index("SUBRGN")
    assert regions.loc["ERCT", "SRNGENAN"] == 1030.0
    assert regions.loc["ERCT", "SRGENAGS"] == 1000.0
    assert regions.loc["AZNM", "SRGENASO"] == 500.0
    assert regions.loc["ERCT", "SRCO2AN"] == 5.0
    assert regions.loc["ERCT", "SRNOXOZ"] == 8.0 / 2000


def test_build_region_table_historical_region_name(results):
    """Historical NERC regions should have eGRID's names.

    Plant static attributes keep the region EIA-860 reported for the data year, so a
    workbook for an earlier year has regions that were later merged or dissolved, e.g.
    FRCC, which merged into SERC in 2019.
    """
    attributes_path = results / "2024/plant_data/plant_static_attributes.csv"
    attributes = pd.read_csv(attributes_path)
    attributes["nerc_region"] = ["FRCC", "SPP"]
    attributes.to_csv(attributes_path, index=False)
    regions = output_egrid_file.build_region_table(2024, "2024/", "NRL")
    assert list(regions["NERCNAME"]) == [
        "Florida Reliability Coordinating Council",
        "Southwest Power Pool",
    ]


def test_build_region_table_without_regions(results):
    """If no plant has a NERC region, the NERC region sheet should be empty but keep
    every column, and the workbooks should still be written.

    Plant static attributes allow a blank NERC region, and plants without a region are
    left out of the sheet, so a sheet with no regions must not stop the workbooks from
    being written.
    """
    attributes_path = results / "2024/plant_data/plant_static_attributes.csv"
    attributes = pd.read_csv(attributes_path)
    attributes["nerc_region"] = pd.NA
    attributes.to_csv(attributes_path, index=False)
    regions = output_egrid_file.build_region_table(2024, "2024/", "NRL")
    assert regions.empty
    assert list(regions.columns) == [
        code for code, _, _ in get_egrid_columns("NRL", 2024)
    ]
    output_egrid_file.write_egrid_files(2024, "2024/")
    workbook = openpyxl.load_workbook(results / "2024/eGRID/oge_egrid2024_data.xlsx")
    # only the header and column code rows are written
    assert workbook["NRL24"].max_row == 2


def test_grid_gross_loss_table(results):
    """The grid gross loss sheet should have OGE's grid gross loss for each
    interconnection and the U.S., with eGRID's other columns filled so that eGRID's
    formula gives OGE's value.

    - Regions are named and ordered as on the sheet: the contiguous U.S. first, then
      Alaska and Hawaii, then the U.S.
    - TOTDISP adds imports from other countries and other interconnections to net
      generation, and DIRCTUSE adds customer-sited sales to self-supplied direct use.
    - Records that couldn't be placed in an interconnection have no row of their own.
    """
    table = output_egrid_file.build_grid_gross_loss_table(2024, "2024/")

    assert list(table["REGION"]) == ["Eastern", "Maui", "U.S."]
    assert (table["YEAR"] == 2024).all()
    eastern = table.set_index("REGION").loc["Eastern"]
    assert eastern["ESTLOSS"] == 400.0
    assert eastern["TOTDISP"] == 9000.0 + 200.0 + 50.0
    assert eastern["DIRCTUSE"] == 60.0 + 190.0
    # eGRID's formula gives OGE's grid gross loss in every row, as a percentage with
    # two decimals (4.44%)
    assert eastern["GGRSLOSS"] == 0.0444
    results = pd.read_csv(results / "2024/grid_gross_loss/grid_gross_loss.csv")
    results = results.dropna(subset="region").set_index("region")["grid_gross_loss"]
    assert table["GGRSLOSS"].to_numpy() == pytest.approx(
        results.loc[["eastern", "maui", "united_states"]].to_numpy(), abs=0.00005
    )


def test_grid_gross_loss_table_before_first_year(results):
    """Grid gross loss isn't calculated before 2016, so the sheet should have no rows,
    rather than reading a results file that doesn't exist.
    """
    assert output_egrid_file.build_grid_gross_loss_table(2015, "2015/").empty


def test_grid_gross_loss_table_unnamed_region(results):
    """A grid gross loss region without a name on the sheet (for example, a new
    interconnection) should raise an error, so it isn't written without a name.
    """
    path = results / "2024/grid_gross_loss/grid_gross_loss.csv"
    grid_gross_loss = pd.read_csv(path)
    grid_gross_loss.loc[0, "region"] = "new_grid"
    grid_gross_loss.to_csv(path, index=False)

    with pytest.raises(ValueError, match="new_grid"):
        output_egrid_file.build_grid_gross_loss_table(2024, "2024/")


def test_egrid_tables_have_every_column(results):
    tables = output_egrid_file.build_egrid_tables(2024, "2024/")
    assert list(tables) == EGRID_SHEETS
    for sheet, table in tables.items():
        assert list(table.columns) == [
            code for code, _, _ in get_egrid_columns(sheet, 2024)
        ]
    assert list(tables["BA"]["BACODE"]) == ["BA1", "BA2"]
    assert len(tables["UNT"]) == 3
    assert len(tables["GEN"]) == 2
    assert len(tables["SUBP"]) == 3
    assert list(tables["ST"]["PSTATABB"]) == ["AZ", "TX"]
    assert list(tables["NRL"]["NERC"]) == ["TRE", "WECC"]
    assert list(tables["SRL"]["SUBRGN"]) == ["AZNM", "ERCT"]
    assert list(tables["GGL"]["REGION"]) == ["Eastern", "Maui", "U.S."]
    # the plant sheet counts all of each plant's rows on the unit sheet, including
    # generators that are units of their own, and its generators
    plants = tables["PLNT"].set_index("ORISPL")
    assert plants.loc[1, ["NUMUNT", "NUMGEN"]].tolist() == [2, 1]
    assert plants.loc[2, ["NUMUNT", "NUMGEN"]].tolist() == [1, 1]
    # plants with CEMS units report to EPA's Clean Air Markets Division
    assert plants.loc[1, "CAPDFLAG"] == "Yes"
    assert pd.isna(plants.loc[2, "CAPDFLAG"])
    # the subplant sheet counts and lists each subplant's rows on the unit and
    # generator sheets. Plant 1's gas subplant lists its CAMPD units, plant 2's
    # subplant lists PV1, which is a unit of its own, and plant 1's solar subplant has
    # neither
    subplants = tables["SUBP"].set_index(["ORISPL", "SUBPID"])
    assert subplants.loc[(1, 1), ["NUMUNT", "NUMGEN"]].tolist() == [2, 1]
    assert subplants.loc[(1, 2), ["NUMUNT", "NUMGEN"]].tolist() == [0, 0]
    assert subplants.loc[(2, 1), ["NUMUNT", "NUMGEN"]].tolist() == [1, 1]
    assert subplants.loc[(1, 1), ["UNITIDS", "GENIDS"]].tolist() == ["1, 2", "GT1"]
    assert subplants.loc[(2, 1), ["UNITIDS", "GENIDS"]].tolist() == ["PV1", "PV1"]
    assert subplants.loc[(1, 2), ["UNITIDS", "GENIDS"]].isna().all()
    assert subplants.loc[(1, 1), "CAPDFLAG"] == "Yes"
    assert subplants.loc[[(1, 2), (2, 1)], "CAPDFLAG"].isna().all()
    # regional capacity sums the capacity of the plant sheet
    assert list(tables["ST"]["STNAMEPCAP"]) == [50.0, 100.0]
    assert list(tables["BA"]["BANAMEPCAP"]) == [100.0, 50.0]
    assert list(tables["NRL"]["NRNAMEPCAP"]) == [100.0, 50.0]
    assert list(tables["SRL"]["SRNAMEPCAP"]) == [50.0, 100.0]
    assert list(tables["US"]["USNAMEPCAP"]) == [150.0]
    # the subplant ID links the sheets, but is not a column of the unit and generator
    # sheets
    assert "SUBPID" not in tables["UNT"]
    assert "SUBPID" not in tables["GEN"]


def test_convert_to_metric():
    table = pd.DataFrame(
        {code: [1.0] for code, _, _ in get_egrid_columns("US", 2024)}
    ).assign(YEAR=2024)
    metric = output_egrid_file.convert_to_metric(table, "US", 2024)
    assert list(metric.columns) == [
        code for code, _, _ in get_egrid_columns("US", 2024, metric=True)
    ]
    assert metric.loc[0, "YEAR"] == 2024
    assert metric.loc[0, "USNGENAN"] == 1.0
    assert metric.loc[0, "USNGENAN2"] == pytest.approx(3.6)
    assert metric.loc[0, "USCO2AN"] == pytest.approx(0.907184)
    assert metric.loc[0, "USCH4AN"] == pytest.approx(0.453592)
    assert metric.loc[0, "USHTIANT"] == pytest.approx(1.055056)
    assert metric.loc[0, "USCO2RTA"] == pytest.approx(0.453592)
    assert metric.loc[0, "USCO2RTA2"] == pytest.approx(0.453592 / 3.6)
    assert metric.loc[0, "USCO2RA"] == pytest.approx(0.453592 / 1.055056)
    assert metric.loc[0, "USCLPR"] == 1.0


def test_write_egrid_files(results):
    output_egrid_file.write_egrid_files(2024, "2024/")
    for file, metric in [
        ("oge_egrid2024_data.xlsx", False),
        ("oge_egrid2024_data_metric.xlsx", True),
    ]:
        path = results / "2024/eGRID" / file
        workbook = openpyxl.load_workbook(path)
        assert workbook.sheetnames == ["Contents"] + [
            f"{sheet}24" for sheet in EGRID_SHEETS
        ]
        worksheet = workbook["PLNT24"]
        columns = get_egrid_columns("PLNT", 2024, metric)
        assert [cell.value for cell in worksheet[1]] == [h for _, h, _ in columns]
        assert [cell.value for cell in worksheet[2]] == [c for c, _, _ in columns]
        assert worksheet.max_row == 4
        codes = [code for code, _, _ in columns]
        # filled columns are colored by category and blank columns are grayed out
        filled = worksheet.cell(1, codes.index("PLNGENAN") + 1)
        assert filled.fill.fgColor.rgb == "FFF2DCDB"
        unit_codes = [code for code, _, _ in get_egrid_columns("UNT", 2024, metric)]
        # no unit in the test data has SO2 controls
        blank = workbook["UNT24"].cell(1, unit_codes.index("SO2CTLDV") + 1)
        assert blank.font.color.rgb == "FFA6A6A6"
        # Hg is blank where it is incomplete, but OGE calculates it
        hg = worksheet.cell(1, codes.index("PLHGAN") + 1)
        assert hg.fill.fgColor.rgb == "FFF2DCDB"
        assert hg.font.color.rgb != "FFA6A6A6"
    assert egrid_workbook.is_hg_column("BA", "BAHGRTA2")
    assert egrid_workbook.is_hg_column("PLNT", "UNHGSRC")
    assert not egrid_workbook.is_hg_column("BA", "BANBHG")
    assert not egrid_workbook.is_hg_column("UNT", "HGAN")


def test_skip_outputs_writes_nothing(results):
    output_egrid_file.write_egrid_files(2024, "2024/", skip_outputs=True)
    assert not (results / "2024/eGRID").exists()


def test_number_formats_follow_egrid():
    plant = egrid_workbook.get_number_formats("PLNT", 2024)
    assert plant["PNAME"] == "General"
    assert plant["NAMEPCAP"] == "#,##0.0"
    assert plant["PLNGENAN"] == egrid_workbook.QUANTITY_FORMAT
    assert plant["PLCO2RTA"] == egrid_workbook.RATE_FORMAT
    assert plant["PLHGAN"] == egrid_workbook.HG_MASS_FORMAT
    assert plant["UNCO2"] == "#,##0"
    assert plant["PLCLPR"] == egrid_workbook.PERCENT_FORMAT
    state = egrid_workbook.get_number_formats("ST", 2024)
    assert state["STNAMEPCAP"] == egrid_workbook.QUANTITY_FORMAT
    assert state["STCCH4RT"] == egrid_workbook.SMALL_RATE_FORMAT
    assert state["STCCO2RT"] == egrid_workbook.RATE_FORMAT
    unit = egrid_workbook.get_number_formats("UNT", 2024)
    assert unit["NOXAN"] == egrid_workbook.UNIT_MASS_FORMAT
    assert unit["HTIAN"] == "#,##0"
    # GJ columns have the format of the column they follow
    metric = egrid_workbook.get_number_formats("US", 2024, metric=True)
    assert metric["USNGENAN2"] == metric["USNGENAN"]
    assert metric["USCO2RTA2"] == egrid_workbook.RATE_FORMAT
    assert set(metric) == {code for code, _, _ in get_egrid_columns("US", 2024, True)}


def test_contents_sheet_links(results):
    output_egrid_file.write_egrid_files(2024, "2024/")
    worksheet = openpyxl.load_workbook(results / "2024/eGRID/oge_egrid2024_data.xlsx")[
        "Contents"
    ]
    values = [cell.value for row in worksheet.iter_rows() for cell in row]
    assert "eGRID2024_Data.xlsx" in values
    assert "Balancing authority area year 2024 data" in values
    assert "Color Coding Legend" in values
    links = {
        cell.coordinate: cell.hyperlink.location
        for row in worksheet.iter_rows()
        for cell in row
        if cell.hyperlink is not None and cell.hyperlink.location
    }
    assert "'PLNT24'!A1" in links.values()
    # the legend links to the first column of each category on each sheet, e.g. the
    # plant annual heat input
    plant_heat_input = [code for code, _, _ in get_egrid_columns("PLNT", 2024)].index(
        "PLHTIAN"
    )
    assert f"'PLNT24'!{get_column_letter(plant_heat_input + 1)}1" in links.values()


def test_describe_sheets():
    assert egrid_workbook.describe_sheets() == (
        "Unit, Generator, Subplant, Plant, State, Balancing Authority Area, eGRID "
        "Subregion, NERC Region, U.S., and Grid Gross Loss (%)"
    )


def test_sheets_filter_on_column_codes(results):
    # no plant has an eGRID subregion, so the eGRID subregion sheet has no rows
    attributes_path = results / "2024/plant_data/plant_static_attributes.csv"
    attributes = pd.read_csv(attributes_path)
    attributes["egrid_subregion"] = pd.NA
    attributes.to_csv(attributes_path, index=False)
    output_egrid_file.write_egrid_files(2024, "2024/")
    workbook = openpyxl.load_workbook(results / "2024/eGRID/oge_egrid2024_data.xlsx")
    columns = get_egrid_columns("PLNT", 2024)
    assert workbook["PLNT24"].auto_filter.ref == (
        f"A2:{get_column_letter(len(columns))}4"
    )
    # sheets with no rows filter on the codes alone
    assert workbook["SRL24"].auto_filter.ref == "A2:FM2"


def test_emission_rates_and_resource_mix():
    columns = [code for code, _, _ in get_egrid_columns("PLNT", 2024)]
    table = pd.DataFrame({code: [0.0, 0.0] for code in columns}).assign(
        PLNOXAN=[1.0, 1.0],
        PLNOXOZ=[0.5, 0.5],
        PLCH4AN=[30.0, 30.0],
        PLCO2EQA=[600.0, 0.0],
        PLNGENAN=[1000.0, 0.0],
        PLNGENOZ=[400.0, 0.0],
        PLHTIAN=[10000.0, 500.0],
        PLHTIOZ=[4000.0, 200.0],
        PLGENACY=[800.0, -10.0],
        PLGENAGS=[800.0, -10.0],
        PLGENASO=[200.0, 0.0],
        PLGENAOP=[-50.0, 0.0],
        PLGENATN=[800.0, -10.0],
        PLGENATR=[200.0, 0.0],
    )
    table[f"PL{egrid_schema.OZONE_COMBUSTION_GENERATION}"] = [320.0, 0.0]
    rates = output_egrid_file.add_emission_rates_and_resource_mix(table, "PLNT", 2024)
    gas, idle = rates.iloc[0], rates.iloc[1]
    # tons are converted to lb, and masses in lb are used as they are
    assert gas["PLNOXRTA"] == 2.0
    assert gas["PLCH4RTA"] == 0.03
    assert gas["PLC2ERTA"] == 1200.0
    assert gas["PLNOXRA"] == 0.2
    assert gas["PLNOXCRT"] == 2.5
    # ozone season rates divide ozone season NOx by ozone season denominators
    assert gas["PLNOXRTO"] == 2.5
    assert gas["PLNOXRO"] == 0.25
    assert gas["PLNOXCRO"] == 3.125
    # rates are blank where the denominator is zero or negative
    assert pd.isna(idle["PLNOXRTA"])
    assert pd.isna(idle["PLNOXCRT"])
    assert idle["PLNOXRA"] == 4.0
    # shares are of positive generation, and negative generation has a 0% share
    assert gas["PLGSPR"] == 0.8
    assert gas["PLSOPR"] == 0.2
    assert gas["PLOPPR"] == 0
    assert gas["PLTNPR"] == 0.8
    assert gas["PLCYPR"] == 0.8
    assert pd.isna(idle["PLGSPR"])
    assert f"PL{egrid_schema.OZONE_COMBUSTION_GENERATION}" not in rates


def test_grouped_resource_mix_uses_positive_fuel_generation():
    """Grouped resource mix shares should add up to 100%, like the fuel shares, when a
    fuel in a group has negative generation.

    The plant has 100 MWh of gas, -10 MWh of oil and 100 MWh of solar. Netting the oil
    against the gas would give nonrenewables 45% while gas alone has 50%.
    """
    columns = [code for code, _, _ in get_egrid_columns("PLNT", 2024)]
    table = pd.DataFrame({code: [0.0] for code in columns}).assign(
        PLGENAGS=[100.0],
        PLGENAOL=[-10.0],
        PLGENASO=[100.0],
        PLGENATN=[90.0],
        PLGENATR=[100.0],
        PLGENACY=[90.0],
        PLGENACN=[100.0],
    )
    table[f"PL{egrid_schema.OZONE_COMBUSTION_GENERATION}"] = [0.0]
    mix = output_egrid_file.add_emission_rates_and_resource_mix(
        table, "PLNT", 2024
    ).iloc[0]
    assert mix["PLGSPR"] == 0.5
    assert mix["PLOLPR"] == 0
    # groups sum the positive generation of their fuels
    assert mix["PLTNPR"] == 0.5
    assert mix["PLTRPR"] == 0.5
    assert mix["PLCYPR"] == 0.5
    assert mix["PLCNPR"] == 0.5


def test_sum_ozone_season_values_keeps_unknown_values_blank():
    """Ozone season totals should be blank when every ozone season value is missing,
    and zero only when the group did not operate in the ozone season.

    - unit A has data in January and July, so its total is the July value.
    - unit B has data in January but a blank in July, so its total is unknown, not
      zero.
    - unit C only has a January record, so it did not operate in the ozone season.
    - unit D only has a blank January record, so its total is unknown.
    """
    data = pd.DataFrame(
        {
            "unit": ["A", "A", "B", "B", "C", "D"],
            "report_date": pd.to_datetime(
                [
                    "2024-01-01",
                    "2024-07-01",
                    "2024-01-01",
                    "2024-07-01",
                    "2024-01-01",
                    "2024-01-01",
                ]
            ),
            "nox_mass_lb": [1.0, 2.0, 3.0, None, 4.0, None],
        }
    )
    totals = output_egrid_file.sum_ozone_season_values(
        data, ["unit"], ["nox_mass_lb"]
    ).set_index("unit")["nox_mass_lb_ozone_season"]
    assert totals["A"] == 2.0
    assert pd.isna(totals["B"])
    assert totals["C"] == 0
    assert pd.isna(totals["D"])


def test_fuel_type_rates_include_other_fossil_in_fossil():
    """The fossil rates by fuel type should include eGRID's other fossil category, and
    rates should be blank where a fuel group has emissions but no generation.
    """
    annual = pd.DataFrame(
        {
            "net_generation_mwh": [100.0, 50.0, 0.0],
            "fuel_consumed_for_electricity_mmbtu": [1000.0, 800.0, 10.0],
            "co2_mass_lb_for_electricity_adjusted": [100_000.0, 50_000.0, 1000.0],
        },
        index=pd.Index(
            ["gas", "other_fossil", "oil"], name=output_egrid_file.EGRID_FUEL_CATEGORY
        ),
    )
    for column in output_egrid_file.FUEL_TYPE_RATE_MASSES.values():
        if column not in annual:
            annual[column] = 0.0
    rates = output_egrid_file.calculate_fuel_type_rates(annual, annual)
    assert rates["FSC2RT"] == 151_000 / 150
    assert rates["FSC2R"] == 151_000 / 1810
    # oil has emissions but no generation, so its output rate is blank
    assert pd.isna(rates["OCO2RT"])
    assert rates["OCO2R"] == 100.0
    assert pd.isna(rates["CCO2RT"])


def test_plant_adjustment_values_and_sources(results):
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    gas = plants.loc[1]
    # adjustments are differences between OGE's unadjusted and adjusted values
    assert gas["BIOCO2"] == 250.0
    assert gas["CHPCO2"] == 250.0
    assert gas["UNCO2"] - gas["BIOCO2"] - gas["CHPCO2"] == gas["PLCO2AN"]
    assert gas["BIONOX"] == 0
    assert gas["CHPNOXOZ"] == 0.001
    assert gas["CHPCHTI"] == 2000.0
    assert gas["CHPCHTIOZ"] == 1000.0
    assert gas["RMBMFLAG"] == "Yes"
    assert gas["CHPFLAG"] == "Yes"
    assert pd.isna(plants.loc[2, "CHPFLAG"])
    # sources list the data sources of the subplant-months with a positive value
    assert gas["UNCO2SRC"] == "EPA/CAPD; EIA"
    assert gas["UNHTISRC"] == "EPA/CAPD; EIA"
    assert gas["UNNOZSRC"] == "EIA"
    assert gas["UNHOZSRC"] == "EIA"
    # sources are blank where the value is blank, like the gas plant's Hg
    assert pd.isna(gas["UNHG"])
    assert pd.isna(gas["UNHGSRC"])
    assert plants.loc[2, "UNHTISRC"] == "EIA"
    assert pd.isna(plants.loc[2, "UNCO2SRC"])


def test_plant_chp_values(results):
    """The plant sheet's CHP values should be filled only for plants flagged as CHP:
    - useful thermal output sums the plant's gross thermal output from the electric
      allocation factors, including the negative value of a subplant that is not CHP
    - the power to heat ratio is net generation in MMBtu over useful thermal output
    - the electric allocation factor is the share of fuel OGE allocated to
      electricity, so it agrees with the plant's CHP-adjusted values
    - a plant in the factors file that is not flagged as CHP is left blank
    """
    plants = output_egrid_file.build_plant_table(2024, "2024/").set_index("ORISPL")
    gas = plants.loc[1]
    assert gas["USETHRMO"] == 900.0
    assert gas["PWRTOHT"] == pytest.approx(1030.0 * 3.412142 / 900.0)
    assert gas["ELCALLOC"] == pytest.approx(10100.0 / 12100.0)
    assert plants.loc[2, ["USETHRMO", "PWRTOHT", "ELCALLOC"]].isna().all()


def test_add_chp_values_blank_without_thermal_output_or_fuel():
    """The power to heat ratio should be blank where useful thermal output is zero or
    negative, and the electric allocation factor blank where fuel is zero, rather than
    dividing by zero."""
    plants = pd.DataFrame(
        {
            "chp_adjustment_flag": ["Yes", "Yes"],
            "gross_thermal_output_for_heating_mmbtu": [0.0, -5.0],
            "net_generation_mwh": [10.0, 10.0],
            "fuel_consumed_mmbtu": [0.0, 100.0],
            "fuel_consumed_for_electricity_mmbtu": [0.0, 90.0],
        }
    )
    plants = output_egrid_file.add_chp_values(plants)
    assert plants["power_to_heat_ratio"].isna().all()
    assert pd.isna(plants.loc[0, "electric_allocation_factor"])
    assert plants.loc[1, "electric_allocation_factor"] == pytest.approx(0.9)


def test_fill_zeros_when_not_operating():
    """Blank values should become zeros only in months before a generator started
    operating or after it retired, when it is known to have had no generation.

    The generator started operating in March and retired in October. Its blank
    January and November values become zeros, while its blank June value, during its
    operating period, stays blank because it is unknown.
    """
    data = pd.DataFrame(
        {
            "report_date": pd.to_datetime(["2024-01-01", "2024-06-01", "2024-11-01"]),
            "net_generation_mwh": [np.nan, np.nan, np.nan],
            "generator_operating_date": pd.to_datetime(["2024-03-15"] * 3),
            "generator_retirement_date": pd.to_datetime(["2024-10-15"] * 3),
        }
    )
    filled = output_egrid_file.fill_zeros_when_not_operating(
        data, ["net_generation_mwh"]
    )
    assert filled.loc[0, "net_generation_mwh"] == 0
    assert pd.isna(filled.loc[1, "net_generation_mwh"])
    assert filled.loc[2, "net_generation_mwh"] == 0
    # the input is not changed
    assert data["net_generation_mwh"].isna().all()


@pytest.fixture
def nonbaseload_tables():
    """Plant and regional sheets for testing nonbaseload values, with masses in the
    units of eGRID's columns (tons, except CH4 and N2O in lb).

    - Plant 1 (TX, BA1) is a coal plant with a nonbaseload factor of 0.5.
    - Plant 2 (TX, BA1) is a gas peaker with a factor of 1.
    - Plant 3 (TX, BA1) is nuclear, with no factor. Its large generation and emissions
      would make BA1's rates obviously wrong if they were counted.
    - Plant 4 (AZ, BA2) is solar, with no factor, so BA2 and AZ have no nonbaseload
      plants.
    - Plant 5 has no state, BA, eGRID subregion or NERC region, so it is only counted
      in the U.S.
    """
    plants = pd.DataFrame(
        {
            "ORISPL": [1, 2, 3, 4, 5],
            "PSTATABB": ["TX", "TX", "TX", "AZ", None],
            "BACODE": ["BA1", "BA1", "BA1", "BA2", None],
            "NERC": ["TRE", "TRE", "TRE", "WECC", None],
            "SUBRGN": ["ERCT", "ERCT", "ERCT", "AZNM", None],
            "PLFUELCT": ["COAL", "GAS", "NUCLEAR", "SOLAR", "GAS"],
            "NBFACTOR": [0.5, 1.0, np.nan, np.nan, 1.0],
            "PLNGENAN": [1000.0, 100.0, 1_000_000.0, 500.0, 10.0],
            "PLNGENOZ": [400.0, 80.0, 400_000.0, 250.0, 0.0],
            "PLNOXAN": [1.0, 0.1, 1000.0, 0.0, 0.0],
            "PLNOXOZ": [0.4, 0.08, 400.0, 0.0, 0.0],
            "PLSO2AN": [2.0, 0.0, 1000.0, 0.0, 0.0],
            "PLCO2AN": [1000.0, 60.0, 1000.0, 0.0, 6.0],
            "PLCH4AN": [100.0, 10.0, 1000.0, 0.0, 1.0],
            "PLN2OAN": [20.0, 1.0, 1000.0, 0.0, 0.1],
            "PLCO2EQA": [1010.0, 61.0, 1000.0, 0.0, 6.1],
        }
    )
    plants["PLNGENNB"] = plants["PLNGENAN"] * plants["NBFACTOR"]
    return {
        "PLNT": plants,
        "ST": pd.DataFrame({"PSTATABB": ["AZ", "TX"]}),
        "BA": pd.DataFrame({"BACODE": ["BA1", "BA2"]}),
        "SRL": pd.DataFrame({"SUBRGN": ["AZNM", "ERCT"]}),
        "NRL": pd.DataFrame({"NERC": ["TRE", "WECC"]}),
        "US": pd.DataFrame({"YEAR": [2024]}),
    }


def test_regional_nonbaseload_values(nonbaseload_tables):
    """Regional nonbaseload values should be summed from the plant sheet as in eGRID,
    so that each region's rates and generation are consistent with its plants'
    nonbaseload factors.

    eGRID's 2024 and 2025 files divide nonbaseload emissions by a nonbaseload
    generation that doesn't match their plants' factors, which makes their rates about
    18% too high, so this checks the identities that those files break:

    - regional nonbaseload generation is the sum of its plants' PLNGENNB;
    - each rate is the sum of emissions times the factor divided by the regional
      nonbaseload generation, with tons converted to lb;
    - the ozone season NOx rate applies the annual factor to ozone season values;
    - nonbaseload generation by fuel type follows each plant's fuel category and adds
      up to the total, and the resource mix adds up to 100%;
    - plants without a factor (nuclear, solar) are not counted, and regions without
      any nonbaseload plants have blank values.
    """
    tables = output_egrid_file.add_regional_nonbaseload_values(nonbaseload_tables, 2024)
    ba = tables["BA"].set_index("BACODE")
    # 0.5 * 1000 + 1 * 100
    assert ba.loc["BA1", "BANGENNB"] == 600.0
    assert (
        ba.loc["BA1", "BANGENNB"]
        == (tables["PLNT"].groupby("BACODE")["PLNGENNB"].sum()["BA1"])
    )
    # tons are converted to lb, and the nuclear plant is not counted
    assert ba.loc["BA1", "BANBCO2"] == pytest.approx((0.5 * 1000 + 60) * 2000 / 600)
    assert ba.loc["BA1", "BANBNOX"] == pytest.approx((0.5 * 1.0 + 0.1) * 2000 / 600)
    assert ba.loc["BA1", "BANBCH4"] == pytest.approx((0.5 * 100 + 10) / 600)
    assert ba.loc["BA1", "BANBC2E"] == pytest.approx((0.5 * 1010 + 61) * 2000 / 600)
    # the ozone season rate divides nonbaseload ozone season NOx by nonbaseload ozone
    # season generation
    assert ba.loc["BA1", "BANBNXO"] == pytest.approx(
        (0.5 * 0.4 + 0.08) * 2000 / (0.5 * 400 + 80)
    )
    # generation by fuel type follows the plant's fuel category, fuel types without
    # nonbaseload plants are zero, and the fuel types add up to the total
    assert ba.loc["BA1", "BANBGNCL"] == 500.0
    assert ba.loc["BA1", "BANBGNGS"] == 100.0
    assert ba.loc["BA1", "BANBGNNC"] == 0.0
    nonbaseload_generation = [
        f"BA{code}" for code in egrid_schema.NONBASELOAD_GENERATION_CODES.values()
    ]
    assert ba.loc["BA1", nonbaseload_generation].sum() == ba.loc["BA1", "BANGENNB"]
    assert ba.loc["BA1", "BANBCLPR"] == pytest.approx(500 / 600)
    nonbaseload_mix = [
        f"BA{code}" for code in egrid_schema.NONBASELOAD_RESOURCE_MIX_GENERATION
    ]
    assert ba.loc["BA1", nonbaseload_mix].sum() == pytest.approx(1.0)
    # BA2 only has a solar plant, so it has no nonbaseload values
    assert ba.loc["BA2", ["BANGENNB", "BANBCO2", "BANBGNSO", "BANBSOPR"]].isna().all()
    # states, eGRID subregions and NERC regions are summed the same way
    assert tables["ST"].set_index("PSTATABB").loc["TX", "STNGENNB"] == 600.0
    assert tables["SRL"].set_index("SUBRGN").loc["ERCT", "SRNGENNB"] == 600.0
    assert tables["NRL"].set_index("NERC").loc["TRE", "NRNGENNB"] == 600.0
    # the U.S. includes the plant without a region
    us = tables["US"].iloc[0]
    assert us["USNGENNB"] == 610.0
    assert us["USNBCO2"] == pytest.approx((0.5 * 1000 + 60 + 6) * 2000 / 610)
    assert us["USNBGNGS"] == 110.0


def test_grid_gross_loss_region_names_cover_interconnections():
    """Every interconnection that grid gross loss is calculated for should have a name
    on the eGRID workbook's grid gross loss sheet.

    Building the sheet stops at any region without a name, so a renamed or new
    interconnection in the reference tables must be added to
    `GRID_GROSS_LOSS_REGION_NAMES` too. The Alaska and Hawaii grids come from the
    utility table, and the lower 48 interconnections from the BA reference table.
    """
    utility_interconnections = set(
        load_data.load_utility_interconnection()["interconnection"].dropna()
    )
    names = output_egrid_file.GRID_GROSS_LOSS_REGION_NAMES
    assert utility_interconnections | {"eastern", "western", "ercot"} <= set(names)
