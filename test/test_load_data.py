import pandas as pd
import pytest

import oge.load_data as load_data


def load_emissions_controls_helper(years, expect_empty=False):
    for year in years:
        print(f"-- Loading emission controls data from EIA-923 for {year}")
        df_emission_controls = load_data.load_emissions_controls_eia923(year)
        print("Columns:\n", df_emission_controls.columns)
        if expect_empty:
            assert len(df_emission_controls) == 0
        else:
            assert len(df_emission_controls) > 0
        print("Looks good!")


def test_load_emissions_controls_eia923_post_2015():
    load_emissions_controls_helper(list(reversed(range(2016, 2021))))


def test_load_emissions_controls_eia923_2012_to_2015():
    load_emissions_controls_helper(list(reversed(range(2012, 2016))))


def test_load_emissions_controls_eia923_pre_2012():
    """Not available before 2008 because EIA publishes 906/920 instead of 923."""
    load_emissions_controls_helper(list(reversed(range(2008, 2012))), expect_empty=True)


def test_load_diba_data():
    """Make sure that the DIBA data from EIA-930 is loaded without errors."""
    load_data.load_diba_data(2021)
    load_data.load_diba_data(2020)
    load_data.load_diba_data(2019)


def test_load_campd_facility_cleans_unit_ids_and_types(monkeypatch, tmp_path):
    """Leading zeros should be removed from unit IDs, each unit should keep the unit
    type in use at the end of the year, boilers should get their firing type and
    wet/dry bottom type, primary fuels should get an EIA energy source code, and plant
    IDs remapped in the manual crosswalk should get their EIA plant ID."""
    (tmp_path / "epa").mkdir()
    (tmp_path / "epa/facility-2025.csv").write_text(
        '"State","Facility Name","Facility ID","Unit ID","Source Category",'
        '"Unit Type","Primary Fuel Type","Secondary Fuel Type",'
        '"Associated Generators & Nameplate Capacity (MWe)","Program Code",'
        '"Operating Status","SO2 Controls","NOx Controls","Hg Controls",'
        '"Commercial Operation Date"\n'
        '"AL","Plant A",1,"01","Electric Utility","Tangentially-fired","Coal",,'
        '"1 (100)","ARP, CSOSG2","Operating","Wet Limestone",'
        '"Overfire Air|Selective Catalytic Reduction",'
        '"Halogenated PAC Sorbent Injection","1975-06-01"\n'
        '"CA","AES Alamitos",315,"CT1","Electric Utility",'
        '"Combustion turbine (Started May 19, 2025)","Pipeline Natural Gas",'
        '"Diesel Oil","CT1 (50), ST1 (25)","ARP","Operating (Started 05/19/2025)",'
        ',"Selective Catalytic Reduction",,"2025-05-19"\n'
        '"FL","Plant B",2,"4","Electric Utility",'
        '"Integrated gasification combined cycle (Ended Jun 07, 2025), '
        'Combustion turbine (Started Jun 07, 2025)","Natural Gas",,,"ARP",'
        '"Operating",,,,"1996-09-01"\n'
        '"FL","Plant B",2,"5","Electric Utility","Dry bottom wall-fired boiler",'
        '"Coal, Pipeline Natural Gas",,"5 (300)","ARP","Retired",,,,"1980-01-01"\n'
    )
    monkeypatch.setattr(
        load_data, "downloads_folder", lambda path: str(tmp_path / path)
    )

    facility = load_data.load_campd_facility(2025)

    assert facility["emissions_unit_id_epa"].tolist() == ["1", "CT1", "4", "5"]
    assert facility["unit_type_epa"].tolist() == [
        "Tangentially-fired",
        "Combustion turbine",
        "Combustion turbine",
        "Dry bottom wall-fired boiler",
    ]
    assert facility["boiler_firing_type"].tolist() == [
        "tangential_firing",
        pd.NA,
        pd.NA,
        "wall_fired",
    ]
    assert facility["wet_dry_bottom"].tolist() == [pd.NA, pd.NA, pd.NA, "dry"]
    assert facility["energy_source_code_epa"].tolist() == ["SUB", "NG", "NG", "SUB"]
    assert facility["plant_id_eia"].tolist() == [1, 62115, 2, 2]
    assert facility["associated_generators_and_capacity_epa"].tolist()[:2] == [
        "1 (100)",
        "CT1 (50), ST1 (25)",
    ]
    assert facility["program_code_epa"].tolist() == ["ARP, CSOSG2", "ARP", "ARP", "ARP"]
    assert facility["nox_controls_epa"].tolist()[:2] == [
        "Overfire Air|Selective Catalytic Reduction",
        "Selective Catalytic Reduction",
    ]
    assert facility["commercial_operation_date_epa"].dt.year.tolist() == [
        1975,
        2025,
        1996,
        1980,
    ]


def _write_excel_sheets(path, sheets: dict) -> None:
    """Writes each table to its own sheet, below a number of blank title rows."""
    with pd.ExcelWriter(path) as writer:
        for sheet_name, (title_rows, table) in sheets.items():
            table.to_excel(
                writer, sheet_name=sheet_name, startrow=title_rows, index=False
            )


def test_load_raw_eia860m_puerto_rico_generators(monkeypatch, tmp_path):
    """Operating and planned generators should be kept, along with generators that
    retired during the year, with the status code taken from the status description,
    dates built from their month and year columns, and the notes below each table
    dropped."""
    notes = {"Entity ID": "NOTES: capacity under 1 MW is excluded"}
    operating = pd.DataFrame(
        [
            {
                "Entity ID": 1,
                "Entity Name": "Utility A",
                "Plant ID": 61034,
                "Plant Name": "Plant A",
                "Plant State": "PR",
                "Generator ID": "1",
                "Unit Code": "CC1",
                "Nameplate Capacity (MW)": 100.0,
                "Energy Source Code": "NG",
                "Prime Mover Code": "CT",
                "Operating Month": 3,
                "Operating Year": 2000,
                "Planned Retirement Month": " ",
                "Planned Retirement Year": " ",
                "Status": "(SB) Standby/Backup: available for service but not normally used",
            },
            notes,
        ]
    )
    planned = pd.DataFrame(
        [
            {
                "Entity ID": 1,
                "Entity Name": "Utility A",
                "Plant ID": 61034,
                "Plant Name": "Plant A",
                "Plant State": "PR",
                "Generator ID": "BESS",
                "Unit Code": None,
                "Nameplate Capacity (MW)": 50.0,
                "Energy Source Code": "MWH",
                "Prime Mover Code": "BA",
                "Planned Operation Month": 6,
                "Planned Operation Year": 2025,
                "Status": "(V) Under construction, more than 50 percent complete",
            },
            notes,
        ]
    )
    retired_generator = {
        "Entity ID": 2,
        "Entity Name": "Utility B",
        "Plant ID": 61147,
        "Plant Name": "Plant B",
        "Plant State": "PR",
        "Generator ID": "2",
        "Unit Code": None,
        "Nameplate Capacity (MW)": 50.0,
        "Energy Source Code": "RFO",
        "Prime Mover Code": "ST",
        "Operating Month": 2,
        "Operating Year": 1959,
    }
    retired = pd.DataFrame(
        [
            retired_generator | {"Retirement Month": 7, "Retirement Year": 2024},
            retired_generator
            | {"Generator ID": "1", "Retirement Month": 7, "Retirement Year": 2009},
            notes,
        ]
    )
    (tmp_path / "eia860m").mkdir()
    _write_excel_sheets(
        tmp_path / "eia860m/december_generator2024.xlsx",
        {
            "Operating_PR": (2, operating),
            "Planned_PR": (1, planned),
            "Retired_PR": (2, retired),
        },
    )
    monkeypatch.setattr(
        load_data, "downloads_folder", lambda path: str(tmp_path / path)
    )

    generators = load_data.load_raw_eia860m_puerto_rico_generators(2024)

    assert generators["generator_id"].tolist() == ["1", "BESS", "2"]
    assert generators["unit_id_eia"].tolist() == ["CC1", pd.NA, pd.NA]
    assert generators["operational_status_code"].tolist() == ["SB", "V", "RE"]
    assert generators["operational_status"].tolist() == [
        "existing",
        "proposed",
        "retired",
    ]
    assert generators["generator_operating_date"].tolist()[0] == pd.Timestamp(
        "2000-03-01"
    )
    assert pd.isna(generators["planned_generator_retirement_date"].iloc[0])
    assert generators["current_planned_generator_operating_date"].tolist()[
        1
    ] == pd.Timestamp("2025-06-01")
    assert generators["generator_retirement_date"].tolist()[2] == pd.Timestamp(
        "2024-07-01"
    )
    assert (generators["report_date"] == pd.Timestamp("2024-01-01")).all()


def test_load_raw_eia923_puerto_rico_generation_fuel(monkeypatch, tmp_path):
    """Each month should become its own row with PUDL's column names, state increment
    rows should be dropped, and rows reporting the same prime mover and fuel for a
    plant should be combined, with their heat content recalculated."""
    months = pd.date_range("2024-01-01", periods=12, freq="MS").strftime("%B")

    def plant_row(plant_id, fuel, quantity, mmbtu_per_unit, netgen):
        row = {
            "Plant Id": plant_id,
            "Combined Heat And\nPower Plant": "N",
            "Plant Name": f"Plant {plant_id}",
            "Operator Name": "Utility A",
            "Operator Id": 1,
            "Reported\nPrime Mover": "IC",
            "Reported\nFuel Type Code": fuel,
        }
        for month in months:
            row |= {
                f"Quantity\n{month}": quantity,
                f"Elec_Quantity\n{month}": quantity,
                f"MMBtuPer_Unit\n{month}": mmbtu_per_unit,
                f"Tot_MMBtu\n{month}": quantity * mmbtu_per_unit,
                f"Elec_MMBtu\n{month}": quantity * mmbtu_per_unit,
                f"Netgen\n{month}": netgen,
            }
        return row

    page_1 = pd.DataFrame(
        [
            plant_row(61034, "DFO", 10, 5.8, 3),
            plant_row(62410, "NG", 100, 1.0, 10),
            plant_row(62410, "NG", 300, 1.2, 30),
            plant_row(99999, "DFO", 0, 0, 0),
        ]
    )
    (tmp_path / "eia923/f923_2024").mkdir(parents=True)
    filepath = (
        tmp_path / "eia923/f923_2024/EIA923_Schedules_2_3_4_5_M_12_2024_Final.xlsx"
    )
    _write_excel_sheets(filepath, {"Page 1 Puerto Rico": (6, page_1)})
    monkeypatch.setattr(
        load_data, "find_downloaded_file", lambda directory, pattern: str(filepath)
    )
    monkeypatch.setattr(
        load_data,
        "load_pudl_table",
        lambda table_name, columns=None: pd.DataFrame(
            {"code": ["DFO", "NG"], "fuel_type_code_pudl": ["oil", "gas"]}
        ),
    )

    generation_fuel = load_data.load_raw_eia923_puerto_rico_generation_fuel(2024)

    assert len(generation_fuel) == 24
    assert set(generation_fuel["plant_id_eia"]) == {61034, 62410}
    assert generation_fuel["report_date"].min() == pd.Timestamp("2024-01-01")
    assert generation_fuel["report_date"].max() == pd.Timestamp("2024-12-01")
    january = generation_fuel[
        generation_fuel["report_date"] == pd.Timestamp("2024-01-01")
    ].set_index("plant_id_eia")
    assert january.loc[61034, "energy_source_code"] == "DFO"
    assert january.loc[61034, "fuel_consumed_mmbtu"] == 58
    assert january.loc[61034, "fuel_mmbtu_per_unit"] == 5.8
    assert january.loc[62410, "fuel_consumed_units"] == 400
    assert january.loc[62410, "fuel_consumed_mmbtu"] == 460
    assert january.loc[62410, "fuel_mmbtu_per_unit"] == 1.15
    assert january.loc[62410, "net_generation_mwh"] == 40
    assert january["fuel_type_code_pudl"].tolist() == ["oil", "gas"]
    assert (generation_fuel["data_maturity"] == "final").all()


def test_replace_puerto_rico_data():
    """PUDL's Puerto Rico rows should be replaced by the data of each year loaded from
    2018 onward, limited to the columns loaded."""

    def load_puerto_rico_year(year):
        return pd.DataFrame(
            {
                "plant_id_eia": [61034],
                "generator_id": ["CT1"],
                "report_date": [pd.Timestamp(year=year, month=1, day=1)],
                "unit_id_eia": ["CC1"],
            }
        )

    pudl_table = pd.DataFrame(
        {
            "plant_id_eia": [3, 61034],
            "generator_id": ["1", "CT1"],
            "report_date": pd.to_datetime(["2017-01-01", "2026-01-01"]),
        }
    )

    all_years = load_data.replace_puerto_rico_data(
        pudl_table, load_puerto_rico_year, year=None, end_year=None, columns=None
    )
    assert all_years["report_date"].dt.year.tolist() == [2017] + list(
        range(2018, load_data.latest_validated_year + 1)
    )

    some_years = load_data.replace_puerto_rico_data(
        pudl_table[["plant_id_eia", "generator_id"]],
        load_puerto_rico_year,
        year=2016,
        end_year=2019,
        columns=["plant_id_eia", "generator_id", "unit_id_pudl"],
    )
    assert some_years.columns.tolist() == [
        "plant_id_eia",
        "generator_id",
        "unit_id_pudl",
    ]
    assert some_years["plant_id_eia"].tolist() == [3, 61034, 61034]

    before_2018 = load_data.replace_puerto_rico_data(
        pudl_table.iloc[[0]],
        load_puerto_rico_year,
        year=2010,
        end_year=2015,
        columns=None,
    )
    assert before_2018["plant_id_eia"].tolist() == [3]


def test_load_puerto_rico_generators_fills_late_reporters(monkeypatch):
    """Plants that report generation but are missing from the December EIA-860M should
    get the generators from PUDL's snapshot that operated during the year.

    Lilly del Caribe (66319) reported generation in 2022 but first appears in the
    December 2023 EIA-860M, so without this its generation couldn't be allocated. The
    test checks that:
    - only snapshot generators operating during the year are kept, and those that
      retired after the year are treated as operating
    - `fuel_type_count` counts the distinct fuel types at each plant, as in PUDL, so a
      plant with oil and gas generators isn't treated as a single-fuel plant
    """
    monkeypatch.setattr(
        load_data,
        "load_raw_eia860m_puerto_rico_generators",
        lambda year: pd.DataFrame(
            {
                "plant_id_eia": [61034],
                "generator_id": ["CT1"],
                "energy_source_code_1": ["NG"],
                "operational_status_code": ["OP"],
                "operational_status": ["existing"],
                "generator_operating_date": pd.to_datetime(["2000-01-01"]),
                "generator_retirement_date": pd.to_datetime([pd.NaT]),
                "unit_id_eia": ["CC1"],
                "report_date": pd.to_datetime(["2022-01-01"]),
            }
        ),
    )
    monkeypatch.setattr(
        load_data,
        "load_raw_eia923_puerto_rico_generation_fuel",
        lambda year: pd.DataFrame({"plant_id_eia": [61034, 66319]}),
    )
    snapshot = pd.DataFrame(
        {
            "plant_id_eia": [66319, 66319, 66319, 66319],
            "generator_id": ["OLD", "RETIRED_LATER", "NEW", "RETIRED_EARLIER"],
            "energy_source_code_1": ["DFO", "NG", "SUN", "DFO"],
            "operational_status_code": ["SB", "RE", "OP", "RE"],
            "operational_status": ["existing", "retired", "existing", "retired"],
            "generator_operating_date": pd.to_datetime(
                ["1991-01-01", "2004-06-01", "2023-06-01", "1990-01-01"]
            ),
            "generator_retirement_date": pd.to_datetime(
                [pd.NaT, "2025-04-01", pd.NaT, "2020-01-01"]
            ),
        }
    )
    fuel_codes = pd.DataFrame(
        {"code": ["DFO", "NG", "SUN"], "fuel_type_code_pudl": ["oil", "gas", "solar"]}
    )
    for loader in ["load_pudl_table_from_local", "load_pudl_table_from_s3"]:
        monkeypatch.setattr(
            load_data, loader, lambda table_name, columns=None: snapshot
        )
    monkeypatch.setattr(
        load_data, "load_pudl_table", lambda table_name, columns=None: fuel_codes
    )
    load_data.load_puerto_rico_generators.cache_clear()

    generators = load_data.load_puerto_rico_generators(2022).set_index("generator_id")
    load_data.load_puerto_rico_generators.cache_clear()

    assert generators.index.tolist() == ["CT1", "OLD", "RETIRED_LATER"]
    assert generators.loc["RETIRED_LATER", "operational_status_code"] == "OP"
    assert pd.isna(generators.loc["RETIRED_LATER", "generator_retirement_date"])
    assert (generators["report_date"] == pd.Timestamp("2022-01-01")).all()
    assert generators["fuel_type_code_pudl"].tolist() == ["gas", "oil", "gas"]
    # the number of distinct fuel types of each plant's generators
    assert generators["fuel_type_count"].tolist() == [1, 2, 2]


def test_load_pudl_table_replaces_puerto_rico_data_without_plant_id(monkeypatch):
    """Puerto Rico data should be replaced even when the plant ID isn't one of the
    columns requested, and only the requested columns should be returned.

    PUDL's Puerto Rico rows are matched to the replacement data by plant, so the plant
    ID has to be read even when the caller doesn't ask for it. In this test, PUDL's row
    for plant 61034 has a capacity (999 MW) that should be replaced.
    """
    pudl_generators = pd.DataFrame(
        {
            "plant_id_eia": [3, 61034],
            "generator_id": ["1", "CT1"],
            "capacity_mw": [100.0, 999.0],
            "report_date": pd.to_datetime(["2024-01-01", "2024-01-01"]),
        }
    )

    def read_pudl_table(table_name, columns=None, **kwargs):
        return pudl_generators[columns] if columns is not None else pudl_generators

    for reader in ["load_pudl_table_from_local", "load_pudl_table_from_s3"]:
        monkeypatch.setattr(load_data, reader, read_pudl_table)
    monkeypatch.setattr(
        load_data,
        "load_puerto_rico_generators",
        lambda year: pd.DataFrame(
            {
                "plant_id_eia": [61034],
                "generator_id": ["CT1"],
                "capacity_mw": [50.0],
                "report_date": [pd.Timestamp(year=year, month=1, day=1)],
            }
        ),
    )

    capacity = load_data.load_pudl_table(
        "core_eia860__scd_generators", 2024, columns=["capacity_mw"]
    )

    # only the requested column is returned
    assert capacity.columns.tolist() == ["capacity_mw"]
    # PUDL's Puerto Rico row is replaced, and the other plant is kept
    assert capacity["capacity_mw"].tolist() == [100.0, 50.0]


def test_load_mats_data_before_mats():
    """There is no MATS data before 2015, so an empty table is returned."""
    mats = load_data.load_mats_data(2014)

    assert mats.empty
    assert mats.columns.tolist() == [
        "plant_id_epa",
        "emissions_unit_id_epa",
        "datetime_utc",
        "hg_mass_lb",
        "hg_mass_measurement_code",
    ]
    assert mats["hg_mass_lb"].dtype == "float64"


@pytest.mark.parametrize("title_rows", [1, 2])
def test_load_raw_eia860_stack_heights(monkeypatch, tmp_path, title_rows):
    """Each stack should be listed once with its height, whether the file has one title
    row (final release) or two (early release).

    The sheet has a stack repeated as a blank row, a stack repeated exactly, a stack
    repeated with a different height (the tallest is kept), a stack with no height, and
    the note below the table, which should all be dropped.
    """
    stack = {
        "Utility ID": 1,
        "Plant Code": 3,
        "Stack or Flue ID": "1",
        "Stack Flue Status": "OP",
        "Stack Height (Feet)": 600,
    }
    sheet = pd.DataFrame(
        [
            stack,
            # blank repeat of stack 1
            stack | {"Stack Flue Status": " ", "Stack Height (Feet)": " "},
            # exact repeat of stack 2
            stack | {"Stack or Flue ID": "2", "Stack Height (Feet)": 300},
            stack | {"Stack or Flue ID": "2", "Stack Height (Feet)": 300},
            # stack 3 is repeated with a different height
            stack | {"Stack or Flue ID": "3", "Stack Height (Feet)": 100},
            stack | {"Stack or Flue ID": "3", "Stack Height (Feet)": 120},
            # stack without a height
            stack | {"Stack or Flue ID": "4", "Stack Height (Feet)": " "},
            {"Utility ID": "NOTE: plants under 100 MW are not reported"},
        ]
    )
    (tmp_path / "eia860/eia8602024").mkdir(parents=True)
    _write_excel_sheets(
        tmp_path / "eia860/eia8602024/6_2_EnviroEquip_Y2024.xlsx",
        {"Stack Flue": (title_rows, sheet)},
    )
    monkeypatch.setattr(
        load_data, "downloads_folder", lambda path: str(tmp_path / path)
    )

    stacks = load_data.load_raw_eia860_stack_heights(2024).sort_values(
        "stack_flue_id_eia"
    )

    assert stacks["stack_flue_id_eia"].tolist() == ["1", "2", "3"]
    assert stacks["stack_height_ft"].tolist() == [600.0, 300.0, 120.0]
    assert stacks["operational_status_code"].tolist() == ["OP", "OP", "OP"]
    assert stacks["plant_id_eia"].tolist() == [3, 3, 3]


def test_load_raw_eia860_stack_heights_before_2013():
    """Years before the Stack Flue layout should load no stacks rather than misread an
    older file, so stack heights are blank for those years."""
    stacks = load_data.load_raw_eia860_stack_heights(2012)
    assert stacks.empty
    assert list(stacks.columns) == [
        "plant_id_eia",
        "stack_flue_id_eia",
        "operational_status_code",
        "stack_height_ft",
    ]


def test_load_eia_international_trade(monkeypatch, tmp_path):
    """The U.S. total imports and exports for the year (or each country's, with
    `by_country`) should be read from the annual totals of Electric Power Monthly Table
    7.1, not from the monthly values below them, and a year without an annual total
    should raise an error.

    The table is laid out like EIA's: title rows, a row of group titles (Canada, Mexico,
    U.S. Total), a row of column names, the annual totals, and then monthly values below
    a row for each year.
    """
    rows = [
        ["Table 7.1. Electric Power Industry - U.S. Electricity Imports from"]
        + [None] * 7,
        ["and Mexico (Megawatthours)"] + [None] * 7,
        [None, "Canada", None, "Mexico", None, "U.S. Total", None, None],
        [
            "Period",
            "Imports from",
            "Exports to",
            "Imports from",
            "Exports to",
            "Imports",
            "Exports",
            "Net Imports",
        ],
        ["Annual Totals"] + [None] * 7,
        [2016, 65, 3, 7, 4, 72, 7, 65],
        [2017, 60, 3, 6, 6, 66, 9, 57],
        ["Year 2017"] + [None] * 7,
        ["January", 5, 1, 1, 1, 6, 2, 4],
        ["Source: U.S. Energy Information Administration, Form EIA-111"] + [None] * 7,
    ]
    (tmp_path / "eia_electric_power_monthly").mkdir()
    pd.DataFrame(rows).to_excel(
        tmp_path / "eia_electric_power_monthly/table_7_01_international_trade.xlsx",
        header=False,
        index=False,
    )
    monkeypatch.setattr(
        load_data, "downloads_folder", lambda path: str(tmp_path / path)
    )

    trade = load_data.load_eia_international_trade(2017)

    assert len(trade) == 1
    assert trade["report_date"].iloc[0] == pd.Timestamp("2017-01-01")
    assert trade["international_imports_mwh"].iloc[0] == 66
    assert trade["international_exports_mwh"].iloc[0] == 9
    # each country's imports and exports are under its group title
    by_country = load_data.load_eia_international_trade(2017, by_country=True)
    by_country = by_country.set_index("country")
    assert by_country.loc["canada", "international_imports_mwh"] == 60
    assert by_country.loc["canada", "international_exports_mwh"] == 3
    assert by_country.loc["mexico", "international_imports_mwh"] == 6
    assert by_country.loc["mexico", "international_exports_mwh"] == 6
    # the annual totals start in 2016, so earlier years aren't available
    with pytest.raises(ValueError):
        load_data.load_eia_international_trade(2015)


def test_load_raw_eia923_state_fuel_increments(monkeypatch, tmp_path):
    """Only EIA's state-level estimates (plant ID 99999) should be kept from the raw
    EIA-923 generation and fuel data, with PUDL's column names, since PUDL already has
    the plants' own data.

    The table is below a few title rows, has line breaks in its column names, and
    writes a missing value as ".".
    """
    page_1 = pd.DataFrame(
        {
            "Plant Id": [3, 99999, 99999],
            "Plant State": ["TX", "TX", "NM"],
            "EIA Sector Number": [1, 1, 2],
            "Reported\nPrime Mover": ["CT", "ST", "PV"],
            "Reported\nFuel Type Code": ["NG", "BIT", "SUN"],
            "Net Generation\n(Megawatthours)": [1000.0, 50.0, "."],
        }
    )
    (tmp_path / "eia923/f923_2024").mkdir(parents=True)
    filepath = (
        tmp_path / "eia923/f923_2024/EIA923_Schedules_2_3_4_5_M_12_2024_Final.xlsx"
    )
    _write_excel_sheets(filepath, {"Page 1 Generation and Fuel Data": (5, page_1)})
    monkeypatch.setattr(
        load_data, "find_downloaded_file", lambda directory, pattern: str(filepath)
    )

    increments = load_data.load_raw_eia923_state_fuel_increments(2024)

    assert list(increments.columns) == [
        "report_date",
        "state",
        "sector_id_eia",
        "prime_mover_code",
        "energy_source_code",
        "net_generation_mwh",
    ]
    assert list(increments["state"]) == ["TX", "NM"]
    assert increments["net_generation_mwh"].iloc[0] == 50.0
    # "." is a missing value, not zero
    assert pd.isna(increments["net_generation_mwh"].iloc[1])
    assert (increments["report_date"] == pd.Timestamp("2024-01-01")).all()


def test_load_raw_eia923_source_and_disposition(monkeypatch, tmp_path):
    """Each nonutility plant's sources and dispositions of electricity should be loaded
    from the raw EIA-923 Schedules 6 and 7, with PUDL's column names, without the notes
    below the table.

    The column names have line breaks, extra spaces and underscores, and a missing
    value is written as ".".
    """
    schedules = pd.DataFrame(
        {
            "YEAR": [2024, 2024, "NOTE: values are in MWh"],
            "Utility ID": [10, 11, None],
            "Sector Code": [7, 5, None],
            "Plant Code": [100, 101, None],
            "Plant State": ["OH", None, None],
            "Gross\n Generation": [300.0, 50.0, None],
            "Incoming\n Electricity": [200.0, ".", None],
            "Station_Use": [10.0, 1.0, None],
            "Direct_Use": [450.0, 20.0, None],
            "Retail Sales": [0.0, 0.0, None],
            "Sales\n for Resale": [40.0, 29.0, None],
            "Tolling\n Agreements": [0.0, ".", None],
            "Outgoing\n Electricity": [0.0, 0.0, None],
        }
    )
    (tmp_path / "eia923/f923_2024").mkdir(parents=True)
    filepath = (
        tmp_path
        / "eia923/f923_2024/EIA923_Schedules_6_7_NU_SourceNDisposition_2024_Final.xlsx"
    )
    _write_excel_sheets(filepath, {"Source_and_disposition": (4, schedules)})
    monkeypatch.setattr(
        load_data, "find_downloaded_file", lambda directory, pattern: str(filepath)
    )

    source_and_disposition = load_data.load_raw_eia923_source_and_disposition(2024)

    assert list(source_and_disposition.columns) == [
        "report_date",
        "plant_id_eia",
        "state",
        "sector_id_eia",
        "gross_generation_mwh",
        "incoming_electricity_mwh",
        "station_use_mwh",
        "direct_use_mwh",
        "retail_sales_mwh",
        "sales_for_resale_mwh",
        "tolling_agreements_mwh",
        "outgoing_electricity_mwh",
    ]
    # the note below the table is dropped
    assert list(source_and_disposition["plant_id_eia"]) == [100, 101]
    first = source_and_disposition.iloc[0]
    assert first["gross_generation_mwh"] == 300.0
    assert first["direct_use_mwh"] == 450.0
    assert first["sales_for_resale_mwh"] == 40.0
    # "." is a missing value, not zero
    assert pd.isna(source_and_disposition["incoming_electricity_mwh"].iloc[1])
    # a plant without a state keeps a blank state, so it can be left out later
    assert pd.isna(source_and_disposition["state"].iloc[1])


def test_load_raw_eia923_source_and_disposition_before_2008(monkeypatch, tmp_path):
    """The EIA-906/920 "Nonutility Source and Disposition" workbooks used before 2008
    should be loaded into the same columns as the later EIA-923 workbooks.

    These workbooks have upper-case column names, call incoming and outgoing
    electricity "OTHER INCOMING ELECTRICITY" and "OTHER OUTGOING ELECTRICITY", repeat
    the "PLANT CODE" column, and have no sector or tolling agreements columns, which
    should be left blank rather than filled with zeros.
    """
    schedules = pd.DataFrame(
        [
            [2005, 100, "Operator A", 100, "Plant A", "WV", 14320.0, 107905.0, 98277.0],
            [2005, 101, "Operator B", 101, "Plant B", "NY", 500.0, ".", "."],
        ],
        columns=[
            "YEAR",
            "PLANT CODE",
            "OPERATOR NAME",
            "PLANT CODE",
            "PLANT NAME",
            "PLANT STATE",
            "GROSS GENERATION",
            "OTHER INCOMING ELECTRICITY",
            "DIRECT USE",
        ],
    ).assign(
        **{
            "SALES FOR RESALE": [0.0, 480.0],
            "OTHER OUTGOING ELECTRICITY": [0.0, 20.0],
        }
    )
    (tmp_path / "eia923/f906920_2005").mkdir(parents=True)
    filepath = (
        tmp_path / "eia923/f906920_2005/2005 Nonutility Source and Disposition.xlsx"
    )
    _write_excel_sheets(filepath, {"Page 1 Source and Disposition": (8, schedules)})
    monkeypatch.setattr(
        load_data, "find_downloaded_file", lambda directory, pattern: str(filepath)
    )

    source_and_disposition = load_data.load_raw_eia923_source_and_disposition(2005)

    assert list(source_and_disposition["plant_id_eia"]) == [100, 101]
    assert list(source_and_disposition["state"]) == ["WV", "NY"]
    first = source_and_disposition.iloc[0]
    # "OTHER INCOMING ELECTRICITY" is incoming electricity
    assert first["incoming_electricity_mwh"] == 107905.0
    assert first["direct_use_mwh"] == 98277.0
    second = source_and_disposition.iloc[1]
    assert second["sales_for_resale_mwh"] == 480.0
    # "OTHER OUTGOING ELECTRICITY" is outgoing electricity
    assert second["outgoing_electricity_mwh"] == 20.0
    # columns that these workbooks don't have are blank, not zero
    assert source_and_disposition["sector_id_eia"].isna().all()
    assert source_and_disposition["tolling_agreements_mwh"].isna().all()
    assert source_and_disposition["retail_sales_mwh"].isna().all()
    assert (source_and_disposition["report_date"] == pd.Timestamp("2005-01-01")).all()


def test_is_early_release_year(monkeypatch):
    """Only the current early release year should use EIA's early release, and only
    while it's newer than the latest validated year.

    Once the early release year is validated, its final release is used instead.
    """
    monkeypatch.setattr(load_data, "current_early_release_year", 2025)
    monkeypatch.setattr(load_data, "latest_validated_year", 2024)
    # the newest year, before it's validated
    assert load_data.is_early_release_year(2025)
    # a validated year
    assert not load_data.is_early_release_year(2024)

    monkeypatch.setattr(load_data, "latest_validated_year", 2025)
    # the newest year, once it's validated
    assert not load_data.is_early_release_year(2025)


def test_load_raw_eia861_customer_sited_sales(monkeypatch, tmp_path):
    """Each customer-sited plant's total sales should be read from the TOTAL group of
    columns, not from a customer class, and its balancing authority should be "UNK" if
    blank, matching EIA's state-level sales adjustment. Plants in Puerto Rico and the
    notes below the table should be dropped.

    The file has two rows of group titles above the column names, and the same column
    names under each group.
    """
    rows = [
        [None] * 6 + ["RESIDENTIAL", None, None, "TOTAL", None, None],
        [None] * 6 + ["Revenues", "Sales", "Customers"] * 2,
        [
            "Data Year",
            "Utility Number",
            "Utility Name",
            "Facility Number",
            "STATE",
            "BA Code",
        ]
        + ["Thousand Dollars", "Megawatthours", "Count"] * 2,
        [2023, 1, "Utility A", 100, "CA", "CISO", 5, 50, 1, 8, 80, 2],
        [2023, 20, "Utility B", 101, "FL", None, ".", ".", ".", 3, 30, 1],
        [2023, 21, "Utility C", 102, "PR", "PREPA", 4, 40, 1, 9, 90, 1],
        ["NOTE: sales by customer-sited plants"] + [None] * 11,
    ]
    filepath = tmp_path / "Sales_Ult_Cust_CS_2023.xlsx"
    pd.DataFrame(rows).to_excel(filepath, header=False, index=False)
    monkeypatch.setattr(
        load_data, "find_downloaded_file", lambda directory, pattern: str(filepath)
    )

    customer_sited = load_data.load_raw_eia861_customer_sited_sales(2023)

    assert list(customer_sited["plant_id_eia"]) == [100, 101]
    # total sales, not residential sales
    assert list(customer_sited["sales_mwh"]) == [80.0, 30.0]
    assert list(customer_sited["balancing_authority_code_eia"]) == ["CISO", "UNK"]
    assert (customer_sited["report_date"] == pd.Timestamp("2023-01-01")).all()
    # earlier years have a different layout
    with pytest.raises(NotImplementedError):
        load_data.load_raw_eia861_customer_sited_sales(2012)
