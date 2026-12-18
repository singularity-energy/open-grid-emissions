import numpy as np
import pandas as pd
import pytest

import oge.helpers as helpers
import oge.load_data as load_data
from oge.filepaths import reference_table_folder


def test_flag_missing_hg():
    """Only data that consumed fuel but has no Hg is missing Hg."""
    df = pd.DataFrame(
        {
            "fuel_consumed_mmbtu": [10, 10, 0, np.nan],
            "hg_mass_lb": [0.1, np.nan, np.nan, np.nan],
        }
    )
    assert helpers.flag_missing_hg(df).tolist() == [False, True, False, False]


def test_remove_incomplete_hg():
    """Summed Hg is removed where any of the summed data was missing Hg, and the
    `missing_hg` column is dropped."""
    df = pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 3],
            "hg_mass_lb": [0.3, 0.1, np.nan],
            "hg_mass_lb_for_electricity": [0.2, 0.1, np.nan],
            "missing_hg": [0, 1, 0],
        }
    )

    result = helpers.remove_incomplete_hg(df)

    assert "missing_hg" not in result.columns
    np.testing.assert_allclose(result["hg_mass_lb"], [0.3, np.nan, np.nan])
    np.testing.assert_allclose(
        result["hg_mass_lb_for_electricity"], [0.2, np.nan, np.nan]
    )


def test_fill_hg_without_fuel():
    """Missing Hg should be set to zero where no fuel was consumed, but only for
    groups that report Hg in the hourly data.

    - Hg stays missing where fuel was consumed, since that is missing data.
    - Plant 2 doesn't report Hg, so it stays blank rather than zero.
    - Plant 3 reports Hg in the hourly data, but none of its Hg is left in the summed
      data (as when every month it operated has a gap), so it should still get zeros.
    """
    df = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 1, 2, 3],
            "fuel_consumed_mmbtu": [10, 0, 10, 0, 0],
            "hg_mass_lb": [0.1, np.nan, np.nan, np.nan, np.nan],
            "hg_mass_lb_for_electricity": [0.1, np.nan, np.nan, np.nan, np.nan],
        }
    )
    hg_data = pd.DataFrame(
        {"plant_id_eia": [1, 2, 3], "hg_mass_lb": [0.1, np.nan, 0.2]}
    )

    result = helpers.fill_hg_without_fuel(df, ["plant_id_eia"], hg_data)

    np.testing.assert_allclose(result["hg_mass_lb"], [0.1, 0, np.nan, np.nan, 0])
    np.testing.assert_allclose(
        result["hg_mass_lb_for_electricity"], [0.1, 0, np.nan, np.nan, 0]
    )


def test_combine_subplant_data_monthly_hg_requires_every_hour():
    """A subplant-month's Hg is missing if any hour that consumed fuel has no Hg."""
    jan, feb = pd.Timestamp("2024-01-01"), pd.Timestamp("2024-02-01")
    cems = pd.DataFrame(
        {
            "plant_id_eia": [1] * 5,
            "subplant_id": [1] * 5,
            "report_date": [jan, jan, jan, feb, feb],
            "fuel_consumed_mmbtu": [10, 10, 0, 10, 0],
            "hg_mass_lb": [0.1, np.nan, 0, 0.2, 0],
        }
    )
    empty = cems.iloc[0:0]

    result = helpers.combine_subplant_data(
        cems,
        empty,
        empty,
        empty,
        resolution="monthly",
        data_columns=["fuel_consumed_mmbtu", "hg_mass_lb"],
    )

    np.testing.assert_allclose(result["hg_mass_lb"], [np.nan, 0.2])
    assert result["fuel_consumed_mmbtu"].tolist() == [20, 10]


@pytest.fixture
def yearly_plants_nerc(monkeypatch):
    """EIA-860 NERC regions of six plants over several years, returned in place of
    PUDL's `out_eia__yearly_plants` table.

    - Plant 1 reports SERC in 2023 and TRE in 2024.
    - Plant 2 reports WECC in 2023 and no region in 2024.
    - Plant 3 only reports after 2024 (NPCC in 2025, RFC in 2026).
    - Plant 4 is in Alaska and reports ASCC in 2019, and is unknown ("UNK") since 2020,
      as in EIA-860.
    - Plant 5 is in Puerto Rico and plant 6 is in Ohio, and neither reports a region.
    """
    yearly_plants = pd.DataFrame(
        {
            "plant_id_eia": [1, 1, 2, 2, 3, 3, 4, 4],
            "report_date": pd.to_datetime(
                [
                    "2023-01-01",
                    "2024-01-01",
                    "2023-01-01",
                    "2024-01-01",
                    "2025-01-01",
                    "2026-01-01",
                    "2019-01-01",
                    "2024-01-01",
                ]
            ),
            "nerc_region": [
                "SERC",
                "TRE",
                "WECC",
                pd.NA,
                "NPCC",
                "RFC",
                "ASCC",
                "UNK",
            ],
        }
    ).astype({"nerc_region": "string"})
    monkeypatch.setattr(
        helpers.load_data,
        "load_pudl_table",
        lambda table, columns=None: yearly_plants,
    )
    return pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 3, 4, 5, 6],
            "state": ["TX", "CA", "NY", "AK", "PR", "OH"],
        }
    )


def test_add_plant_nerc_region_uses_nearest_year(yearly_plants_nerc):
    """Each plant's NERC region should come from its EIA-860 record for the data year,
    or else its most recent earlier record, or else its earliest later record.

    This covers plants that don't report a region for the data year, such as retired or
    CEMS-only plants, the same way BA codes are assigned.
    """
    result = helpers.add_plant_nerc_region(yearly_plants_nerc, 2024).set_index(
        "plant_id_eia"
    )
    # the data year's region is used where it is reported
    assert result.loc[1, "nerc_region"] == "TRE"
    # otherwise the most recent region before the data year
    assert result.loc[2, "nerc_region"] == "WECC"
    # otherwise the earliest region after the data year
    assert result.loc[3, "nerc_region"] == "NPCC"
    # plants that never report a region are left blank
    assert pd.isna(result.loc[6, "nerc_region"])


@pytest.mark.parametrize(
    "year, alaska_region", [(2019, "ASCC"), (2020, "AK"), (2024, "AK")]
)
def test_add_plant_nerc_region_outside_nerc_regions(
    yearly_plants_nerc, year, alaska_region
):
    """Plants in Alaska, Hawaii and Puerto Rico should be labeled as in eGRID.

    EIA-860 reported Alaska plants in ASCC (and Hawaii plants in HICC) until 2019, and
    as unknown since 2020, when eGRID switched to state codes. So an Alaska plant keeps
    its EIA-860 region until 2019 and is "AK" from 2020, even though its last known
    EIA-860 region is ASCC. Puerto Rico plants have no EIA-860 region, and are always
    "PR".
    """
    result = helpers.add_plant_nerc_region(yearly_plants_nerc, year).set_index(
        "plant_id_eia"
    )
    assert result.loc[4, "nerc_region"] == alaska_region
    assert result.loc[5, "nerc_region"] == "PR"


INTERCONNECTIONS = {
    "eastern",
    "western",
    "ercot",
    "quebec",
    "alaska_railbelt",
    "southeast_alaska_power_agency",
    "alaska_juneau",
    "puerto_rico",
    "oahu",
    "maui",
    "hawaii_island",
    "kauai",
}


@pytest.fixture
def plants_ba_nerc(monkeypatch):
    """Plants with each combination of BA, NERC region and Alaska utility the
    interconnection can come from, using the codes and names in the reference tables.

    - Plant 1 is in ERCOT and TRE, which agree.
    - Plant 2 is in MISO but reports WECC, which disagree.
    - Plant 3 is in CISO and has no NERC region.
    - Plant 4 is in NEMS, the BA of Nebraska plants without one, which spans two
      interconnections, so only its NERC region (MRO) is known.
    - Plant 5 is in Alaska with no BA (AKMS), and connects to Juneau's utility.
    - Plant 6 is in Puerto Rico.
    - Plant 7 has no BA ("NA") and no NERC region.
    - Plant 8 is in Alaska in Chugach Electric's BA (CEA).
    - Plant 9 is in Alaska and reports a transmission owner that isn't an Alaska
      utility (as Sweetheart Lake does), so its operator's grid is used.
    - Plant 10 is in Alaska and connects to SEAPA in 2023, but to Kodiak's isolated
      grid in 2024 (as Unalakleet's records change from a Railbelt utility to its
      own).
    - Plant 11 is in Alaska and connects to Kodiak's isolated grid.
    - Plant 12 is in Alaska and never reports a transmission owner, only an operator
      on the Railbelt.
    - Plant 13 is in Alaska and reports a Railbelt transmission owner in 2023 but
      none in 2024, so 2023's is carried forward.
    - Plant 14 is on Molokai, whose small grid is in the miscellaneous Hawaii BA
      (HIMS).
    """
    yearly_plants = pd.DataFrame(
        {
            "plant_id_eia": [5, 8, 9, 10, 10, 11, 12, 13, 13],
            "report_date": pd.to_datetime(
                [
                    "2024-01-01",
                    "2024-01-01",
                    "2024-01-01",
                    "2023-01-01",
                    "2024-01-01",
                    "2024-01-01",
                    "2024-01-01",
                    "2023-01-01",
                    "2024-01-01",
                ]
            ),
            "transmission_distribution_owner_name": [
                "Alaska Electric Light&Power Co",
                "Chugach Electric Assn Inc",
                "4-County Electric Power Assn",
                "Southeast Alaska Power Agency",
                "Kodiak Electric Assn Inc",
                "Kodiak Electric Assn Inc",
                pd.NA,
                "Homer Electric Assn Inc",
                pd.NA,
            ],
            "utility_name_eia": [
                "Alaska Electric Light&Power Co",
                "Chugach Electric Assn Inc",
                "Juneau Hydropower, Inc",
                "Ketchikan Public Utilities",
                "Kodiak Electric Assn Inc",
                "Kodiak Electric Assn Inc",
                "Chugach Electric Assn Inc",
                "Independent Power Producer",
                "Independent Power Producer",
            ],
        }
    )
    monkeypatch.setattr(
        helpers.load_data,
        "load_pudl_table",
        lambda table, columns=None: yearly_plants,
    )
    plants = pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14],
            "ba_code": [
                "ERCO",
                "MISO",
                "CISO",
                "NEMS",
                "AKMS",
                "PRMS",
                "NA",
                "CEA",
                "AKMS",
                "AKMS",
                "AKMS",
                "AKMS",
                "AKMS",
                "HIMS",
            ],
            "nerc_region": ["TRE", "WECC", pd.NA, "MRO"]
            + ["AK", "PR", pd.NA]
            + ["AK"] * 6
            + ["HI"],
        }
    )
    plants["state"] = ["TX", "IA", "CA", "NE", "AK", "PR", "OH"] + ["AK"] * 6 + ["HI"]
    return plants.astype(
        {"state": "string", "ba_code": "string", "nerc_region": "string"}
    )


def test_add_plant_interconnection_uses_ba_then_nerc_region(plants_ba_nerc):
    """Each plant's interconnection should come from its BA, or from its NERC region
    where the BA's is unknown.

    Where the BA and NERC region disagree, which is usually a reporting error in
    EIA-860, the BA is used because it is more often correct.
    """
    result = helpers.add_plant_interconnection(plants_ba_nerc, 2024).set_index(
        "plant_id_eia"
    )
    # the BA and NERC region agree
    assert result.loc[1, "interconnection"] == "ercot"
    # the BA is used over a conflicting NERC region
    assert result.loc[2, "interconnection"] == "eastern"
    # only the BA is known
    assert result.loc[3, "interconnection"] == "western"
    # only the NERC region is known
    assert result.loc[4, "interconnection"] == "eastern"
    # neither is known, so the interconnection is left blank
    assert pd.isna(result.loc[7, "interconnection"])
    # no helper columns are left behind
    assert set(result.columns) == {
        "state",
        "ba_code",
        "nerc_region",
        "interconnection",
    }


def test_add_plant_interconnection_logs_conflicts(plants_ba_nerc, caplog):
    """Plants whose BA and NERC region are in different interconnections should be
    logged, since the log is the only place these likely reporting errors show up.

    Only plant 2 (MISO but WECC) conflicts; plants with a blank BA or NERC
    interconnection are not counted as conflicts.
    """
    helpers.add_plant_interconnection(plants_ba_nerc, 2024)
    conflict_messages = [
        r.getMessage()
        for r in caplog.records
        if "different interconnections" in r.getMessage()
    ]
    assert len(conflict_messages) == 1
    assert conflict_messages[0].startswith("1 plants")
    assert "[2]" in conflict_messages[0]


def test_add_plant_interconnection_alaska(plants_ba_nerc):
    """Alaska plants should be in the grid of their utility, since most have no BA.

    - A plant in a Railbelt BA (CEA) gets the Railbelt from its BA.
    - Otherwise the grid comes from the plant's transmission owner, or from its
      operator if the transmission owner isn't a known Alaska utility.
    - A plant on a small isolated grid, such as Kodiak's, has no interconnection,
      since each isolated grid is a separate system.
    - The most recent year's utility is used even if it's on an isolated grid,
      rather than an earlier year's utility on another grid.
    - Missing transmission owners are filled from the plant's other years, and plants
      that never report one use their operator.
    """
    result = helpers.add_plant_interconnection(plants_ba_nerc, 2024).set_index(
        "plant_id_eia"
    )
    assert result.loc[5, "interconnection"] == "alaska_juneau"
    assert result.loc[8, "interconnection"] == "alaska_railbelt"
    assert result.loc[9, "interconnection"] == "alaska_juneau"
    assert pd.isna(result.loc[10, "interconnection"])
    assert pd.isna(result.loc[11, "interconnection"])
    assert result.loc[12, "interconnection"] == "alaska_railbelt"
    assert result.loc[13, "interconnection"] == "alaska_railbelt"


def test_add_plant_interconnection_logs_missing_outside_alaska_and_hawaii(
    plants_ba_nerc, caplog
):
    """Plants without an interconnection should be logged, except in Alaska and
    Hawaii, where plants on small isolated grids are expected to have none and would
    otherwise be logged in every run."""
    helpers.add_plant_interconnection(plants_ba_nerc, 2024)
    missing_messages = [
        r.getMessage()
        for r in caplog.records
        if "missing an interconnection" in r.getMessage()
    ]
    # only plant 7 (no BA or NERC region) is logged, not Alaska plant 11 or Molokai
    # plant 14
    assert len(missing_messages) == 1
    assert missing_messages[0].endswith("[7]")


def test_add_plant_interconnection_puerto_rico(plants_ba_nerc):
    """Puerto Rico plants should be in a single interconnection, as in eGRID."""
    result = helpers.add_plant_interconnection(plants_ba_nerc, 2024).set_index(
        "plant_id_eia"
    )
    assert result.loc[6, "interconnection"] == "puerto_rico"


@pytest.mark.parametrize(
    "file_name",
    [
        "ba_reference.csv",
        "nerc_region_interconnection.csv",
        "utility_interconnection.csv",
    ],
)
def test_reference_table_interconnections(file_name):
    """Interconnections in the reference tables should be one of the known names or
    blank, so a misspelled name can't create a new interconnection."""
    table = pd.read_csv(
        reference_table_folder(file_name), keep_default_na=False, na_values=[""]
    )
    assert set(table["interconnection"].dropna()) <= INTERCONNECTIONS


def test_utility_interconnection_is_consistent():
    """Each utility should be on a single grid, whether it's found by ID or by name.

    Plants are matched to the table by utility name and EIA-861 sales by utility ID,
    so a utility listed on two grids would put its plants and its sales in different
    interconnections:
    - each utility ID has one interconnection, across all its name spellings
    - each Alaska utility name has one interconnection, across all its IDs
    - every record has an ID, name and state
    """
    table = load_data.load_utility_interconnection()
    assert table[["utility_id_eia", "utility_name_eia", "state"]].notna().all().all()
    assert (table.groupby("utility_id_eia")["interconnection"].nunique() == 1).all()
    alaska = table[table["state"] == "AK"]
    assert (alaska.groupby("utility_name_eia")["interconnection"].nunique() == 1).all()


def test_add_plant_egrid_subregion(monkeypatch):
    """Each step of the subregion assignment should give the subregion eGRID uses.

    The test data has one plant for each step, using keys that are in the real
    crosswalks, so a typo or a change in step order shows up as a wrong subregion. It
    also covers:
    - Hawaii plants on the island BAs, which must match eGRID: HIOA for Oahu (HECO)
      and HIMS for the other islands (e.g. MECO), even where EPA's transmission owner
      and utility rows for HECO give a Maui plant HIMS;
    - an Alaska plant with OGE's AKMS code, which the crosswalks list under BA "NA";
    - a plant-level assignment that replaces the subregion of the plant's BA;
    - a transmission owner that is not in any crosswalk, which must stay blank.
    """
    # plant ID, state, BA, NERC region, transmission owner ID, utility ID
    rows = [
        (1, "TX", "ERCO", "TRE", pd.NA, 1),
        (2, "PR", "PRMS", "PR", pd.NA, 1),
        (3, "OR", "BPAT", "WECC", pd.NA, 1),
        (4, "MN", "MISO", "MRO", 295, 1),
        (5, "HI", "HECO", "HI", 19547, 57372),
        (8, "HI", "MECO", "HI", 19547, 1),
        (6, "AK", "AKMS", "AK", pd.NA, 18963),
        (63574, "MO", "AECI", "SERC", pd.NA, 1),
        (2248, "CO", "WACM", "WECC", pd.NA, 1),
        (7, "MN", "MISO", "MRO", 99999, 1),
    ]
    columns = [
        "plant_id_eia",
        "state",
        "ba_code",
        "nerc_region",
        "transmission_distribution_owner_id",
        "utility_id_eia",
    ]
    data = pd.DataFrame(rows, columns=columns).astype(
        {"transmission_distribution_owner_id": "Int64"}
    )
    plants = data[columns[:4]]
    yearly_plants = data[["plant_id_eia"] + columns[4:]].assign(
        report_date=pd.Timestamp("2024-01-01")
    )
    monkeypatch.setattr(
        helpers.load_data,
        "load_pudl_table",
        lambda table, columns=None: yearly_plants,
    )
    result = helpers.add_plant_egrid_subregion(plants, 2024).set_index("plant_id_eia")
    expected = {
        1: "ERCT",  # NERC region TRE
        2: "PRMS",  # Puerto Rico
        3: "NWPP",  # BA entirely within a subregion
        4: "MROW",  # transmission owner crosswalk
        5: "HIOA",  # Oahu's BA
        8: "HIMS",  # Maui's BA
        6: "AKMS",  # utility crosswalk, matching OGE's AKMS BA code as "NA"
        63574: "MROW",  # plant-level assignment replaces the BA's SRMW
        2248: "RMPA",  # NERC assessment area
    }
    for plant_id, subregion in expected.items():
        assert result.loc[plant_id, "egrid_subregion"] == subregion
    # a transmission owner that is not in the crosswalk is left blank
    assert pd.isna(result.loc[7, "egrid_subregion"])


def test_add_plant_egrid_subregion_alaska_before_2020(monkeypatch):
    """Alaska plants before 2020 should match the crosswalk rows for NERC region AK,
    while keeping the NERC region EIA-860 reported.

    Before 2020, Alaska and Hawaii plants keep the ASCC and HICC regions that EIA-860
    reported, or have no region, while the crosswalks use the state codes AK and HI
    that eGRID adopted in 2020. Without matching on the state, these plants miss their
    transmission owner and utility rows, and are left out of the subregion totals of
    every year before 2020.

    Both plants use the utility row for NERC region AK and utility 18963 (AKMS): plant
    1 reports ASCC and plant 2 reports no region.
    """
    plants = pd.DataFrame(
        {
            "plant_id_eia": [1, 2],
            "state": ["AK", "AK"],
            "ba_code": ["AKMS", "AKMS"],
            "nerc_region": ["ASCC", pd.NA],
        }
    )
    yearly_plants = pd.DataFrame(
        {
            "plant_id_eia": [1, 2],
            "transmission_distribution_owner_id": pd.array([pd.NA, pd.NA], "Int64"),
            "utility_id_eia": [18963, 18963],
            "report_date": pd.Timestamp("2019-01-01"),
        }
    )
    monkeypatch.setattr(
        helpers.load_data,
        "load_pudl_table",
        lambda table, columns=None: yearly_plants,
    )
    result = helpers.add_plant_egrid_subregion(plants, 2019).set_index("plant_id_eia")
    assert list(result["egrid_subregion"]) == ["AKMS", "AKMS"]
    # the published NERC region is unchanged, and the matching column is dropped
    assert result.loc[1, "nerc_region"] == "ASCC"
    assert pd.isna(result.loc[2, "nerc_region"])
    assert "crosswalk_nerc_region" not in result


def test_fill_egrid_subregion_from_crosswalk_conflicting_keys():
    """A key that maps to more than one subregion should raise an error, unless the
    step drops conflicting keys, as eGRID does for the utility and NERC assessment
    area crosswalks.

    Duplicate rows and rows without a subregion must not count as conflicts, since
    EPA's crosswalks contain both.
    """
    plants = pd.DataFrame(
        {"ba_code": ["A", "B", "C"], "egrid_subregion": pd.NA}, index=[10, 11, 12]
    )
    crosswalk = pd.DataFrame(
        {
            "ba_code": ["A", "A", "B", "B", "C"],
            "egrid_subregion": ["X", "X", "Y", "Z", pd.NA],
        }
    )
    with pytest.raises(ValueError):
        helpers.fill_egrid_subregion_from_crosswalk(plants, crosswalk, on=["ba_code"])
    result = helpers.fill_egrid_subregion_from_crosswalk(
        plants, crosswalk, on=["ba_code"], drop_conflicting_keys=True
    )
    # no plants are added or dropped
    assert result["ba_code"].tolist() == ["A", "B", "C"]
    # a duplicated row still gives its subregion
    assert result.loc[0, "egrid_subregion"] == "X"
    # a conflicting key and a blank subregion are left blank
    assert result.loc[[1, 2], "egrid_subregion"].isna().all()


def test_fill_egrid_subregion_from_crosswalk_replace():
    """Plant-level assignments should replace a plant's subregion, while other steps
    should only fill plants that don't have one yet."""
    plants = pd.DataFrame(
        {"plant_id_eia": [1, 2, 3], "egrid_subregion": ["X", pd.NA, "X"]}
    )
    crosswalk = pd.DataFrame({"plant_id_eia": [1, 2], "egrid_subregion": ["Y", "Y"]})
    filled = helpers.fill_egrid_subregion_from_crosswalk(
        plants, crosswalk, on=["plant_id_eia"]
    )
    assert filled["egrid_subregion"].tolist() == ["X", "Y", "X"]
    replaced = helpers.fill_egrid_subregion_from_crosswalk(
        plants, crosswalk, on=["plant_id_eia"], replace=True
    )
    assert replaced["egrid_subregion"].tolist() == ["Y", "Y", "X"]


@pytest.mark.parametrize(
    "file_name",
    [
        "xwalk_balancing_authority.csv",
        "xwalk_subregion_transmission.csv",
        "xwalk_subregion_utility.csv",
        "xwalk_oris_subregion.csv",
        "nerc_assessment_areas_grouped_by_plant.csv",
        "xwalk_nerc_assessment.csv",
    ],
)
def test_egrid_subregion_crosswalk_values(file_name):
    """Rows added to the crosswalks by hand should use known sources and subregions.

    Every row needs a source of EPA or OGE, so that OGE's rows can be told
    apart from EPA's, and every subregion must be in egrid_nerc_subregions.csv, so a
    misspelled code can't create a new subregion.
    """
    crosswalk = load_data.load_egrid_subregion_crosswalk(file_name)
    assert crosswalk["source"].isin(["EPA", "OGE"]).all()
    if "egrid_subregion" in crosswalk.columns:
        subregions = load_data.load_egrid_subregion_crosswalk(
            "egrid_nerc_subregions.csv"
        )["egrid_subregion"]
        assert crosswalk["egrid_subregion"].dropna().isin(subregions).all()


@pytest.fixture
def hawaii_plant_ba():
    """Plants with the columns create_plant_ba_table has when Hawaii BAs are assigned.

    - Plants 1–6 are on Oahu, Maui, Molokai, Lanai, Hawaii Island and Kauai. Plant 2
      reports HECO, as some Maui plants do in EIA-860, and the others have no BA
      (HIMS). Plants 1 and 6 report HIMS but are on islands with their own BA.
    - Plant 7 has no coordinates and is in Honolulu County, which is only Oahu.
    - Plant 8 has no coordinates and is in Maui County, which has three islands.
    - Plant 9 is in Ohio and keeps its BA.
    """
    return pd.DataFrame(
        {
            "plant_id_eia": [1, 2, 3, 4, 5, 6, 7, 8, 9],
            "state": ["HI", "HI", "HI", "HI", "HI", "HI", "HI", "HI", "OH"],
            "county": [
                "Honolulu",
                "Maui",
                "Maui",
                "Maui",
                "Hawaii",
                "Kauai",
                "Honolulu",
                "Maui",
                "Franklin",
            ],
            "latitude": [21.3, 20.9, 21.1, 20.8, 19.7, 22.0, np.nan, np.nan, 40.0],
            "longitude": [
                -158.0,
                -156.5,
                -157.0,
                -156.9,
                -155.1,
                -159.5,
                np.nan,
                np.nan,
                -83.0,
            ],
            "ba_code": [
                "HIMS",
                "HECO",
                "HIMS",
                "HIMS",
                "HIMS",
                "HIMS",
                "HIMS",
                "HECO",
                "PJM",
            ],
        }
    ).assign(ba_code_physical=lambda df: df["ba_code"])


def test_assign_hawaii_island_ba(hawaii_plant_ba, caplog):
    """Each Hawaii plant should get the BA of the island its coordinates are on, for
    both its commercial and physical BA, ignoring the BA reported in EIA-860.

    - Plants on Molokai and Lanai, whose small grids don't have their own BA, are
      assigned to HIMS without being logged.
    - Plants without coordinates are placed by county where the county is a single
      island, and otherwise assigned to HIMS and logged.
    - Plants outside Hawaii are not changed.
    """
    result = helpers.assign_hawaii_island_ba(hawaii_plant_ba).set_index("plant_id_eia")
    expected = {
        1: "HECO",
        2: "MECO",
        3: "HIMS",
        4: "HIMS",
        5: "HELC",
        6: "KIUC",
        7: "HECO",
        8: "HIMS",
        9: "PJM",
    }
    assert result["ba_code"].to_dict() == expected
    assert result["ba_code_physical"].to_dict() == expected
    # only the plant that can't be placed is logged
    placement_messages = [
        r.getMessage()
        for r in caplog.records
        if "could not be placed" in r.getMessage()
    ]
    assert len(placement_messages) == 1
    assert placement_messages[0].endswith("[8]")


def test_assign_hawaii_island_ba_requires_island_counties(hawaii_plant_ba, monkeypatch):
    """An island without a county in the island table should raise an error.

    Otherwise the blank county would count as a single-island county, and every
    Hawaii plant without coordinates or a county would be placed on that island.
    """
    islands = helpers.load_data.load_hawaii_island_ba()
    islands.loc[islands["island"] == "Kauai", "county"] = pd.NA
    monkeypatch.setattr(helpers.load_data, "load_hawaii_island_ba", lambda: islands)
    with pytest.raises(ValueError, match="Kauai"):
        helpers.assign_hawaii_island_ba(hawaii_plant_ba)


def test_hawaii_island_bas_are_in_ba_reference():
    """Every island BA should be in the BA reference table, and every island BA
    except the miscellaneous one (HIMS, for Molokai and Lanai) should have the island's
    interconnection, so Hawaii plants get an interconnection from their BA."""
    islands = load_data.load_hawaii_island_ba()
    ba_reference = load_data.load_ba_reference().set_index("ba_code")
    assert set(islands["ba_code"]) <= set(ba_reference.index)
    island_bas = islands.loc[islands["ba_code"] != "HIMS", "ba_code"]
    assert ba_reference.loc[island_bas, "interconnection"].notna().all()


def test_hawaii_island_boxes_do_not_overlap():
    """No two islands' bounding boxes should overlap, so each plant with coordinates
    is placed on at most one island."""
    islands = load_data.load_hawaii_island_ba()
    pairs = islands.merge(islands, how="cross", suffixes=("_a", "_b"), validate="m:m")
    pairs = pairs[pairs["island_a"] < pairs["island_b"]]
    overlap = (
        (pairs["latitude_min_a"] <= pairs["latitude_max_b"])
        & (pairs["latitude_min_b"] <= pairs["latitude_max_a"])
        & (pairs["longitude_min_a"] <= pairs["longitude_max_b"])
        & (pairs["longitude_min_b"] <= pairs["longitude_max_a"])
    )
    assert not overlap.any()
