import numpy as np
import pandas as pd
import requests

from geopy.geocoders import Nominatim
from geopy.exc import GeocoderUnavailable
from timezonefinder import TimezoneFinder
from urllib3.exceptions import ReadTimeoutError

from oge.column_checks import get_dtypes, apply_dtypes, DATA_COLUMNS, HG_DATA_COLUMNS
from oge.constants import (
    earliest_data_year,
    latest_validated_year,
    current_early_release_year,
    EIA930_INTEGRATED_STORAGE_CATEGORIES,
    ENERGY_STORAGE_PRIME_MOVERS,
)
from oge.filepaths import reference_table_folder, outputs_folder, results_folder

import oge.load_data as load_data
from oge.logging_util import get_logger

logger = get_logger(__name__)

tf = TimezoneFinder()
geolocator = Nominatim(user_agent="oge")
# reverse geocoding (coordinates -> state/county/city) uses the Census Bureau's free,
# unrate-limited geocoder instead of Nominatim, since OGE only geocodes US locations
CENSUS_GEOCODER_COORDINATES_URL = (
    "https://geocoding.geo.census.gov/geocoder/geographies/coordinates"
)


def create_plant_attributes_table(
    cems: pd.DataFrame,
    eia923_allocated: pd.DataFrame,
    year: int,
    primary_fuel_table: pd.DataFrame,
) -> pd.DataFrame:
    """Creates the plant attributes table.

    Args:
        cems (pd.DataFrame): CEMS table.
        eia923_allocated (pd.DataFrame): allocated EIA-923 data.
        year (int): a four-digit year
        primary_fuel_table (pd.DataFrame): primary fuel table.

    Returns:
        pd.DataFrame: the plants attributes table. Timezone, geographical and fuel
            information can be found in this table.
    """
    # create a table with the unique plantids from both dataframes
    eia_plants = eia923_allocated.copy()[
        ["plant_id_eia", "plant_primary_fuel"]
    ].drop_duplicates()
    cems_plants = cems[["plant_id_eia"]].drop_duplicates()

    # merge primary fuel into cems
    cems_plants = cems_plants.merge(
        primary_fuel_table.drop_duplicates(subset="plant_id_eia")[
            ["plant_id_eia", "plant_primary_fuel"]
        ],
        how="left",
        on="plant_id_eia",
        validate="1:1",
    )

    # identify any CEMS-only plants that are missing a primary fuel assignment
    plants_missing_primary_fuel = list(
        cems_plants.loc[cems_plants["plant_primary_fuel"].isna(), "plant_id_eia"]
    )

    # calculate primary fuel for each of these missing plants
    cems_primary_fuel = cems.loc[
        cems["plant_id_eia"].isin(plants_missing_primary_fuel),
        ["plant_id_eia", "energy_source_code", "fuel_consumed_mmbtu"],
    ]

    # calculate the total fuel consumption by fuel type and keep the fuel code with the
    # largest fuel consumption
    cems_primary_fuel = (
        cems_primary_fuel.groupby(["plant_id_eia", "energy_source_code"], dropna=False)
        .sum()
        .reset_index()
        .sort_values(by="fuel_consumed_mmbtu", ascending=False)
        .drop_duplicates(subset="plant_id_eia", keep="first")
        .drop(columns="fuel_consumed_mmbtu")
    )

    # merge the cems primary fuel back in and use it to fill any missing fuel codes
    cems_plants = cems_plants.merge(
        cems_primary_fuel,
        how="left",
        on="plant_id_eia",
        validate="1:1",
    )
    cems_plants["plant_primary_fuel"] = cems_plants["plant_primary_fuel"].fillna(
        cems_plants["energy_source_code"]
    )
    cems_plants = cems_plants.drop(columns="energy_source_code")

    # concat the two lists together
    plant_attributes = eia_plants.merge(
        cems_plants,
        how="outer",
        on="plant_id_eia",
        indicator="data_availability",
        suffixes=(None, "_cems"),
        validate="1:1",
    )
    plant_attributes["plant_primary_fuel"] = plant_attributes[
        "plant_primary_fuel"
    ].fillna(plant_attributes["plant_primary_fuel_cems"])
    plant_attributes = plant_attributes.drop(columns=["plant_primary_fuel_cems"])
    plant_attributes["data_availability"] = plant_attributes[
        "data_availability"
    ].cat.rename_categories(
        {
            "left_only": "eia_only",
            "right_only": "cems_only",
            "both": "cems_and_eia",
        }
    )

    # add the plant primary prime mover so that storage plants can be identified when
    # assigning fuel categories. Rows from the manual primary fuel table do not have a
    # prime mover, so drop missing values before merging
    plant_attributes = plant_attributes.merge(
        primary_fuel_table.copy()[["plant_id_eia", "plant_primary_prime_mover_code"]]
        .dropna(subset="plant_primary_prime_mover_code")
        .drop_duplicates(),
        how="left",
        on="plant_id_eia",
        validate="1:1",
    )

    # add the storage category (standalone, co-located, or hybrid) of plants that
    # contain an energy storage generator
    plant_attributes = plant_attributes.merge(
        primary_fuel_table.copy()[["plant_id_eia", "plant_storage_category"]]
        .dropna(subset="plant_storage_category")
        .drop_duplicates(),
        how="left",
        on="plant_id_eia",
        validate="1:1",
    )

    # assign a BA code to each plant
    plant_attributes = assign_ba_code_to_plant(plant_attributes, year)

    # add a flag about whether the plant is distribution connected
    plant_attributes = identify_distribution_connected_plants(
        plant_attributes, year, voltage_threshold_kv=60
    )

    # assign a fuel category to each plant based on what is most likely to match with
    # the category used in EIA-930
    plant_attributes = assign_fuel_category_to_esc(
        df=plant_attributes,
        esc_column="plant_primary_fuel",
        pm_column="plant_primary_prime_mover_code",
    )

    # add geographical info
    plant_attributes = add_plant_entity(plant_attributes)

    # fill out missing location/coordinates
    plant_attributes = add_missing_location(plant_attributes)

    # add the NERC region, which uses the plant's state for Alaska, Hawaii and Puerto
    # Rico
    plant_attributes = add_plant_nerc_region(plant_attributes, year)

    # add the interconnection, checking the plant's BA and NERC region against each
    # other
    plant_attributes = add_plant_interconnection(plant_attributes, year)

    # add the eGRID subregion, which uses the BA code and NERC region
    plant_attributes = add_plant_egrid_subregion(plant_attributes, year)

    # add nameplate capacity
    plant_attributes = add_plant_nameplate_capacity(year, plant_attributes)

    # add operating and retirement dates
    plant_attributes = add_plant_operating_and_retirement_dates(plant_attributes)

    # convert types
    plant_attributes = apply_dtypes(plant_attributes)

    # change order of columns
    new_column_ordering = [
        "plant_id_eia",
        "plant_name_eia",
        "capacity_mw",
        "plant_primary_fuel",
        "fuel_category",
        "fuel_category_eia930",
        "plant_storage_category",
        "state",
        "county",
        "city",
        "ba_code",
        "ba_code_physical",
        "nerc_region",
        "interconnection",
        "egrid_subregion",
        "latitude",
        "longitude",
        "plant_operating_date",
        "plant_retirement_date",
        "distribution_flag",
        "timezone",
        "data_availability",
    ]
    plant_attributes = plant_attributes[new_column_ordering]

    return plant_attributes


def assign_ba_code_to_plant(df: pd.DataFrame, year: int) -> pd.DataFrame:
    """Assigns a balancing authority code to each plant based on the plant id.

    Args:
         df (pd.DataFrame): data frame containing a 'plant_id_eia' column.
         year (int): a four-digit year.

     Returns:
         pd.DataFrame: original data frame with additional 'ba_code' column.
    """
    plant_ba = create_plant_ba_table(year)[
        ["plant_id_eia", "ba_code", "ba_code_physical"]
    ]

    # merge the ba code into the dataframe
    df = df.merge(plant_ba, how="left", on="plant_id_eia", validate="m:1")

    if len(df[df["ba_code"].isna()]) > 0:
        logger.warning("the following plants are missing ba_code:")
        logger.warning("\n" + df[df["ba_code"].isna()].to_string())

    # replace missing ba codes with NA
    df["ba_code"] = df["ba_code"].fillna("NA")
    df["ba_code_physical"] = df["ba_code_physical"].fillna("NA")

    return df


def assign_fleet_to_subplant_data(
    subplant_data: pd.DataFrame,
    plant_attributes_table: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
    ba_col: str = "ba_code",
    primary_fuel_col: str = "subplant_primary_fuel",
    fuel_category_col: str = "fuel_category",
    other_attribute_cols: list[str] = [],
    drop_primary_fuel_col: bool = True,
) -> pd.DataFrame:
    """Assigns a BA code and fuel category to each subplant.

    This facilitates aggregating the data to the fleet level. The fuel category is
    assigned based on the subplant primary fuel specified by `primary_fuel_col`, and
    subplants with a storage `subplant_primary_prime_mover_code` are assigned a
    "storage" fuel category when `fuel_category_col` is "fuel_category".

    When assigning a primary fuel/fuel category, the general options we should follow
    are:
        - For applying to CEMS data for the residual hourly profile calculation:
            - primary_fuel_col = "subplant_primary_fuel_from_capacity_mw"
            - fuel_category_col = "fuel_category_eia930"
            - Notes: this matches how generators would likely be classified for 930
            reporting
        - For applying to monthly EIA-923 data to shape:
            - primary_fuel_col = "subplant_primary_fuel_from_capacity_mw"
            - fuel_category_col = "fuel_category"
            - Notes: This means that we are assigning our "flat" profiles for all the
            fuels that are categorized as "other" in 930, rather than using the "other"
            profile for all of these individual categories
        - For aggregating subplant data to fleet-level results:
            - primary_fuel_col = "subplant_primary_fuel"
            - fuel_category_col = "fuel_category"


    Args:
        subplant_data (pd.DataFrame): dataframe to assign fleet to
        plant_attributes_table (pd.DataFrame): static plant attributes
        primary_fuel_table (pd.DataFrame): table of subplant-level primary fuels
        ba_col (str, optional): Whether to use commercial "ba_code" balancing area
            definition or physical BA "ba_code_physical". Defaults to "ba_code".
        primary_fuel_col (str, optional): Name of column from primary_fuel_table to use
            to assign a fuel type to the subplant. Defaults to "subplant_primary_fuel".
        year (int): Used to fill missing CEMS fuels if necessary
        fuel_category_col (str, optional): name of fuel category column to map to the
            energy source code specified by the primary_fuel_col in primary_fuel_table.
            Defaults to "fuel_category".
        other_attribute_cols (list[str], optional): a list of additional columns from
            plant_attributes_table to add to subplant_data. Defaults to [].
        drop_primary_fuel_col (bool, optional): Whether to drop the ESC-level
            primary_fuel_col and the subplant_primary_prime_mover_code column before
            returning the table. Can be set to False for use of this function in
            output_data.identify_percent_of_data_by_input_source(). Defaults to True.

    Raises:
        UserWarning: If a BA code or fuel type cannot be assigned to a subplant

    Returns:
        pd.DataFrame: subplant_data with ba_code and fuel_category columns added
    """
    # check to make sure none of the columns added by this function are already in the
    # dataframe. If so, drop them before merging to avoid creating duplicate columns
    cols_to_add = [
        ba_col,
        "ba_code",
        primary_fuel_col,
        "subplant_primary_prime_mover_code",
        fuel_category_col,
    ] + other_attribute_cols
    fleet_cols_already_in_subplant_data = [
        col for col in subplant_data.columns if col in cols_to_add
    ]
    if len(fleet_cols_already_in_subplant_data) > 0:
        subplant_data = subplant_data.drop(columns=fleet_cols_already_in_subplant_data)

    # Assign a BA to the data
    subplant_data = subplant_data.merge(
        plant_attributes_table[["plant_id_eia", ba_col] + other_attribute_cols].rename(
            columns={ba_col: "ba_code"}
        ),
        how="left",
        on=["plant_id_eia"],
        validate="m:1",
    )

    # assign a fuel category to the subplant
    # ensure no missing primary fuel
    if "subplant" in primary_fuel_col:
        default_col = "subplant_primary_fuel"
    else:
        default_col = "plant_primary_fuel"
    primary_fuel_table[primary_fuel_col] = primary_fuel_table[primary_fuel_col].fillna(
        primary_fuel_table[default_col]
    )
    # the storage category of the plant identifies solar and wind with integrated
    # storage in the expanded EIA-930 category
    storage_category_cols = [
        col for col in ["plant_storage_category"] if col in primary_fuel_table.columns
    ]
    subplant_primary_fuel = primary_fuel_table[
        [
            "plant_id_eia",
            "subplant_id",
            primary_fuel_col,
            "subplant_primary_prime_mover_code",
        ]
        + storage_category_cols
    ].drop_duplicates()

    subplant_primary_fuel = assign_fuel_category_to_esc(
        subplant_primary_fuel,
        fuel_category_names=[fuel_category_col],
        esc_column=primary_fuel_col,
        pm_column="subplant_primary_prime_mover_code",
    ).drop(columns=storage_category_cols)
    if drop_primary_fuel_col:
        subplant_primary_fuel = subplant_primary_fuel.drop(
            columns=[primary_fuel_col, "subplant_primary_prime_mover_code"]
        )
    # merge in the fuel data
    subplant_data = subplant_data.merge(
        subplant_primary_fuel,
        how="left",
        on=["plant_id_eia", "subplant_id"],
        validate="m:1",
    )

    # if there are any missing ESCs in the dataframe, these might be from unmapped CEMS
    # units. Attempt to add the primary fuel reported to CAMPD
    if len(subplant_data[subplant_data[fuel_category_col].isna()]) > 0:
        # load the CAMPD fuels, and assign subplant_id
        campd_fuels = load_data.load_campd_facility(year)[
            ["plant_id_eia", "emissions_unit_id_epa", "energy_source_code_epa"]
        ].drop_duplicates(subset=["plant_id_eia", "emissions_unit_id_epa"])
        campd_fuels = add_subplant_ids_to_df(
            campd_fuels, year, "emissions_unit_id_epa", "left", "1:m"
        )

        # only keep a unique fuel per subplant
        campd_fuels = campd_fuels[
            ["plant_id_eia", "subplant_id", "energy_source_code_epa"]
        ].drop_duplicates(subset=["plant_id_eia", "subplant_id"])

        campd_fuels = assign_fuel_category_to_esc(
            campd_fuels,
            fuel_category_names=[fuel_category_col],
            esc_column="energy_source_code_epa",
        )
        campd_fuels = campd_fuels.drop(columns=["energy_source_code_epa"])

        subplant_data = subplant_data.merge(
            campd_fuels,
            how="left",
            on=["plant_id_eia", "subplant_id"],
            validate="m:1",
            suffixes=(None, "_fill"),
        )
        subplant_data[fuel_category_col] = subplant_data[fuel_category_col].fillna(
            subplant_data[f"{fuel_category_col}_fill"]
        )
        subplant_data = subplant_data.drop(columns=[f"{fuel_category_col}_fill"])

    # check that there is no missing ba or fuel codes for subplants with nonzero gen
    # for CEMS data, check only units that report positive gross generaiton
    if (
        "gross_generation_mwh" in subplant_data.columns
        or "net_generation_mwh" in subplant_data.columns
    ):
        if "gross_generation_mwh" in subplant_data.columns:
            missing_fleet_keys = subplant_data[
                (
                    (
                        (subplant_data["ba_code"].isna())
                        | (subplant_data[fuel_category_col].isna())
                    )
                    & (
                        (subplant_data["gross_generation_mwh"] > 0)
                        | (subplant_data["fuel_consumed_for_electricity_mmbtu"] > 0)
                    )
                )
            ]
        # otherwise, check units that report non-zero net generation
        else:
            missing_fleet_keys = subplant_data[
                (
                    (
                        (subplant_data["ba_code"].isna())
                        | (subplant_data[fuel_category_col].isna())
                    )
                    & (
                        (subplant_data["net_generation_mwh"] != 0)
                        | (subplant_data["fuel_consumed_for_electricity_mmbtu"] != 0)
                    )
                )
            ]
        if len(missing_fleet_keys) > 0:
            logger.error(
                "The plant attributes table is missing ba_code or fuel_category data for some plants. This will result in incomplete power sector results."
            )
            logger.error(
                missing_fleet_keys.groupby(
                    [
                        "plant_id_eia",
                        "subplant_id",
                        "ba_code",
                        fuel_category_col,
                    ],
                    dropna=False,
                )[["net_generation_mwh", "fuel_consumed_for_electricity_mmbtu"]]
                .sum()
                .to_string()
            )
    else:
        pass

    return subplant_data


def combine_subplant_data(
    cems: pd.DataFrame,
    partial_cems_subplant: pd.DataFrame,
    partial_cems_plant: pd.DataFrame,
    eia_data: pd.DataFrame,
    resolution: str,
    data_columns: list[str] = DATA_COLUMNS,
) -> pd.DataFrame:
    """Combines subplant-level data from multiple sources into a single dataframe.
    Data can be returned at either the monthly or hourly resolution.

    When passing hourly data in later in the pipeline, we only want to combine cems data
    so we can pass an empty dataframe for eia_data.

    Args:
        cems (pd.DataFrame): One of the dfs to combine
        partial_cems_subplant (pd.DataFrame): One of the dfs to combine
        partial_cems_plant (pd.DataFrame): One of the dfs to combine
        eia_data (pd.DataFrame): One of the dfs to combine
        resolution (str): Whether to combine "hourly" data or "monthly" data. All input
            dataframes should have "datetime_utc" columns for the former, and
            "report_date" columns for the latter
        data_columns (list[str], optional): the data columns to keep. Defaults to
            DATA_COLUMNS.

    Raises:
        UserWarning: If acceptable option for resolution arg not passed

    Returns:
        pd.DataFrame: combined data from the four input dfs at the resolution
    """

    KEY_COLUMNS = [
        "plant_id_eia",
        "subplant_id",
        "report_date",
    ]
    if resolution == "hourly":
        KEY_COLUMNS += ["datetime_utc"]
    elif resolution == "monthly":
        pass
    else:
        raise UserWarning(
            f"`resolution` must be 'monthly' or 'hourly'. '{resolution}' specified"
        )

    ALL_COLUMNS = KEY_COLUMNS + data_columns

    # Hg is only summed where every row that consumed fuel has Hg data. Both groupbys
    # use the same keys and order, so their rows are aligned.
    hg_columns = [col for col in HG_DATA_COLUMNS if col in data_columns]
    if hg_columns:
        missing_hg = (
            flag_missing_hg(cems)
            .groupby([cems[col] for col in KEY_COLUMNS], dropna=False, sort=False)
            .any()
            .to_numpy()
        )
    # group data by subplant-month or subplant-hour and filter columns
    cems = (
        cems.groupby(KEY_COLUMNS, dropna=False, sort=False)
        .sum(numeric_only=True, min_count=1)
        .reset_index()[[col for col in cems.columns if col in ALL_COLUMNS]]
    )
    if hg_columns:
        cems.loc[missing_hg, hg_columns] = np.nan
    # don't group if there is no data in the dataframe
    if len(partial_cems_subplant) > 0:
        partial_cems_subplant = (
            partial_cems_subplant.groupby(KEY_COLUMNS, dropna=False, sort=False)
            .sum(numeric_only=True, min_count=1)
            .reset_index()[
                [col for col in partial_cems_subplant.columns if col in ALL_COLUMNS]
            ]
        )
    if len(partial_cems_plant) > 0:
        partial_cems_plant = (
            partial_cems_plant.groupby(KEY_COLUMNS, dropna=False, sort=False)
            .sum(numeric_only=True, min_count=1)
            .reset_index()[
                [col for col in partial_cems_plant.columns if col in ALL_COLUMNS]
            ]
        )
    eia_data = (
        eia_data.groupby(KEY_COLUMNS, dropna=False, sort=False)
        .sum(numeric_only=True, min_count=1)
        .reset_index()[[col for col in eia_data.columns if col in ALL_COLUMNS]]
    )

    # concat together - filter out empty dataframes to avoid FutureWarning
    df_to_concat = [
        df
        for df in [cems, partial_cems_subplant, partial_cems_plant, eia_data]
        if not df.empty
    ]

    if df_to_concat:
        combined_subplant_data = pd.concat(
            df_to_concat,
            axis=0,
            ignore_index=True,
            copy=False,
        )
    else:
        # If all dataframes are empty, create an empty dataframe with the expected columns
        combined_subplant_data = pd.DataFrame(columns=ALL_COLUMNS)

    # re-order the columns
    combined_subplant_data = combined_subplant_data[ALL_COLUMNS]

    return combined_subplant_data


def flag_missing_hg(df: pd.DataFrame) -> pd.Series:
    """Flags data that consumed fuel but has no Hg data.

    Summing this flag as a `missing_hg` column along with the other data columns counts
    the data in each group that is missing Hg, so that `remove_incomplete_hg()` can
    remove Hg from any group that is not complete.

    Args:
        df (pd.DataFrame): data with `fuel_consumed_mmbtu` and `hg_mass_lb` columns

    Returns:
        pd.Series: True where data consumed fuel but has no Hg data
    """
    return df["hg_mass_lb"].isna() & (df["fuel_consumed_mmbtu"] > 0)


def fill_hg_without_fuel(
    df: pd.DataFrame, groupby_cols: list[str], hg_data: pd.DataFrame
) -> pd.DataFrame:
    """Sets missing Hg to zero where no fuel was consumed, for groups that report Hg.

    Data without fuel consumption has no Hg emissions. This fills Hg for data that
    is missing from CEMS, such as months in which a subplant did not operate, and hours
    that are added to complete a timeseries. Groups that don't report any Hg remain
    blank.

    Whether a group reports Hg is identified from `hg_data`, which should be the hourly
    CEMS data before Hg is summed to `df`. Summing Hg removes it wherever it is
    incomplete, so a group that reports Hg can have no Hg left in `df`.

    Args:
        df (pd.DataFrame): data with `fuel_consumed_mmbtu` and Hg columns
        groupby_cols (list[str]): columns identifying each group, such as a plant or
            subplant
        hg_data (pd.DataFrame): data with `hg_mass_lb` and `groupby_cols` columns,
            used to identify the groups that report Hg

    Returns:
        pd.DataFrame: `df` with missing Hg set to zero where no fuel was consumed
    """
    reporting_groups = pd.MultiIndex.from_frame(
        hg_data.loc[hg_data["hg_mass_lb"].notna(), groupby_cols].drop_duplicates()
    )
    reports_hg = pd.MultiIndex.from_frame(df[groupby_cols]).isin(reporting_groups)
    no_fuel = reports_hg & ~(df["fuel_consumed_mmbtu"] > 0)
    hg_columns = [col for col in HG_DATA_COLUMNS if col in df.columns]
    df.loc[no_fuel, hg_columns] = df.loc[no_fuel, hg_columns].fillna(0)
    return df


def remove_incomplete_hg(df: pd.DataFrame) -> pd.DataFrame:
    """Removes summed Hg data where any of the summed data was missing Hg, using the
    summed `missing_hg` column (see `flag_missing_hg()`), and drops that column.

    Args:
        df (pd.DataFrame): summed data with Hg and `missing_hg` columns

    Returns:
        pd.DataFrame: `df` with Hg removed where it is not complete
    """
    hg_columns = [col for col in HG_DATA_COLUMNS if col in df.columns]
    df.loc[df["missing_hg"] > 0, hg_columns] = np.nan
    return df.drop(columns="missing_hg")


def create_plant_ba_table(year: int) -> pd.DataFrame:
    """Creates a table assigning a BA code and physical BA code to each plant ID.

    Args:
        year (int): a four-digit year.

    Returns:
        pd.DataFrame: table relating BA codes to plant ID.
    """

    plant_ba = load_data.load_pudl_table(
        "out_eia__yearly_plants",
        columns=[
            "plant_id_eia",
            "report_date",
            "balancing_authority_code_eia",
            "balancing_authority_name_eia",
            "utility_id_eia",
            "transmission_distribution_owner_name",
        ],
    )

    # for some earlier years, the plants data is missing BA codes.
    # backfill and forwardfill to make sure that we have complete data for all years, if
    # data is available for any year
    for col in [
        "balancing_authority_code_eia",
        "utility_id_eia",
        "balancing_authority_name_eia",
        "transmission_distribution_owner_name",
    ]:
        plant_ba[col] = plant_ba.groupby(["plant_id_eia"])[col].bfill()
        plant_ba[col] = plant_ba.groupby(["plant_id_eia"])[col].ffill()

    # some plants only have a record for years after the current year. To help ensure
    # that we have complete BA codes, create a dataframe containing only those plants
    # whose first record is after the current year, so that we can add these plants back
    # to plant_ba after filtering
    plant_ba_only_data_after_year = plant_ba[
        plant_ba.groupby(["plant_id_eia"])["report_date"].transform("min").dt.year
        > year
    ]
    # only keep the oldest record
    plant_ba_only_data_after_year = plant_ba_only_data_after_year[
        plant_ba_only_data_after_year["report_date"]
        == plant_ba_only_data_after_year.groupby(["plant_id_eia"])[
            "report_date"
        ].transform("min")
    ]

    # remove report dates newer than the current year
    plant_ba = plant_ba[plant_ba["report_date"].dt.year <= year]

    # sort the data from newest to oldest
    plant_ba = plant_ba.sort_values(by=["plant_id_eia", "report_date"], ascending=False)

    # add back plants that only have records after the current year
    # if for some reason this adds a duplicate plant, this will be dropped in the next
    # step since these records will be added to the end of the dataframe
    plant_ba = pd.concat([plant_ba, plant_ba_only_data_after_year], axis=0)

    # only keep the most recent row of data
    plant_ba = plant_ba.drop_duplicates(subset=["plant_id_eia"], keep="first")

    # merge utility name
    utilities_eia = load_data.load_pudl_table(
        "core_eia__entity_utilities", columns=["utility_id_eia", "utility_name_eia"]
    )
    plant_ba = plant_ba.merge(
        utilities_eia, how="left", on="utility_id_eia", validate="m:1"
    )
    # merge plant state, and the county and coordinates used to find the island of
    # Hawaii plants
    plant_states = load_data.load_pudl_table(
        "core_eia__entity_plants",
        columns=["plant_id_eia", "state", "county", "latitude", "longitude"],
    )
    plant_ba = plant_ba.merge(
        plant_states, how="outer", on="plant_id_eia", validate="m:1"
    )

    # load the ba name reference
    ba_name_to_ba_code = pd.read_csv(
        reference_table_folder("ba_reference.csv"),
        dtype={"ba_name": "string", "ba_code": "string"},
    )
    ba_name_to_ba_code = dict(
        zip(
            ba_name_to_ba_code["ba_name"],
            ba_name_to_ba_code["ba_code"],
        )
    )

    # specify a ba code for certain utilities
    utility_as_ba_code = pd.read_csv(
        reference_table_folder("utility_name_ba_code_map.csv"),
        dtype={"name": "string", "ba_code": "string"},
    )
    utility_as_ba_code = dict(
        zip(
            utility_as_ba_code["name"],
            utility_as_ba_code["ba_code"],
        )
    )

    # fill missing BA codes first based on the BA name, then utility name, then on
    # the transmisison owner name
    plant_ba["balancing_authority_code_eia"] = plant_ba[
        "balancing_authority_code_eia"
    ].fillna(plant_ba["balancing_authority_name_eia"].map(ba_name_to_ba_code))
    plant_ba["balancing_authority_code_eia"] = plant_ba[
        "balancing_authority_code_eia"
    ].fillna(plant_ba["balancing_authority_name_eia"].map(utility_as_ba_code))
    plant_ba["balancing_authority_code_eia"] = plant_ba[
        "balancing_authority_code_eia"
    ].fillna(plant_ba["utility_name_eia"].map(utility_as_ba_code))
    plant_ba["balancing_authority_code_eia"] = plant_ba[
        "balancing_authority_code_eia"
    ].fillna(plant_ba["transmission_distribution_owner_name"].map(utility_as_ba_code))

    # rename the ba column
    plant_ba = plant_ba.rename(columns={"balancing_authority_code_eia": "ba_code"})

    plant_ba["ba_code"] = plant_ba["ba_code"].replace("None", pd.NA)

    # get a list of all of the BAs that retired prior to the current year
    retired_bas = load_data.load_ba_reference()[["ba_code", "retirement_date"]]
    retired_bas = list(
        retired_bas.loc[
            retired_bas["retirement_date"].dt.year < year, "ba_code"
        ].unique()
    )
    # if there are any plants that have been assigned to a retired BA, set its BA code
    # as missing
    plant_ba.loc[plant_ba["ba_code"].isin(retired_bas), "ba_code"] = pd.NA

    # for plants without a BA code assign the miscellaneous BA code based on the state
    plant_ba["ba_code"] = plant_ba["ba_code"].fillna(plant_ba["state"] + "MS")

    # add a physical ba code based on the owner of the transmission system
    plant_ba["ba_code_physical"] = plant_ba["ba_code"]
    plant_ba.update(
        {
            "ba_code_physical": plant_ba["transmission_distribution_owner_name"].map(
                utility_as_ba_code
            )
        }
    )

    # update based on mapping table when ambiguous
    physical_ba = pd.read_csv(
        reference_table_folder("physical_ba.csv"),
        dtype=get_dtypes(),
    )
    plant_ba = plant_ba.merge(
        physical_ba,
        how="left",
        on=["ba_code", "transmission_distribution_owner_name"],
        suffixes=("", "_map"),
        validate="m:1",
    )
    plant_ba.update({"ba_code_physical": plant_ba["ba_code_physical_map"]})

    # each Hawaiian island's grid is its own BA, so replace the BA of Hawaii plants
    # with that of the island they are on
    plant_ba = assign_hawaii_island_ba(plant_ba)

    # drop the intermediate columns used to assign the BAs
    plant_ba = plant_ba[["plant_id_eia", "ba_code", "ba_code_physical"]]

    return plant_ba


def assign_hawaii_island_ba(plant_ba: pd.DataFrame) -> pd.DataFrame:
    """Assigns each Hawaii plant the BA of the island it is on.

    The Hawaiian islands' grids are not connected to each other, so each is balanced
    on its own. But EIA only reports one Hawaii BA, Hawaiian Electric (HECO), and only
    for some plants on Oahu, Maui and Hawaii Island. So the commercial and physical BA
    of every Hawaii plant are replaced with the BA of its island's grid, which is the
    island's utility: Hawaiian Electric for Oahu (HECO), Maui Electric for Maui
    (MECO), Hawaii Electric Light for Hawaii Island (HELC), and Kauai Island Utility
    Cooperative for Kauai (KIUC). Molokai and Lanai each have their own small grid,
    but, like Alaska's small isolated grids, they don't get their own BA, so their
    plants are assigned to the miscellaneous Hawaii BA (HIMS).

    A plant's island is the one whose bounding box contains its coordinates. Plants
    without coordinates are assigned from their county where the county is a single
    island, and otherwise to HIMS, which is logged.

    Args:
        plant_ba (pd.DataFrame): table with 'plant_id_eia', 'state', 'county',
            'latitude', 'longitude', 'ba_code' and 'ba_code_physical' columns.

    Returns:
        pd.DataFrame: original data frame with the BA codes of Hawaii plants replaced.
    """
    islands = load_data.load_hawaii_island_ba()
    # some plants have no state, which can't be used to select rows
    is_hawaii = (plant_ba["state"] == "HI").fillna(False)
    hawaii_plants = plant_ba.loc[
        is_hawaii, ["plant_id_eia", "county", "latitude", "longitude"]
    ]

    # find the island whose bounding box contains each plant's coordinates, by pairing
    # every plant with every island
    on_island = hawaii_plants.merge(islands, how="cross", validate="m:m")
    on_island = on_island[
        on_island["latitude"].between(
            on_island["latitude_min"], on_island["latitude_max"]
        )
        & on_island["longitude"].between(
            on_island["longitude_min"], on_island["longitude_max"]
        )
    ]
    on_two_islands = on_island["plant_id_eia"].duplicated()
    if on_two_islands.any():
        raise ValueError(
            "Some Hawaii plants are in more than one island's bounding box: "
            f"{on_island.loc[on_two_islands, 'plant_id_eia'].tolist()}"
        )
    island_ba = on_island.set_index("plant_id_eia")["ba_code"]

    # for plants without an island, use the BA of their county where the county is a
    # single island. An island without a county would count as a single-island county,
    # and place every plant without a county on it
    if islands["county"].isna().any():
        raise ValueError(
            "Every island in hawaii_island_ba.csv must have a county: "
            f"{islands.loc[islands['county'].isna(), 'island'].tolist()}"
        )
    single_island_counties = islands.groupby("county", dropna=False).filter(
        lambda g: len(g) == 1
    )
    county_ba = single_island_counties.set_index("county")["ba_code"]
    hawaii_ba = hawaii_plants["plant_id_eia"].map(island_ba)
    hawaii_ba = hawaii_ba.fillna(hawaii_plants["county"].map(county_ba))

    missing = hawaii_ba.isna()
    if missing.any():
        logger.warning(
            f"{missing.sum()} Hawaii plants could not be placed on an island, so they "
            "are assigned to HIMS: "
            f"{hawaii_plants.loc[missing, 'plant_id_eia'].tolist()}"
        )
    hawaii_ba = hawaii_ba.fillna("HIMS")

    plant_ba.loc[is_hawaii, "ba_code"] = hawaii_ba
    plant_ba.loc[is_hawaii, "ba_code_physical"] = hawaii_ba

    return plant_ba


def add_plant_nerc_region(df: pd.DataFrame, year: int) -> pd.DataFrame:
    """Adds the NERC region of each plant reported in EIA-860.

    As with BA codes, a plant's region is taken from its most recent EIA-860 record up
    to the current year, or from its earliest record after the current year if it has
    none before. Records with an unknown region ("UNK") are skipped.

    Alaska, Hawaii and Puerto Rico are not in a NERC region. EIA-860 reported Alaska and
    Hawaii plants in the ASCC and HICC regions until 2019, and reports them as unknown
    since 2020, when eGRID switched to state codes. So, as in eGRID, Alaska and Hawaii
    plants keep their EIA-860 region until 2019 and use their state abbreviation (AK
    or HI) from 2020, and Puerto Rico plants, which have no EIA-860 region, always use
    PR.

    Args:
        df (pd.DataFrame): table with 'plant_id_eia' and 'state' columns.
        year (int): a four-digit year.

    Returns:
        pd.DataFrame: original data frame with an additional 'nerc_region' column.
    """
    plant_nerc = load_data.load_pudl_table(
        "out_eia__yearly_plants",
        columns=["plant_id_eia", "report_date", "nerc_region"],
    )
    plant_nerc = plant_nerc[
        plant_nerc["nerc_region"].notna() & (plant_nerc["nerc_region"] != "UNK")
    ]
    plant_nerc = select_plant_record_for_year(plant_nerc, year)
    df = df.merge(
        plant_nerc[["plant_id_eia", "nerc_region"]],
        how="left",
        on="plant_id_eia",
        validate="m:1",
    )
    # use the state as the region of plants outside NERC regions that EIA-860 does not
    # report a region for
    states_outside_nerc = ["PR"] if year < 2020 else ["AK", "HI", "PR"]
    outside_nerc = df["state"].isin(states_outside_nerc)
    df.loc[outside_nerc, "nerc_region"] = df.loc[outside_nerc, "state"]

    if df["nerc_region"].isna().any():
        logger.warning(
            f"{df['nerc_region'].isna().sum()} plants are missing a NERC region: "
            f"{df.loc[df['nerc_region'].isna(), 'plant_id_eia'].tolist()}"
        )
    return df


def add_plant_interconnection(df: pd.DataFrame, year: int) -> pd.DataFrame:
    """Adds the interconnection of each plant, based on its BA and NERC region.

    EIA does not report which interconnection a plant is in, but each BA and each NERC
    region lies within a single interconnection, so the plant's interconnection can be
    found from either one, and the two can be checked against each other. The
    commercial BA ("ba_code") is used rather than the physical BA, because the physical
    BA is inferred from the name of the plant's transmission owner, which places plants
    of utilities that operate in more than one BA in the wrong one. However, the commercial
    BA does reflect pseudoties, so eventually this may switch to use the physical BA.

    Where the BA and NERC region are in different interconnections, which is usually a
    reporting error in one of the two EIA-860 fields, the BA's interconnection is used,
    since it is more often correct, and the plants are logged. The NERC region's
    interconnection is only used for plants whose BA spans more than one interconnection
    or has none, such as the catch-all BAs of plants without a BA in Nebraska, South
    Dakota and Texas.

    The grids of Hawaii's four main islands are each their own BA and interconnection
    (see `assign_hawaii_island_ba`). Most Alaska plants have no BA, so their
    interconnection is found from their utility (see `assign_alaska_interconnection`).
    Plants on the small isolated grids of Alaska, Molokai and Lanai are left without an
    interconnection. Puerto Rico is treated as a single interconnection.

    Args:
        df (pd.DataFrame): table with 'plant_id_eia', 'state', 'ba_code' and
            'nerc_region' columns.
        year (int): a four-digit year.

    Returns:
        pd.DataFrame: original data frame with an additional 'interconnection' column.
    """
    # load the interconnection of each BA and of each NERC region
    ba_interconnection = load_data.load_ba_reference()[["ba_code", "interconnection"]]
    nerc_region_interconnection = load_data.load_nerc_region_interconnection()[
        ["nerc_region", "interconnection"]
    ]

    df = df.merge(
        ba_interconnection.rename(columns={"interconnection": "interconnection_ba"}),
        how="left",
        on="ba_code",
        validate="m:1",
    )
    df = df.merge(
        nerc_region_interconnection.rename(
            columns={"interconnection": "interconnection_nerc_region"}
        ),
        how="left",
        on="nerc_region",
        validate="m:1",
    )

    # use the BA's interconnection where it is known, and the NERC region's otherwise
    df["interconnection"] = df["interconnection_ba"].fillna(
        df["interconnection_nerc_region"]
    )

    # log the plants whose BA and NERC region are in different interconnections, so
    # that the reporting error can be found
    different = (
        df["interconnection_ba"].notna()
        & df["interconnection_nerc_region"].notna()
        & (df["interconnection_ba"] != df["interconnection_nerc_region"])
    )
    if different.any():
        logger.warning(
            f"{different.sum()} plants are in a BA and NERC region of different "
            "interconnections, so the BA's interconnection is used: "
            f"{df.loc[different, 'plant_id_eia'].tolist()}"
        )

    # Alaska plants without a BA are in many separate grids, so find their
    # interconnection from their utility
    df = assign_alaska_interconnection(df, year)

    # log plants without an interconnection, except in Alaska and Hawaii, where plants
    # on small isolated grids are expected to have none
    missing = df["interconnection"].isna() & ~df["state"].isin(["AK", "HI"])
    if missing.any():
        logger.warning(
            f"{missing.sum()} plants are missing an interconnection: "
            f"{df.loc[missing, 'plant_id_eia'].tolist()}"
        )

    df = df.drop(columns=["interconnection_ba", "interconnection_nerc_region"])

    return df


def assign_alaska_interconnection(df: pd.DataFrame, year: int) -> pd.DataFrame:
    """Assigns Alaska plants without an interconnection the grid of their utility.

    Alaska has two regional grids: the Railbelt, which runs from the Kenai Peninsula
    through Anchorage to Fairbanks, and the Southeast Alaska Power Agency's grid, which
    connects Ketchikan, Wrangell and Petersburg. Every other community, including
    Juneau, has its own isolated grid. EIA only reports BAs for two Railbelt utilities,
    Chugach Electric (CEA) and Anchorage Municipal Light and Power (AMPL), so the BA
    can't place most Alaska plants. Instead, a plant's grid is found from the utility
    that owns the transmission or distribution system it connects to, as reported in
    EIA-860, or else from the plant's operator. Juneau, the largest isolated grid, is
    its own interconnection. Plants on Alaska's other isolated grids are left without an
    interconnection, since each is a separate system and grouping them together
    wouldn't describe any real grid.

    As with BA codes, missing utilities are filled from the plant's other EIA-860
    records, and the utilities are taken from its most recent record up to the current
    year. So a plant whose most recent utility is on an isolated grid is left without
    an interconnection, even if earlier records name a utility on another grid.

    Args:
        df (pd.DataFrame): table with 'plant_id_eia', 'state' and 'interconnection'
            columns.
        year (int): a four-digit year.

    Returns:
        pd.DataFrame: original data frame with the interconnection of Alaska plants
            filled in where it was missing.
    """
    # the grid of each Alaska utility name. Some names (such as the Southeast Alaska
    # Power Agency's) belong to more than one utility ID on the same grid
    utility_interconnection = load_data.load_utility_interconnection()
    utility_interconnection = utility_interconnection[
        utility_interconnection["state"] == "AK"
    ]
    utility_interconnection = utility_interconnection.drop_duplicates(
        subset=["utility_name_eia", "interconnection"]
    )
    utility_interconnection = utility_interconnection.set_index("utility_name_eia")[
        "interconnection"
    ]
    plant_utilities = load_data.load_pudl_table(
        "out_eia__yearly_plants",
        columns=[
            "plant_id_eia",
            "report_date",
            "transmission_distribution_owner_name",
            "utility_name_eia",
        ],
    )

    # fill missing utilities from the plant's other years, as for BA codes. EIA-860
    # didn't report transmission owners before 2007
    plant_utilities = plant_utilities.sort_values(["plant_id_eia", "report_date"])
    for col in ["transmission_distribution_owner_name", "utility_name_eia"]:
        plant_utilities[col] = plant_utilities.groupby("plant_id_eia", dropna=False)[
            col
        ].bfill()
        plant_utilities[col] = plant_utilities.groupby("plant_id_eia", dropna=False)[
            col
        ].ffill()

    # keep the most recent record up to the current year
    plant_utilities = plant_utilities[plant_utilities["report_date"].dt.year <= year]
    plant_utilities = plant_utilities.drop_duplicates(
        subset="plant_id_eia", keep="last"
    )

    # find the grid from the transmission owner, or else the operator. Utilities on
    # isolated grids aren't in the table, so their plants have no interconnection
    plant_utilities["interconnection"] = plant_utilities[
        "transmission_distribution_owner_name"
    ].map(utility_interconnection)
    plant_utilities["interconnection"] = plant_utilities["interconnection"].fillna(
        plant_utilities["utility_name_eia"].map(utility_interconnection)
    )
    plant_grid = plant_utilities.set_index("plant_id_eia")["interconnection"]

    # some plants have no state, which can't be used to select rows
    is_alaska = (df["state"] == "AK").fillna(False)
    needs_grid = is_alaska & df["interconnection"].isna()
    df.loc[needs_grid, "interconnection"] = df.loc[needs_grid, "plant_id_eia"].map(
        plant_grid
    )

    return df


def add_plant_egrid_subregion(df: pd.DataFrame, year: int) -> pd.DataFrame:
    """Adds the eGRID subregion of each plant.

    Subregions are assigned with the crosswalks in reference_tables/egrid_subregions,
    which started as the tables EPA used for eGRID2023. They are applied in the order
    described in the eGRID technical guide (section 3.4.2). Each step only fills plants
    that are still unassigned, except for the plant-level assignments, which replace
    earlier ones:

    1. NERC region TRE is assigned ERCT, FRCC is assigned FRCC, and Puerto Rico is
       assigned PRMS.
    2. BAs located entirely within one subregion.
    3. NERC region, BA and transmission or distribution system owner ID.
    4. NERC region, BA, transmission or distribution system owner ID and utility ID.
    5. Plant-level assignments.
    6. The plant's NERC Long-Term Reliability Assessment area.

    EPA's eGRID production code applies steps 3 and 4 in the opposite order.

    The transmission or distribution system owner ID and utility ID are taken from the
    plant's EIA-860 record for the current year, chosen the same way as the NERC
    region. As in eGRID, plants that the crosswalks do not cover are left without a
    subregion, and are mapped by adding rows to the crosswalks by hand, with
    notebooks/manual_data/update_egrid_subregion_crosswalks.ipynb.

    Args:
        df (pd.DataFrame): table with 'plant_id_eia', 'state', 'ba_code' and
            'nerc_region' columns.
        year (int): a four-digit year.

    Returns:
        pd.DataFrame: original data frame with an additional 'egrid_subregion'
            column.
    """
    # add the plant's transmission owner and utility, which some crosswalks match on
    plant_ids = load_data.load_pudl_table(
        "out_eia__yearly_plants",
        columns=[
            "plant_id_eia",
            "report_date",
            "transmission_distribution_owner_id",
            "utility_id_eia",
        ],
    )
    plant_ids = select_plant_record_for_year(plant_ids, year)
    plant_ids = plant_ids.drop(columns="report_date")
    df = df.merge(plant_ids, how="left", on="plant_id_eia", validate="m:1")
    df = df.astype(
        {"transmission_distribution_owner_id": "Int32", "utility_id_eia": "Int32"}
    )

    # the crosswalks give plants without a BA a blank BA code, so match on a copy of
    # the BA code without the state codes that OGE gives these plants (e.g. AKMS)
    state_ba_code = (df["ba_code"] == df["state"] + "MS").fillna(False)
    df["crosswalk_ba_code"] = df["ba_code"].mask(state_ba_code)
    # the crosswalks use the state codes AK and HI as the NERC region of Alaska and
    # Hawaii plants, which eGRID adopted in 2020, so match on a copy of the NERC region
    # that uses them in every year, including before 2020, when plants keep the ASCC
    # and HICC regions that EIA-860 reported, and plants without a reported region
    alaska_hawaii = df["state"].isin(["AK", "HI"])
    df["crosswalk_nerc_region"] = df["nerc_region"].mask(alaska_hawaii, df["state"])

    # 1. NERC regions within a single subregion, and Puerto Rico
    df["egrid_subregion"] = df["nerc_region"].map(
        {"TRE": "ERCT", "FRCC": "FRCC", "PR": "PRMS"}
    )

    # 2. BAs located entirely within one subregion
    ba_xwalk = load_data.load_egrid_subregion_crosswalk("xwalk_balancing_authority.csv")
    df = fill_egrid_subregion_from_crosswalk(
        df,
        ba_xwalk.rename(columns={"ba_code": "crosswalk_ba_code"}),
        on=["crosswalk_ba_code"],
    )

    # 3. NERC region, BA and transmission owner
    transmission_xwalk = load_data.load_egrid_subregion_crosswalk(
        "xwalk_subregion_transmission.csv"
    )
    df = fill_egrid_subregion_from_crosswalk(
        df,
        transmission_xwalk.rename(
            columns={
                "nerc_region": "crosswalk_nerc_region",
                "ba_code": "crosswalk_ba_code",
            }
        ),
        on=[
            "crosswalk_nerc_region",
            "crosswalk_ba_code",
            "transmission_distribution_owner_id",
        ],
    )

    # 4. NERC region, BA, transmission owner and utility, for plants that the
    # transmission owner alone does not resolve. As in eGRID, keys that map to more
    # than one subregion are not used
    utility_xwalk = load_data.load_egrid_subregion_crosswalk(
        "xwalk_subregion_utility.csv"
    )
    df = fill_egrid_subregion_from_crosswalk(
        df,
        utility_xwalk.rename(
            columns={
                "nerc_region": "crosswalk_nerc_region",
                "ba_code": "crosswalk_ba_code",
            }
        ),
        on=[
            "crosswalk_nerc_region",
            "crosswalk_ba_code",
            "transmission_distribution_owner_id",
            "utility_id_eia",
        ],
        drop_conflicting_keys=True,
    )

    # 5. plant-level assignments, which replace earlier assignments
    plant_xwalk = load_data.load_egrid_subregion_crosswalk("xwalk_oris_subregion.csv")
    df = fill_egrid_subregion_from_crosswalk(
        df, plant_xwalk, on=["plant_id_eia", "state"], replace=True
    )

    # 6. NERC assessment area. As in eGRID, plants in more than one area are not used
    assessment_areas = load_data.load_egrid_subregion_crosswalk(
        "nerc_assessment_areas_grouped_by_plant.csv"
    ).drop(columns="source")
    assessment_xwalk = load_data.load_egrid_subregion_crosswalk(
        "xwalk_nerc_assessment.csv"
    )
    assessment_areas = assessment_areas.merge(
        assessment_xwalk, how="left", on="nerc_assessment_area", validate="m:1"
    )
    df = fill_egrid_subregion_from_crosswalk(
        df, assessment_areas, on=["plant_id_eia"], drop_conflicting_keys=True
    )

    df = df.drop(
        columns=[
            "transmission_distribution_owner_id",
            "utility_id_eia",
            "crosswalk_ba_code",
            "crosswalk_nerc_region",
        ]
    )
    df["egrid_subregion"] = df["egrid_subregion"].astype("string")

    if df["egrid_subregion"].isna().any():
        missing = df[df["egrid_subregion"].isna()]
        logger.warning(
            f"{len(missing)} plants are missing an eGRID subregion and need to be "
            "added to the crosswalks with notebooks/manual_data/"
            "update_egrid_subregion_crosswalks.ipynb. Plants by BA: "
            f"{missing['ba_code'].value_counts().to_dict()}"
        )
    return df


def fill_egrid_subregion_from_crosswalk(
    df: pd.DataFrame,
    crosswalk: pd.DataFrame,
    on: list[str],
    drop_conflicting_keys: bool = False,
    replace: bool = False,
) -> pd.DataFrame:
    """Fills each plant's eGRID subregion from one of the eGRID subregion crosswalks.

    Rows without a subregion and duplicate rows are dropped from the crosswalk first.
    As in the crosswalks, blank keys match blank keys, e.g. a plant without a
    transmission owner matches a crosswalk row with a blank owner.

    Args:
        df (pd.DataFrame): table with the `on` columns and an 'egrid_subregion'
            column.
        crosswalk (pd.DataFrame): crosswalk with the `on` columns and an
            'egrid_subregion' column.
        on (list[str]): columns to match plants to the crosswalk on.
        drop_conflicting_keys (bool, optional): if True, keys that map to more than
            one subregion are dropped, as eGRID does for the utility and NERC
            assessment area crosswalks. If False, such keys raise an error. Defaults to
            False.
        replace (bool, optional): if True, the crosswalk's subregion replaces the
            plant's subregion. If False, it only fills plants without one. Defaults to
            False.

    Raises:
        ValueError: if a key maps to more than one subregion and
            `drop_conflicting_keys` is False.

    Returns:
        pd.DataFrame: original data frame with the 'egrid_subregion' column filled
            from the crosswalk.
    """
    crosswalk = crosswalk.copy()[on + ["egrid_subregion"]]
    crosswalk = crosswalk.dropna(subset="egrid_subregion").drop_duplicates()

    # keys that map to more than one subregion can't be used
    conflicting = crosswalk.duplicated(subset=on, keep=False)
    if conflicting.any():
        if not drop_conflicting_keys:
            raise ValueError(
                f"eGRID subregion crosswalk keys map to more than one subregion:\n"
                f"{crosswalk[conflicting].to_string()}"
            )
        crosswalk = crosswalk[~conflicting]

    crosswalk = crosswalk.rename(columns={"egrid_subregion": "crosswalk_subregion"})
    df = df.merge(crosswalk, how="left", on=on, validate="m:1")
    if replace:
        df["egrid_subregion"] = df["crosswalk_subregion"].fillna(df["egrid_subregion"])
    else:
        df["egrid_subregion"] = df["egrid_subregion"].fillna(df["crosswalk_subregion"])
    return df.drop(columns="crosswalk_subregion")


def select_plant_record_for_year(records: pd.DataFrame, year: int) -> pd.DataFrame:
    """Keeps one yearly record per plant for the current year.

    The most recent record up to the current year is kept, or the earliest record after
    the current year if a plant has none before.

    Args:
        records (pd.DataFrame): yearly plant records with 'plant_id_eia' and
            'report_date' columns.
        year (int): a four-digit year.

    Returns:
        pd.DataFrame: one record per plant.
    """
    report_year = records["report_date"].dt.year
    records = records.assign(
        after_year=report_year > year, years_apart=(report_year - year).abs()
    )
    records = records.sort_values(["plant_id_eia", "after_year", "years_apart"])
    records = records.drop_duplicates(subset="plant_id_eia", keep="first")
    return records.drop(columns=["after_year", "years_apart"])


def add_plant_operating_and_retirement_dates(df: pd.DataFrame) -> pd.DataFrame:
    """Adds the operating and retirement dates of a plant to input data frame. The
    operating date of a plant is taken as the earliest date among all generators'
    operating date over all report dates. Likewise, the retirement date of a plant is
    taken as the latest date among all generators' retirement date over all report
    dates.

    Note that the operating date is the date the generator began commercial operation.
    The retirement date is the date of the scheduled or effected retirement of the
    generator.

    Args:
        df (pd.DataFrame): table with a 'plant_id_eia' column.

    Returns:
        pd.DataFrame: original data frame with additional 'plant_operating_date' and
            'plant_retirement_date' column.
    """
    generator_dates = load_data.load_pudl_table(
        "out_eia__yearly_generators",
        year=earliest_data_year,
        end_year=max(latest_validated_year, current_early_release_year),
        columns=[
            "plant_id_eia",
            "generator_id",
            "report_date",
            "generator_operating_date",
            "generator_retirement_date",
        ],
    ).sort_values(by=["plant_id_eia", "generator_id", "report_date"], ascending=True)

    # fill missing dates
    date_columns = ["generator_operating_date", "generator_retirement_date"]

    for col in date_columns:
        generator_dates[col] = generator_dates.groupby(
            ["plant_id_eia", "generator_id"]
        )[col].bfill()
        generator_dates[col] = generator_dates.groupby(
            ["plant_id_eia", "generator_id"]
        )[col].ffill()

    # keep only the most recent year of data
    generator_dates = generator_dates.drop_duplicates(
        subset=["plant_id_eia", "generator_id"], keep="last"
    )

    plant_dates = (
        generator_dates.groupby("plant_id_eia")[
            ["generator_operating_date", "generator_retirement_date"]
        ]
        .agg(
            {
                "generator_operating_date": "min",
                "generator_retirement_date": lambda x: x.max(skipna=False),
            }
        )
        .rename(
            columns={
                "generator_operating_date": "plant_operating_date",
                "generator_retirement_date": "plant_retirement_date",
            }
        )
    )

    df = df.merge(plant_dates, how="left", on=["plant_id_eia"], validate="1:1")

    return df


def add_plant_nameplate_capacity(year: int, df: pd.DataFrame) -> pd.DataFrame:
    """Adds nameplate capacity to input data frame.

    Includes multiple steps for ensuring complete data for capacity. These values will
    only be used if there is no "existing" capcity reported for a year.
    1. Some plants report data before reporting to EIA-860. In this case, find the
        earliest reported capacity for the plant and fill missing capacity values.
    2. Sometimes plants report data before they are operational. Find the capacity of
        any proposed generators and use this to fill missing capacity values.
    3. Sometimes plants report data after they have retired. In this case, find the
        capacity of all generators in the latest year in which the plant was operating.

    Args:
        year (int): a four-digit year.
        df (pd.DataFrame): table with a 'plant_id_eia' column.

    Returns:
        pd.DataFrame: original data frame with additional 'capacity_mw' column.
    """
    generator_capacity = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year=earliest_data_year,
        end_year=max(latest_validated_year, current_early_release_year),
        columns=[
            "plant_id_eia",
            "generator_id",
            "report_date",
            "capacity_mw",
            "operational_status",
            "generator_retirement_date",
        ],
    ).sort_values(by=["plant_id_eia", "generator_id", "report_date"], ascending=True)

    generator_capacity["capacity_mw"] = generator_capacity.groupby(
        ["plant_id_eia", "generator_id"]
    )["capacity_mw"].bfill()
    generator_capacity["capacity_mw"] = generator_capacity.groupby(
        ["plant_id_eia", "generator_id"]
    )["capacity_mw"].ffill()

    # fill missing operational status with the last known status
    generator_capacity["operational_status"] = generator_capacity.groupby(
        ["plant_id_eia", "generator_id"]
    )["operational_status"].ffill()

    # if a generator retires in a year, change the status to existing for that year
    generator_capacity.loc[
        generator_capacity["generator_retirement_date"]
        >= generator_capacity["report_date"],
        "operational_status",
    ] = "existing"

    # find the earliest reported plant capacity - used for filling missing values later
    # only keep the earliest year of reported data
    earliest_plant_capacity = generator_capacity.drop_duplicates(
        subset=["plant_id_eia", "generator_id"], keep="first"
    )
    # only keep capacities for generators reported in the earliest year
    earliest_plant_capacity = earliest_plant_capacity[
        earliest_plant_capacity["report_date"]
        == earliest_plant_capacity.groupby(["plant_id_eia", "generator_id"])[
            "report_date"
        ].transform("min")
    ].reset_index()
    # calculate the plant capacity
    earliest_plant_capacity = (
        earliest_plant_capacity.groupby("plant_id_eia")["capacity_mw"]
        .sum()
        .reset_index()
    )

    # remove any years after the current year
    generator_capacity = generator_capacity[
        generator_capacity["report_date"].dt.year <= year
    ]

    # get all proposed generators in the current year
    proposed_plant_capacity = (
        generator_capacity[
            (generator_capacity["operational_status"] == "proposed")
            & (generator_capacity["report_date"].dt.year == year)
        ]
        .groupby(["plant_id_eia"])["capacity_mw"]
        .sum()
        .reset_index()
    )

    # Only consider generators that are existing (operating, standby, etc.)
    generator_capacity = generator_capacity[
        generator_capacity["operational_status"] == "existing"
    ]

    # get the total plant capacity in the year when the plant was most recently operating
    latest_plant_capacity = (
        generator_capacity[
            generator_capacity["report_date"]
            == generator_capacity.groupby(["plant_id_eia", "generator_id"])[
                "report_date"
            ].transform("max")
        ]
        .groupby(["plant_id_eia"])["capacity_mw"]
        .sum()
        .reset_index()
    )

    # keep only the specified year of data
    generator_capacity = generator_capacity[
        generator_capacity["report_date"].dt.year == year
    ]

    plant_capacity = (
        generator_capacity.groupby(["plant_id_eia"])["capacity_mw"]
        .sum()
        .round(2)
        .reset_index()
    )

    # if there are any plants that are missing from plant_capacity because they've
    # already retired, add the most recent capacity for that plant
    plant_capacity = pd.concat(
        [
            plant_capacity,
            latest_plant_capacity[
                ~latest_plant_capacity["plant_id_eia"].isin(
                    list(plant_capacity.plant_id_eia.unique())
                )
            ],
            proposed_plant_capacity[
                ~proposed_plant_capacity["plant_id_eia"].isin(
                    list(plant_capacity.plant_id_eia.unique())
                )
                & ~proposed_plant_capacity["plant_id_eia"].isin(
                    list(latest_plant_capacity.plant_id_eia.unique())
                )
            ],
            earliest_plant_capacity[
                ~earliest_plant_capacity["plant_id_eia"].isin(
                    list(plant_capacity.plant_id_eia.unique())
                )
                & ~earliest_plant_capacity["plant_id_eia"].isin(
                    list(latest_plant_capacity.plant_id_eia.unique())
                )
                & ~earliest_plant_capacity["plant_id_eia"].isin(
                    list(proposed_plant_capacity.plant_id_eia.unique())
                )
            ],
        ],
        axis=0,
    )

    df = df.merge(plant_capacity, how="left", on=["plant_id_eia"], validate="1:1")

    return df


def identify_distribution_connected_plants(
    df: pd.DataFrame, year: int, voltage_threshold_kv: int = 60
) -> pd.DataFrame:
    """Identifies which plant are "distribution grid connected" based on a voltage
    threshold.

    Args:
        df (pd.DataFrame): table with a 'plant_id_eia' column.
        year (int): a four-digit year.
        voltage_threshold_kv (int, optional): the voltage (kV) under which a plant
            will be considered to be a distribution asset. Defaults to 60.

    Returns:
        pd.DataFrame: original column with additional 'distribution_flag' binary column.
    """

    # load the EIA-860 data
    plant_voltage = load_data.load_pudl_table(
        "out_eia__yearly_plants", year, columns=["plant_id_eia", "grid_voltage_1_kv"]
    )

    plant_voltage = plant_voltage.assign(
        distribution_flag=lambda x: np.where(
            x.grid_voltage_1_kv <= voltage_threshold_kv, True, False
        )
    )

    df = df.merge(
        plant_voltage[["plant_id_eia", "distribution_flag"]],
        how="left",
        on="plant_id_eia",
        validate="m:1",
    )

    return df


def assign_fuel_category_to_esc(
    df: pd.DataFrame,
    fuel_category_names: list = ["fuel_category", "fuel_category_eia930"],
    esc_column: str = "energy_source_code",
    pm_column: str = "prime_mover_code",
    storage_category_column: str = "plant_storage_category",
) -> pd.DataFrame:
    """Assigns a fuel category to each energy source code in a dataframe.

    Not all energy storage resources have a MWH energy source code, so this function
    also uses `prime_mover_code` to identify storage resources. A warning is logged for
    any resources that are missing a prime mover code, since these cannot be checked for
    the storage fuel category.

    The "fuel_category_eia930_expanded" category follows the energy sources that
    EIA-930 introduced in 2024, which the energy source code alone can't tell apart. If
    prime mover data is available, pumped storage (prime mover PS) is assigned
    "pumped_storage", batteries (BA) "battery_storage", and other storage that doesn't
    burn a fuel (e.g. flywheels) "other_energy_storage". If the plant storage category
    is available, solar and wind at plants with integrated storage (see
    `EIA930_INTEGRATED_STORAGE_CATEGORIES`) are assigned
    "solar_w_integrated_battery_storage" and "wind_w_integrated_battery_storage".

    Args:
        df (pd.DataFrame): table containing the `esc_column` column, and optionally
            the `pm_column` column.
        fuel_category_names (list, optional): columns in
            reference_tables/energy_source_groups.csv that contains the desired
            category mapping. Defaults to ["fuel_category", "fuel_category_eia930"].
        esc_column (str, optional): name of the column in `df` that contains the energy
            source codes to assign a category to. Defaults to "energy_source_code".
        pm_column (str, optional): name of the column in `df` that contains the prime
            mover codes used to identify storage resources. Defaults to
            "prime_mover_code".
        storage_category_column (str, optional): name of the column in `df` that
            contains the storage category of the plant, used to identify solar and wind
            with integrated storage for "fuel_category_eia930_expanded". Defaults to
            "plant_storage_category".

    Returns:
        pd.DataFrame: original data frame with additional `fuel_category_names`
            column(s).
    """
    # load the fuel category table
    energy_source_groups = pd.read_csv(
        reference_table_folder("energy_source_groups.csv"),
        dtype=get_dtypes(),
    )[["energy_source_code"] + fuel_category_names].rename(
        columns={"energy_source_code": esc_column}
    )
    # assign a fuel category to the monthly eia data
    df = df.merge(
        energy_source_groups[[esc_column] + fuel_category_names],
        how="left",
        on=esc_column,
        validate="m:1",
    )

    # the storage fuel category only applies to the main fuel_category column, and can
    # only be assigned if prime mover data is available
    if "fuel_category" in fuel_category_names:
        if pm_column in df.columns:
            is_storage = identify_energy_storage(df[pm_column], df[esc_column])
            df.loc[is_storage, "fuel_category"] = "storage"

            id_cols = [
                id
                for id in [
                    "plant_id_eia",
                    "generator_id",
                    "subplant_id",
                    "emissions_unit_id_epa",
                ]
                if id in df.columns
            ]

            # Warn if there are any resources missing a prime mover code, since these
            # cannot be identified as storage unless they have a MWH energy source code
            missing_pm_resources = df.loc[
                df[pm_column].isna(), id_cols + [esc_column]
            ].drop_duplicates()
            if len(missing_pm_resources) > 0:
                logger.warning(
                    f"{len(missing_pm_resources)} resources are missing a prime mover "
                    f"code in '{pm_column}' and could not be checked for the storage "
                    "fuel category. The first 50 of these resources are:\n"
                    f"{missing_pm_resources.head(50).to_string()}"
                )

            # Warn if a storage fuel category is assigned to a non pumped storage (WAT)
            # or battery (MWH) resource
            non_mwh_storage_resources = df.loc[
                (df["fuel_category"] == "storage")
                & ~(df[esc_column].isin(["MWH", "WAT"])),
                id_cols + [esc_column, pm_column],
            ].drop_duplicates()
            if len(non_mwh_storage_resources) > 0:
                logger.warning(
                    "Assigned storage fuel category to gens with atypical energy source"
                    " codes. These gens are:\n"
                    f"{non_mwh_storage_resources.to_string()}"
                )
        else:
            logger.warning(
                f"No prime mover code column '{pm_column}' provided to complete storage"
                " fuel category assignment"
            )

    # the expanded EIA-930 category separates storage by prime mover, and solar and
    # wind with integrated storage by the storage category of their plant
    if "fuel_category_eia930_expanded" in fuel_category_names:
        if pm_column in df.columns:
            df.loc[df[pm_column] == "PS", "fuel_category_eia930_expanded"] = (
                "pumped_storage"
            )
            df.loc[df[pm_column] == "BA", "fuel_category_eia930_expanded"] = (
                "battery_storage"
            )
            # storage that burns a fuel (e.g. compressed air storage that burns natural
            # gas) keeps the category of its fuel
            is_other_storage = df[pm_column].isin(["CE", "ES", "FW"]) & (
                df[esc_column] == "MWH"
            )
            df.loc[is_other_storage.fillna(False), "fuel_category_eia930_expanded"] = (
                "other_energy_storage"
            )
        if storage_category_column in df.columns:
            is_integrated = df[storage_category_column].isin(
                EIA930_INTEGRATED_STORAGE_CATEGORIES
            )
            df.loc[
                is_integrated & (df["fuel_category_eia930_expanded"] == "solar"),
                "fuel_category_eia930_expanded",
            ] = "solar_w_integrated_battery_storage"
            df.loc[
                is_integrated & (df["fuel_category_eia930_expanded"] == "wind"),
                "fuel_category_eia930_expanded",
            ] = "wind_w_integrated_battery_storage"

    return df


def identify_energy_storage(
    prime_mover_code: pd.Series, energy_source_code: pd.Series
) -> pd.Series:
    """Identify storage for fuel categories and plant capacity factors.

    Compressed air units that burn fuel keep the category of that fuel, so their
    capacity must count alongside their generation. Only compressed air units
    reporting MWH are classified as storage here.

    Args:
        prime_mover_code (pd.Series): EIA prime mover codes.
        energy_source_code (pd.Series): corresponding primary energy source codes.

    Returns:
        pd.Series: boolean mask identifying storage resources.
    """
    storage_pm = prime_mover_code.isin(ENERGY_STORAGE_PRIME_MOVERS)
    compressed_air = prime_mover_code.isin(["CE"])
    return storage_pm & (~compressed_air | energy_source_code.isin(["MWH"]))


def add_plant_entity(df: pd.DataFrame) -> pd.DataFrame:
    """Adds timezone and geographical information to input data frame.

    Args:
        df (pd.DataFrame): table with a 'plant_id_eia' column.

    Returns:
        pd.DataFrame: original data frame with additional 'timezone', 'lat', 'lon',
            'state', 'county', 'city', 'zip_code' and 'street_address' columns
    """
    eia860_info = [
        "latitude",
        "longitude",
        "state",
        "county",
        "city",
        "plant_name_eia",
    ]
    plants_entity = load_data.load_pudl_table(
        "core_eia__entity_plants",
        columns=["plant_id_eia", "timezone"] + eia860_info,
    )
    plants_entity_from_eia860 = load_data.load_raw_eia860_plant_geographical_info(
        max(latest_validated_year, current_early_release_year)
    )
    complete_plants_entity = plants_entity.merge(
        plants_entity_from_eia860,
        how="left",
        on=["plant_id_eia"],
        validate="1:1",
        suffixes=["", "_eia"],
    )

    for c in eia860_info:
        # Handle NAs
        if complete_plants_entity[c].isna().sum() > 0:
            complete_plants_entity[c] = complete_plants_entity[c].fillna(
                complete_plants_entity[f"{c}_eia"]
            )
        # Handle positive longitude
        if c == "longitude" and (complete_plants_entity[c] > 0).any():
            # Replace if EIA-860 longitude is negative, otherwise flip the sign.
            for i in complete_plants_entity[complete_plants_entity[c] > 0].index:
                lat_eia = complete_plants_entity.loc[i, "latitude_eia"]
                lon_eia = complete_plants_entity.loc[i, "longitude_eia"]
                if lon_eia < 0:
                    complete_plants_entity.loc[i, "latitude"] = lat_eia
                    complete_plants_entity.loc[i, "longitude"] = lon_eia
                # Otherwise flip the sign of longitude and keep PUDL latitude
                else:
                    complete_plants_entity.loc[
                        i, "longitude"
                    ] = -complete_plants_entity.loc[i, "longitude"]
                # Get new timezone
                complete_plants_entity.loc[i, "timezone"] = tf.timezone_at(
                    lng=complete_plants_entity.loc[i, "longitude"],
                    lat=complete_plants_entity.loc[i, "latitude"],
                )

    # Clean data frame
    complete_plants_entity = complete_plants_entity.drop(
        columns=[f"{c}_eia" for c in eia860_info]
    )

    df = df.merge(
        complete_plants_entity, how="left", on=["plant_id_eia"], validate="m:1"
    )

    return df


def add_missing_location(df: pd.DataFrame) -> pd.DataFrame:
    """Add missing latitude, longitude, state, county and city when possible.

    Args:
        df (pd.DataFrame): table with 'latitude', 'longitude', 'state', 'county' and
            'city' columns

    Returns:
        pd.DataFrame: original data frame with missing 'latitude', 'longitude',
            'state', 'county' and 'city' filled out when possible.
    """
    # Puerto Rico has no incorporated cities. Its municipios, which EIA and the Census
    # Bureau report as the county, are its local governments, so use these as the city.
    is_puerto_rico = df["state"] == "PR"
    df.loc[is_puerto_rico, "city"] = df.loc[is_puerto_rico, "city"].fillna(
        df.loc[is_puerto_rico, "county"]
    )

    # get lat/lon
    missing_coord = df[df["longitude"].isna() | df["latitude"].isna()]
    if len(missing_coord) > 0:
        # only get coordinates when state, county and city are available
        for i in missing_coord.index:
            state = df.loc[i, "state"]
            county = df.loc[i, "county"]
            city = df.loc[i, "city"]

            lat, lon = get_coordinates_of_location(state, county, city)
            df.loc[i, "latitude"] = lat
            df.loc[i, "longitude"] = lon

    # get missing state, county and city from coordinates
    missing_location = df[df["state"].isna() | df["county"].isna() | df["city"].isna()]
    if len(missing_location) > 0:
        for i in missing_location.index:
            if df.loc[i, ["latitude", "longitude"]].isna().sum() == 0:
                state, county, city = search_location_from_coordinates(
                    df.loc[i, "latitude"],
                    df.loc[i, "longitude"],
                )
                if pd.isna(df.loc[i, "state"]):
                    df.loc[i, "state"] = state
                if pd.isna(df.loc[i, "county"]):
                    df.loc[i, "county"] = county
                if pd.isna(df.loc[i, "city"]):
                    df.loc[i, "city"] = city

    # For Puerto Rico, if any counties have been filled by the geocoder, attempt to
    # fill any missing cities again
    df.loc[is_puerto_rico, "city"] = df.loc[is_puerto_rico, "city"].fillna(
        df.loc[is_puerto_rico, "county"]
    )

    return df


def search_location_from_coordinates(latitude: float, longitude: float) -> tuple[str]:
    """Get state, county, city at latitude/longitude using the Census Bureau geocoder.

    Example:
        >>> latitude = 33.458665
        >>> longitude = -87.35682
        >>> geographies = requests.get(
        ...     CENSUS_GEOCODER_COORDINATES_URL,
        ...     params={
        ...         "x": longitude,
        ...         "y": latitude,
        ...         "benchmark": "Public_AR_Current",
        ...         "vintage": "Current_Current",
        ...         "format": "json",
        ...     },
        ... ).json()["result"]["geographies"]
        >>> geographies["States"][0]["STUSAB"]
        'AL'
        >>> geographies["Counties"][0]["BASENAME"]
        'Tuscaloosa'

    Args:
        latitude (float): latitude of the location.
        longitude (float): longitude of the location.

    Returns:
        tuple[str]: state, county and city of the location.
    """

    # try to look up the geographies. This often fails when contacting the server, so
    # retry once. If it fails on the retry, return no value
    for i in range(0, 2):
        try:
            response = requests.get(
                CENSUS_GEOCODER_COORDINATES_URL,
                params={
                    "x": longitude,
                    "y": latitude,
                    "benchmark": "Public_AR_Current",
                    "vintage": "Current_Current",
                    "format": "json",
                },
                timeout=10,
            )
            response.raise_for_status()
            geographies = response.json()["result"]["geographies"]
            break
        except requests.exceptions.RequestException as error:
            if i < 1:
                logger.warning(f"{error} for reverse coordinate lookup")
                continue
            else:
                logger.warning(f"{error} for reverse coordinate lookup, returning NA")
                return pd.NA, pd.NA, pd.NA

    # coordinates outside the US return an empty "geographies" dict
    if not geographies.get("States"):
        return pd.NA, pd.NA, pd.NA

    state = geographies["States"][0]["STUSAB"]
    county = (
        geographies["Counties"][0]["BASENAME"] if geographies.get("Counties") else pd.NA
    )
    city = (
        geographies["Incorporated Places"][0]["BASENAME"]
        if geographies.get("Incorporated Places")
        else pd.NA
    )
    return state, county, city


def get_coordinates_of_location(state: str, county: str, city: str) -> tuple[float]:
    """Use state, county and city information to get coordinates.

    Example:
            >>> location = geolocator.geocode("Bucks, Mobile county, AL").raw
            >>> location
            {'place_id': 379392554, 'licence': 'Data © OpenStreetMap contributors,
            ODbL 1.0. http://osm.org/copyright', 'osm_type': 'relation',
            'osm_id': 17019769, 'lat': '31.01630685', 'lon': '-88.02448016014876',
            'class': 'boundary', 'type': 'census', 'place_rank': 25,
            'importance': 0.4106648553911631, 'addresstype': 'census', 'name': 'Bucks',
            'display_name': 'Bucks, Mobile County, Alabama, United States',
            'boundingbox': ['31.0072629', '31.0244919', '-88.0286929', '-88.0198599']}

        Args:
            state (str): state of the location.
            county (str): county of the location.
            city (str): city of the location.


        Returns:
            tuple[float]: the latitude and longitude.
    """
    if pd.isna(state):
        return np.NaN, np.NaN
    if pd.isna(city) | (city == "unsited"):
        if not (pd.isna(county) | (county == "NOT IN FILE")):
            query = f"{county} county, {state}, USA"
        else:
            query = f"{state}, USA"
    else:
        query = f"{city}, {state}, USA"

    try:
        location = geolocator.geocode(query, country_codes="us")
        if location is None:
            logger.warning(f"No location returned for {query}")
            return np.NaN, np.NaN
        else:
            return float(location.raw["lat"]), float(location.raw["lon"])
    except ReadTimeoutError:
        logger.warning(f"ReadTimeoutError for {query}")
        return np.NaN, np.NaN
    except GeocoderUnavailable:
        logger.warning(f"GeocoderUnavailable for {query}")
        return np.NaN, np.NaN


def add_subplant_ids_to_df(
    df: pd.DataFrame,
    year: int,
    plant_part_to_map: str,
    how_merge: str,
    validate_merge: str,
) -> pd.DataFrame:
    """Helper function for adding subplant_id's to a dataframe based on the `plant_part_to_map`.

    Validates that all rows have non-missing subplant_id's assigned.

    Args:
        df (pd.DataFrame): Dataframe to add subplant_id's to
        year (int): the data year
        plant_part_to_map (str): one of the plant parts in the subplant crosswalk that
            exists in df to use to map the subplant ids. Acceptable options include:
            "generator_id", "boiler_id", or "emissions_unit_id_epa"
        how_merge (str): used for `how=` argument of pd.merge(): e.g. "left", "right",
            "inner", "outer"
        validate_merge (str): used for `validate=` argument of pd.merge(): eg. "1:1",
            "1:m","m:1","m:m". Depends on the merge key specified in plant_part_to_map
            and the structure of `df`

    Returns:
        pd.DataFrame: df with subplant_id column added
    """
    # add subplant id, dropping duplicate entries for the relevant plant part
    subplant_crosswalk = (
        pd.read_csv(
            outputs_folder(f"{year}/subplant_crosswalk_{year}.csv.zip"),
            dtype=get_dtypes(),
        )[["plant_id_eia", plant_part_to_map, "subplant_id"]]
        .drop_duplicates()
        .dropna(subset=plant_part_to_map)
    )
    df = df.merge(
        subplant_crosswalk,
        how=how_merge,
        on=["plant_id_eia", plant_part_to_map],
        validate=validate_merge,
    )
    test_for_missing_subplant_id(df, plant_part_to_map)

    return df


def test_for_missing_subplant_id(df, plant_part):
    """Checks if any records are missing a `subplant_id`.

    Moved this from validation since it is only used by the above function in helpers,
    to avoid circular import issues
    """
    logger.info("Checking that all data has an associated `subplant_id`...  ")
    missing_subplant_test = df[df["subplant_id"].isna()]
    if not missing_subplant_test.empty:
        logger.warning(
            f"There are {len(missing_subplant_test)} records for {len(missing_subplant_test[['plant_id_eia']].drop_duplicates())} plants without a subplant ID"
        )
        missing_subplants = missing_subplant_test[
            ["plant_id_eia", plant_part, "subplant_id"]
            + [
                col
                for col in missing_subplant_test.columns
                if col
                in [
                    "net_generation_mwh",
                    "gross_generation_mwh",
                    "fuel_consumed_mmbtu",
                    "capacity_mw",
                ]
            ]
        ].drop_duplicates()
        if len(missing_subplants) > 200:
            missing_subplants = pd.concat(
                [missing_subplants.head(100), missing_subplants.tail(100)], axis=0
            )
        logger.warning("\n" + missing_subplants.to_string())
    else:
        logger.info("OK")
    return missing_subplant_test


def calculate_subplant_nameplate_capacity(year: int) -> pd.DataFrame:
    """Calculates the total nameplate capacity of each subplant.

    The primary prime mover of each subplant is available in the
    `subplant_primary_prime_mover_code` column of the primary fuel table.

    Args:
        year (int): the data year.

    Returns:
        pd.DataFrame: table with the total `capacity_mw` of each subplant.
    """
    # load generator data
    gen_capacity = load_data.load_pudl_table(
        "core_eia860__scd_generators",
        year,
        columns=[
            "plant_id_eia",
            "generator_id",
            "capacity_mw",
            "operational_status_code",
        ],
    )

    # add subplant ids to the generator data
    logger.info("Adding subplant_id to gen_capacity")
    gen_capacity = add_subplant_ids_to_df(
        gen_capacity,
        year,
        plant_part_to_map="generator_id",
        how_merge="inner",
        validate_merge="1:1",
    )
    subplant_capacity = (
        gen_capacity.groupby(["plant_id_eia", "subplant_id"])["capacity_mw"]
        .sum()
        .reset_index()
    )

    return subplant_capacity


def create_subplant_attributes_table(
    monthly_subplant_data: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
    path_prefix: str,
):
    """Writes a "subplant_attributes" table to the results/plant_data folder that
    contains subplant-specific attributes including the primary fuel, fuel category,
    nameplate capacity, primary prime mover, and storage attributes (for storage
    subplants) for each subplant in monthly_subplant_data.

    Args:
        monthly_subplant_data (pd.DataFrame): Used to determine the full set of
            subplants in the data
        plant_attributes (pd.DataFrame): Used for assigning fleet
        primary_fuel_table (pd.DataFrame): used for assigning fleet
        year (int): the data year
        path_prefix (str): used for exporting data
    """
    # create subplant attributes

    # get list of unique subplants
    subplant_attributes = monthly_subplant_data[
        ["plant_id_eia", "subplant_id"]
    ].drop_duplicates()

    # assign fleet to each subplant
    subplant_attributes = assign_fleet_to_subplant_data(
        subplant_attributes,
        plant_attributes,
        primary_fuel_table,
        year,
        drop_primary_fuel_col=False,
    )
    subplant_attributes = subplant_attributes.drop(columns="ba_code")

    # add the storage category (standalone, co-located, or hybrid) of storage subplants,
    # the method used to assign it, and any other plants that the storage is co-located
    # with
    subplant_attributes = subplant_attributes.merge(
        primary_fuel_table.copy()[
            [
                "plant_id_eia",
                "subplant_id",
                "subplant_storage_category",
                "subplant_storage_category_method",
                "co_located_plant_ids",
            ]
        ]
        .dropna(subset="subplant_storage_category")
        .drop_duplicates(),
        how="left",
        on=["plant_id_eia", "subplant_id"],
        validate="1:1",
    )

    # add subplant capacity and primary fuel
    subplant_capacity = calculate_subplant_nameplate_capacity(year)

    subplant_attributes = subplant_attributes.merge(
        subplant_capacity, how="left", on=["plant_id_eia", "subplant_id"]
    )

    subplant_attributes.to_csv(
        results_folder(f"{path_prefix}plant_data/subplant_attributes.csv"),
        index=False,
    )


def create_local_year_timestamps(year: int, timezone: str) -> pd.DataFrame:
    """Creates a complete hourly timeseries for a single local year in a given timezone.

    Builds an hourly datetime_local range from Jan 1 to Dec 31 of `year` in `timezone`,
    then converts it to the corresponding UTC timestamps and local calendar month. This
    represents what "a complete year" means for data reported on that timezone's local
    calendar, as distinct from a complete UTC calendar year.

    Args:
        year (int): the year to create a complete local timeseries for.
        timezone (str): a timezone name (e.g. "America/New_York") to localize the
            timeseries to.

    Returns:
        pd.DataFrame: a dataframe with one row per local hour of `year`, containing
            "datetime_utc" and "report_date" (the local calendar month) columns.
    """
    timezone_df = pd.DataFrame(
        data=pd.date_range(
            start=f"{year}-01-01 00:00:00",
            end=f"{year}-12-31 23:00:00",
            freq="h",
            tz=timezone,
            name="datetime_local",
        )
    )
    timezone_df["datetime_utc"] = timezone_df["datetime_local"].dt.tz_convert("UTC")
    timezone_df["report_date"] = (
        timezone_df["datetime_local"]
        .dt.tz_localize(None)
        .dt.to_period("M")
        .dt.to_timestamp()
    )
    timezone_df = timezone_df.drop(columns=["datetime_local"])

    return timezone_df


def add_local_timezone_offset(
    df: pd.DataFrame, year: int, timezone_col: str = "timezone"
) -> pd.DataFrame:
    """Adds a "local_timezone_offset" column based on each row's standard-time UTC
    offset for `year`.

    Two timezone names produce the exact same set of UTC hours for a full local
    year whenever they share the same standard-time (January) UTC offset,
    regardless of whether either observes daylight saving time or on what dates:
    a local year always starts and ends in standard time (DST is a summer-only
    phenomenon in North America), so a full year's span is unaffected by
    whatever happens to the clock in between. This is the same reasoning PUDL
    uses to convert CEMS timestamps to UTC (see
    pudl.transform.epacems._load_plant_utc_offset).

    Using this offset as a merge key collapses a legacy alias (e.g.
    ba_reference.csv's "US/Central") and its canonical IANA name (e.g.
    "America/Chicago", used in core_eia__entity_plants) onto the same value,
    while still correctly keeping timezones with genuinely different standard
    offsets distinct -- without needing every caller to agree on a single
    spelling of a given physical timezone.

    Args:
        df (pd.DataFrame): dataframe with a column of timezone name strings.
        year (int): the year to compute standard-time offsets for.
        timezone_col (str): name of the column containing timezone name strings.
            Defaults to "timezone".

    Returns:
        pd.DataFrame: `df` with a new "local_timezone_offset" column (a pandas
            Timedelta) added.
    """
    offsets = {
        timezone: pd.Timestamp(year, 1, 1, tz=timezone).utcoffset()
        for timezone in pd.unique(df[timezone_col].dropna())
    }
    df = df.copy()
    df["local_timezone_offset"] = df[timezone_col].map(offsets)
    return df
