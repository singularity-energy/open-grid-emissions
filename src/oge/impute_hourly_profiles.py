import gc
import pandas as pd
import numpy as np

# import open-grid-emissions modules
from oge.column_checks import (
    apply_dtypes,
    DATA_COLUMNS,
    HG_DATA_COLUMNS,
    STORAGE_DATA_COLUMNS,
)
from oge.constants import EIA930_INTEGRATED_STORAGE_CATEGORIES
import oge.load_data as load_data
from oge.filepaths import reference_table_folder
import oge.validation as validation
import oge.output_data as output_data
from oge.logging_util import get_logger
from oge.helpers import (
    add_local_timezone_offset,
    assign_fleet_to_subplant_data,
    create_local_year_timestamps,
    fill_hg_without_fuel,
    flag_missing_hg,
    remove_incomplete_hg,
)
from oge.data_cleaning import complete_hourly_timeseries
from oge.eia930 import (
    assign_expanded_category_after_cutover,
    assign_local_time_and_category_to_eia930_data,
)

logger = get_logger(__name__)

# the hourly discharging and charging profiles of energy storage, which are blank for
# other fuels
STORAGE_PROFILE_COLUMNS = ["storage_discharge_profile", "storage_charge_profile"]

# the monthly charging and discharging that energy storage is shaped with, in the same
# order as `STORAGE_DATA_COLUMNS`. Shaping fills in the discharge of pumped storage with
# natural inflow (see `add_storage_data_to_monthly_eia_data`) and adjusts the volumes to
# keep the net generation (see `calculate_storage_volumes_for_shaping`), so these are
# kept separate from the reported `STORAGE_DATA_COLUMNS`, which are output as reported
STORAGE_SHAPING_COLUMNS = [f"{column}_for_shaping" for column in STORAGE_DATA_COLUMNS]

# the categories whose profiles are used to shape energy storage (see
# assign_storage_shaping_category)
STORAGE_SHAPING_CATEGORIES = [
    "battery_storage",
    "pumped_storage",
    "solar_w_integrated_battery_storage",
    "wind_w_integrated_battery_storage",
]

# the keys of the hourly storage series
STORAGE_SERIES_KEYS = [
    "ba_code",
    "fuel_category",
    "datetime_utc",
    "datetime_local",
    "report_date",
]


def calculate_hourly_profiles(
    cems: pd.DataFrame,
    partial_cems_subplant: pd.DataFrame,
    partial_cems_plant: pd.DataFrame,
    eia930_data: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    monthly_eia_data_to_shape: pd.DataFrame,
    year: int,
    transmission_only: bool = False,
    ba_column_name: str = "ba_code",
    cutover_dates: pd.DataFrame | None = None,
    storage_profiles: pd.DataFrame | None = None,
    other_storage_months: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Coordinating function for calculating the hourly residual profiles that will be
    used to shape monthly EIA data.

    First, we calculate residual profiles by subtracting known, hourly CEMS data from
    the hourly EIA-930, fleet-level profiles.

    Where these residual profiles cannot be calculated, we then estimate the profiles in
    impute_missing_hourly_profiles, either by using regional wind and solar profiles, or
    assuming flat generation for certain resources.

    Next, we add the average hourly profile of all subplants in a fleet that report CEMS
    data.

    Finally, of the various profile options created, we select the best available
    profile based on a hierarchy. The available profile types to select from include:
        - "residual_profile"
        - "shifted_residual_profile"
        - "eia930_profile"
        - "cems_profile"
        - "DIBA_average"
        - "national_average"
        - "assumed_flat"

    Args:
        cems (pd.DataFrame): Hourly, unit- or subplant-level CEMS data
        partial_cems_subplant (pd.DataFrame): Hourly data for partial-CEMS subplants
        partial_cems_plant (pd.DataFrame): Hourly data for partial-CEMS plants
        eia930_data (pd.DataFrame): Hourly EIA-930 net generation data for each fleet
        plant_attributes (pd.DataFrame): table of plant-level static attributes
        monthly_eia_data_to_shape (pd.DataFrame): Monthly, subplant-level EIA data for
            subplants that only report to EIA-923
        year (int): The data year
        transmission_only (bool, optional): Whether or not to only consider subplants
            that are connected to the transmission grid when calculating residual
            profiles. Defaults to False.
        ba_column_name (str, optional): Whether to use "ba_code" or "ba_code_physical"
            to define fleet composition. Defaults to "ba_code".
        cutover_dates (pd.DataFrame | None, optional): when each BA started to report
            each new EIA-930 energy source, as returned by
            `eia930.calculate_energy_source_cutover_dates`. CEMS subplants in those
            categories are subtracted from the new energy source in the months after
            the cutover. Defaults to None, for no cutovers.
        storage_profiles (pd.DataFrame | None, optional): hourly discharging and
            charging profiles of storage, from `calculate_storage_profiles`,
            added to the profiles of the other fleets. The EIA-930 storage categories
            are not used as residual profiles. Defaults to None, for no storage
            profiles.
        other_storage_months (pd.DataFrame | None, optional): the BA-months whose
            EIA-930 "other" category is used for battery storage, from
            `calculate_storage_profiles`. The fleets shaped with "other" get an
            imputed profile in these months instead. Defaults to None.

    Returns:
        pd.DataFrame: dataframe of hourly profiles (in MW) for each fleet. The table
            includes a profile for each method, as well as a selected best "profile".
            Profiles must still be converted to a percent of the monthly total using
            convert_profile_to_percent()
    """
    eia930_data = remove_storage_from_eia930_data(eia930_data, other_storage_months)
    residual_profiles = calculate_residual(
        cems,
        partial_cems_subplant,
        partial_cems_plant,
        eia930_data,
        plant_attributes,
        primary_fuel_table,
        year,
        transmission_only=transmission_only,
        ba_column_name=ba_column_name,
        cutover_dates=cutover_dates,
    )

    # add backstop profiles where residuals were not available
    hourly_profiles = impute_missing_hourly_profiles(
        monthly_eia_data_to_shape,
        residual_profiles,
        plant_attributes,
        primary_fuel_table,
        year,
    )
    hourly_profiles = add_cems_backstop_profile(
        hourly_profiles, cems, plant_attributes, primary_fuel_table, year
    )

    # if there are any months that have incomplete cems data, replace the cems profile with na
    incomplete_cems = hourly_profiles.loc[
        hourly_profiles["cems_profile"].isna(),
        ["ba_code", "fuel_category", "report_date"],
    ].drop_duplicates()
    hourly_profiles = hourly_profiles.merge(
        incomplete_cems,
        how="outer",
        on=["ba_code", "fuel_category", "report_date"],
        indicator="source",
        validate="m:1",
    )
    hourly_profiles.loc[(hourly_profiles["source"] == "both"), "cems_profile"] = np.NaN
    hourly_profiles.drop(columns="source", inplace=True)

    hourly_profiles = select_best_available_profile(hourly_profiles)
    if storage_profiles is not None:
        hourly_profiles = pd.concat(
            [hourly_profiles, storage_profiles], axis=0, ignore_index=True, copy=False
        )

    # round the data to the nearest tenth
    hourly_profiles["profile"] = hourly_profiles["profile"].round(1)

    # add a flat profile for negative generation
    hourly_profiles["flat_profile"] = 1.0

    logger.info(
        "Summary of methods used to estimate missing hourly profiles (count of ba-months):"
    )
    summary_table = (
        hourly_profiles[["ba_code", "fuel_category", "report_date", "profile_method"]]
        .drop_duplicates()
        .drop(columns=["ba_code"])
        .pivot_table(index="fuel_category", columns="profile_method", aggfunc="count")
        .fillna(0)
        .astype(int)
        .droplevel(level=0, axis=1)
    )

    # Format outputs
    profile_methods = [
        "residual_profile",
        "shifted_residual_profile",
        "eia930_profile",
        "cems_profile",
        "DIBA_average",
        "national_average",
        "assumed_flat",
    ]
    # Add default value of zero: let users know this method exists but was not used
    for pm in profile_methods:
        if pm not in summary_table.columns:
            summary_table[pm] = 0
    # re-order columns
    summary_table = summary_table.loc[
        :,
        profile_methods,
    ]
    logger.info("\n" + summary_table.to_string())

    return hourly_profiles


def remove_storage_from_eia930_data(
    eia930_data: pd.DataFrame, other_storage_months: pd.DataFrame | None = None
) -> pd.DataFrame:
    """Removes the EIA-930 data used for storage from the data used for residual
    profiles.

    Storage is shaped with its own discharging and charging profiles (see
    `calculate_storage_profiles`), so the EIA-930 storage categories aren't residual
    profiles. In BA-months whose "other" category is used for battery storage, "other"
    is removed too, so that the fleets that would be shaped with it get an imputed
    profile instead, and the same series doesn't shape both.

    Args:
        eia930_data (pd.DataFrame): EIA-930 generation from
            `eia930.prepare_eia930_for_shaping`.
        other_storage_months (pd.DataFrame | None, optional): "ba_code" and
            "report_date" of the BA-months whose "other" is used for battery storage.
            Defaults to None.

    Returns:
        pd.DataFrame: `eia930_data` without those categories and months.
    """
    eia930_data = eia930_data[
        ~eia930_data["fuel_category_eia930"].isin(
            STORAGE_SHAPING_CATEGORIES + ["other_energy_storage"]
        )
    ]
    if other_storage_months is None or len(other_storage_months) == 0:
        return eia930_data
    eia930_data = eia930_data.merge(
        other_storage_months.assign(fuel_category_eia930="other"),
        how="left",
        on=["ba_code", "fuel_category_eia930", "report_date"],
        validate="m:1",
        indicator="is_storage_month",
    )
    return eia930_data[eia930_data["is_storage_month"] == "left_only"].drop(
        columns="is_storage_month"
    )


def select_best_available_profile(hourly_profiles: pd.DataFrame) -> pd.DataFrame:
    """Selects the best available hourly profile from the options available.
    The order of preference is:
        1. If the residual profile does not have a negative total for a month, use that
        2. If the eia930 profile doesn't have missing data, use that next
        3. If there are at least 3 CEMS plants available, use the combined CEMS profile
        4. Use the imputed profile

    We could create two different profiles - one for positive and one for negative values

    Args:
        hourly_profiles (pd.DataFrame): dataframe of hourly profiles

    Returns:
        pd.DataFrame: hourly_profiles with a new "profile" column added
    """

    # create a filtered version of the residual profile, removing months where the
    # residual contains negative values
    residual_filter = (
        hourly_profiles.groupby(["ba_code", "fuel_category", "report_date"])[
            "residual_profile"
        ]
        .min()
        .reset_index()
    )
    residual_filter = residual_filter[residual_filter["residual_profile"] < 0]

    hourly_profiles = hourly_profiles.merge(
        residual_filter[["ba_code", "fuel_category", "report_date"]],
        how="outer",
        on=["ba_code", "fuel_category", "report_date"],
        indicator="negative_filter",
        validate="m:1",
    )
    hourly_profiles["residual_profile_filtered"] = hourly_profiles["residual_profile"]
    hourly_profiles.loc[
        hourly_profiles["negative_filter"] == "both", "residual_profile_filtered"
    ] = np.NaN
    hourly_profiles.drop(columns=["negative_filter"], inplace=True)

    # implement a filter on the shifted residual profile so that we don't use it if
    # greater than the eia930 data
    shifted_filter = (
        hourly_profiles.groupby(["ba_code", "fuel_category", "report_date"])
        .sum(numeric_only=True)
        .reset_index()
    )
    shifted_filter = shifted_filter.loc[
        shifted_filter["shifted_residual_profile"] > shifted_filter["eia930_profile"],
        ["ba_code", "fuel_category", "report_date"],
    ]

    hourly_profiles = hourly_profiles.merge(
        shifted_filter,
        how="outer",
        on=["ba_code", "fuel_category", "report_date"],
        indicator="shifted_filter",
        validate="m:1",
    )
    # create a new filtered column, replacing filtered values with nan
    hourly_profiles["shifted_residual_profile_filtered"] = hourly_profiles[
        "shifted_residual_profile"
    ]
    hourly_profiles.loc[
        hourly_profiles["shifted_filter"] == "both", "shifted_residual_profile_filtered"
    ] = np.NaN
    hourly_profiles.drop(columns=["shifted_filter"], inplace=True)

    # pick the profile

    hourly_profiles["profile"] = np.NaN
    hourly_profiles["profile_method"] = pd.NA
    # specify the profile as the best available data
    profile_hierarchy = [
        "residual_profile_filtered",
        "shifted_residual_profile_filtered",
        "eia930_profile",
        "cems_profile",
        "imputed_profile",
    ]
    for profile in profile_hierarchy:
        # fill in the name of the method
        hourly_profiles.loc[
            hourly_profiles["profile"].isna() & ~hourly_profiles[profile].isna(),
            "profile_method",
        ] = profile
        # fill missing values with non-missing values from the filtered profile data
        hourly_profiles["profile"] = hourly_profiles["profile"].fillna(
            hourly_profiles[profile]
        )

    # for imputed profiles, identify the specific imputation method
    hourly_profiles.loc[
        hourly_profiles["profile_method"] == "imputed_profile", "profile_method"
    ] = hourly_profiles.loc[
        hourly_profiles["profile_method"] == "imputed_profile", "imputation_method"
    ]
    # replace the filtered method names with the regular method name
    hourly_profiles["profile_method"] = hourly_profiles["profile_method"].replace(
        {
            "shifted_residual_profile_filtered": "shifted_residual_profile",
            "residual_profile_filtered": "residual_profile",
        }
    )
    hourly_profiles.drop(
        columns=[
            "imputation_method",
            "residual_profile_filtered",
            "shifted_residual_profile_filtered",
        ],
        inplace=True,
    )

    return hourly_profiles


def aggregate_cems_to_fleet_for_residual_calc(
    cems: pd.DataFrame,
    partial_cems_subplant: pd.DataFrame,
    partial_cems_plant: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
    datetime_col: str = "datetime_utc",
    ba_column_name: str = "ba_code",
    transmission_only: bool = False,
    cutover_dates: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Utility function for trying different BA aggregations in 930 and 923 data

    Args:
        cems (pd.DataFrame): Hourly, unit-level or subplant-level CEMS data
        partial_cems_subplant (pd.DataFrame): Hourly data for partial-subplant CEMS
            subplants
        partial_cems_plant (pd.DataFrame): Hourly data for partial-plant CEMS subplants
        plant_attributes (pd.DataFrame): table of plant-level static attributes
        year (int): The data year
        datetime_col (str, optional): Name of datetime column to use. Defaults to
            "datetime_utc".
        ba_column_name (str, optional): Whether to use "ba_code" or "ba_code_physical"
            to define fleet composition.. Defaults to "ba_code".
        transmission_only (bool, optional): Whether or not to only consider subplants
            that are connected to the transmission grid when calculating residual
            profiles. Defaults to False.
        cutover_dates (pd.DataFrame | None, optional): when each BA started to report
            each new EIA-930 energy source, as returned by
            `eia930.calculate_energy_source_cutover_dates`. In the months after a
            cutover, subplants in that category are aggregated with the new energy
            source instead of the original category. Defaults to None, for no
            cutovers.

    Raises:
        UserWarning: If a fuel category cannot be assigned to a CEMS subplant

    Returns:
        pd.DataFrame: dataframe of all hourly CEMS data aggregated to the fleet level
    """

    # add the partial cems data
    cems_agg = pd.concat(
        [cems, partial_cems_subplant, partial_cems_plant], axis=0, copy=False
    )
    validation.validate_unique_datetimes(
        year, cems_agg, "cems_for_residual", ["plant_id_eia", "subplant_id"]
    )

    # Assign CEMS-subplant level data to a fleet based on the subplant-specific,
    # capacity-based primary fuel, and using the EIA-930 fuel categories. This should
    # best match the way data is aggregated to fleet in 930.
    cems_agg = assign_fleet_to_subplant_data(
        subplant_data=cems_agg,
        plant_attributes_table=plant_attributes,
        primary_fuel_table=primary_fuel_table,
        year=year,
        ba_col=ba_column_name,
        primary_fuel_col="subplant_primary_fuel_from_capacity_mw",
        fuel_category_col="fuel_category_eia930",
        other_attribute_cols=["distribution_flag"],
    )

    # the expanded category of each subplant, used in the months after the BA switched
    # to reporting it in a new EIA-930 energy source (e.g. battery storage)
    cems_agg = cems_agg.merge(
        assign_fleet_to_subplant_data(
            subplant_data=cems_agg[["plant_id_eia", "subplant_id"]].drop_duplicates(),
            plant_attributes_table=plant_attributes,
            primary_fuel_table=primary_fuel_table,
            year=year,
            ba_col=ba_column_name,
            primary_fuel_col="subplant_primary_fuel_from_capacity_mw",
            fuel_category_col="fuel_category_eia930_expanded",
        )[["plant_id_eia", "subplant_id", "fuel_category_eia930_expanded"]],
        how="left",
        on=["plant_id_eia", "subplant_id"],
        validate="m:1",
    )

    if transmission_only:
        cems_agg = cems_agg[cems_agg["distribution_flag"] is False]

    cems_agg = (
        cems_agg.groupby(
            [
                ba_column_name,
                "fuel_category_eia930",
                "fuel_category_eia930_expanded",
                datetime_col,
            ],
            dropna=False,
        )["net_generation_mwh"]
        .sum()
        .reset_index()
    )
    # in the months after the BA switched to reporting a category in a new energy
    # source, the category's generation is subtracted from that energy source instead
    # of the original category. The months are the BA's local months, as in
    # `eia930.prepare_eia930_for_shaping`, which differ from a plant's local months in
    # the first and last hours of a month if the plant is in another timezone.
    if cutover_dates is not None and len(cutover_dates) > 0:
        cems_agg["report_date"] = calculate_ba_local_month(
            cems_agg, ba_column_name, datetime_col
        )
    cems_agg = assign_expanded_category_after_cutover(
        cems_agg.rename(columns={ba_column_name: "ba_code"}), cutover_dates
    ).rename(columns={"ba_code": ba_column_name})
    cems_agg = (
        cems_agg.groupby(
            [ba_column_name, "fuel_category_eia930", datetime_col], dropna=False
        )["net_generation_mwh"]
        .sum()
        .reset_index()
    )

    if ba_column_name == "ba_code_physical":
        cems_agg = cems_agg.rename(columns={"ba_code_physical": "ba_code"})

    # clean up the eia930 data before merging
    cems_agg = cems_agg.rename(columns={"fuel_category_eia930": "fuel_category"})

    # rename the net generation column to cems profile
    cems_agg = cems_agg.rename(columns={"net_generation_mwh": "cems_profile"})

    return cems_agg


def calculate_ba_local_month(
    data: pd.DataFrame, ba_column_name: str, datetime_col: str
) -> pd.Series:
    """Calculates the first day of the month of each hour in its BA's local time.

    Args:
        data (pd.DataFrame): data with a BA column and a UTC datetime column.
        ba_column_name (str): name of the BA column.
        datetime_col (str): name of the UTC datetime column.

    Returns:
        pd.Series: the first day of the BA-local month of each row (without a
            timezone), or NaT for rows without a BA.
    """
    report_date = pd.Series(pd.NaT, index=data.index, dtype="datetime64[ns]")
    for ba, rows in data.groupby(ba_column_name).groups.items():
        report_date[rows] = (
            data.loc[rows, datetime_col]
            .dt.tz_convert(load_data.ba_timezone(ba=ba, type="local"))
            .dt.tz_localize(None)
            .dt.to_period("M")
            .dt.to_timestamp()
        )
    return report_date


def aggregate_non_930_fuel_categories(cems, plant_attributes):
    # get a list of the fuel categories not in EIA-930
    fuel_categories_not_in_eia930 = list(
        set(plant_attributes.fuel_category.unique())
        - set(plant_attributes.fuel_category_eia930.unique())
    )

    # create a new dataframe with only these fuels grouped together
    cems_profiles_for_non_930_fuels = cems.loc[
        cems["fuel_category"].isin(fuel_categories_not_in_eia930),
        ["ba_code", "fuel_category", "datetime_utc", "net_generation_mwh"],
    ]
    cems_profiles_for_non_930_fuels = (
        cems_profiles_for_non_930_fuels.groupby(
            ["ba_code", "fuel_category", "datetime_utc"], dropna=False
        )
        .sum()
        .reset_index()
    )
    return cems_profiles_for_non_930_fuels


def calculate_residual(
    cems: pd.DataFrame,
    partial_cems_subplant: pd.DataFrame,
    partial_cems_plant: pd.DataFrame,
    eia930_data: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
    transmission_only: bool = False,
    ba_column_name: str = "ba_code",
    cutover_dates: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Creates a dataframe of residual hourly profiles for each fleet.

    NOTE: We do not return the CEMS profile used for the residual calculation. The back-
    stop CEMS value will be calculated in add_cems_backstop_profile()

    Args:
        cems (pd.DataFrame): Hourly, unit- or subplant-level CEMS data
        partial_cems_subplant (pd.DataFrame): Hourly data for partial-subplant CEMS
            subplants
        partial_cems_plant (pd.DataFrame): Hourly data for partial-plant CEMS subplants
        eia930_data (pd.DataFrame): Hourly EIA-930 net generation data for each fleet
        plant_attributes (pd.DataFrame): table of plant-level static attributes
        plant_attributes (pd.DataFrame): Static plant attributes table
        year (int): The data year
        transmission_only (bool, optional): Whether or not to only consider subplants
            that are connected to the transmission grid when calculating residual
            profiles. Defaults to False.
        ba_column_name (str, optional): Whether to use "ba_code" or "ba_code_physical"
            to define fleet composition. Defaults to "ba_code".
        cutover_dates (pd.DataFrame | None, optional): when each BA started to report
            each new EIA-930 energy source (see
            `aggregate_cems_to_fleet_for_residual_calc`). Defaults to None, for no
            cutovers.

    Returns:
        pd.DataFrame: Dataframe of hourly profiles, containing columns
    """

    cems_agg = aggregate_cems_to_fleet_for_residual_calc(
        cems,
        partial_cems_subplant,
        partial_cems_plant,
        plant_attributes,
        primary_fuel_table,
        year,
        "datetime_utc",
        ba_column_name,
        transmission_only,
        cutover_dates=cutover_dates,
    )

    # clean up the eia930 data before merging
    eia930_data = eia930_data.rename(
        columns={
            "fuel_category_eia930": "fuel_category",
            "net_generation_mwh_930": "eia930_profile",
        }
    )
    # only keep rows where local datetime is in the current year
    eia930_data = eia930_data[eia930_data["datetime_local"].str[:4].astype(int) == year]

    # combine the data from both sources together
    combined_data = eia930_data.merge(
        cems_agg,
        how="left",
        on=["ba_code", "fuel_category", "datetime_utc"],
        validate="1:1",
    )

    # if there is no cems data for a ba-fuel, and there is eia profile data replace
    # missing values with zero. This means that the profile will match the EIA profile
    combined_data.loc[~combined_data["eia930_profile"].isna(), "cems_profile"] = (
        combined_data.loc[
            ~combined_data["eia930_profile"].isna(), "cems_profile"
        ].fillna(0)
    )

    combined_data = calculate_scaled_residual(combined_data)
    combined_data = calculate_shifted_residual(combined_data)

    # calculate the residual
    combined_data["residual_profile"] = (
        combined_data["eia930_profile"] - combined_data["cems_profile"]
    )

    return combined_data[
        [
            "ba_code",
            "fuel_category",
            "datetime_utc",
            "datetime_local",
            "report_date",
            "eia930_profile",
            "residual_profile",
            "scaled_residual_profile",
            "shifted_residual_profile",
        ]
    ]


def calculate_scaled_residual(combined_data: pd.DataFrame) -> pd.DataFrame:
    """Scaling:
    If the residual is ever negative, we want to scale the cems net generation data to
    always be less than or equal to the 930 net generation.
    To do this, we'll try scaling the data as a percentage:
        1. For each hour, calculate the ratio between 930 NG and CEMS NG.
        2. For each BA-fuel, find the minimum ratio. If the minimum ratio is >= 1,
            it means that 930 is always greater than CEMS and doesn't need to be
            scaled. For any BA-fuels where the ratio is < 1, we will use this as a
            scaling factor to scale the CEMS data such that the scaled data is
            always <= the 930 data
        3. Multiply all hourly CEMS values by the scaling factor

    Args:
        combined_data (pd.DataFrame): dataframe containing combined CEMS and EIA-930
            data from previous steps

    Returns:
        pd.DataFrame: combined_data with an added "scaled_residual_profile" column
    """
    # Find scaling factor
    # only keep data where the cems data is greater than zero
    scaling_factors = combined_data[combined_data["cems_profile"] > 0].copy()
    # calculate the ratio of 930 net generation to cems net generation
    # if correct, ratio should be >=1
    scaling_factors["scaling_factor"] = (
        scaling_factors["eia930_profile"] / scaling_factors["cems_profile"]
    )
    # find the minimum ratio for each ba-fuel
    scaling_factors = (
        scaling_factors.groupby(
            ["ba_code", "fuel_category", "report_date"], dropna=False
        )["scaling_factor"]
        .min()
        .reset_index()
    )

    # only keep scaling factors < 1, which means the data needs to be scaled
    scaling_factors = scaling_factors[
        (scaling_factors["scaling_factor"] < 1)
        & (scaling_factors["scaling_factor"] > 0)
    ]

    # merge the scaling factor into the combined data
    # for any BA-fuels without a scaling factor, fill with 1 (scale to 100% of the origina data)
    combined_data = combined_data.merge(
        scaling_factors,
        how="left",
        on=["ba_code", "fuel_category", "report_date"],
        validate="m:1",
    )
    combined_data["scaling_factor"] = combined_data["scaling_factor"].fillna(1)

    # calculate the scaled cems data
    combined_data["cems_profile_scaled"] = (
        combined_data["cems_profile"] * combined_data["scaling_factor"]
    )

    # calculate the residual
    combined_data["scaled_residual_profile"] = (
        combined_data["eia930_profile"] - combined_data["cems_profile_scaled"]
    )

    return combined_data


def calculate_shifted_residual(combined_data):
    # Find scaling factor
    # only keep data where the cems data is greater than zero
    scaling_factors = combined_data[combined_data["cems_profile"] != 0].copy()
    # calculate the ratio of 930 net generation to cems net generation
    # if correct, ratio should be >=1
    scaling_factors["shift_factor"] = (
        scaling_factors["eia930_profile"] - scaling_factors["cems_profile"]
    )
    # find the minimum factor for each ba-fuel
    scaling_factors = (
        scaling_factors.groupby(
            ["ba_code", "fuel_category", "report_date"], dropna=False
        )["shift_factor"]
        .min()
        .reset_index()
    )

    # only keep scaling factors < 0, which means the data needs to be scaled
    scaling_factors = scaling_factors[scaling_factors["shift_factor"] < 0]

    # merge the scaling factor into the combined data
    # for any BA-fuels without a scaling factor, fill with 1 (scale to 100% of the origina data)
    combined_data = combined_data.merge(
        scaling_factors,
        how="left",
        on=["ba_code", "fuel_category", "report_date"],
        validate="m:1",
    )
    combined_data["shift_factor"] = combined_data["shift_factor"].fillna(0)

    # calculate the scaled cems data
    combined_data["cems_profile_shifted"] = (
        combined_data["cems_profile"] + combined_data["shift_factor"]
    )

    # calculate the residual
    combined_data["shifted_residual_profile"] = (
        combined_data["eia930_profile"] - combined_data["cems_profile_shifted"]
    )

    return combined_data


def create_flat_profile(report_date, ba, fuel):
    year = report_date.year

    df_temporary = pd.DataFrame(
        index=pd.date_range(
            start=f"{year - 1}-12-31 00:00:00",
            end=f"{year + 1}-01-01 23:00:00",
            freq="h",
            tz="UTC",
            name="datetime_utc",
        ),
        columns=["ba_code", "fuel_category"],
    ).reset_index()

    df_temporary["imputed_profile"] = 1.0
    df_temporary["datetime_local"] = ""
    df_temporary["datetime_local"] = (
        df_temporary["datetime_utc"]
        .dt.tz_convert(load_data.ba_timezone(ba=ba, type="local"))
        .astype(str)
    )
    # only keep data for which the local datetime is in the current year
    df_temporary = df_temporary[
        df_temporary["datetime_local"].str[:4].astype(int) == year
    ]

    # create a report date column
    df_temporary["report_date"] = df_temporary["datetime_local"].str[:7]
    df_temporary["report_date"] = pd.to_datetime(df_temporary["report_date"]).astype(
        "datetime64[s]"
    )

    # only keep the report dates that match
    df_temporary = df_temporary[df_temporary["report_date"] == report_date]

    df_temporary["ba_code"] = ba
    df_temporary["fuel_category"] = fuel

    return df_temporary


def impute_missing_hourly_profiles(
    monthly_eia_data_to_shape: pd.DataFrame,
    residual_profiles: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
) -> pd.DataFrame:
    """Identifies which hourly profiles are missing after calculating residual_profiles,
    and imputes profiles for wind and solar, as well as flat profiles for "baseload" gen


    Args:
        monthly_eia_data_to_shape (pd.DataFrame): used to identify the complete set of
            fleet-months for which we have data
        residual_profiles (pd.DataFrame): Calculated from calculate_residual(), the df
            we evaluate for missing fleet-months
        plant_attributes (pd.DataFrame): Used to assign fleet keys
        primary_fuel_table (pd.DataFrame): used to assign fleet keys
        year (int): the data year

    Raises:
        UserWarning: if hourly_profiles contains an unrecognized fuel category

    Returns:
        pd.DataFrame: new hourly_profiles dataframe that includes complete data for all
            fleet-months, including calculated residual profiles and imputed backstop
            profiles
    """

    # round the data to the nearest tenth
    # residual_profiles["profile"] = residual_profiles["profile"].round(1)

    missing_profiles = identify_missing_profiles(
        monthly_eia_data_to_shape,
        residual_profiles,
        plant_attributes,
        primary_fuel_table,
        year,
    )

    # load information about directly interconnected balancing authorities (DIBAs)
    # this will help us fill profiles using data from nearby BAs
    dibas = load_data.load_diba_data(year)

    # calculate the national-average wind/solar profile once for the whole year,
    # rather than recomputing it for every (ba, fuel, month) that needs it
    national_average_profiles = calculate_national_average_wind_solar_profiles(
        residual_profiles, year
    )

    # create an hourly datetime series in local time for each ba/fuel type
    hourly_profiles_to_add = []

    for index, row in missing_profiles.iterrows():
        ba = row["ba_code"]
        fuel = row["fuel_category"]
        report_date = row["report_date"]

        # for wind and solar, average the wind and solar generation profiles from
        # nearby interconnected BAs
        if fuel in ["wind", "solar"]:
            # get a list of diba located in the same region and located in the same time zone
            ba_dibas = list(
                dibas.loc[
                    (dibas["ba_code"] == ba)
                    & (dibas["ba_region"] == dibas["diba_region"])
                    & (dibas["timezone_local"] == dibas["timezone_local_diba"]),
                    "diba_code",
                ].unique()
            )
            if len(ba_dibas) > 0:
                df_temporary = average_diba_wind_solar_profiles(
                    residual_profiles,
                    ba,
                    fuel,
                    report_date,
                    ba_dibas,
                    national_average_profiles,
                    year,
                )
            # if there are no neighboring DIBAs, calculate a national average profile
            else:
                df_temporary = get_national_average_profile_for_fuel_month(
                    national_average_profiles, ba, fuel, report_date, year
                )

        # certain fuels we assume would be operated as baseload
        elif fuel in ["geothermal", "biomass", "waste", "nuclear"]:
            # assign a flat profile
            df_temporary = create_flat_profile(report_date, ba, fuel)
            df_temporary["imputation_method"] = "assumed_flat"

        # For now assume hydro is dispatched with a flat profile
        # TODO improve this assumption see: https://github.com/singularity-energy/open-grid-emissions/issues/37
        elif fuel in ["hydro"]:
            df_temporary = create_flat_profile(report_date, ba, fuel)
            df_temporary["imputation_method"] = "assumed_flat"
        # for any other fossil resources, use a flat profile
        # TODO: we need to improve this method
        # see: https://github.com/singularity-energy/open-grid-emissions/issues/96
        elif fuel in ["natural_gas", "coal", "petroleum"]:
            df_temporary = create_flat_profile(report_date, ba, fuel)
            df_temporary["imputation_method"] = "assumed_flat"
        elif fuel in ["other"]:
            # assign a flat profile
            df_temporary = create_flat_profile(report_date, ba, fuel)
            df_temporary["imputation_method"] = "assumed_flat"
        else:
            raise UserWarning(f"Fuel category {fuel} not recognized.")

        hourly_profiles_to_add.append(df_temporary)

    hourly_profiles_to_add = pd.concat(
        hourly_profiles_to_add, axis=0, ignore_index=True, copy=False
    )

    hourly_profiles = pd.concat(
        [residual_profiles, hourly_profiles_to_add], axis=0, copy=False
    )

    # convert to datetime64[s] format
    hourly_profiles["datetime_utc"] = (
        pd.to_datetime(hourly_profiles["datetime_utc"])
        .dt.tz_localize(None)
        .astype("datetime64[s]")
        .dt.tz_localize("UTC")
    )
    validation.validate_unique_datetimes(
        year, hourly_profiles, "hourly_profiles", ["ba_code", "fuel_category"]
    )

    return hourly_profiles


def identify_missing_profiles(
    monthly_eia_data_to_shape: pd.DataFrame,
    residual_profiles: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year,
) -> pd.DataFrame:
    """Identifies the fleet-months for which there is no profile data in residual_profiles

    Args:
        monthly_eia_data_to_shape (pd.DataFrame): used to determine the complete set of
            fleet-months for which we should have a profile.
        residual_profiles (pd.DataFrame): used to determine which profiles are available
        plant_attributes (pd.DataFrame): used to identify fleet keys
        primary_fuel_table (pd.DataFrame): used to identify fleet keys
        year (int): the data year

    Returns:
        pd.DataFrame: table with three columns (ba_code, fuel_category, report_date)
            that list the combinations of these keys for which a profile is missing in
            residual_profiles
    """
    # drop ba fuel months where the reported profile is all zeros
    MONTHLY_GROUP_COLUMNS = [
        "ba_code",
        "fuel_category",
        "report_date",
    ]

    # determine for which BA-fuels we are missing residual profiles
    available_profiles = residual_profiles[MONTHLY_GROUP_COLUMNS].drop_duplicates()
    # assign fleet to the subplant-level monthly data
    monthly_eia_data_to_shape = assign_fleet_to_subplant_data(
        monthly_eia_data_to_shape,
        plant_attributes,
        primary_fuel_table,
        year,
        ba_col="ba_code",
        primary_fuel_col="subplant_primary_fuel_from_capacity_mw",
        fuel_category_col="fuel_category",
    )
    # storage gets its own discharging and charging profiles (see
    # calculate_storage_profiles)
    ba_fuel_to_distribute = monthly_eia_data_to_shape.loc[
        monthly_eia_data_to_shape["fuel_category"] != "storage", MONTHLY_GROUP_COLUMNS
    ].drop_duplicates()
    missing_profiles = ba_fuel_to_distribute.merge(
        available_profiles,
        how="outer",
        on=MONTHLY_GROUP_COLUMNS,
        indicator="source",
        validate="1:1",
    )
    # identify ba fuel months where there is no data in the available residual profiles
    missing_profiles = missing_profiles[missing_profiles.source == "left_only"]
    missing_profiles.drop(columns="source", inplace=True)
    missing_profiles = missing_profiles.sort_values(by=MONTHLY_GROUP_COLUMNS)

    return missing_profiles


def average_diba_wind_solar_profiles(
    residual_profiles,
    ba,
    fuel,
    report_date,
    ba_dibas,
    national_average_profiles,
    year,
    validation_run=False,
):
    """Imputes a missing wind/solar profile for a BA-fuel-month by averaging the
    EIA-930 residual profile of its neighboring directly-interconnected BAs (DIBAs).

    Falls back to the precomputed national-average profile (see
    get_national_average_profile_for_fuel_month) when none of `ba_dibas` has usable
    data for this fuel-month, unless `validation_run` is set, in which case the
    fallback is skipped so that cross-validation only scores the DIBA method itself.

    Args:
        residual_profiles (pd.DataFrame): EIA-930 residual profiles for all BAs, with
            "ba_code", "fuel_category", "datetime_utc", "datetime_local",
            "report_date", and "eia930_profile" columns.
        ba (str): the BA code to impute a profile for.
        fuel (str): the fuel category to impute a profile for.
        report_date (pd.Timestamp): the month to impute a profile for.
        ba_dibas (list[str]): BA codes of `ba`'s directly-interconnected neighbors in
            the same region and timezone.
        national_average_profiles (pd.DataFrame): from
            calculate_national_average_wind_solar_profiles(), used for the
            no-DIBA-data fallback.
        year (int): the data year, used for the no-DIBA-data fallback.
        validation_run (bool, optional): if True, skip the national-average fallback
            even when no DIBA data is available, so cross-validation only scores the
            DIBA method itself. Defaults to False.

    Returns:
        pd.DataFrame: the imputed profile for `ba`/`fuel`/`report_date`, with
            "datetime_utc", "datetime_local", "report_date", "fuel_category",
            "imputed_profile", "ba_code", and "imputation_method" columns.
    """
    # calculate the average generation profile for the fuel in all neighboring DIBAs
    df_temporary = residual_profiles[
        (residual_profiles["ba_code"].isin(ba_dibas))
        & (residual_profiles["fuel_category"] == fuel)
        & (residual_profiles["report_date"] == report_date)
    ]
    if len(df_temporary) == 0 and not validation_run:
        # if this error is raised, we might have to implement an approach that uses average values for the wider region
        logger.warning(f"There is no {fuel} data in the DIBAs for {ba}: {ba_dibas}")
        df_temporary = get_national_average_profile_for_fuel_month(
            national_average_profiles, ba, fuel, report_date, year
        )
    else:
        df_temporary = (
            df_temporary.groupby(
                ["fuel_category", "datetime_utc", "datetime_local", "report_date"],
                dropna=False,
            )["eia930_profile"]
            .mean()
            .reset_index()
        )
        df_temporary["ba_code"] = ba
        df_temporary["imputation_method"] = "DIBA_average"
        df_temporary = df_temporary.rename(
            columns={"eia930_profile": "imputed_profile"}
        )

    return df_temporary


def calculate_national_average_wind_solar_profiles(
    residual_profiles: pd.DataFrame, year: int
) -> pd.DataFrame:
    """Calculates the national-average EIA-930 wind/solar profile for the whole year,
    once, for use by get_national_average_profile_for_fuel_month() as a last-resort
    imputation fallback when a ba has no usable residual profile of its own and no
    neighboring DIBA data either.

    Averages every ba's residual profile by local STANDARD time (each ba's own
    fixed, non-DST UTC offset) across the whole year in a single pass, rather than
    recomputing a fresh national average for every (ba, fuel, month) that happens to
    need one. Standard time has a fixed offset from UTC year-round, so unlike naive
    prevailing (DST-observing) local time, converting to and from it is always a
    simple, bijective shift -- with no DST ambiguous ("fall back") or nonexistent
    ("spring forward") hour to resolve, and no artificial one-hour jump in the shape
    of the profile itself for a month straddling a DST transition (wind/solar output
    tracks the sun, which does not observe DST). Computing this once for the whole
    year, rather than once per (ba, fuel, month), also avoids a subtler bug: slicing
    the national average by report_date -- itself a ba-relative tag, computed from
    each ba's own prevailing local time -- while averaging by a different
    (standard-time) offset let the same real hour get computed independently from
    two different report_dates' worth of national data, producing duplicate
    datetime_utc values downstream.

    Args:
        residual_profiles (pd.DataFrame): EIA-930 residual profiles for all BAs, with
            "ba_code", "fuel_category", "datetime_utc", and "eia930_profile" columns.
        year (int): the year to compute standard-time offsets for.

    Returns:
        pd.DataFrame: one row per (fuel_category, datetime_local_standard) actually
            reported nationally for wind or solar, with a "national_average_profile"
            column.
    """
    df_temporary = residual_profiles[
        residual_profiles["fuel_category"].isin(["wind", "solar"])
    ].copy()

    # convert each row's utc time to its own ba's local standard time (no DST)
    # before averaging by clock time, instead of each ba's naive prevailing local
    # time
    ba_offsets = add_local_timezone_offset(
        load_data.load_ba_reference()[["ba_code", "timezone_local"]],
        year,
        timezone_col="timezone_local",
    )[["ba_code", "local_timezone_offset"]]
    df_temporary = df_temporary.merge(
        ba_offsets, on="ba_code", how="left", validate="m:1"
    )
    df_temporary["datetime_local_standard"] = (
        df_temporary["datetime_utc"].dt.tz_localize(None)
        + df_temporary["local_timezone_offset"]
    )

    return (
        df_temporary.groupby(
            ["fuel_category", "datetime_local_standard"], dropna=False
        )["eia930_profile"]
        .mean()
        .reset_index()
        .rename(columns={"eia930_profile": "national_average_profile"})
    )


def get_national_average_profile_for_fuel_month(
    national_average_profiles, ba, fuel, report_date, year
):
    """Looks up `ba`'s imputed wind/solar profile for one month from the precomputed
    national-average profile (see calculate_national_average_wind_solar_profiles),
    for use when no neighboring DIBA has usable data.

    Localizes the fuel's national-average profile -- indexed by naive local
    standard time -- onto `ba`'s own timeline: recovering datetime_utc from
    standard time is a simple, bijective offset (no DST ambiguity to resolve), and
    converting that forward to `ba`'s own actual (DST-observing) local time is
    always well-defined, so `report_date` and `datetime_local` can be computed
    directly from it. The result is joined against `ba`'s own complete local year
    so that a true gap at the very start/end of the year (where no adjacent-year
    national data exists, since residual_profiles only ever holds a single year) is
    filled from the nearest available hour, bounded to a small window so a genuine
    gap elsewhere in the year stays missing instead of being silently smoothed
    over -- then the result is filtered down to the requested month.

    Args:
        national_average_profiles (pd.DataFrame): from
            calculate_national_average_wind_solar_profiles(), with "fuel_category",
            "datetime_local_standard", and "national_average_profile" columns.
        ba (str): the BA code to impute a profile for.
        fuel (str): the fuel category to impute a profile for.
        report_date (pd.Timestamp): the month to impute a profile for.
        year (int): the data year.

    Returns:
        pd.DataFrame: the imputed national-average profile for `ba`/`fuel`/
            `report_date`, with "datetime_utc", "datetime_local", "report_date",
            "fuel_category", "imputed_profile", "ba_code", and "imputation_method"
            columns.
    """
    # widest number of hours ba's own local year could plausibly need to borrow
    # from an adjacent calendar year at the true start/end-of-year edge, since
    # residual_profiles only ever holds a single year of national data
    edge_window_hours = 4

    # ba's own fixed, non-DST offset -- the same quantity used to build
    # national_average_profiles's "datetime_local_standard" axis, so subtracting it
    # is a plain, bijective inverse (see calculate_national_average_wind_solar_
    # profiles for why this is safe, unlike prevailing local time)
    local_tz = load_data.ba_timezone(ba, "local")
    ba_offset = pd.Timestamp(year, 1, 1, tz=local_tz).utcoffset()

    df_temporary = national_average_profiles[
        national_average_profiles["fuel_category"] == fuel
    ].copy()
    df_temporary["datetime_utc"] = (
        df_temporary["datetime_local_standard"] - ba_offset
    ).dt.tz_localize("UTC")

    # join onto ba's own complete local year (every hour of `year` in ba's own
    # prevailing calendar) so that any hour missing from the national average --
    # only expected at the true start/end of the year, where residual_profiles has
    # no adjacent-year data to draw from -- shows up as a row with a NaN profile
    # rather than simply being absent
    reassembled = (
        create_local_year_timestamps(year, local_tz)
        .merge(
            df_temporary[["datetime_utc", "national_average_profile"]],
            how="left",
            on="datetime_utc",
            validate="1:1",
        )
        .sort_values("datetime_utc")
        .reset_index(drop=True)
    )

    # fill only missing hours within edge_window_hours of the true start/end of the
    # year (found from the row's position, since reassembled is one full year
    # sorted chronologically with a fresh 0..N-1 index). Restricting the fill to
    # this window -- rather than filling any missing value -- means a genuine gap
    # in national coverage elsewhere in the year stays missing instead of being
    # silently smoothed over.
    is_missing = reassembled["national_average_profile"].isna()
    hours_from_start = reassembled.index.to_series()
    hours_from_end = (len(reassembled) - 1) - hours_from_start
    edge_mask = is_missing & (
        (hours_from_start < edge_window_hours) | (hours_from_end < edge_window_hours)
    )
    # ffill/bfill the whole column to get each edge hour's nearest real neighbor,
    # then only copy those candidate values in at the edge positions identified
    # above -- this way a fill can never leak into a non-edge gap
    filled = reassembled["national_average_profile"].ffill().bfill()
    reassembled.loc[edge_mask, "national_average_profile"] = filled.loc[edge_mask]

    # only now, with ba's own complete local year assembled, filter down to the
    # requested month using report_date as computed for ba's own timeline (not
    # passed through from whichever source bas contributed to the national average)
    reassembled = reassembled[reassembled["report_date"] == report_date].copy()
    reassembled["ba_code"] = ba
    reassembled["fuel_category"] = fuel
    reassembled["imputation_method"] = "national_average"
    reassembled["datetime_local"] = reassembled["datetime_utc"].dt.tz_convert(local_tz)
    reassembled = reassembled.rename(
        columns={"national_average_profile": "imputed_profile"}
    )

    return reassembled


def validate_wind_solar_imputation(hourly_profiles, year):
    """Coordinating function for cross-validating the wind/solar profile imputation
    methods.

    For every BA-fuel-month where we actually have a real EIA-930 profile, imputes a
    profile as if that data were missing -- once using the DIBA-average method, once
    using the national-average method -- and correlates each imputed profile against
    the real one. This estimates how well each fallback method performs, using the
    BA-fuel-months where we can check it against real data, as a proxy for its
    performance on the BA-fuel-months where it's actually used (where no real
    profile exists to validate against).

    Args:
        hourly_profiles (pd.DataFrame): hourly wind/solar profiles, with "ba_code",
            "fuel_category", "datetime_utc", "datetime_local", "report_date", and
            "eia930_profile" columns.
        year (int): the data year.

    Returns:
        pd.DataFrame: one row per (fuel_category, ba_code), with
            "diba_method_correlation_coefficient" and
            "national_method_correlation_coefficient" columns.
    """
    # calculate the results and merge together
    diba_results = validate_diba_imputation_method(hourly_profiles, year)
    nationaal_results = validate_national_imputation_method(hourly_profiles, year)

    imputation_results = diba_results.merge(
        nationaal_results, how="outer", on=["fuel_category", "ba_code"], validate="1:1"
    )

    return imputation_results


def validate_diba_imputation_method(hourly_profiles, year):
    """Validates the method for imputing missing wind and solar profiles.

    Calculates an imputed profile for regions where we have actual wind and solar profiles,
    then calculates how well each imputed profile is correlated with the actual profile.
    Calculates the correlation for each month, then calculates an annual average correlation coefficient.
    """

    # only keep wind and solar data
    data_to_validate = hourly_profiles[
        (hourly_profiles["fuel_category"].isin(["wind", "solar"]))
        & (~hourly_profiles["eia930_profile"].isna())
    ]
    data_to_validate = data_to_validate[
        [
            "ba_code",
            "fuel_category",
            "datetime_utc",
            "datetime_local",
            "report_date",
            "eia930_profile",
        ]
    ]

    profiles_to_impute = data_to_validate[
        ["ba_code", "fuel_category", "report_date"]
    ].drop_duplicates()

    profiles_to_impute = profiles_to_impute[
        profiles_to_impute["report_date"].dt.year == year
    ]

    dibas = load_data.load_diba_data(year)
    national_average_profiles = calculate_national_average_wind_solar_profiles(
        data_to_validate, year
    )

    # create an hourly datetime series in local time for each ba/fuel type
    hourly_profiles_to_add = []

    for index, row in profiles_to_impute.iterrows():
        ba = row["ba_code"]
        fuel = row["fuel_category"]
        report_date = row["report_date"]

        # for wind and solar, average the wind and solar generation profiles from
        # nearby interconnected BAs
        if fuel in ["wind", "solar"]:
            # get a list of diba located in the same region and located in the same time zone
            ba_dibas = list(
                dibas.loc[
                    (dibas["ba_code"] == ba)
                    & (dibas["ba_region"] == dibas["diba_region"])
                    & (dibas["timezone_local"] == dibas["timezone_local_diba"]),
                    "diba_code",
                ].unique()
            )
            if len(ba_dibas) > 0:
                df_temporary = average_diba_wind_solar_profiles(
                    data_to_validate,
                    ba,
                    fuel,
                    report_date,
                    ba_dibas,
                    national_average_profiles,
                    year,
                    True,
                )

                hourly_profiles_to_add.append(df_temporary)
            # if there are no neighboring DIBAs, calculate a national average profile
            else:
                pass

    hourly_profiles_to_add = pd.concat(
        hourly_profiles_to_add, axis=0, ignore_index=True, copy=False
    )

    # merge the imputed data with the actual data
    compare_method = data_to_validate.merge(
        hourly_profiles_to_add,
        how="left",
        on=[
            "fuel_category",
            "datetime_utc",
            "datetime_local",
            "report_date",
            "ba_code",
        ],
        validate="1:1",
    )

    # calculate the correlation coefficient for each fleet-month
    compare_method = (
        compare_method.groupby(["fuel_category", "report_date", "ba_code"])
        .corr(numeric_only=True)
        .reset_index()
    )
    compare_method = compare_method[compare_method["level_3"] == "eia930_profile"]

    # calculate the annual average correlation coefficent for each month
    compare_method = (
        compare_method.groupby(["fuel_category", "ba_code"])["imputed_profile"]
        .mean()
        .reset_index()
    )

    compare_method = compare_method.rename(
        columns={"imputed_profile": "diba_method_correlation_coefficient"}
    )

    return compare_method


def validate_national_imputation_method(hourly_profiles, year):
    # only keep wind and solar data
    data_to_validate = hourly_profiles[
        (hourly_profiles["fuel_category"].isin(["wind", "solar"]))
        & (~hourly_profiles["eia930_profile"].isna())
    ]
    data_to_validate = data_to_validate[
        [
            "ba_code",
            "fuel_category",
            "datetime_utc",
            "datetime_local",
            "report_date",
            "eia930_profile",
        ]
    ]

    profiles_to_impute = data_to_validate[
        ["ba_code", "fuel_category", "report_date"]
    ].drop_duplicates()

    national_average_profiles = calculate_national_average_wind_solar_profiles(
        data_to_validate, year
    )

    # create an hourly datetime series in local time for each ba/fuel type
    hourly_profiles_to_add = []

    for index, row in profiles_to_impute.iterrows():
        ba = row["ba_code"]
        fuel = row["fuel_category"]
        report_date = row["report_date"]

        # for wind and solar, average the wind and solar generation profiles from
        # nearby interconnected BAs
        if fuel in ["wind", "solar"]:
            # get a list of diba located in the same region and located in the same time zone
            df_temporary = get_national_average_profile_for_fuel_month(
                national_average_profiles, ba, fuel, report_date, year
            )

        hourly_profiles_to_add.append(df_temporary)

    hourly_profiles_to_add = pd.concat(
        hourly_profiles_to_add, axis=0, ignore_index=True, copy=False
    )

    # merge the imputed data with the actual data
    compare_method = data_to_validate.merge(
        hourly_profiles_to_add,
        how="left",
        on=["fuel_category", "datetime_utc", "report_date", "ba_code"],
        validate="1:1",
    )

    # calculate the correlation coefficient for each fleet-month
    compare_method = (
        compare_method.groupby(["fuel_category", "report_date", "ba_code"])
        .corr(numeric_only=True)
        .reset_index()
    )
    compare_method = compare_method[compare_method["level_3"] == "eia930_profile"]

    # calculate the annual average correlation coefficent for each month
    compare_method = (
        compare_method.groupby(["fuel_category", "ba_code"])["imputed_profile"]
        .mean()
        .reset_index()
    )

    compare_method = compare_method.rename(
        columns={"imputed_profile": "national_method_correlation_coefficient"}
    )

    return compare_method


def add_cems_backstop_profile(
    hourly_profiles: pd.DataFrame,
    cems: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year,
) -> pd.DataFrame:
    """Adds a "cems_profile" column to hourly_profiles to use as a backstop where
    residuals are not available.

    This function only adds a profile if there are at least 4 plants in the fleet so
    that the profile is not overly-fit to a specific plant.

    We also use OGE fuel categories to aggregate to the fleet so that if data for
    fuel categories that do not exist in EIA-930 (ie waste, biomass) are in CEMS, we
    have profiles to use rather than using the flat backstop.

    Args:
        hourly_profiles (pd.DataFrame): dataframe calculated by
            impute_missing_hourly_profiles(). "cems_profile" will be added to this.
        cems (pd.DataFrame): Used to create cems profiles
        plant_attributes (pd.DataFrame): Used to identify fleet keys
        primary_fuel_table (pd.DataFrame): Used to identify fleet keys

    Returns:
        pd.DataFrame: hourly_profiles with a "cems_profile" column added
    """
    cems_ba_fuel = assign_fleet_to_subplant_data(
        cems,
        plant_attributes,
        primary_fuel_table,
        year,
        ba_col="ba_code",
        primary_fuel_col="subplant_primary_fuel_from_capacity_mw",
        fuel_category_col="fuel_category",
    ).rename(columns={"fuel_category": "fuel_category"})

    # Count unique plants: after grouping by BA we will remove where n_unique_plants < 3
    cems_count = (
        cems_ba_fuel.groupby(["ba_code", "fuel_category", "report_date"], dropna=False)[
            "plant_id_eia"
        ]
        .nunique()
        .reset_index()
        .rename(columns={"plant_id_eia": "n_unique_plants"})
    )

    # grouping by datetime_utc and report_date will lead to some duplicate datetime
    # values since report_date is based on datetime_local, and some plants in a ba may
    # be located in different timezones. We will remove these duplicates through a later
    # groupby operation once we no longer need report_date as a merge key
    cems_ba_fuel = (
        cems_ba_fuel.groupby(
            ["ba_code", "fuel_category", "datetime_utc", "report_date"], dropna=False
        )["net_generation_mwh"]
        .sum()
        .reset_index()
    )

    # Remove data where too few plants
    cems_ba_fuel = cems_ba_fuel.merge(
        cems_count,
        how="left",
        on=["ba_code", "fuel_category", "report_date"],
        validate="m:1",
    )
    cems_ba_fuel = cems_ba_fuel[cems_ba_fuel["n_unique_plants"] > 3]
    cems_ba_fuel.drop(columns=["n_unique_plants"], inplace=True)

    # remove months where there is zero generation reported
    months_with_zero_data = (
        cems_ba_fuel.groupby(["ba_code", "fuel_category", "report_date"], dropna=False)[
            "net_generation_mwh"
        ]
        .sum()
        .reset_index()
    )
    months_with_zero_data = months_with_zero_data.loc[
        months_with_zero_data["net_generation_mwh"] == 0,
        ["ba_code", "fuel_category", "report_date"],
    ]
    cems_ba_fuel = cems_ba_fuel.merge(
        months_with_zero_data,
        how="outer",
        on=["ba_code", "fuel_category", "report_date"],
        indicator="zero_filter",
        validate="m:1",
    )
    cems_ba_fuel = cems_ba_fuel[cems_ba_fuel["zero_filter"] != "both"]
    cems_ba_fuel.drop(columns=["zero_filter"], inplace=True)

    # remove months where the cems profile has negative values
    months_with_negative_data = (
        cems_ba_fuel.groupby(["ba_code", "fuel_category", "report_date"], dropna=False)[
            "net_generation_mwh"
        ]
        .min()
        .reset_index()
    )
    months_with_negative_data = months_with_negative_data.loc[
        months_with_negative_data["net_generation_mwh"] < 0,
        ["ba_code", "fuel_category", "report_date"],
    ]
    cems_ba_fuel = cems_ba_fuel.merge(
        months_with_negative_data,
        how="outer",
        on=["ba_code", "fuel_category", "report_date"],
        indicator="neg_filter",
        validate="m:1",
    )
    cems_ba_fuel = cems_ba_fuel[cems_ba_fuel["neg_filter"] != "both"]
    cems_ba_fuel.drop(columns=["neg_filter", "report_date"], inplace=True)

    # remove duplicate datetime values
    cems_ba_fuel = (
        cems_ba_fuel.groupby(
            ["ba_code", "fuel_category", "datetime_utc"], dropna=False
        )["net_generation_mwh"]
        .sum()
        .reset_index()
    ).rename(columns={"net_generation_mwh": "cems_profile"})

    # fill missing cems profile data
    hourly_profiles = hourly_profiles.merge(
        cems_ba_fuel[["ba_code", "fuel_category", "datetime_utc", "cems_profile"]],
        how="left",
        on=["ba_code", "fuel_category", "datetime_utc"],
        validate="1:1",
    )

    return hourly_profiles


def expand_hourly_profiles_to_plant_timezones(
    hourly_profiles: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    year: int,
) -> pd.DataFrame:
    """Builds absolute hourly profiles for each non-native plant timezone in each BA.

    `hourly_profiles` represents each BA's hourly generation shape on the BA's own
    local calendar. But a "complete year" of hourly data means a different set of UTC
    timestamps in each timezone, so plants located in a different timezone than their
    BA need monthly EIA data shaped using a profile aligned to their own local
    calendar, not the BA's.

    For each (ba_code, fuel_category) present in `hourly_profiles`, this reassembles
    the BA's absolute profile onto every additional timezone actually used by a plant
    assigned to that BA, joining on "datetime_utc" so that hours near a local month
    boundary borrow from the adjacent BA-local month. Hours at the true start/end of
    the year, where no adjacent-year BA data exists to borrow from, are filled by
    forward/backward filling within each (ba_code, fuel_category, local_timezone_offset)
    group. Only missing hours within edge_window_hours of the very start or end of
    the year are eligible to be filled this way: if the BA's own profile has an
    unrelated gap somewhere in the middle of the year (or a leading/trailing gap
    wider than the window, which would indicate a timezone offset larger than
    expected), those hours are left missing rather than silently smoothed over.

    This function does not convert the resulting profiles to a percent of the monthly
    total. Callers should concatenate this output with the BA's native-timezone
    profiles and then run convert_profile_to_percent() on the combined table, so that
    percent shares are computed using each timezone's own local calendar month.

    Args:
        hourly_profiles (pd.DataFrame): absolute (pre-percent) hourly profiles, with
            "ba_code", "fuel_category", "datetime_utc", "report_date", "profile",
            "flat_profile", "profile_method", and "local_timezone_offset" (the ba's
            own native offset, from helpers.add_local_timezone_offset()) columns.
        plant_attributes (pd.DataFrame): table with "plant_id_eia", "ba_code",
            "timezone", and "local_timezone_offset" (from
            helpers.add_local_timezone_offset()) columns, used to identify which
            timezones are actually used by plants in each BA.
        year (int): the data year.

    Returns:
        pd.DataFrame: absolute hourly profiles for each non-native (ba_code,
            fuel_category, local_timezone_offset) combination actually needed, with
            the same columns as `hourly_profiles`.
    """
    # Widest number of hours a plant's local year could plausibly need to borrow from an
    # adjacent calendar year at the true start/end-of-year edge, i.e. the largest
    # realistic timezone offset between a ba and a plant assigned to it. Confirmed
    # against real plant/ba assignments: the widest observed spread (MISO, spanning
    # America/Los_Angeles to America/New_York) is 3 hours, so a 4-hour window always
    # includes at least one hour with a real (non-missing) value to fill from.
    edge_window_hours = 4

    profile_columns = ["profile", "flat_profile", "profile_method"]
    # the storage profiles are blank for other fuels, so they're filled with the other
    # profiles, but not checked for missing values
    storage_columns = [
        column
        for column in STORAGE_PROFILE_COLUMNS + ["storage_charge_profile_method"]
        if column in hourly_profiles.columns
    ]
    fill_columns = profile_columns + storage_columns

    # each ba's own native offset, straight from hourly_profiles's own tagging
    ba_native_timezone = (
        hourly_profiles[["ba_code", "local_timezone_offset"]]
        .drop_duplicates()
        .rename(columns={"local_timezone_offset": "ba_local_timezone_offset"})
    )
    hourly_profiles = hourly_profiles[
        ["ba_code", "fuel_category", "datetime_utc", "report_date"] + fill_columns
    ].copy()

    # identify which (ba_code, timezone) combinations are used by a plant but don't
    # share their ba's own native offset. We keep the plant's raw timezone name
    # (needed below to build its actual local-year grid) alongside its offset
    # (needed to compare against the ba's native offset and to tag the output,
    # since two different raw names can be the same physical timezone).
    plant_timezones = (
        plant_attributes[["ba_code", "timezone", "local_timezone_offset"]]
        .dropna(subset=["ba_code", "timezone", "local_timezone_offset"])
        .drop_duplicates()
        .merge(ba_native_timezone, how="left", on="ba_code", validate="m:1")
    )
    # keep one representative raw timezone name per (ba_code, local_timezone_offset):
    # if two different raw names for the same ba happen to share the same offset
    # (e.g. two Indiana zone spellings that are both Eastern-equivalent), we only
    # need to reassemble one of them, since they'd produce identical rows
    non_native_combos = plant_timezones.loc[
        plant_timezones["local_timezone_offset"]
        != plant_timezones["ba_local_timezone_offset"]
    ].drop_duplicates(subset=["ba_code", "local_timezone_offset"])[
        ["ba_code", "timezone", "local_timezone_offset"]
    ]

    expanded_profiles = []
    for ba_code, group in non_native_combos.groupby("ba_code", dropna=False):
        ba_profile = (
            hourly_profiles.loc[hourly_profiles["ba_code"] == ba_code]
            .drop(columns="ba_code")
            .rename(columns={"report_date": "ba_report_date"})
        )
        if ba_profile.empty:
            continue

        # confirm the ba's own native profile has no gaps before reassembling. The
        # fill below is restricted to the first/last EDGE_WINDOW_HOURS of the year,
        # so a gap here won't get silently smoothed over -- it will instead surface
        # as missing values in the reassembled profile. This is a property of the
        # ba's own native profile, so it only needs checking once per ba_code, not
        # once per non-native timezone the ba happens to have.
        expected_native_hours = 8784 if year % 4 == 0 else 8760
        hours_per_fuel = ba_profile.groupby("fuel_category", dropna=False)[
            "datetime_utc"
        ].nunique()
        incomplete_fuels = hours_per_fuel[hours_per_fuel != expected_native_hours]
        if len(incomplete_fuels) > 0:
            logger.warning(
                f"hourly_profiles for ba_code {ba_code} is missing hours for fuel "
                f"categories {list(incomplete_fuels.index)} before reassembling to "
                "other plant timezones; these hours will be missing (not filled) "
                "in the reassembled profile, since only true year-edge hours are "
                "filled"
            )
        missing_values = ba_profile[profile_columns].isna().any(axis=1)
        if missing_values.any():
            logger.warning(
                f"hourly_profiles for ba_code {ba_code} has {missing_values.sum()} "
                "hour(s) with missing profile values before reassembling to other "
                "plant timezones; these hours will be missing (not filled) in the "
                "reassembled profile, since only true year-edge hours are filled"
            )

        fuel_categories = pd.DataFrame(
            {"fuel_category": ba_profile["fuel_category"].unique()}
        )

        for timezone, local_timezone_offset in group[
            ["timezone", "local_timezone_offset"]
        ].itertuples(index=False):
            # build a local-year grid for every fuel category reported by this ba
            local_timestamps = create_local_year_timestamps(year, timezone).merge(
                fuel_categories, how="cross"
            )

            # join in the ba's absolute profile by datetime_utc, so hours near a
            # local month boundary borrow from the adjacent ba-local month
            reassembled = (
                local_timestamps.merge(
                    ba_profile,
                    how="left",
                    on=["fuel_category", "datetime_utc"],
                    validate="1:1",
                )
                .sort_values(["fuel_category", "datetime_utc"])
                .reset_index(drop=True)
            )
            # if the adjacent ba-local month uses another method (e.g. a flat profile
            # of 1s next to a profile in MW), its values aren't on the same scale, so
            # those hours take the nearest value of the plant's own month instead
            month_method = (
                ba_profile.groupby(["fuel_category", "ba_report_date"])[
                    "profile_method"
                ]
                .first()
                .reindex(
                    pd.MultiIndex.from_frame(
                        reassembled[["fuel_category", "report_date"]]
                    )
                )
                .to_numpy()
            )
            other_method = (
                reassembled["ba_report_date"].notna()
                & (reassembled["ba_report_date"] != reassembled["report_date"])
                & (reassembled["profile_method"] != month_method)
            )
            reassembled.loc[other_method, fill_columns] = (
                reassembled[fill_columns]
                .mask(other_method)
                .groupby([reassembled["fuel_category"], reassembled["report_date"]])
                .transform(lambda column: column.ffill().bfill())
                .loc[other_method]
            )

            # fill only missing hours within EDGE_WINDOW_HOURS of the true start/end
            # of the year, where no adjacent-year ba data exists to join against,
            # using a simple forward/backward fill of the adjacent value.
            # Restricting the fill to this window (rather than filling any missing
            # value in the group) means an unrelated gap in the ba's own profile --
            # or a leading/trailing gap wider than expected -- stays missing here
            # instead of being silently smoothed over.
            is_missing = reassembled[profile_columns].isna().any(axis=1)
            hours_from_start = reassembled.groupby(
                "fuel_category", dropna=False
            ).cumcount()
            hours_from_end = (
                reassembled[::-1]
                .groupby("fuel_category", dropna=False)
                .cumcount()[::-1]
            )
            edge_mask = is_missing & (
                (hours_from_start < edge_window_hours)
                | (hours_from_end < edge_window_hours)
            )
            filled = (
                reassembled.groupby("fuel_category", dropna=False)[fill_columns]
                .ffill()
                .bfill()
            )
            reassembled.loc[edge_mask, fill_columns] = filled.loc[
                edge_mask, fill_columns
            ]

            reassembled = reassembled.drop(columns="ba_report_date")
            reassembled["ba_code"] = ba_code
            reassembled["local_timezone_offset"] = local_timezone_offset
            expanded_profiles.append(reassembled)

    if len(expanded_profiles) == 0:
        return hourly_profiles.iloc[0:0].assign(
            local_timezone_offset=pd.Series(dtype="timedelta64[ns]")
        )

    return pd.concat(expanded_profiles, ignore_index=True)


def convert_profile_to_percent(hourly_profiles, group_keys, columns_to_convert):
    """converts hourly timeseries profiles from absolute mwh to percentage of monthly total mwh."""
    # convert the profile so that each hour is a percent of the monthly total
    monthly_group_columns = group_keys + ["report_date"]

    monthly_total = (
        hourly_profiles.groupby(monthly_group_columns, dropna=False)[columns_to_convert]
        .sum()
        .reset_index()
    )

    # merge the hourly totals back into the hourly data
    hourly_profiles = hourly_profiles.merge(
        monthly_total,
        how="left",
        on=monthly_group_columns,
        suffixes=(None, "_monthly_total"),
        validate="m:1",
    )
    for col in columns_to_convert:
        hourly_profiles[col] = (
            hourly_profiles[col] / hourly_profiles[f"{col}_monthly_total"]
        )
        hourly_profiles.drop(columns=[f"{col}_monthly_total"], inplace=True)

    return hourly_profiles


def combine_and_export_hourly_plant_data(
    year: int,
    cems: pd.DataFrame,
    partial_cems_subplant: pd.DataFrame,
    partial_cems_plant: pd.DataFrame,
    monthly_eia_data_to_shape: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    hourly_profiles: pd.DataFrame,
    path_prefix: str,
    skip_outputs: bool,
    region_to_group: str = "ba_code",
):
    """
    Exports files with hourly data for each individual plant, split up by region.

    Creating hourly records for all EIA plants in the US at once will cause memory errors
    on most computers, so we need to only shape data for one subset of plants at a time.
    This function shapes the EIA monthly data for one region at a time, combines it with
    the hourly CEMS data for that region, and exports the data as a csv file.

    Process:
        1. Combine all hourly CEMS data together and aggregate to plant level
        2. Add a BA code to the CEMS data to help with filtering
        3. Add fleet identifiers to the EIA data to help with filtering and shaping
        4. For each BA:
            a. Filter the EIA data to the region and shape the data to hourly
            b. Aggregate EIA data to the plant level
            c. Combine the hourly EIA plant data with the hourly CEMS plant data
            d. Export the data

    All of the inputs are dataframes containing data from the data pipeline except for `region_to_group`
    `region_to_group` identifying whether "ba_code" or "state" should be used to group the data. "ba_code" is the default.

    `plant_attributes` must have a "local_timezone_offset" column (from
    helpers.add_local_timezone_offset()), matching the same column already present
    on `hourly_profiles`, so that a plant's own timezone joins correctly against its
    ba's native profile whenever the two refer to the same physical timezone.
    """

    # specify the names of the columns that we want to use to group the data
    key_columns = [
        "plant_id_eia",
        "datetime_utc",
    ]
    # specify the data columns that should be included in the output files
    data_columns_for_plant_export = [
        "net_generation_mwh",
        "fuel_consumed_mmbtu",
        "fuel_consumed_for_electricity_mmbtu",
        "co2_mass_lb",
        "ch4_mass_lb",
        "n2o_mass_lb",
        "nox_mass_lb",
        "so2_mass_lb",
        "co2_mass_lb_for_electricity",
        "ch4_mass_lb_for_electricity",
        "n2o_mass_lb_for_electricity",
        "nox_mass_lb_for_electricity",
        "so2_mass_lb_for_electricity",
        "co2_mass_lb_for_electricity_adjusted",
    ] + HG_DATA_COLUMNS
    all_columns = key_columns + data_columns_for_plant_export

    # ensure that we will not be duplicating data when we combine
    validation.ensure_non_overlapping_data_from_all_sources(
        cems, partial_cems_subplant, partial_cems_plant, monthly_eia_data_to_shape
    )

    # combine all the CEMS data together and only keep relevant columns
    combined_cems_data = pd.concat(
        [cems, partial_cems_subplant, partial_cems_plant],
        axis=0,
        ignore_index=True,
        copy=False,
    )
    # flag data that is missing Hg, so that Hg is only summed where it is complete
    combined_cems_data["missing_hg"] = flag_missing_hg(combined_cems_data)
    combined_cems_data = combined_cems_data[
        [
            col
            for col in combined_cems_data.columns
            if col in all_columns + ["missing_hg"]
        ]
    ]

    # Free memory after combining
    gc.collect()

    # aggregate combined CEMS data to the plant level
    combined_cems_data = (
        combined_cems_data.groupby(
            key_columns,
            dropna=False,
        )
        .sum(numeric_only=True, min_count=1)
        .reset_index()
    )

    # add ba_codes to the input data to help with regional filtering
    combined_cems_data = combined_cems_data.merge(
        plant_attributes[["plant_id_eia", region_to_group]],
        how="left",
        on="plant_id_eia",
        validate="m:1",
    )

    # Partial CEMS and EIA-only data is shaped from monthly totals, so a plant's Hg is
    # not complete in any hour of a month in which this data consumed fuel. This is
    # identified from monthly totals, since hours with zero values have been removed
    # from the partial CEMS data.
    non_cems_plant_months = identify_non_cems_plant_months(
        [partial_cems_subplant, partial_cems_plant, monthly_eia_data_to_shape]
    )

    # because we need to shape the EIA based on its fleet category, we need to assign
    # fleet based on the subplant fuel, not the plant fuel
    monthly_eia_data_to_shape = assign_fleet_to_subplant_data(
        monthly_eia_data_to_shape,
        plant_attributes,
        primary_fuel_table,
        year,
        ba_col="ba_code",
        primary_fuel_col="subplant_primary_fuel_from_capacity_mw",
        fuel_category_col="fuel_category",
    )
    # storage is shaped with the profiles of its storage shaping category
    monthly_eia_data_to_shape = assign_storage_shaping_category(
        monthly_eia_data_to_shape, primary_fuel_table
    )

    # add each plant's own local_timezone_offset, so shaping can use a profile
    # aligned to the plant's own local calendar rather than its ba's. This is the
    # same offset-based column already on hourly_profiles, so a plant whose
    # timezone is equivalent to its ba's native timezone -- even under a different
    # name, e.g. "America/Chicago" vs the legacy alias "US/Central" -- joins
    # correctly against its ba's native profile without any extra mapping step.
    monthly_eia_data_to_shape = monthly_eia_data_to_shape.merge(
        plant_attributes[["plant_id_eia", "local_timezone_offset"]],
        how="left",
        on="plant_id_eia",
        validate="m:1",
    )

    # for each region, shape the EIA-only data, combine with CEMS data, and export
    for region in list(
        plant_attributes.sort_values(by=region_to_group)[region_to_group].unique()
    ):
        logger.info(f"Shaping hourly plant data for {region}")
        # filter each of the data sources to the region
        # Note: copy needed because we'll be modifying this subset
        eia_region = monthly_eia_data_to_shape[
            monthly_eia_data_to_shape[region_to_group] == region
        ].copy()

        # shape the EIA subplant-level data
        shaped_eia_region_data = shape_monthly_eia_data_as_hourly(
            eia_region, hourly_profiles, year
        )
        # validate that the shaped data contains no duplicate datetimes
        validation.validate_unique_datetimes(
            year,
            df=shaped_eia_region_data,
            df_name="shaped_eia_region_data",
            keys=["plant_id_eia", "subplant_id"],
        )

        # group the subplant data to plant
        shaped_eia_region_data = (
            shaped_eia_region_data.groupby(
                key_columns,
                dropna=False,
            )[
                [
                    col
                    for col in shaped_eia_region_data.columns
                    if col in data_columns_for_plant_export
                ]
            ]
            .sum(numeric_only=True)
            .reset_index()
        )

        # filter the CEMS data to the region and combine it with the EIA data
        # Note: copy needed because we'll be modifying this subset
        cems_region = combined_cems_data[
            combined_cems_data[region_to_group] == region
        ].copy()
        combined_plant_data = pd.concat(
            [
                cems_region,
                shaped_eia_region_data,
            ],
            axis=0,
            ignore_index=True,
            copy=False,
        )

        del (
            cems_region,
            shaped_eia_region_data,
        )

        # groupby plant in case some plant data was split between multiple dfs
        combined_plant_data = (
            combined_plant_data.groupby(key_columns, dropna=False)
            .sum(numeric_only=True, min_count=1)
            .reset_index()
        )

        combined_plant_data = complete_hourly_timeseries(
            df=combined_plant_data,
            year=year,
            group_cols=["plant_id_eia"],
            columns_to_fill_with_zero=[
                col
                for col in data_columns_for_plant_export
                if col not in HG_DATA_COLUMNS
            ],
        )

        # Hg is zero in hours without fuel at plants that report Hg, including hours
        # added to complete the timeseries
        combined_plant_data = fill_hg_without_fuel(
            combined_plant_data, ["plant_id_eia"], hg_data=cems
        )
        combined_plant_data = remove_incomplete_hg(combined_plant_data)
        combined_plant_data = remove_hg_in_non_cems_plant_months(
            combined_plant_data,
            non_cems_plant_months,
            plant_attributes.copy()[["plant_id_eia", "timezone"]],
        )

        # round the data columns to two decimal places. Hg values are too small to
        # round this way, so they are rounded in `output_to_results()`
        combined_plant_data = combined_plant_data.round(
            {
                col: 2
                for col in data_columns_for_plant_export
                if col not in HG_DATA_COLUMNS
            }
        )

        # re-order columns
        combined_plant_data = combined_plant_data[all_columns]

        # validate that there are complete timeseries
        validation.check_for_complete_hourly_timeseries(
            df=combined_plant_data,
            df_name=f"plant_data/hourly/{region}",
            keys=["plant_id_eia"],
            period="year",
        )

        # write data
        output_data.output_to_results(
            combined_plant_data,
            year,
            region,
            "plant_data/hourly/",
            path_prefix,
            skip_outputs,
            include_metric=False,
        )


def identify_non_cems_plant_months(dfs: list[pd.DataFrame]) -> pd.MultiIndex:
    """Identifies plant-months with fuel consumption in data that is not from CEMS.

    Hg data only comes from CEMS, so a plant's hourly Hg is only complete in hours
    when every subplant that consumed fuel has measured Hg. Partial CEMS and EIA-only
    subplants have no Hg, and their hourly fuel consumption is shaped from monthly
    totals using a profile, so we can't tell in which hours of the month they actually
    consumed fuel. A plant's Hg is therefore not complete in any hour of a month in
    which one of these subplants consumed fuel, and these plant-months are used to
    remove Hg from the hourly plant data (see `remove_hg_in_non_cems_plant_months()`).

    These plant-months are identified from monthly fuel totals rather than from the
    hourly rows, because hours in which the shaped data is zero have been removed from
    the partial CEMS data, so the hourly rows don't cover every hour of the month.

    Args:
        dfs (list[pd.DataFrame]): partial CEMS and EIA-only subplant data, with
            `plant_id_eia`, `report_date` and `fuel_consumed_mmbtu` columns

    Returns:
        pd.MultiIndex: the `plant_id_eia` and `report_date` of each plant-month in
            which this data consumed fuel
    """
    columns = ["plant_id_eia", "report_date", "fuel_consumed_mmbtu"]
    dfs = [df[columns] for df in dfs if not df.empty]
    if not dfs:
        return pd.MultiIndex.from_arrays([[], []], names=columns[:2])
    fuel = pd.concat(dfs, ignore_index=True)
    fuel["report_date"] = fuel["report_date"].astype("datetime64[s]")
    monthly_fuel = fuel.groupby(["plant_id_eia", "report_date"], dropna=False)[
        "fuel_consumed_mmbtu"
    ].sum(min_count=1)
    return monthly_fuel[monthly_fuel > 0].index


def remove_hg_in_non_cems_plant_months(
    plant_data: pd.DataFrame,
    non_cems_plant_months: pd.MultiIndex,
    plant_timezone: pd.DataFrame,
) -> pd.DataFrame:
    """Removes hourly plant Hg data in every hour of plant-months with fuel consumption
    in data that is not from CEMS (see `identify_non_cems_plant_months()`).

    In these plant-months, a subplant without Hg data consumed fuel in hours we can't
    identify, so the Hg of the plant's other subplants doesn't represent the whole
    plant in any hour of the month. Without this step, hours in which the shaped data
    happens to be zero (or was removed) would report the Hg of the other subplants as
    if it were complete. Each hour is assigned to the month of the plant's local time,
    to match the `report_date` of the monthly data.

    Args:
        plant_data (pd.DataFrame): hourly plant data with `plant_id_eia`,
            `datetime_utc` and Hg columns
        non_cems_plant_months (pd.MultiIndex): `plant_id_eia` and `report_date` of the
            plant-months to remove Hg from
        plant_timezone (pd.DataFrame): the `timezone` of each `plant_id_eia`, used to
            assign each hour to a local month

    Returns:
        pd.DataFrame: `plant_data` with Hg removed in these plant-months
    """
    report_date = load_data.add_report_date(
        plant_data.copy()[["plant_id_eia", "datetime_utc"]], plant_timezone
    )["report_date"]
    in_non_cems_month = pd.MultiIndex.from_arrays(
        [plant_data["plant_id_eia"].to_numpy(), report_date.to_numpy()]
    ).isin(non_cems_plant_months)
    plant_data.loc[in_non_cems_month, HG_DATA_COLUMNS] = np.nan
    return plant_data


def get_shaped_plant_id_from_ba_fuel(df: pd.DataFrame) -> pd.DataFrame:
    """Return artificial plant code. Max real plant is 64663
    Our codes look like 9BBBFF where BBB is the three digit BA number and FF is the
    two-digit fuel number

    Args:
        df (pd.DataFrame): df to add shaped plant IDs to. must contain `ba_code` and
            `fuel_category`

    Returns:
        pd.DataFrame: df with added "shaped_plant_id" column
    """
    # specify the ba numbers with leading zeros
    FUEL_NUMBERS = {
        "biomass": "01",
        "coal": "02",
        "geothermal": "03",
        "hydro": "04",
        "natural_gas": "05",
        "nuclear": "06",
        "other": "07",
        "petroleum": "08",
        "solar": "09",
        "storage": "10",
        "battery_storage": "10",
        "pumped_storage": "10",
        "solar_w_integrated_battery_storage": "10",
        "wind_w_integrated_battery_storage": "10",
        "waste": "11",
        "wind": "12",
    }

    # load the ba reference table with all of the ba number ids
    ba_numbers = pd.read_csv(reference_table_folder("ba_reference.csv"))[
        ["ba_code", "ba_number"]
    ]
    # reformat the number with leading zeros
    ba_numbers["ba_number"] = ba_numbers["ba_number"].astype(str).str.zfill(3)
    # convert to a dictionary
    ba_numbers = dict(zip(ba_numbers["ba_code"], ba_numbers["ba_number"]))

    # make sure the ba codes are strings
    df["ba_code"] = df["ba_code"].astype(str)
    # create a new column with the shaped plant ids
    df["shaped_plant_id"] = df.apply(
        lambda row: (
            f"9{ba_numbers[row['ba_code']]}{FUEL_NUMBERS[row['fuel_category_for_shaping']]}"
        ),
        axis=1,
    )
    # convert to an int32 column
    df["shaped_plant_id"] = df["shaped_plant_id"].astype("Int32")

    return df


def aggregate_eia_data_to_fleet(
    monthly_eia_data_to_shape: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
) -> pd.DataFrame:
    """Aggregates monthly EIA-923 data to the fleet level prior to assigning an hourly
    profile

    Given cleaned monthly EIA-923 data and plant attributes, aggregate to BA-fuel
    using artificial plant IDs 9XXXYYY where XXX=BA code (see `ba_reference.csv`)
    and YY=fuel (see `impute_hourly_profiles.get_shaped_plant_id_from_ba_fuel`).
    These IDs are only used for the aggregated fleets, and are not added to the plant
    attributes.

    Args:
        monthly_eia_data_to_shape (pd.DataFrame): data that will be aggregated and
            shaped
        plant_attributes (pd.DataFrame): for assigning fleet keys
        primary_fuel_table (pd.DataFrame): for assigning fleet keys
        year (int): the data year

    Returns:
        pd.DataFrame: returns eia_agg, which is aggregated to the fleet-month level
            using shaped_plant_id
    """

    # NOTE: currently using ba_code, could alternatively use ba_code_physical
    # First, add capacity-based fuel category for shaping the data
    eia_agg = assign_fleet_to_subplant_data(
        monthly_eia_data_to_shape,
        plant_attributes,
        primary_fuel_table,
        year,
        ba_col="ba_code",
        primary_fuel_col="subplant_primary_fuel_from_capacity_mw",
        fuel_category_col="fuel_category",
    )
    eia_agg = eia_agg.rename(columns={"fuel_category": "fuel_category_for_shaping"})
    # storage is shaped with the profiles of its storage shaping category
    eia_agg = assign_storage_shaping_category(
        eia_agg, primary_fuel_table, fuel_category_col="fuel_category_for_shaping"
    )

    # now, add fuel-based fuel category for fleet aggregation
    eia_agg = assign_fleet_to_subplant_data(
        eia_agg,
        plant_attributes,
        primary_fuel_table,
        year,
        ba_col="ba_code",
        primary_fuel_col="subplant_primary_fuel",
        fuel_category_col="fuel_category",
    )

    # create a column with shaped plant ids
    eia_agg = get_shaped_plant_id_from_ba_fuel(eia_agg)

    # storage is shaped with the volumes of each subplant, as in the plant-level data,
    # so that subplants whose net generation differs from discharge minus charge in
    # opposite directions don't cancel out in the fleet. The reported volumes are summed
    # as they are, as in the monthly data
    if set(STORAGE_SHAPING_COLUMNS).issubset(eia_agg.columns):
        has_storage = eia_agg[STORAGE_SHAPING_COLUMNS].notna().any(axis=1)
        (
            eia_agg.loc[has_storage, "storage_discharge_mwh_for_shaping"],
            eia_agg.loc[has_storage, "storage_charge_mwh_for_shaping"],
        ) = calculate_storage_volumes_for_shaping(eia_agg.loc[has_storage])

    # Group
    fleet_groups = eia_agg.groupby(
        [
            "shaped_plant_id",
            "ba_code",
            "report_date",
            "fuel_category",
            "fuel_category_for_shaping",
        ],
        dropna=False,
    )
    storage_columns = [
        column
        for column in STORAGE_DATA_COLUMNS + STORAGE_SHAPING_COLUMNS
        if column in eia_agg.columns
    ]
    eia_agg = fleet_groups.sum(numeric_only=True).reset_index()
    # storage data stays blank for fleets without any
    eia_agg[storage_columns] = (
        fleet_groups[storage_columns].sum(min_count=1).reset_index(drop=True)
    )
    eia_agg = eia_agg.drop(columns=["plant_id_eia", "subplant_id"]).rename(
        columns={"shaped_plant_id": "plant_id_eia"}
    )

    return eia_agg


def calculate_storage_volumes_for_shaping(
    data: pd.DataFrame,
) -> tuple[pd.Series, pd.Series]:
    """Calculates the monthly discharge and charge that storage is shaped with.

    Where the monthly net generation isn't equal to the discharge minus the charge (see
    `energy_storage.identify_inconsistent_net_generation`), the difference is added to
    the charge if the net generation is lower, or to the discharge if it is higher, as
    under-reported energy in that direction, so that shaping keeps the monthly net
    generation. A blank charge or discharge counts as zero.

    Args:
        data (pd.DataFrame): monthly data with "net_generation_mwh" and
            `STORAGE_SHAPING_COLUMNS`.

    Returns:
        tuple[pd.Series, pd.Series]: the discharge and the charge to shape.
    """
    discharge = data["storage_discharge_mwh_for_shaping"].fillna(0)
    charge = data["storage_charge_mwh_for_shaping"].fillna(0)
    difference = data["net_generation_mwh"] - (discharge - charge)
    return discharge + difference.clip(lower=0), charge + (-difference).clip(lower=0)


def shape_monthly_eia_data_as_hourly(
    monthly_eia_data_to_shape: pd.DataFrame,
    hourly_profiles: pd.DataFrame,
    year: int,
    fuel_category_col_for_shaping: str = "fuel_category",
) -> pd.DataFrame:
    """Assigns an hourly profile to monthly-level EIA data.

    Can be used to shape subplant-level data (if monthly_eia_data_to_shape contains a
    subplant_id column), or shape fleet (BA-fuel) level data.

    The fuel_category column from both monthly_eia_data_to_shape and hourly_profiles
    is used to identify the correct profile. This column can be based on any fuel
    assignment method before passing the dataframe to this function.

    Storage with monthly charging or discharging volumes to shape
    (`STORAGE_SHAPING_COLUMNS`) is shaped with its discharging and charging profiles
    (`STORAGE_PROFILE_COLUMNS`): hourly net generation is the shaped discharge minus the
    shaped charge. In months when the monthly net generation isn't equal to the
    discharge minus the charge, the difference is added to the charge (if the net
    generation is lower) or to the discharge (if it is higher) before shaping, so that
    the monthly net generation is kept. The reported charge and discharge
    (`STORAGE_DATA_COLUMNS`) are shaped with the charging and discharging profiles
    without this adjustment, so that they add up to the monthly reported values, and
    stay blank where they are not reported. The other data columns of storage are
    shaped with the discharging profile.

    Args:
        monthly_eia_data_to_shape (pd.DataFrame): The monthly data to shape
        hourly_profiles (pd.DataFrame): The profiles used to shape the other df
        year (int): the data year, only used in the validation function
        fuel_category_col_for_shaping (str): the name of the fuel column for shaping
            the data. When shaping the data in step 18 we assign a
            fuel_category_for_shaping column

    Returns:
        pd.DataFrame: plant- or fleet-level hourly activity data
    """

    storage_profile_columns = [
        column
        for column in STORAGE_PROFILE_COLUMNS
        if column in hourly_profiles.columns
    ]
    # merge the hourly profiles into each plant-month
    # this will create a row for each hour in a month
    shaped_monthly_data = monthly_eia_data_to_shape.merge(
        hourly_profiles[
            [
                "ba_code",
                "fuel_category",
                "datetime_utc",
                "report_date",
                "profile",
                "flat_profile",
                "profile_method",
                "local_timezone_offset",
            ]
            + storage_profile_columns
        ].rename(columns={"fuel_category": fuel_category_col_for_shaping}),
        how="left",
        on=[
            "report_date",
            fuel_category_col_for_shaping,
            "ba_code",
            "local_timezone_offset",
        ],
        validate="m:m",
    )

    # storage with charging or discharging data is shaped with its own profiles
    has_storage_data = all(
        column in shaped_monthly_data.columns
        for column in STORAGE_SHAPING_COLUMNS + STORAGE_PROFILE_COLUMNS
    )
    if has_storage_data:
        is_shaped_storage = shaped_monthly_data[
            "storage_discharge_profile"
        ].notna() & shaped_monthly_data[STORAGE_SHAPING_COLUMNS].notna().any(axis=1)
    else:
        is_shaped_storage = pd.Series(False, index=shaped_monthly_data.index)

    # plant-months where there is negative net generation, assign a flat profile
    is_negative = (shaped_monthly_data["net_generation_mwh"] < 0) & ~is_shaped_storage
    shaped_monthly_data.loc[is_negative, "profile"] = shaped_monthly_data.loc[
        is_negative, "flat_profile"
    ]
    # update the method column
    shaped_monthly_data.loc[is_negative, "profile_method"] = "flat_negative_generation"

    # a profile that has no positive values in a month gives blank shares of the
    # monthly total, which would drop the monthly data. Assign a flat profile instead.
    has_no_shares = ~np.isfinite(shaped_monthly_data["profile"]) & np.isfinite(
        shaped_monthly_data["flat_profile"]
    )
    shaped_monthly_data.loc[has_no_shares, "profile"] = shaped_monthly_data.loc[
        has_no_shares, "flat_profile"
    ]
    shaped_monthly_data.loc[has_no_shares, "profile_method"] = "flat_zero_profile"

    # hourly net generation of storage: the shaped discharge minus the shaped charge
    if is_shaped_storage.any():
        storage = shaped_monthly_data.loc[is_shaped_storage]
        discharge, charge = calculate_storage_volumes_for_shaping(storage)
        storage_net_generation = (
            discharge * storage["storage_discharge_profile"]
            - charge * storage["storage_charge_profile"]
        )

    # shape the data by multiplying the monthly activity data by the fraction of total
    # monthly activity occuring in that hour ("profile")
    storage_columns = [
        column
        for column in STORAGE_DATA_COLUMNS
        if column in shaped_monthly_data.columns
    ]
    for column in DATA_COLUMNS + storage_columns:
        if column in shaped_monthly_data.columns:
            shaped_monthly_data[column] = (
                shaped_monthly_data[column] * shaped_monthly_data["profile"]
            )
        else:
            pass
    if is_shaped_storage.any():
        shaped_monthly_data.loc[is_shaped_storage, "net_generation_mwh"] = (
            storage_net_generation
        )
        # the reported charge and discharge are shaped with their own profiles
        for column, profile in [
            ("storage_discharge_mwh", "storage_discharge_profile"),
            ("storage_charge_mwh", "storage_charge_profile"),
        ]:
            if column in storage_columns:
                shaped_monthly_data.loc[is_shaped_storage, column] = (
                    storage[column] * storage[profile]
                )

    # re order the columns
    column_order = (
        [
            "plant_id_eia",
            "subplant_id",
            "ba_code",
            "fuel_category",
            "datetime_utc",
            "report_date",
            "profile_method",
        ]
        + DATA_COLUMNS
        + STORAGE_DATA_COLUMNS
    )

    # re-order and drop intermediate columns
    shaped_monthly_data = shaped_monthly_data[
        [col for col in column_order if col in shaped_monthly_data.columns]
    ]

    # validate that the shaping did not alter data at the monthly level
    validation.validate_shaped_totals(
        shaped_monthly_data,
        monthly_eia_data_to_shape,
        year,
        group_keys=["ba_code", "fuel_category"],
    )

    return shaped_monthly_data


def shape_partial_cems_plants(cems, eia923_allocated, year):
    """Shapes the monthly data for subplants where partial plant data is available in
    CEMS."""

    SUBPLANT_KEYS = ["report_date", "plant_id_eia", "subplant_id"]

    # identify all of the partial cems plants and group by subplant-month
    eia_data_to_shape = eia923_allocated.loc[
        eia923_allocated.hourly_data_source == "partial_cems_plant"
    ].copy()

    # if there is no data in the partial cems dataframe, skip.
    if len(eia_data_to_shape) > 0:
        # group the eia data by subplant
        eia_data_to_shape = (
            eia_data_to_shape.groupby(SUBPLANT_KEYS, dropna=False)[DATA_COLUMNS]
            .sum(min_count=1)
            .reset_index()
        )

        # get a list of plant ids for plants with partial plant data in CEMS
        partial_cems_plant_ids = list(eia_data_to_shape.plant_id_eia.unique())

        # get the hourly cems data for the partial plants and aggregate by plant-hour to use for shaping
        partial_cems_profiles = (
            cems[cems["plant_id_eia"].isin(partial_cems_plant_ids)]
            .groupby(["plant_id_eia", "report_date", "datetime_utc"], dropna=False)[
                ["gross_generation_mwh", "fuel_consumed_mmbtu"]
            ]
            .sum()
            .reset_index()
        )
        # add a column for flat profiles
        partial_cems_profiles["flat_profile"] = 1
        # convert the profiles to a percent
        partial_cems_profiles = convert_profile_to_percent(
            partial_cems_profiles,
            group_keys=["plant_id_eia"],
            columns_to_convert=[
                "gross_generation_mwh",
                "fuel_consumed_mmbtu",
                "flat_profile",
            ],
        )
        partial_cems_profiles = partial_cems_profiles.rename(
            columns={
                "gross_generation_mwh": "generation_profile",
                "fuel_consumed_mmbtu": "fuel_profile",
            }
        )

        # prepare the profiles
        # generation or fuel profiles will be missing for a month if there was zero generation or fuel reported for that month
        # if we are missing a profile, try filling it with the other profile (e.g. fill generation with fuel profile)
        partial_cems_profiles["generation_profile"] = partial_cems_profiles[
            "generation_profile"
        ].fillna(partial_cems_profiles["fuel_profile"])
        partial_cems_profiles["fuel_profile"] = partial_cems_profiles[
            "fuel_profile"
        ].fillna(partial_cems_profiles["generation_profile"])
        # if the profile is still missing, fill it using a flat profile
        partial_cems_profiles["generation_profile"] = partial_cems_profiles[
            "generation_profile"
        ].fillna(partial_cems_profiles["flat_profile"])
        partial_cems_profiles["fuel_profile"] = partial_cems_profiles[
            "fuel_profile"
        ].fillna(partial_cems_profiles["flat_profile"])

        # merge the profiles into the monthly data
        shaped_partial_plants = eia_data_to_shape.merge(
            partial_cems_profiles,
            how="left",
            on=["plant_id_eia", "report_date"],
            validate="m:m",
        )

        # where monthly net generation is negative, replace the generation profile with a flat profile
        shaped_partial_plants.loc[
            shaped_partial_plants["net_generation_mwh"] < 0, "generation_profile"
        ] = shaped_partial_plants.loc[
            shaped_partial_plants["net_generation_mwh"] < 0, "flat_profile"
        ]

        # check that no profiles contain NA values
        missing_profiles = shaped_partial_plants[
            shaped_partial_plants["generation_profile"].isna()
            | shaped_partial_plants["fuel_profile"].isna()
        ]

        if len(missing_profiles) > 0:
            logger.warning(
                "Certain partial CEMS plants are missing hourly profile data. This will result in inaccurate results"
            )
        # check that all profiles add to 1 for each month
        incorrect_profiles = (
            shaped_partial_plants.groupby(SUBPLANT_KEYS)[
                ["generation_profile", "fuel_profile"]
            ]
            .sum()
            .reset_index()
        )
        incorrect_profiles = incorrect_profiles[
            (~np.isclose(incorrect_profiles["generation_profile"], 1))
            | (~np.isclose(incorrect_profiles["fuel_profile"], 1))
        ]

        if len(incorrect_profiles) > 0:
            logger.warning(
                "Certain partial CEMS profiles do not add to 100%. This will result in inaccurate results"
            )

        # shape the profiles
        for col in DATA_COLUMNS:
            # use the generation profile to shape net generation data, otherwise use the fuel profile
            if col == "net_generation_mwh":
                profile_to_use = "generation_profile"
            else:
                profile_to_use = "fuel_profile"

            shaped_partial_plants[col] = (
                shaped_partial_plants[col] * shaped_partial_plants[profile_to_use]
            )

        # remove the intermediate columns in-place
        shaped_partial_plants.drop(
            columns=["generation_profile", "fuel_profile", "flat_profile"],
            inplace=True,
        )

        # validate that the shaping process did not alter the data
        validation.validate_shaped_totals(
            shaped_partial_plants,
            eia_data_to_shape,
            year,
            group_keys=["plant_id_eia", "subplant_id"],
        )

    else:
        shaped_partial_plants = pd.DataFrame(
            columns=(
                ["plant_id_eia", "subplant_id", "report_date", "datetime_utc"]
                + DATA_COLUMNS
            )
        )
    return shaped_partial_plants


def shape_partial_cems_subplants(cems, eia923_allocated, year):
    """Scales CEMS subplant data for which there is partial units reporting.

    Returns:
        cems_data: cems dataframe with partial_cems subplant-months removed
        partial_cems_shaped: dataframe with hourly data from EIA scaled using partial
        cems data
    """
    SUBPLANT_KEYS = ["report_date", "plant_id_eia", "subplant_id"]

    # identify all of the partial cems plants and group by subplant-month
    eia_data_to_shape = eia923_allocated.loc[
        eia923_allocated.hourly_data_source == "partial_cems_subplant"
    ].copy()
    # if there is no data in the partial cems dataframe, skip.
    if len(eia_data_to_shape) > 0:
        # NOTE: missing values are intentionally treated as zero here, since the logic
        # used to scale or shift the CEMS data below requires a value for each column
        eia_data_to_shape = (
            eia_data_to_shape.groupby(SUBPLANT_KEYS, dropna=False)[DATA_COLUMNS]
            .sum()
            .reset_index()
        )

        # split the cems data into partial cems and cems
        cems = cems.merge(
            eia_data_to_shape[SUBPLANT_KEYS],
            how="outer",
            on=SUBPLANT_KEYS,
            indicator="data_source",
            validate="m:1",
        )
        if len(cems[cems["data_source"] == "right_only"]) > 0:
            raise UserWarning(
                " At least one subplant-month identified as partial_cems does not exist in the cems data."
            )
        partial_cems_data = cems[cems["data_source"] == "both"].copy()
        # Hg is never kept for partial CEMS subplants (see
        # `data_cleaning.remove_incomplete_hg_data()`)
        partial_cems_data.drop(columns=["data_source", "hg_mass_lb"], inplace=True)
        cems = cems[cems["data_source"] == "left_only"]
        cems.drop(columns=["data_source"], inplace=True)

        # merge cems gross generation and fuel consumption totals into the EIA totals
        # these will be used to scale the EIA data
        partial_cems_totals = (
            partial_cems_data.groupby(SUBPLANT_KEYS, dropna=False)[
                ["gross_generation_mwh", "fuel_consumed_mmbtu"]
            ]
            .sum()
            .reset_index()
        )
        eia_data_to_shape = eia_data_to_shape.merge(
            partial_cems_totals,
            how="left",
            on=SUBPLANT_KEYS,
            validate="1:1",
            suffixes=(None, "_cems"),
        )

        partial_cems_shaped = partial_cems_data.copy()

        # shape the cems data
        for index, row in eia_data_to_shape.iterrows():
            plant_id = row.plant_id_eia
            subplant_id = row.subplant_id
            report_date = row.report_date

            for eia_column in DATA_COLUMNS:
                # we will shape net generation data based on the cems gross gen profile
                if eia_column == "net_generation_mwh":
                    cems_total_column = "gross_generation_mwh"
                    cems_column = "gross_generation_mwh"
                # all other fuel and emissions data will be shaped using the fuel profile
                else:
                    cems_total_column = "fuel_consumed_mmbtu_cems"
                    cems_column = "fuel_consumed_mmbtu"

                # if both values are zero, do nothing since the profile is already zero
                if (row[eia_column] == 0) & (row[cems_total_column] == 0):
                    partial_cems_shaped = set_value_to_zero(
                        partial_cems_shaped,
                        partial_cems_data,
                        report_date,
                        plant_id,
                        subplant_id,
                        eia_column,
                    )
                # if the eia data is positive, but the cems data is zero, use the fuel data to shape it
                elif (
                    (row[eia_column] > 0)
                    & (row[cems_total_column] == 0)
                    & (row["fuel_consumed_mmbtu_cems"] != 0)
                ):
                    cems_column = "fuel_consumed_mmbtu"
                    scaling_factor = row[eia_column] / row["fuel_consumed_mmbtu_cems"]
                    partial_cems_shaped = scale_data(
                        partial_cems_shaped,
                        partial_cems_data,
                        report_date,
                        plant_id,
                        subplant_id,
                        eia_column,
                        cems_column,
                        scaling_factor,
                    )
                # if the eia data is positive and the cems fuel is zero, but there is
                # cems generation, use the generation data to shape it. This happens
                # when units only report generation to CEMS. This only applies to
                # fuel and emissions, since net generation is already shaped with the
                # cems generation data when it is positive (see the last case below)
                elif (
                    (row[eia_column] > 0)
                    & (row[cems_total_column] == 0)
                    & (row["fuel_consumed_mmbtu_cems"] == 0)
                    & (row["gross_generation_mwh"] > 0)
                ):
                    cems_column = "gross_generation_mwh"
                    scaling_factor = row[eia_column] / row["gross_generation_mwh"]
                    partial_cems_shaped = scale_data(
                        partial_cems_shaped,
                        partial_cems_data,
                        report_date,
                        plant_id,
                        subplant_id,
                        eia_column,
                        cems_column,
                        scaling_factor,
                    )
                # if the eia data is positive but all cems data is zero, assign a flat profile
                elif (
                    (row[eia_column] > 0)
                    & (row[cems_total_column] == 0)
                    & (row["fuel_consumed_mmbtu_cems"] == 0)
                ):
                    shift_factor = row[eia_column] - row[cems_total_column]
                    partial_cems_shaped = shift_data(
                        partial_cems_shaped,
                        partial_cems_data,
                        report_date,
                        plant_id,
                        subplant_id,
                        eia_column,
                        cems_column,
                        shift_factor,
                    )
                # if the eia value is negative (should only be for net generation), shift data
                elif row[eia_column] < 0:
                    shift_factor = row[eia_column] - row[cems_total_column]
                    partial_cems_shaped = shift_data(
                        partial_cems_shaped,
                        partial_cems_data,
                        report_date,
                        plant_id,
                        subplant_id,
                        eia_column,
                        cems_column,
                        shift_factor,
                    )
                # if the eia net generation is zero and cems gross generation is positive, shift the data
                elif (
                    (eia_column == "net_generation_mwh")
                    & (row[eia_column] == 0)
                    & (row[cems_total_column] > 0)
                ):
                    shift_factor = row[eia_column] - row[cems_total_column]
                    partial_cems_shaped = shift_data(
                        partial_cems_shaped,
                        partial_cems_data,
                        report_date,
                        plant_id,
                        subplant_id,
                        eia_column,
                        cems_column,
                        shift_factor,
                    )
                # if both values are positive, scale the data
                elif (row[eia_column] >= 0) & (row[cems_total_column] > 0):
                    scaling_factor = row[eia_column] / row[cems_total_column]
                    partial_cems_shaped = scale_data(
                        partial_cems_shaped,
                        partial_cems_data,
                        report_date,
                        plant_id,
                        subplant_id,
                        eia_column,
                        cems_column,
                        scaling_factor,
                    )
                else:
                    raise UserWarning(
                        f"Uncategorized combination of {eia_column} data for plant {plant_id} subplant {subplant_id} in {report_date}:\n   EIA data is {row[eia_column]} and CEMS data is {row[cems_total_column]}"
                    )

        # validate that the scaled totals match
        validation.validate_shaped_totals(
            partial_cems_shaped,
            eia_data_to_shape,
            year,
            group_keys=["plant_id_eia", "subplant_id"],
        )

        partial_cems_shaped.drop(
            columns=["steam_load_lbs", "gross_generation_mwh"],
            errors="ignore",
            inplace=True,
        )

        partial_cems_shaped = apply_dtypes(partial_cems_shaped)
    else:
        partial_cems_shaped = pd.DataFrame(
            columns=(
                ["plant_id_eia", "subplant_id", "report_date", "datetime_utc"]
                + DATA_COLUMNS
            )
        )

    return cems, partial_cems_shaped


def set_value_to_zero(
    partial_cems_shaped,
    partial_cems_data,
    report_date,
    plant_id,
    subplant_id,
    eia_column,
):
    """Used by `scale_partial_cems_data` to set a shaped value to all zeros."""
    partial_cems_shaped.loc[
        (partial_cems_shaped.report_date == report_date)
        & (partial_cems_shaped.plant_id_eia == plant_id)
        & (partial_cems_shaped.subplant_id == subplant_id),
        eia_column,
    ] = 0

    return partial_cems_shaped


def scale_data(
    partial_cems_shaped,
    partial_cems_data,
    report_date,
    plant_id,
    subplant_id,
    eia_column,
    cems_column,
    scaling_factor,
):
    """Used by `scale_partial_cems_data` to shape data using a scaling factor."""
    partial_cems_shaped.loc[
        (partial_cems_shaped.report_date == report_date)
        & (partial_cems_shaped.plant_id_eia == plant_id)
        & (partial_cems_shaped.subplant_id == subplant_id),
        eia_column,
    ] = (
        partial_cems_data.loc[
            (partial_cems_data.report_date == report_date)
            & (partial_cems_data.plant_id_eia == plant_id)
            & (partial_cems_data.subplant_id == subplant_id),
            cems_column,
        ]
        * scaling_factor
    )

    return partial_cems_shaped


def shift_data(
    partial_cems_shaped,
    partial_cems_data,
    report_date,
    plant_id,
    subplant_id,
    eia_column,
    cems_column,
    shift_factor,
):
    """Used by `scale_partial_cems_data` to shape data using a shift factor."""
    # get a count of the number of hours
    number_of_hours = len(
        partial_cems_data.loc[
            (partial_cems_data.report_date == report_date)
            & (partial_cems_data.plant_id_eia == plant_id)
            & (partial_cems_data.subplant_id == subplant_id),
            cems_column,
        ]
    )
    # divide the scaling factor by the number of hours to get the hourly shift
    hourly_shift = shift_factor / number_of_hours
    # add the shift factor to the hourly profile
    partial_cems_shaped.loc[
        (partial_cems_shaped.report_date == report_date)
        & (partial_cems_shaped.plant_id_eia == plant_id)
        & (partial_cems_shaped.subplant_id == subplant_id),
        eia_column,
    ] = (
        partial_cems_data.loc[
            (partial_cems_data.report_date == report_date)
            & (partial_cems_data.plant_id_eia == plant_id)
            & (partial_cems_data.subplant_id == subplant_id),
            cems_column,
        ]
        + hourly_shift
    )

    return partial_cems_shaped


# STORAGE PROFILES
################################################################################


def calculate_storage_profiles(
    net_generation_by_energy_source: pd.DataFrame,
    operations: pd.DataFrame,
    monthly_eia_data_to_shape: pd.DataFrame,
    monthly_storage_data: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
    cutover_dates: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Coordinating function for calculating hourly discharging and charging profiles
    for energy storage.

    Storage doesn't report to CEMS, so its hourly data is shaped from its monthly
    EIA-923 data, including battery storage at plants where other units report to CEMS
    (see `data_cleaning.identify_partial_cems_plants`).

    Storage subplants are shaped with the profiles of their storage shaping category
    (see `assign_storage_shaping_category`). Each BA's own profiles come from EIA-930:
    its battery and pumped storage series (`calculate_eia930_storage_series`), its
    "other" category for BAs that still report batteries there
    (`calculate_storage_series_from_other`), and the batteries backed out of solar or
    wind with integrated battery storage (`calculate_integrated_storage_series`). A
    series is only used in months when it looks like storage
    (`identify_usable_storage_series`); otherwise the profile is imputed
    (`select_storage_profiles`).

    Args:
        net_generation_by_energy_source (pd.DataFrame): reconciled EIA-930 generation
            by energy source.
        operations (pd.DataFrame): reconciled EIA-930 operations, with "demand_mwh".
        monthly_eia_data_to_shape (pd.DataFrame): monthly, subplant-level EIA data for
            subplants that only report to EIA-923, with `STORAGE_DATA_COLUMNS` and
            `STORAGE_SHAPING_COLUMNS`. The volume checks use the volumes to shape.
        monthly_storage_data (pd.DataFrame): monthly charging and discharging of every
            storage subplant, from
            `energy_storage.create_monthly_energy_storage_data`.
        plant_attributes (pd.DataFrame): table of plant-level static attributes.
        primary_fuel_table (pd.DataFrame): table of primary fuels by generator.
        year (int): the data year.
        cutover_dates (pd.DataFrame | None, optional): when each BA started to report
            each new EIA-930 energy source, from
            `eia930.calculate_energy_source_cutover_dates`. Defaults to None.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame]: the hourly profiles (in MW) for each BA,
            storage shaping category and month, with "ba_code", "fuel_category",
            "datetime_utc", "datetime_local", "report_date", `STORAGE_PROFILE_COLUMNS`,
            "profile" (the discharging profile, used for the other data columns),
            "profile_method" (of the discharging profile) and
            "storage_charge_profile_method"; and the BA-months whose EIA-930 "other"
            category is used for battery storage ("ba_code" and "report_date").
    """
    eia930_generation = assign_local_time_and_category_to_eia930_data(
        net_generation_by_energy_source, year, cutover_dates
    )
    # only keep the hours in each BA's local year
    eia930_generation = eia930_generation[
        eia930_generation["datetime_local"].str[:4].astype(int) == year
    ]
    # all storage, for the EIA-923 ratios and losses, and the storage whose monthly data
    # is shaped, for the volume checks
    monthly_storage_by_ba = aggregate_storage_data_to_ba(
        monthly_storage_data, plant_attributes, primary_fuel_table, year
    )
    monthly_storage_to_shape = aggregate_storage_data_to_ba(
        monthly_eia_data_to_shape,
        plant_attributes,
        primary_fuel_table,
        year,
        storage_columns=STORAGE_SHAPING_COLUMNS,
    )

    eia930_storage_series = calculate_eia930_storage_series(eia930_generation)
    # without any series, the empty EIA-930 series keeps the columns and their types
    storage_series = [
        series
        for series in [
            eia930_storage_series,
            calculate_storage_series_from_other(
                eia930_generation, eia930_storage_series, monthly_storage_by_ba
            ),
            calculate_integrated_storage_series(
                eia930_generation, monthly_storage_by_ba
            ),
        ]
        if len(series) > 0
    ] or [eia930_storage_series]
    storage_series = identify_usable_storage_series(
        pd.concat(storage_series, ignore_index=True), monthly_storage_to_shape
    )
    other_storage_months = (
        storage_series.loc[
            (storage_series["method"] == "other_residual_profile")
            & storage_series[STORAGE_PROFILE_COLUMNS].notna().any(axis=1),
            ["ba_code", "report_date"],
        ]
        .drop_duplicates()
        .reset_index(drop=True)
    )

    # profiles for every month of the year, so that plants in a different timezone
    # than their BA can borrow hours from the adjacent month
    storage_fleet_months = (
        monthly_storage_to_shape[["ba_code", "fuel_category"]]
        .drop_duplicates()
        .merge(
            pd.DataFrame(
                {
                    "report_date": pd.date_range(
                        f"{year}-01-01", periods=12, freq="MS"
                    ).astype("datetime64[s]")
                }
            ),
            how="cross",
        )
    )
    storage_profiles = select_storage_profiles(
        storage_fleet_months,
        storage_series,
        calculate_net_load_storage_proxy(operations, eia930_generation),
        year,
    )
    logger.info(
        "Methods used for storage discharging and charging profiles (count of "
        "ba-months):\n"
        + storage_profiles.groupby(
            ["fuel_category", "profile_method", "storage_charge_profile_method"],
            dropna=False,
        )[["ba_code", "report_date"]]
        .apply(lambda months: len(months.drop_duplicates()))
        .to_string()
    )
    return storage_profiles, other_storage_months


def assign_storage_shaping_category(
    subplant_data: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    fuel_category_col: str = "fuel_category",
) -> pd.DataFrame:
    """Replaces the "storage" fuel category of storage subplants with the storage
    shaping category whose profiles shape them.

    Pumped storage (prime mover PS) is "pumped_storage". Other storage at plants with
    integrated storage (`EIA930_INTEGRATED_STORAGE_CATEGORIES`, as for solar and wind
    in `helpers.assign_fuel_category_to_esc`) is "solar_w_integrated_battery_storage"
    if the plant has solar, or "wind_w_integrated_battery_storage" if it has wind. All
    other storage is "battery_storage".

    Args:
        subplant_data (pd.DataFrame): data with "plant_id_eia", "subplant_id" and
            `fuel_category_col` columns.
        primary_fuel_table (pd.DataFrame): table of primary fuels by generator, with
            "subplant_primary_prime_mover_code", "plant_storage_category" and
            "energy_source_code" columns.
        fuel_category_col (str, optional): the fuel category column to update.
            Defaults to "fuel_category".

    Returns:
        pd.DataFrame: `subplant_data` with the storage shaping category instead of
            "storage" in `fuel_category_col`.
    """
    categories = primary_fuel_table.copy()[
        [
            "plant_id_eia",
            "subplant_id",
            "subplant_primary_prime_mover_code",
            "plant_storage_category",
        ]
    ].drop_duplicates(subset=["plant_id_eia", "subplant_id"])
    categories = categories.merge(
        primary_fuel_table.assign(
            has_solar=primary_fuel_table["energy_source_code"] == "SUN",
            has_wind=primary_fuel_table["energy_source_code"] == "WND",
        )
        .groupby("plant_id_eia", dropna=False)[["has_solar", "has_wind"]]
        .any()
        .reset_index(),
        how="left",
        on="plant_id_eia",
        validate="m:1",
    )
    is_integrated = categories["plant_storage_category"].isin(
        EIA930_INTEGRATED_STORAGE_CATEGORIES
    )
    categories["storage_shaping_category"] = np.select(
        [
            # some subplants are missing a prime mover code
            categories["subplant_primary_prime_mover_code"].eq("PS").fillna(False),
            is_integrated & categories["has_solar"].eq(True),
            is_integrated & categories["has_wind"].eq(True),
        ],
        [
            "pumped_storage",
            "solar_w_integrated_battery_storage",
            "wind_w_integrated_battery_storage",
        ],
        "battery_storage",
    )
    subplant_data = subplant_data.merge(
        categories[["plant_id_eia", "subplant_id", "storage_shaping_category"]],
        how="left",
        on=["plant_id_eia", "subplant_id"],
        validate="m:1",
    )
    is_storage = subplant_data[fuel_category_col] == "storage"
    subplant_data.loc[is_storage, fuel_category_col] = subplant_data.loc[
        is_storage, "storage_shaping_category"
    ]
    return subplant_data.drop(columns="storage_shaping_category")


def aggregate_storage_data_to_ba(
    subplant_data: pd.DataFrame,
    plant_attributes: pd.DataFrame,
    primary_fuel_table: pd.DataFrame,
    year: int,
    storage_columns: list[str] = STORAGE_DATA_COLUMNS,
) -> pd.DataFrame:
    """Adds up the monthly charging and discharging of storage subplants by BA and
    storage shaping category.

    Args:
        subplant_data (pd.DataFrame): monthly subplant data with `storage_columns`.
        plant_attributes (pd.DataFrame): table of plant-level static attributes.
        primary_fuel_table (pd.DataFrame): table of primary fuels by generator.
        year (int): the data year.
        storage_columns (list[str], optional): the charge and discharge columns of
            `subplant_data`, in the same order as `STORAGE_DATA_COLUMNS`, e.g.
            `STORAGE_SHAPING_COLUMNS` for the volumes that storage is shaped with.
            Defaults to `STORAGE_DATA_COLUMNS`.

    Returns:
        pd.DataFrame: monthly `STORAGE_DATA_COLUMNS` by "ba_code", "fuel_category"
            (the storage shaping category) and "report_date".
    """
    storage = assign_storage_shaping_category(
        assign_fleet_to_subplant_data(
            subplant_data,
            plant_attributes,
            primary_fuel_table,
            year,
            ba_col="ba_code",
            primary_fuel_col="subplant_primary_fuel_from_capacity_mw",
            fuel_category_col="fuel_category",
        ),
        primary_fuel_table,
    )
    storage = (
        storage[storage["fuel_category"].isin(STORAGE_SHAPING_CATEGORIES)]
        .groupby(["ba_code", "fuel_category", "report_date"], dropna=False)[
            storage_columns
        ]
        .sum(min_count=1)
        .rename(columns=dict(zip(storage_columns, STORAGE_DATA_COLUMNS)))
        .reset_index()
    )
    storage["report_date"] = storage["report_date"].astype("datetime64[s]")
    return storage


def calculate_eia930_storage_series(eia930_generation: pd.DataFrame) -> pd.DataFrame:
    """Calculates each BA's hourly battery and pumped storage discharging and charging
    from its EIA-930 storage energy sources, in the months after it switched to
    reporting them.

    Battery storage includes the battery, unknown (which some BAs use for charging)
    and other energy storage energy sources.

    Args:
        eia930_generation (pd.DataFrame): EIA-930 generation by energy source, from
            `eia930.assign_local_time_and_category_to_eia930_data`.

    Returns:
        pd.DataFrame: hourly `STORAGE_PROFILE_COLUMNS` (in MW) by
            `STORAGE_SERIES_KEYS`, with a "method" column.
    """
    storage = eia930_generation[
        eia930_generation["fuel_category_eia930"].isin(
            ["battery_storage", "other_energy_storage", "pumped_storage"]
        )
    ]
    storage = calculate_discharge_and_charge(
        storage.assign(
            fuel_category=storage["fuel_category_eia930"].replace(
                {"other_energy_storage": "battery_storage"}
            )
        )
    )
    return storage.assign(method="eia930_profile")


def calculate_discharge_and_charge(data: pd.DataFrame) -> pd.DataFrame:
    """Splits hourly net generation of storage into discharging (the positive part)
    and charging (the negative part, made positive).

    The split is done for each energy source before adding them up, so that a BA that
    reports discharging and charging as separate energy sources keeps both.

    Args:
        data (pd.DataFrame): hourly "net_generation_mwh_930" with
            `STORAGE_SERIES_KEYS`, and optionally one row per energy source.

    Returns:
        pd.DataFrame: hourly `STORAGE_PROFILE_COLUMNS` by `STORAGE_SERIES_KEYS`.
    """
    return (
        data.assign(
            storage_discharge_profile=data["net_generation_mwh_930"].clip(lower=0),
            storage_charge_profile=(-data["net_generation_mwh_930"]).clip(lower=0),
        )
        .groupby(STORAGE_SERIES_KEYS, dropna=False)[STORAGE_PROFILE_COLUMNS]
        .sum(min_count=1)
        .reset_index()
    )


def calculate_storage_series_from_other(
    eia930_generation: pd.DataFrame,
    eia930_storage_series: pd.DataFrame,
    monthly_storage_by_ba: pd.DataFrame,
) -> pd.DataFrame:
    """Calculates hourly battery discharging and charging from the EIA-930 "other"
    category of BAs that still report their batteries there.

    For BAs whose "other" is mostly battery storage, "other" is used for battery storage
    until the BA switched to reporting it separately. In 2025, CISO is the only BA
    whose "other" clearly shows both battery charging and discharging. The rest of "other" (e.g. geothermal and biomass) is
    assumed to be flat within the month. Its size is uncertain, so it is set so that
    the remainder discharges and charges in the same ratio as the BA's batteries in
    EIA-923 (see `calculate_offset_for_discharge_charge_ratio`).

    Args:
        eia930_generation (pd.DataFrame): EIA-930 generation by energy source, from
            `eia930.assign_local_time_and_category_to_eia930_data`.
        eia930_storage_series (pd.DataFrame): the BAs' own storage series, from
            `calculate_eia930_storage_series`, which show when a BA switched.
        monthly_storage_by_ba (pd.DataFrame): monthly storage data by BA and storage
            shaping category, from `aggregate_storage_data_to_ba`.

    Returns:
        pd.DataFrame: hourly battery `STORAGE_PROFILE_COLUMNS` (in MW) by
            `STORAGE_SERIES_KEYS`, with a "method" column.
    """
    # BAs whose "other" category is mostly battery storage until they report battery
    # storage separately
    other_battery_storage_bas = ["CISO"]
    month_keys = ["ba_code", "report_date"]
    other = (
        eia930_generation[
            (eia930_generation["fuel_category_eia930"] == "other")
            & eia930_generation["ba_code"].isin(other_battery_storage_bas)
        ]
        .groupby(
            ["ba_code", "datetime_utc", "datetime_local", "report_date"], dropna=False
        )["net_generation_mwh_930"]
        .sum(min_count=1)
        .reset_index()
    )
    # only the months before the BA switched to reporting battery storage
    other = other.merge(
        eia930_storage_series.loc[
            eia930_storage_series["fuel_category"] == "battery_storage", month_keys
        ].drop_duplicates(),
        how="left",
        on=month_keys,
        validate="m:1",
        indicator="switched",
    )
    other = other[other["switched"] == "left_only"]

    # the ratio of discharging to charging of the BA's batteries in EIA-923
    battery_ratio = (
        monthly_storage_by_ba[
            monthly_storage_by_ba["fuel_category"] != "pumped_storage"
        ]
        .groupby(month_keys, dropna=False)[STORAGE_DATA_COLUMNS]
        .sum(min_count=1)
    )
    battery_ratio = (
        battery_ratio["storage_discharge_mwh"] / battery_ratio["storage_charge_mwh"]
    ).rename("discharge_charge_ratio")
    other = other.join(battery_ratio, on=month_keys, how="inner")
    other = other[
        np.isfinite(other["discharge_charge_ratio"])
        & (other["discharge_charge_ratio"] > 0)
    ]
    if len(other) == 0:
        return pd.DataFrame()

    offsets = (
        other.groupby(month_keys, dropna=False)
        .apply(
            lambda month: calculate_offset_for_discharge_charge_ratio(
                month["net_generation_mwh_930"].to_numpy(),
                month["discharge_charge_ratio"].iloc[0],
            ),
            include_groups=False,
        )
        .rename("offset")
    )
    other = other.join(offsets, on=month_keys)
    other["net_generation_mwh_930"] = other["net_generation_mwh_930"] - other["offset"]
    return calculate_discharge_and_charge(
        other.assign(fuel_category="battery_storage")
    ).assign(method="other_residual_profile")


def calculate_offset_for_discharge_charge_ratio(
    values: np.ndarray, target_ratio: float
) -> float:
    """Finds by bisection the constant that, subtracted from hourly values, gives a
    target ratio of positive to negative energy.

    Args:
        values (np.ndarray): hourly values, e.g. net generation in MWh.
        target_ratio (float): the target ratio of the sum of the positive parts to the
            sum of the negative parts (made positive).

    Returns:
        float: the offset.
    """
    values = values[np.isfinite(values)]
    low, high = values.min(), values.max()
    for _ in range(100):
        offset = (low + high) / 2
        shifted = values - offset
        if shifted.clip(min=0).sum() > target_ratio * (-shifted).clip(min=0).sum():
            low = offset
        else:
            high = offset
    return (low + high) / 2


def calculate_integrated_storage_series(
    eia930_generation: pd.DataFrame, monthly_storage_by_ba: pd.DataFrame
) -> pd.DataFrame:
    """Backs out the hourly discharging and charging of batteries integrated with
    solar or wind from each BA's EIA-930 solar or wind with integrated battery storage.

    The combined series is the output of the generators and their batteries. In the
    months after the BA switched to reporting it, the generators' part is estimated
    with the BA's plain solar (or wind) profile, scaled so that its monthly energy
    equals the combined series plus the batteries' monthly losses from EIA-923
    (charging minus discharging):

        battery net = combined - k * plain,  k = (sum(combined) + losses) / sum(plain)

    Months in which the combined or plain series add up to zero or less are left out.

    Args:
        eia930_generation (pd.DataFrame): EIA-930 generation by energy source, from
            `eia930.assign_local_time_and_category_to_eia930_data`.
        monthly_storage_by_ba (pd.DataFrame): monthly storage data by BA and storage
            shaping category, from `aggregate_storage_data_to_ba`.

    Returns:
        pd.DataFrame: hourly `STORAGE_PROFILE_COLUMNS` (in MW) by
            `STORAGE_SERIES_KEYS`, with a "method" column.
    """
    month_keys = ["ba_code", "report_date"]
    hourly_keys = ["ba_code", "datetime_utc", "datetime_local", "report_date"]
    # the EIA-930 energy source with the plain solar or wind profile, which is
    # subtracted from solar or wind with integrated battery storage
    plain_energy_sources = {
        "solar_w_integrated_battery_storage": "solar",
        "wind_w_integrated_battery_storage": "wind",
    }
    integrated_series = []
    for category, plain_energy_source in plain_energy_sources.items():
        data = (
            eia930_generation[eia930_generation["fuel_category_eia930"] == category]
            .groupby(hourly_keys, dropna=False)["net_generation_mwh_930"]
            .sum(min_count=1)
            .rename("combined_mwh")
            .reset_index()
            .merge(
                eia930_generation[
                    eia930_generation["generation_energy_source"] == plain_energy_source
                ]
                .groupby(["ba_code", "datetime_utc"], dropna=False)[
                    "net_generation_mwh_930"
                ]
                .sum(min_count=1)
                .clip(lower=0)
                .rename("plain_mwh")
                .reset_index(),
                how="left",
                on=["ba_code", "datetime_utc"],
                validate="1:1",
            )
        )
        monthly = data.groupby(month_keys, dropna=False)[
            ["combined_mwh", "plain_mwh"]
        ].sum(min_count=1)
        losses = monthly_storage_by_ba[
            monthly_storage_by_ba["fuel_category"] == category
        ].set_index(month_keys)
        # blank losses mean that there is no EIA-923 data for the batteries, so
        # assume that they had no losses
        monthly["scaling_factor"] = (
            monthly["combined_mwh"]
            + (losses["storage_charge_mwh"] - losses["storage_discharge_mwh"])
            .reindex(monthly.index)
            .fillna(0)
        ) / monthly["plain_mwh"]
        monthly = monthly[
            (monthly["combined_mwh"] > 0)
            & (monthly["plain_mwh"] > 0)
            & (monthly["scaling_factor"] > 0)
        ]
        data = data.join(monthly["scaling_factor"], on=month_keys, how="inner")
        # a blank plain solar or wind value means that there is none to back out
        data["net_generation_mwh_930"] = data["combined_mwh"] - data[
            "scaling_factor"
        ] * data["plain_mwh"].fillna(0)
        if len(data) > 0:
            integrated_series.append(
                calculate_discharge_and_charge(data.assign(fuel_category=category))
            )
    if len(integrated_series) == 0:
        return pd.DataFrame()
    return pd.concat(integrated_series, ignore_index=True).assign(
        method="integrated_residual_profile"
    )


def identify_usable_storage_series(
    storage_series: pd.DataFrame, monthly_storage_to_shape: pd.DataFrame
) -> pd.DataFrame:
    """Blanks the months of each storage series that don't look like storage or that
    represent too little of the storage they would shape.

    Some EIA-930 storage series only cover a few batteries, report only one
    direction, or (when backed out of another category) aren't storage. A series is
    used in a month if:
        - for a BA's own EIA-930 series, it discharges at most 1.1 times what it
          charges. Round-trip losses, and batteries that charge while others discharge
          in the same hour, only lower this ratio, so higher ratios mean that charging
          is missing. Series backed out of other categories are sized from EIA-923's
          ratio.
        - both directions happen on at least half of the days (the smaller direction
          is at least a tenth of the larger)
        - its energy is at least 20% of the EIA-923 energy of the storage it shapes
    Some BAs (e.g. ISNE) report no charging in EIA-930. For a month without any
    charging, the discharging is used if it passes the volume check against EIA-923
    discharging. Battery series are compared with all battery-type storage in the BA,
    other series with the storage of their category.

    Args:
        storage_series (pd.DataFrame): hourly `STORAGE_PROFILE_COLUMNS` by
            `STORAGE_SERIES_KEYS`, with a "method" column.
        monthly_storage_to_shape (pd.DataFrame): monthly `STORAGE_DATA_COLUMNS` of the
            storage to shape, by "ba_code", "fuel_category" and
            "report_date".

    Returns:
        pd.DataFrame: `storage_series`, blank in the months and directions that aren't
            used.
    """
    # the maximum ratio of discharging to charging of a BA's own EIA-930 series.
    # Round-trip losses make discharging less than charging, so a higher ratio means that
    # charging is missing or reported elsewhere.
    max_discharge_charge_ratio = 1.1
    # the minimum ratio of the smaller to the larger of a day's discharging and charging
    # for the day to count as one on which the series both charges and discharges
    min_daily_balance = 0.1
    # the minimum share of the month's days on which the series both charges and
    # discharges
    min_share_of_balanced_days = 0.5
    # the minimum energy of the series (discharging plus charging) as a share of the
    # EIA-923 discharging plus charging of the storage it shapes
    min_volume_ratio = 0.2

    month_keys = ["ba_code", "fuel_category", "method", "report_date"]
    if len(storage_series) == 0:
        return storage_series
    eia923_volumes = pd.concat(
        [
            monthly_storage_to_shape[
                monthly_storage_to_shape["fuel_category"] != "pumped_storage"
            ]
            .groupby(["ba_code", "report_date"], dropna=False)[STORAGE_DATA_COLUMNS]
            .sum(min_count=1)
            .reset_index()
            .assign(fuel_category="battery_storage"),
            monthly_storage_to_shape[
                monthly_storage_to_shape["fuel_category"] != "battery_storage"
            ],
        ],
        ignore_index=True,
    )

    daily = (
        storage_series.assign(day=storage_series["datetime_local"].str[:10])
        .groupby(month_keys + ["day"], dropna=False)[STORAGE_PROFILE_COLUMNS]
        .sum()
    )
    daily["is_balanced"] = (daily.max(axis=1) > 0) & (
        daily.min(axis=1) >= min_daily_balance * daily.max(axis=1)
    )
    monthly = (
        daily.groupby(month_keys, dropna=False)
        .agg(
            discharge=("storage_discharge_profile", "sum"),
            charge=("storage_charge_profile", "sum"),
            share_of_balanced_days=("is_balanced", "mean"),
        )
        .reset_index()
        .merge(
            eia923_volumes,
            how="left",
            on=["ba_code", "fuel_category", "report_date"],
            validate="m:1",
        )
    )
    # blank EIA-923 data fails the volume checks, since there is nothing to compare to
    has_both_directions = (
        (
            (monthly["method"] != "eia930_profile")
            | (monthly["discharge"] <= max_discharge_charge_ratio * monthly["charge"])
        )
        & (monthly["share_of_balanced_days"] >= min_share_of_balanced_days)
        & (
            monthly["discharge"] + monthly["charge"]
            >= min_volume_ratio
            * (monthly["storage_discharge_mwh"] + monthly["storage_charge_mwh"])
        )
    )
    has_discharge_only = (
        (monthly["charge"] == 0)
        & (monthly["discharge"] > 0)
        & (monthly["discharge"] >= min_volume_ratio * monthly["storage_discharge_mwh"])
    )
    monthly["use_discharge"] = has_both_directions | has_discharge_only
    monthly["use_charge"] = has_both_directions
    logger.info(
        "Storage series used as profiles (count of ba-months):\n"
        + monthly.assign(
            result=np.select(
                [has_both_directions, has_discharge_only],
                ["used", "discharge only"],
                "not used",
            )
        )
        .groupby(["fuel_category", "method", "result"], dropna=False)
        .size()
        .unstack(fill_value=0)
        .to_string()
    )

    storage_series = storage_series.merge(
        monthly[month_keys + ["use_discharge", "use_charge"]],
        how="left",
        on=month_keys,
        validate="m:1",
    )
    storage_series.loc[
        ~storage_series["use_discharge"], "storage_discharge_profile"
    ] = np.nan
    storage_series.loc[~storage_series["use_charge"], "storage_charge_profile"] = np.nan
    return storage_series.drop(columns=["use_discharge", "use_charge"])


def calculate_net_load_storage_proxy(
    operations: pd.DataFrame, eia930_generation: pd.DataFrame
) -> pd.DataFrame:
    """Calculates hourly discharging and charging profiles for storage from each BA's
    net load.

    Storage tends to charge when net load (EIA-930 demand minus solar and wind,
    including with integrated battery storage) is low, and to discharge when it is
    high. For each BA and local day, hours above the day's average net load get a
    discharging profile proportional to how far above it they are, and hours below it a
    charging profile proportional to how far below.

    Args:
        operations (pd.DataFrame): reconciled EIA-930 operations, with
            "balancing_authority_code_eia", "datetime_utc" and "demand_mwh" columns.
        eia930_generation (pd.DataFrame): EIA-930 generation by energy source in each
            BA's local year, from
            `eia930.assign_local_time_and_category_to_eia930_data`.

    Returns:
        pd.DataFrame: hourly `STORAGE_PROFILE_COLUMNS` (in MW) by "ba_code" and
            "datetime_utc", for BAs with demand data.
    """
    hourly_keys = ["ba_code", "datetime_utc", "datetime_local"]
    demand = operations.rename(columns={"balancing_authority_code_eia": "ba_code"})[
        ["ba_code", "datetime_utc", "demand_mwh"]
    ]
    demand["datetime_utc"] = demand["datetime_utc"].astype("datetime64[ns, UTC]")
    # summing blank solar or wind gives zero: a BA that doesn't report them has none
    solar_and_wind = (
        eia930_generation[
            eia930_generation["generation_energy_source"].isin(
                [
                    "solar",
                    "wind",
                    "solar_w_integrated_battery_storage",
                    "wind_w_integrated_battery_storage",
                ]
            )
        ]
        .groupby(hourly_keys, dropna=False)["net_generation_mwh_930"]
        .sum()
        .rename("solar_and_wind_mwh")
    )
    net_load = (
        eia930_generation[hourly_keys]
        .drop_duplicates()
        .merge(demand, how="inner", on=["ba_code", "datetime_utc"], validate="1:1")
        .join(solar_and_wind, on=hourly_keys)
    )
    # a BA without solar or wind in EIA-930 has none to subtract
    net_load["net_load_mwh"] = net_load["demand_mwh"] - net_load[
        "solar_and_wind_mwh"
    ].fillna(0)
    difference = net_load["net_load_mwh"] - net_load.groupby(
        [net_load["ba_code"], net_load["datetime_local"].str[:10]], dropna=False
    )["net_load_mwh"].transform("mean")
    return net_load[["ba_code", "datetime_utc"]].assign(
        storage_discharge_profile=difference.clip(lower=0),
        storage_charge_profile=(-difference).clip(lower=0),
    )


def select_storage_profiles(
    storage_fleet_months: pd.DataFrame,
    storage_series: pd.DataFrame,
    net_load_proxy: pd.DataFrame,
    year: int,
) -> pd.DataFrame:
    """Selects the discharging and charging profile of each BA, storage shaping
    category and month, separately for each direction.

    The order of preference is:
        1. The BA's own usable series for the category
        2. For storage integrated with solar or wind: the BA's own battery series
        3. The BA's net-load profile ("net_load_proxy", see
           `calculate_net_load_storage_proxy`)
        4. For BAs without EIA-930 demand data: the average of the BAs' own series,
           by local standard time ("national_average"; battery series for integrated
           storage)
        5. A flat profile ("assumed_flat")
    A profile is used in a month if it has a non-zero total and values in at least
    half of the month's hours.

    Args:
        storage_fleet_months (pd.DataFrame): the "ba_code", "fuel_category" (storage
            shaping category) and "report_date" to calculate profiles for.
        storage_series (pd.DataFrame): hourly `STORAGE_PROFILE_COLUMNS` by
            `STORAGE_SERIES_KEYS`, with a "method" column, blank where not usable.
        net_load_proxy (pd.DataFrame): hourly `STORAGE_PROFILE_COLUMNS` by "ba_code"
            and "datetime_utc", from `calculate_net_load_storage_proxy`.
        year (int): the data year.

    Returns:
        pd.DataFrame: hourly profiles, as described in `calculate_storage_profiles`.
    """
    hourly_keys = ["ba_code", "fuel_category", "datetime_utc"]
    month_keys = ["ba_code", "fuel_category", "report_date"]
    base_categories = pd.DataFrame(
        {
            "fuel_category": STORAGE_SHAPING_CATEGORIES,
            "base_category": [
                "pumped_storage" if category == "pumped_storage" else "battery_storage"
                for category in STORAGE_SHAPING_CATEGORIES
            ],
        }
    )
    # each BA's offset from UTC in local standard time, to average across BAs
    standard_offsets = add_local_timezone_offset(
        load_data.load_ba_reference()[["ba_code", "timezone_local"]],
        year,
        timezone_col="timezone_local",
    )[["ba_code", "local_timezone_offset"]]

    # every local hour of the months to calculate profiles for
    storage_hours = []
    for ba in storage_fleet_months["ba_code"].unique():
        local_tz = load_data.ba_timezone(ba=ba, type="local")
        ba_hours = create_local_year_timestamps(year, local_tz).assign(ba_code=ba)
        ba_hours["datetime_local"] = (
            ba_hours["datetime_utc"].dt.tz_convert(local_tz).astype(str)
        )
        storage_hours.append(ba_hours)
    storage_hours = (
        pd.concat(storage_hours, ignore_index=True)
        .astype({"report_date": "datetime64[s]"})
        .merge(
            storage_fleet_months,
            how="inner",
            on=["ba_code", "report_date"],
            validate="m:m",
        )
        .merge(base_categories, how="left", on="fuel_category", validate="m:1")
        .merge(standard_offsets, how="left", on="ba_code", validate="m:1")
    )
    storage_hours["datetime_local_standard"] = (
        storage_hours["datetime_utc"].dt.tz_localize(None)
        + storage_hours["local_timezone_offset"]
    )
    base_series = storage_series[
        storage_series["fuel_category"].isin(["battery_storage", "pumped_storage"])
    ].rename(columns={"fuel_category": "base_category"})
    base_series = base_series.merge(
        standard_offsets, how="left", on="ba_code", validate="m:1"
    )
    base_series["datetime_local_standard"] = (
        base_series["datetime_utc"].dt.tz_localize(None)
        + base_series["local_timezone_offset"]
    )

    candidate_profiles = pd.concat(
        [
            # 1. the BA's own series
            storage_series[hourly_keys + STORAGE_PROFILE_COLUMNS + ["method"]].assign(
                level=1
            ),
            # 2. for integrated storage, the BA's own battery series
            base_series[base_series["base_category"] == "battery_storage"]
            .merge(
                base_categories[base_categories["fuel_category"] != "battery_storage"],
                how="inner",
                on="base_category",
                validate="m:m",
            )[hourly_keys + STORAGE_PROFILE_COLUMNS + ["method"]]
            .assign(level=2),
            # 3. the BA's net-load profile, for every category
            storage_hours[hourly_keys]
            .merge(
                net_load_proxy,
                how="inner",
                on=["ba_code", "datetime_utc"],
                validate="m:1",
            )
            .assign(method="net_load_proxy", level=3),
            # 4. the average of the BAs' own series, by local standard time
            storage_hours[hourly_keys + ["base_category", "datetime_local_standard"]]
            .merge(
                base_series.groupby(
                    ["base_category", "datetime_local_standard"], dropna=False
                )[STORAGE_PROFILE_COLUMNS]
                .mean()
                .reset_index(),
                how="inner",
                on=["base_category", "datetime_local_standard"],
                validate="m:1",
            )[hourly_keys + STORAGE_PROFILE_COLUMNS]
            .assign(method="national_average", level=4),
            # 5. a flat profile
            storage_hours[hourly_keys].assign(
                storage_discharge_profile=1.0,
                storage_charge_profile=1.0,
                method="assumed_flat",
                level=5,
            ),
        ],
        ignore_index=True,
    )

    # pick the best profile with data in each month, for each direction
    hours_in_month = storage_hours.groupby(month_keys, dropna=False).size()
    storage_profiles = storage_hours[hourly_keys + ["datetime_local", "report_date"]]
    for column, method_column in zip(
        STORAGE_PROFILE_COLUMNS, ["profile_method", "storage_charge_profile_method"]
    ):
        candidates = storage_hours[hourly_keys + ["report_date"]].merge(
            candidate_profiles[hourly_keys + [column, "method", "level"]],
            how="inner",
            on=hourly_keys,
            validate="1:m",
        )
        summary = (
            candidates.groupby(month_keys + ["level"], dropna=False)[column]
            .agg(["sum", "count"])
            .reset_index()
            .join(hours_in_month.rename("hours"), on=month_keys)
        )
        best_level = (
            summary[(summary["sum"] > 0) & (summary["count"] >= 0.5 * summary["hours"])]
            .groupby(month_keys, dropna=False)["level"]
            .min()
            .reset_index()
        )
        storage_profiles = storage_profiles.merge(
            candidates.merge(
                best_level, how="inner", on=month_keys + ["level"], validate="m:1"
            )[hourly_keys + [column, "method"]].rename(
                columns={"method": method_column}
            ),
            how="left",
            on=hourly_keys,
            validate="1:1",
        )
        # an hour missing from the selected profile gets no share of the month
        storage_profiles[column] = storage_profiles[column].fillna(0)

    storage_profiles["profile"] = storage_profiles["storage_discharge_profile"]
    storage_profiles["datetime_utc"] = (
        storage_profiles["datetime_utc"]
        .dt.tz_localize(None)
        .astype("datetime64[s]")
        .dt.tz_localize("UTC")
    )
    return storage_profiles[
        ["ba_code", "fuel_category", "datetime_utc", "datetime_local", "report_date"]
        + STORAGE_PROFILE_COLUMNS
        + ["profile", "profile_method", "storage_charge_profile_method"]
    ]


def add_storage_data_to_monthly_eia_data(
    monthly_eia_data_to_shape: pd.DataFrame, monthly_storage_data: pd.DataFrame
) -> pd.DataFrame:
    """Adds monthly charging and discharging to the monthly EIA data to shape.

    The reported charge and discharge (`STORAGE_DATA_COLUMNS`) are kept as they are, and
    copied to the volumes that storage is shaped with (`STORAGE_SHAPING_COLUMNS`). The
    discharge of pumped storage with natural inflow is blank (see
    `energy_storage.create_monthly_energy_storage_data`). For shaping only, it is
    filled with the net generation plus the charge, but not less than zero, so that it
    is shaped with the discharging profile.

    Args:
        monthly_eia_data_to_shape (pd.DataFrame): monthly, subplant-level EIA data for
            subplants that only report to EIA-923.
        monthly_storage_data (pd.DataFrame): monthly charging and discharging of every
            storage subplant, from
            `energy_storage.create_monthly_energy_storage_data`.

    Returns:
        pd.DataFrame: `monthly_eia_data_to_shape` with `STORAGE_DATA_COLUMNS` and
            `STORAGE_SHAPING_COLUMNS`, blank for subplants that aren't storage.
    """
    subplant_month_keys = ["plant_id_eia", "subplant_id", "report_date"]
    data = monthly_eia_data_to_shape.merge(
        monthly_storage_data[subplant_month_keys + STORAGE_DATA_COLUMNS],
        how="left",
        on=subplant_month_keys,
        validate="1:1",
    )
    data[STORAGE_SHAPING_COLUMNS] = data[STORAGE_DATA_COLUMNS].to_numpy()
    has_implied_discharge = (
        data["storage_discharge_mwh"].isna()
        & data["storage_charge_mwh"].notna()
        & data["net_generation_mwh"].notna()
    )
    data.loc[has_implied_discharge, "storage_discharge_mwh_for_shaping"] = (
        data.loc[has_implied_discharge, "net_generation_mwh"]
        + data.loc[has_implied_discharge, "storage_charge_mwh"]
    ).clip(lower=0)
    return data
