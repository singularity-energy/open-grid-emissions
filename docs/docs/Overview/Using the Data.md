---
stoplight-id: using_the_data
---

# Summary of the Data

## Data Availability

The latest release includes data for year 2005-2025 covering the contiguous United States, Alaska, and Hawaii, as well as Puerto Rico from 2018 onward. 2018 is the first year that the EIA reports generator data for Puerto Rico in its monthly EIA-860M files.

Currently, 2005 is the earliest available year. Note that only monthly and annual data are available for year 2005-2018 because 2019 is the first year for which complete EIA-930 data is available (which is used to assign an hourly profile to non-CEMS data).

## Data Release Schedule

In general, annual data releases will be published in Q4 of the following year (i.e. 2026 data should be published in Q4 of 2027)

Parts of the input data used for the Open Grid Emissions dataset is released by the U.S. Energy Information Administration in the Autumn following the end of each year (2025 data was published in September 2026). Each release will include the most recent year of available data as well as updates of all previous available years based on any updates to the OGE methodology. All previous versions of the data will be archived on Zenodo.

Updated datasets will also be published whenever a new minor version of the open-grid-emissions code is released, usually representing methdological enhancements. These releases may happen mutliple times throughout a year.

## Files

The data is organized into three categories based on the primary use case

* **Carbon accounting data**: BA-level, _consumption-_based emission rates and fuel mix data.
    * Intended user: This data is intended for those wishing to understand the source and emission intensity of the electricity they are consuming.
    * File structure: data for each BA will be located in its own separate file.
* **Power sector data**: BA-level and national, _production_-based data on generation, emissions, and fuel consumption split out by fuel type.
    * Intended user: This data is intended for analysts who seek to understand the operating characteristics of the power generation fleets in each region.
    * File structure: data for each BA will be located in its own separate file. National data is located in `US.csv`, which equals the sum or weighted average of all of the BA files at each resolution. Because each hourly BA file covers that BA's local year, the hourly national file only includes a `datetime_utc` column, and the first and last few hours of the file only include data from BAs in some timezones. In addition to one row per fuel category, each file includes a `total` row summing all fuel categories, and a `residual` row with the fossil-only residual mix, which sums only the coal, natural gas, and petroleum fuel categories and can be used as a conservative approximation of residual mix emission rates for market-based accounting. The `residual` row is included for every BA, with values of zero if the BA has no fossil generation. See [Fossil-only Residual Mix](../Methodology/Emissions%20Calculations/Fossil-only%20Residual%20Mix.md) for details.
* **Power plant data**: Plant-level data on hourly power plant operations and static attributes of each plant.
    * Intended user: This data is intended for researchers who seek to understand individual power plants, or who want to perform their own aggregations of the data.
    * File structure: include all dynamic data in a single large csv (perhaps a tar.gz file) and all static attributes (e.g. fuel type, BA, etc) in a separate table, with the plant_id_eia as the primary key

Each of these data categories includes data at different temporal resolutions (hourly, monthly, annual), and in different units (U.S. and Metric). U.S.-unit files uses lb for mass and MMBtu for fuel consumption, while the metric files use kg for mass and GJ for fuel consumption.

OGE also publishes each year's annual results in the layout of EPA's eGRID data file, for users who already work with eGRID. The `eGRID` folder of each year's results holds an Excel workbook in U.S. units (`oge_egrid{year}_data.xlsx`) and one in metric units (`oge_egrid{year}_data_metric.xlsx`). Each workbook has eGRID's sheets, columns, and column codes:

* **Unit (UNT)**: as in eGRID, the units that report to EPA's Clean Air Markets Division (CAMPD), with their annual data from OGE's cleaned CEMS data, unit attributes from EPA's CAMPD facility files and stack heights from EIA-860 (the tallest operating or standby stack of each unit's boiler), and the units that don't, with their annual EIA-923 data allocated to generators and their attributes from EIA-860 (see "Unit and subplant sheets" in [Comparison to eGRID](Comparison%20to%20eGRID.md)).
* **Generator (GEN)**: generators, from OGE's EIA-923 data allocated to generators, with generator attributes from EIA-860. Every generator's generation source is "Distributed from EIA-923 Generation and Fuel", since OGE's generator data are EIA-923's generation and fuel data allocated to generators (EIA-923's generator data are only used to allocate it). The number of associated boilers counts the generator's boilers in EIA-860's boiler-generator associations, without the associations and boilers that PUDL adds, and is blank for generators without any, as in eGRID.
* **Subplant (SUBP)**: Subplants, from OGE's subplant results and subplant attributes, with the plant sheet's data columns. Each subplant lists the IDs of its rows on the unit sheet (`UNITIDS`) and of its generators (`GENIDS`), which link it to the unit and generator sheets. Its attribute columns are those that can differ between a plant's subplants, such as prime mover, primary fuel, and nameplate capacity.
* **Plant (PLNT)**: plants, summed from the subplant sheet (including the numbers of units and generators and the CAPD flag), with plant attributes from OGE's plant results and EIA-860. The CHP values are filled only for plants that OGE flags as CHP, with useful thermal output from the [electric allocation factors file](../Methodology/Emissions%20Calculations/Adjusting%20Emissions%20for%20CHP.md#electric-allocation-factors-file).
* **State (ST), balancing authority (BA), eGRID subregion (SRL), NERC region (NRL), and U.S. (US)**: summed from OGE's subplant results, using each plant's `state`, `ba_code`, `egrid_subregion` and `nerc_region` in the plant static attributes. Plants without a BA are in the "NA" BA, and the U.S. sums every BA, so the BA and U.S. totals equal OGE's power sector results. Nonbaseload values on all five sheets are summed from the plant sheet, using each plant's nonbaseload factor (see [Nonbaseload Emission Rates](../Methodology/Emissions%20Calculations/Nonbaseload%20Emission%20Rates.md)).

* **Grid gross loss (GGL)**: OGE's grid gross loss for each interconnection and the U.S., from OGE's grid gross loss results (see below).

Columns that OGE does not calculate yet are blank, with their headers grayed out. The fuel columns use eGRID's fuel categories rather than OGE's. On the plant sheet, generation and combustion heat input are split among the fuels each plant used in EIA-923, while the regional sheets assign each subplant to its primary fuel's category, as OGE's other results do. So summing the plant sheet's fuel columns by region does not reproduce the regional sheets' fuel columns, although the totals match. The values follow OGE's methods and plant IDs, so they don't match eGRID exactly. See [Comparison to eGRID](Comparison%20to%20eGRID.md) for the differences and for the fields that OGE does not fill yet.

From 2016 onward, OGE also publishes the annual grid gross loss (the share of the electricity entering the grid that is lost in transmission and distribution) of each interconnection and of the U.S., with the supply and disposition of electricity it is calculated from. Each year's results include a `grid_gross_loss` folder with a single file, `grid_gross_loss.csv`, in MWh only. See [Grid Gross Loss](../Methodology/Grid%20Gross%20Loss.md) for the method and the [data dictionary](#grid-gross-loss-table) below for its columns.

<!-- theme: info -->

> #### Carbon accounting data in Hawaii and Alaska
>
> Our carbon accounting data does not include balancing authorities in Hawaii and Alaska, because those BAs do not report their electricity interchange to the EIA. Users interested in carbon accounting in these BAs should use the *power sector data* for their BA of interest.



## Uses and Users

![use_cases.png](https://stoplight.io/api/v1/projects/cHJqOjE1MzAxNA/images/Ax2MofwLkJE)


## Data Dictionary

Generally all column names in the OGE dataset are self-descriptive including the units associated with the data, if relevant. Thus, we do not include a full data dictionary for all files here.

A few notes on column names:
- Data column names generally follow the format `{value_name}_{adjustment_type}_{unit_of_measure}`
- Column names that include the `_for_electricity` adjustment type have been adjusted for CHP (see [methodology](../Methodology/Emissions%20Calculations/Adjusting%20Emissions%20for%20CHP.md)) and represent the portion of the total value that is related to electricity generation.
- Column names that include the `_adjusted` adjustment type have been adjusted for biomass (see [methodology](../Methodology/Emissions%20Calculations/Adjusting%20Emissions%20for%20Biomass.md)). Only CO2 (and therefore CO2e) is adjusted; adjusted CH4, N2O, NOx, and SO2 values are equal to their unadjusted values.
- Column names that include the `_for_electricity_adjusted` adjustment type have been adjusted for both CHP and biomass.
- The `storage_charge_mwh` and `storage_discharge_mwh` columns in the monthly and annual plant and power sector data, and in the hourly power sector data, report the electricity charged and discharged by energy storage resources. They are blank for resources that are not energy storage, and are not yet included in the hourly plant data (see [methodology](../Methodology/Data%20Aggregation/Energy%20Storage.md#energy-storage-charging-and-discharging-data)).
- The `hg_mass_lb` and `hg_mass_lb_for_electricity` columns in the plant and subplant data report mercury (Hg) emissions measured under the EPA's Mercury and Air Toxics Standards. They are only reported for subplants and plants where Hg data is complete, and are blank otherwise. Hg is not included in the power sector or carbon accounting data, and no Hg emission rates are calculated (see [methodology](../Methodology/Emissions%20Calculations/Hg%20Emissions.md)).
- The generated emission rates (`generated_*_rate_lb_per_mwh_*`) in the plant, subplant, and power sector data are the mass of emissions divided by net generation. As in eGRID, a rate is zero only where there are no emissions (e.g. wind, solar, and nuclear), and is blank where there are emissions but net generation is zero or negative, since a rate per MWh generated isn't meaningful there. For example, Lemon Creek (64) had -583 MWh of net generation and 592 tons of CO2 in 2024, so its rates are blank. In the 2024 annual plant data, 126 plants with about 539,000 tons of CO2 (adjusted for biomass and CHP) have blank rates for this reason. The hourly power sector data can also have blank rates in BA-hours where a fuel category, or the residual mix, emitted but had no positive net generation.
- The annual plant data includes each plant's `capacity_factor` (annual net generation divided by nameplate capacity times the hours in the months when each generator was operating or generating, leaving out energy storage, or zero if net generation is negative; blank for plants with only storage) and `nonbaseload_factor` (the share of the plant's generation and emissions considered nonbaseload, as in eGRID). The nonbaseload factor is blank for plants whose primary fuel is not dispatched to follow load, such as nuclear, hydro, wind, and solar, and for plants with no positive generation (see [methodology](../Methodology/Emissions%20Calculations/Nonbaseload%20Emission%20Rates.md)).
- A value of zero means that the value was reported or calculated to be zero, while a blank value means that the data is missing or does not apply. For example, emissions are zero for resources that do not have any direct emissions (such as solar, wind, and hydro) or that did not consume any fuel, but are blank for resources where no fuel consumption data was reported, and energy storage columns are blank for resources that are not energy storage.
- The `report_date` column is in the format `MM/01/YYYY` and represents the month `MM` with which the data is associated. So data with a report date of "03/01/2020" is associated with March 2020.

### Plant Static Attributes Table
This table summarizes static attributes of each plant in the dataset.

Field Name | Type | Description | Source
---------|----------|---------|---------
plant_id_eia | integer | The unique six-digit facility identification number, also called an ORISPL, assigned by the Energy Information Administration | EIA-860
plant_name_eia | string | Plant name | EIA-860
capacity_mw | float | Total installed (nameplate) capacity, in megawatts | EIA-860
plant_primary_fuel | string | two- or three-character energy_source_code of the primary fuel consumed by the plant in a year | [Calculated](../Methodology/Data%20Aggregation/Plant%20Primary%20Fuel.md)
fuel_category | string | named fuel category associated with the identified `plant_primary_fuel`, or `storage` if the plant's primary prime mover is an energy storage technology | [Calculated](../Methodology/Data%20Aggregation/Plant%20Primary%20Fuel.md#assigning-fuel-categories) using this [mapping table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/energy_source_groups.csv)
fuel_category_eia930 | string | named fuel category used by EIA-930 associated with the identified `plant_primary_fuel` | [Mapping table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/energy_source_groups.csv)
plant_storage_category | string | For plants with at least one energy storage generator, whether the storage is `standalone`, `co_located`, or `hybrid`. Blank for plants without energy storage | [Calculated](../Methodology/Data%20Aggregation/Energy%20Storage.md)
state | string | Two-letter state abbreviation where the plant is physically located | EIA-860
county | string | County name (for Puerto Rico, the municipio) | EIA-860
city | string | City name. Puerto Rico has no incorporated cities, so for Puerto Rico this is the municipio, the same as `county`. | EIA-860
ba_code | string | Three- or four-character code representing the commercial balancing authority with which the plant is associated. Hawaii plants are assigned to a BA for their island's grid (see [Hawaii](../Methodology/Data%20Aggregation/Aggregating%20Data%20to%20Balancing%20Authority.md#hawaii)) | EIA-860
ba_code_physical | string | three- or four-character code representing the commercial balancing authority with which the plant is associated | [Inferred from EIA-860](../Methodology/Data%20Aggregation/Aggregating%20Data%20to%20Balancing%20Authority.md)
nerc_region | string | Acronym of the NERC region in which the plant is located, as reported in EIA-860 for the data year. Earlier years can include regions that were later merged or dissolved, such as `FRCC` or `SPP`. Alaska, Hawaii, and Puerto Rico are not in a NERC region, so, as in eGRID, Puerto Rico plants use `PR`, and Alaska and Hawaii plants use their EIA-860 region (`ASCC` or `HICC`) through 2019 and their state abbreviation (`AK` or `HI`) from 2020, when EIA-860 stopped reporting those regions. If EIA-860 does not report a region for the plant in the data year, the most recent earlier year's region is used, or else the earliest later year's | EIA-860
interconnection | string | The interconnection (synchronous grid) the plant is in: `eastern`, `western`, or `ercot` in the lower 48 states. The grid of each of Hawaii's four main islands is its own interconnection, named after the island (`oahu`, `maui`, `hawaii_island`, `kauai`), following the plant's [Hawaii BA](../Methodology/Data%20Aggregation/Aggregating%20Data%20to%20Balancing%20Authority.md#hawaii); plants on Molokai and Lanai's small grids are left blank. In Alaska, the Alaska Railbelt (`alaska_railbelt`, from the Kenai Peninsula through Anchorage to Fairbanks), the Southeast Alaska Power Agency's grid (`southeast_alaska_power_agency`, connecting Ketchikan, Wrangell, and Petersburg), and Alaska Juneau (`alaska_juneau`, Juneau's grid) are each an interconnection. Plants on Alaska's many other small isolated grids are left blank, since each is a separate system. Most Alaska plants have no balancing authority, so their grid is found from the utility that owns the transmission or distribution system they connect to, or else from their operator, using this [mapping table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/utility_interconnection.csv). Puerto Rico is treated as a single interconnection (`puerto_rico`), as in eGRID. EIA does not report a plant's interconnection, but each balancing authority and each NERC region lies within a single interconnection, so it is found from the plant's `ba_code`, using this [mapping table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/ba_reference.csv), and checked against its `nerc_region`, using this [mapping table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/nerc_region_interconnection.csv). Where the two are in different interconnections, which is usually a reporting error in one of them, the balancing authority's is used | [Derived from EIA-860](../Methodology/Data%20Aggregation/Assigning%20Plants%20to%20Interconnections.md)
egrid_subregion | string | Code of the eGRID subregion the plant is in. Assigned with the crosswalks eGRID uses, which match plants to subregions by NERC region, BA code, transmission or distribution system owner ID, utility ID and plant ID. The crosswalks started as the tables EPA used for eGRID2023, and plants they do not cover are added by hand. Blank if the plant is not yet in the crosswalks | EPA eGRID2023, EIA-860
latitude | float | latitude of the plant (in deg.) with Equator as zero point | EIA-860
longitude | float | longitude of the plant (in deg.) measured eastward from Greenwich, UK | EIA-860
plant_operating_date | date | Date the plant began commercial operation | EIA-860
plant_retirement_date | date | Date of the scheduled or effected retirement of the plant | EIA-860
distribution_flag | boolean | Indicates whether a plant is connected to the distribution grid (<= 60kV interconnection) | EIA-860
timezone | string | IANA timezone name for the local timezone where the plant is physically located | EIA-860
data_availability | string | identifies whether this plant only reports to EIA, only reports to CEMS, or reports to both EIA and CEMS | Derived from EIA and CEMS data

### Grid Gross Loss Table

This table has one row for each interconnection and one for the U.S. in a year, with the supply and disposition of electricity in each and its grid gross loss (see [Grid Gross Loss](../Methodology/Grid%20Gross%20Loss.md)). Grid gross loss is `losses_mwh` divided by the energy entering the grid: `net_generation_mwh` plus `international_imports_mwh` and `interregional_imports_mwh`, minus `self_supplied_direct_use_mwh` and `customer_sited_sales_mwh`. The energy entering the grid also equals the sum of its disposition: `delivered_energy_mwh`, `international_exports_mwh`, `interregional_exports_mwh`, `losses_mwh`, and `unaccounted_mwh`. See [Limitations and future work](../Methodology/Grid%20Gross%20Loss.md#limitations-and-future-work) for caveats about the reported data.

Field Name | Type | Description | Source
---------|----------|---------|---------
report_date | date | The first day of the data year | 
region | string | The interconnection, named as in the `interconnection` column of the plant static attributes table, with Alaska's isolated grids grouped as `alaska_isolated`, or `united_states` for the U.S. Maui's grid includes Molokai and Lanai, since their sales and losses are reported together with Maui's | [Calculated](../Methodology/Grid%20Gross%20Loss.md#grid-gross-loss-by-interconnection)
net_generation_mwh | float | Net generation of the plants in the region | EIA-923
international_imports_mwh | float | Imports from Canada and Mexico | EIA-111, EIA-930
interregional_imports_mwh | float | Imports from other interconnections. Zero for the U.S. | EIA-930
self_supplied_direct_use_mwh | float | Electricity that plants generate and use on site, which never enters the grid | EIA-923
customer_sited_sales_mwh | float | Sales of plants sited at their customers, which never enter the grid | EIA-861
delivered_energy_mwh | float | Retail sales and other electricity delivered over the grid to end users | EIA-861
international_exports_mwh | float | Exports to Canada and Mexico | EIA-111, EIA-930
interregional_exports_mwh | float | Exports to other interconnections. Zero for the U.S. | EIA-930
losses_mwh | float | Transmission and distribution losses: the losses that utilities report, plus the estimated losses of short-form utilities | EIA-861, [Calculated](../Methodology/Grid%20Gross%20Loss.md#estimated-losses-of-short-form-utilities)
short_form_losses_mwh | float | The estimated losses of short-form utilities, which are included in `losses_mwh` | [Calculated](../Methodology/Grid%20Gross%20Loss.md#estimated-losses-of-short-form-utilities)
unaccounted_mwh | float | Electricity entering the grid that isn't delivered, exported, or lost, as calculated from the reported data. Can be negative | [Calculated](../Methodology/Grid%20Gross%20Loss.md#unaccounted-electricity)
grid_gross_loss | float | `losses_mwh` divided by the energy entering the grid, as a fraction | [Calculated](../Methodology/Grid%20Gross%20Loss.md)

### Plant Metadata Table

This table sumarizes the methods used to assign hourly profiles to each subplant in the OGE dataset, including the aggregated "synthetic plants" representing all non-CEMS-reporting generation in each BA.