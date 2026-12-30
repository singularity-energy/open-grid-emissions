---
title: Data Quality Metrics
label: quality_metrics
---

To help data users understand the quality of the published data, the dataset includes several tables that summarize different types of metadata.

### Input Data Source
Indicates what percentage of the output data values came from either EIA-923 data or CEMS data. This percentage is calculated for `subplant-hours `(essentially the number of observations), `net_generation_mwh`, `co2_mass_lb`, and `co2_mass_lb_for_electricity`.

Useful for understanding how much of the hourly data represents measured hourly data (CEMS) versus shaped hourly data (EIA). EIA data is further divided by how each plant reports to EIA-923, as described under Annually reported EIA Data below: `eia_annual`, `eia_monthly`, `eia_multiple`, or `eia_assumed_monthly`.

### Annually reported EIA Data
Summarize the percent of input EIA data that was reported annually, the percent of output data that uses the annually-reported EIA data, and the percent of output data that uses mixed CEMS and annually-reported EIA data.

The reporting frequency comes from the code that EIA-923 reports for each prime mover and energy source in the generation and fuel table, since this is the authoritative source of EIA data. Data is annual where the code is "A", meaning that the plant reported an annual total and EIA distributed it to months. Data is monthly where the code is "M" or "AM", meaning that the plant reported monthly values. A plant is labeled as multiple when some of its prime movers and energy sources report annually and others monthly. These codes are only available from 2018, so plants without a code are assumed to report monthly, as PUDL does when it allocates EIA-923 data to generators.

### CEMS Gross-to-Net Methods
Indicates what percentage of `gross_generation_mwh` in CEMS was converted to `net_generation_mwh` using each method. Methods are listed in order of preference in the hierarchy.

### CEMS Pollutant Measurement Quality
Indicates what percentage of the CO2, NOx, SO2, and Hg mass in the cleaned CEMS data was measured, and what percentage was imputed by the reporting units using substitute data or other calculation methods. For Hg, values reported during startup or shutdown are counted as measured, and manually calculated values are counted as imputed. Values that are missing in CEMS and filled by OGE (see [CEMS Data](../Methodology/Data%20Cleaning/CEMS%20Data.md)) don't have a measurement code, so they are not included in either category.

### Hourly Profile Method
Indicates the percentage of hourly data from each shaping method, including reported cems, partial cems, and each of the fleet-specific shaping methods. This percentage is reported for both `net_generation_mwh` and `co2_mass_lb`.

### DIBA Imputation Performance / National Imputation Performance
These two tables indicate report the results of the cross-validation performed for imputing missing wind and solar profiles. Specifically, the tables include the correlation coefficients between the imputed wind and solar profiles for each BA-month and the actual reported profiles for those regions where profiles are available.

### Grid Gross Loss eGRID Comparison
Compares the national grid gross loss (GGL) that eGRID published for the year with eGRID's GGL recalculated from the same data OGE uses, with eGRID's method. There is one row for each value on eGRID's GGL sheet: estimated losses, total disposition, direct use, and GGL. Each row has the published value, the recalculated value, and their difference in MWh (or as a fraction, for GGL) and as a percentage of the published value. A small difference shows that OGE's data reproduces eGRID's inputs, so that differences between OGE's GGL and eGRID's come from the methods rather than the data (see [Grid Gross Loss](../Methodology/Grid%20Gross%20Loss.md)). eGRID rounds GGL to three decimals from 2019, so a difference in GGL of up to 0.0005 can be rounding alone. This table is only produced for years with an eGRID data file, from 2018. The 2024 and 2025 eGRID data files were produced by Cornerstone, not EPA.

### Plant Metadata
Indicates for each subplant-month:
- the input data source
- the hourly profile method
- the gross-to-net generation method

### Data pipeline log
This text file is a log of all of the warnings and messages when running the data pipeline. This information flags when assumptions are being used, anomalies are detected, or known issues are identified. All warnings include the "[WARNING]" flag, which can be used to search them.