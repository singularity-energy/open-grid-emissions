---
title: Loading data from PUDL
short_title: EIA-923 Data
label: cleaning_eia923
---

All of the generation and fuel consumption data that OGE uses from EIA-923 comes from pre-cleaned tables from the PUDL project, rather than from raw EIA-923 webfiles. The PUDL transformation process cleans the input data so that it is adjusted for uniformity, corrected for errors, and ready for bulk programmatic use. More information about the transformations that PUDL applies to the raw data can be found [here](https://docs.catalyst.coop/pudl/en/stable/data_sources/eia923.html#pudl-data-transformations).

Because annual emissions control data from EIA-923 (Schedule 8) has not yet been integrated into PUDL, these tables are loaded from the raw files, and column names are changed so that they are consistent with the column names used in PUDL.

(allocating-generation-and-fuel-data)=
## Allocating Generation and Fuel Data

The EIA-923 dataset reports net generation and fuel consumption data in three different tables, as summarized in the below table.

<table>
  <tr>
   <td>Table Name / abbreviation
   </td>
   <td>Aggregation level
   </td>
   <td>Required reporters
   </td>
   <td>Data reported
   </td>
  </tr>
  <tr>
   <td>Generation and fuel (GF)
   </td>
   <td>Prime-mover / fuel
   </td>
   <td>Any grid-connected plant >1MW nameplate capacity
   </td>
   <td>Monthly net generation and fuel consumption (separated by total and consumed for electricity generation)
   </td>
  </tr>
  <tr>
   <td>Boiler Fuel (BF)
   </td>
   <td>Boiler ID / fuel
   </td>
   <td rowspan="2" >Only units with steam turbines (ST) driven by steam from a boiler fueled by combustible fuels. Mostly consists of units > 10MW.
   </td>
   <td>Monthly fuel consumption totals
   </td>
  </tr>
  <tr>
   <td>Generator (G)
   </td>
   <td>Generator ID
   </td>
   <td>Monthly net generation totals
   </td>
  </tr>
</table>




Because different plants (and parts of plants) report to different tables at different aggregations, the generation and fuel data reported in one table does not always match the generation and fuel data reported in another. Although the GF table is more complete, the BF and G tables are more granular.

OGE loads the `out_eia923__monthly_generation_fuel_by_generator_energy_source` table from PUDL, in which PUDL has distributed the complete data from the GF table (at the prime mover level) to each generator and energy source, using data reported in the G and BF tables and generator data from EIA-860. Because PUDL's description of this method is spread across its [data dictionary](https://docs.catalyst.coop/pudl/en/stable/data_dictionaries/pudl_db.html#out-eia923-monthly-generation-fuel-by-generator-energy-source) and the [documentation of its code](https://docs.catalyst.coop/pudl/en/stable/autoapi/pudl/analysis/allocate_gen_fuel/index.html), the method is summarized below. It assumes that:
* The GF table is the authoritative source of information about how much generation and fuel consumption is attributable to an entire plant.
* The G table is the authoritative source of information about how much generation is attributable to an individual generator, if it reports in that table.
* The BF table is the authoritative source of information about how much fuel consumption is attributable to an individual boiler, if it reports in that table.

### Annual reporters
Some plants report their data to the G and BF tables as annual totals instead of monthly values. Before allocating, PUDL spreads these annual totals evenly across the 12 months of the year. A generator or boiler is identified as an annual reporter using the reporting frequency code that EIA reports for it from 2018 on, where "A" means an annual total and "M" or "AM" mean monthly values. Where this code is missing, which is the norm before 2018, a generator or boiler is identified as an annual reporter only if its data for the year is a single month with a non-zero value and every other month is blank, and is otherwise assumed to report monthly. 

### Matching records to generators
Each GF record is matched to the plant's generators with the same prime mover and energy source. A generator can match several energy sources, since EIA-860 lists up to 6 energy source codes for each generator, as well as planned and startup energy source codes. EIA-923 splits municipal solid waste into biogenic (MSB) and non-biogenic (MSN) parts, while EIA-860 only uses MSW, so generators that list MSW are matched to both. If no generator at the plant lists the energy source of a GF record, the energy source is added to each of the plant's generators with the same prime mover. If no generator at the plant has the prime mover of a GF record, the record is shared among the plant's generators with the same energy source, in proportion to their nameplate capacity.

Because fuel consumption in the BF table is reported per `boiler_id`, it is first mapped to generators using the Boiler-Generator Association table from EIA-860. For boilers that are associated with more than one generator, the fuel is shared among them in proportion to their nameplate capacity. So if boiler "1" was associated with generator A (25 MW) and generator B (75 MW), 25% of the fuel consumption would be allocated to generator A and 75% would be allocated to generator B.

### Retired and proposed generators
Existing generators are always included in the allocation. Retired and proposed generators are only included in a year when there is evidence that they were operating, since EIA-860 reports a single status for the whole year:
* A retired generator is included if its retirement date is during or after the year (that is, its status was changed before it actually retired), if it reports non-zero generation in the G table, or if it is the only generator at the plant with the prime mover and energy source of a GF record that reports data.
* A proposed generator is included if its operating date is during or before the year (that is, its status was not yet changed when it began operating), if it reports non-zero generation in the G table, or if it is the only generator at the plant with the prime mover and energy source of a GF record that reports data.
* Generators are also included if every generator matching a GF record has the same retired or proposed status, and the record reports generation after their retirement date or before their operating date, since the data can only belong to those generators.

Once a retired or proposed generator is included in a year, it is included in every month of that year.

### Allocating net generation
For each plant, prime mover, energy source, and month, net generation from the GF table is shared among the matching generators in one of three ways, depending on how many of them report in the G table:
* **All generators report in the G table** (or any of them reports at least as much generation in the G table as the GF table reports for the whole group): the GF net generation is shared in proportion to each generator's net generation in the G table. The GF total is still used, rather than the G table values directly, because the two tables don't always match.
* **Some generators report in the G table**: if the G table reports a total of X MWh for these generators, and the GF table reports T MWh, then a share of X/T of the GF net generation (up to 100%) goes to the generators that report in the G table, in proportion to their reported generation. The rest is shared among the other generators in proportion to their nameplate capacity.
* **No generators report in the G table**: the GF net generation is shared in proportion to each generator's nameplate capacity.

### Allocating fuel consumption
Fuel consumption from the GF table is shared among the matching generators in the same three ways, using the fuel consumption mapped from the BF table instead of the G table's generation. Fuel consumed for electricity is shared in the same proportions as total fuel consumption.

### Known limitations
* The allocation does not distinguish between a generator's primary and secondary energy sources. For example, if one generator burns mostly natural gas with oil as a backup, and another burns mostly oil with natural gas as a backup, both receive a share of each fuel in proportion to their generation or capacity.
* When generators with the same prime mover and energy source don't report to the G table, they are allocated generation in proportion to their capacity, so they end up with similar capacity factors even if they operated differently.
* A retired or proposed generator that is included in a year is allocated data in every month of that year, including months before its operating date or after its retirement date. PUDL is tracking this in [catalyst-cooperative/pudl#5810](https://github.com/catalyst-cooperative/pudl/issues/5810).
* For plants that report annually, the monthly values in the GF table are EIA's estimates, made by spreading the annual total across months based on the monthly pattern of similar generators, and PUDL spreads the G and BF annual totals evenly across months (see [Annual reporters](#allocating-generation-and-fuel-data)). As a result, the allocated monthly data may not match when these generators actually operated, and may not match CEMS data for the same generators. This matters most for generators that report to CEMS for only part of the year, because OGE uses CEMS data for the months that CEMS reports and EIA-923 data for the other months. A mismatch can then make the gross-to-net ratios for the months with CEMS data less accurate, and can shift total emissions, since emissions come from CEMS in some months and from EIA-923 fuel consumption in others. This is tracked in [open-grid-emissions#427](https://github.com/singularity-energy/open-grid-emissions/issues/427).

### Puerto Rico
EIA-923 reports Puerto Rico's data on a separate sheet, with only a GF table and no G or BF tables. Until PUDL includes Puerto Rico's data in its allocation, the pipeline allocates it from 2018 on, following the same steps PUDL uses for GF records that have no G or BF data. Each record is shared among the plant's generators with the same prime mover and energy source, in proportion to their nameplate capacity. If no generator at the plant has that combination, the record is shared among the generators with the same prime mover, or if there are none, the same energy source. Existing generators are used if any match, and otherwise generators of any status, since a new plant can report data while its generators are still listed as proposed. Records that match no generators are dropped. The generators come from the December EIA-860M of each year.

At the end of this process, each generator is associated with multiple records for each month, which represent the total amount of fuel consumption and net generation associated with each `energy_source_code` consumed by a generator. Before aggregating the data to the generator level, we perform several intermediate calculations that rely on information about the volume of each specific fuel consumed in a generator.

## Updating energy source codes

For each generator, the EIA-860 generator file lists up to 6 energy_source_code, which represents all of the energy sources consumed to produce power, as well as up to 6 startup energy source codes, which represent all of the energy sources consumed during plant startup. The unique set of `energy_source_code` and `startup_source_code` form part of the key on which PUDL allocates generation and fuel data from the GF table to each generator (see [Matching records to generators](#allocating-generation-and-fuel-data)).

Any "Other" (OTH) energy source codes are manually changed to specific fuel types using the methodology described [here](../Emissions%20Calculations/Assigning%20Energy%20Source%20Codes.md).

## Assigning a primary fuel value

While fuel-level data is available for each generator, we assign an annual primary fuel for each generator and plant using the methodology described [here](../Data%20Aggregation/Plant%20Primary%20Fuel.md).

## Calculating emissions
While fuel-level data is available for each generator, we calculate total emissions totals for each fuel consumed. We calculate:
 - GHG emissions ([methodology](../Emissions%20Calculations/GHG%20Emissions.md))
 - NOx emissions ([methodology](../Emissions%20Calculations/NOx%20Emissions.md))
 - SO2 emissions ([methodology](../Emissions%20Calculations/SO2%20Emissions.md))
 - Biomass-adjusted emissions ([methodology](../Emissions%20Calculations/Adjusting%20Emissions%20for%20Biomass.md))
 - CHP-adjusted emissions ([methodology](../Emissions%20Calculations/Adjusting%20Emissions%20for%20CHP.md))

## Validation Checks

While cleaning the EIA-923 data, we run several validation checks to ensure that the cleaned data does not contain any unexpected or anomalous values. These checks include:
 - Check that there are no missing energy source codes associated with records with non-zero fuel consumption.
 - Check that there are no negative fuel consumption or emissions values (net generation may be negative)

## Final data cleaning steps
Once all of the preceding steps are complete, we aggregate the EIA-923 data to the generator level. Generators that do not have any net generation or fuel consumption data in any month of the year (for example, generators that are included in the allocation process but did not report any data) are removed. Generators that report data in some months but not others are kept, and the months without data are left blank rather than being set to zero. Data for plants that are not connected to the grid are also removed, using the same list of plants and dates as the [CEMS data](CEMS%20Data.md#data-removed-from-the-cems-data). A `subplant_id` (see [methodology](../Data%20Aggregation/Subplant%20Aggregation.md)), `plant_primary_fuel`, and `prime_mover_code` are then assigned to each generator record.

