---
title: Background on Combined Heat and Power generation
short_title: Adjusting Emissions for CHP
label: chp_adjustments
---

Combined Heat and Power (CHP) plants produce both electricity and useful thermal energy in the form of heat or steam that may be used for industrial, commercial, or space conditioning purposes. Thus, when considering the emission intensity of generated electricity, the portion of the fuel that was consumed to produce useful thermal output should be excluded from this calculation. At its most basic, this adjustment involves calculating an electric allocation factor (which represents the percentage of fuel consumption was used to generate electricity) and then multiplying it by fuel and emissions totals for each plant. All totals that have been adjusted in this way use the `_for_electricity` string in the column name.

The formula and assumptions used for calculating the electric allocation factor are copied directly from the [eGRID2023 Technical Guide](https://www.epa.gov/egrid) and is summarized below (track progress on updates to this methodology [here](https://github.com/singularity-energy/open-grid-emissions/issues/23)).

Although both total `fuel_consumed_mmbtu` and `fuel_consumed_mmbtu_for_electricity` are reported in EIA-923, the eGRID methodology does not directly use these values to calculate an electric allocation factor. Although this is not explicitly explained in the eGRID methodology, this is ostensibly because they are trying to allocate fuel based on the proportion of energy outputs, not energy inputs. This means that the `fuel_consumed_mmbtu_for_electricity` values calculated using this method will not match the reported `fuel_consumed_mmbtu_for_electricity` values from EIA-923.

All calculations are performed at the subplant level, rather than at the generator or unit level. This is due to the fact that in some CHP systems, all of the reported fuel consumption at the subplant may be associated with one of the subplant's generators, while all of the reported generation data may be associated with another of the subplant's generators. 

The electric allocation factor is applied to all emissions, including mercury (Hg), for which OGE reports `hg_mass_lb_for_electricity`. eGRID does not apply the electric allocation factor to Hg.

### Calculating useful thermal output
In form EIA-923, generators report both the total quantity of each fuel consumed, and the quantity consumed for electric generation. By subtracting these two values, we can calculate the total fuel consumed for heating purposes:

`fuel_consumed_for_heating_mmbtu = fuel_consumed_mmbtu - fuel_consumed_for_electricity_mmbtu`

To calculate the gross thermal output, we use an assumed efficiency factor of 80%:

`gross_thermal_output_for_heating_mmbtu = 0.8 * fuel_consumed_for_heating_mmbtu`

However, not all gross thermal output can be captured for useful purposes such as space heating or industrial processes. Thus, the gross thermal output is further adjusted using an assumed efficiency factor of 75%:

`useful_thermal_output_mmbtu = 0.75 *gross_thermal_output_for_heating_mmbtu`

This assumed efficiency factor assumes that the CHP units generate electricity first and use the waste heat for other purposes, also known as “topping.” While there are some units that generate and use heat first and then use the waste heat to generate electricity, also known as “bottoming, data from the EIA shows that over 90% of CHP facilities are topping facilities (track progress on updating these assumptions [here](https://github.com/singularity-energy/open-grid-emissions/issues/23)).

### Calculating the electric allocation factor
The electric allocation factor is the ratio of the electricity output to the sum of the combined electricity and thermal outputs. Because electricity net generation is in units of MWh, it must be converted to mmbtu using a conversion factor of 3.412142 mmbtu per mwh.

`Electric_Allocation_Factor =  (3.412142 * net_generation_mwh) / (useful_thermal_output_mmbtu + (3.412142 * net_generation_mwh))`

An electric allocation factor is calculated and applied to all generators, regardless of reported CHP status. In the case that total fuel consumed equals total fuel consumed for electricity, the useful thermal output will be zero, and thus the electric allocation factor will be 100%.

The formula is undefined in three cases, which are handled as follows:
- **Missing both generation and fuel:** If both generation and fuel are missing, this indicates that the subplant was not operating (either pre-COD or after retirement). In this case, the electric allocation factor is set to 100% (although with no data to allocate, the specific backstop EAF becomes irrelevant). 
- **Missing generation:** if net generation is missing, the electric allocation factor is the ratio of `fuel_consumed_for_electricity_mmbtu` to `fuel_consumed_mmbtu` reported in EIA-923.
- **Zero or negative generation:** For CHP subplants (any subplant where at least one month reports non-electricity fuel input), if net generation is reported as zero or negative, and the subplant as a whole generated no electricity that month, the electric allocation factor is set to 0%, even if the generator reports non-zero `fuel_consumed_for_electricity_mmbtu` or useful thermal output, since no electricity was produced.

The `eaf_method` column of the [electric allocation factors file](#electric-allocation-factors-file) records which rule set each factor: `1_formula` (the formula above), `2_reported_fuel_ratio` (missing generation), `3_chp_no_generation` (zero or negative generation), or `4_default` (any factor that is still missing is set to 100%, including when both generation and fuel are missing).

## Adjusting CEMS data for CHP
Because the calculation of the electric allocation factor requires `net_generation_mwh` and `fuel_consumed_for_electricity_mmbtu`, neither of which are reported in CEMS, CEMS data is adjusted using the electric allocation factors calculated from EIA-923 data.

For each subplant-month, we average the EIA-923 electric allocation factors of each energy source, weighted by `fuel_consumed_mmbtu`, since CEMS data is not reported by energy source. If a subplant-specific factor cannot be calculated, we use a plant-month specific factor, and if that cannot be calculated, the factor is set to 100%.

For each CEMS subplant, a unique electric allocation factor is used for each month.

Once the electric allocation factor is available, a new value for `fuel_consumed_for_electricity_mmbtu` is calculated by multiplying the factor by the original `fuel_consumed_mmbtu` value.

## Electric allocation factors file
The pipeline writes the electric allocation factors of CHP plants to the intermediate output `outputs/{year}/electric_allocation_factors_{year}.csv.zip`, after cleaning the EIA-923 data. A plant is included if any of its factors is less than 100%. Every subplant at those plants is included, even subplants that are not CHP, because plant totals such as eGRID's useful thermal output include them. **Plants that are not in the file have an electric allocation factor of 100% for all of their data.**

Each row is a subplant-month-energy source, the level at which the factor is calculated. The columns are:
- `plant_id_eia`, `subplant_id`, `report_date`, and `energy_source_code`
- `fuel_consumed_mmbtu`, `net_generation_mwh`, and `fuel_consumed_for_electricity_mmbtu`, as reported in EIA-923. `fuel_consumed_for_electricity_mmbtu` is the reported value, not the allocated value in OGE's results.
- `gross_thermal_output_for_heating_mmbtu` and `useful_thermal_output_mmbtu`, calculated as described above. They are blank where either fuel value is missing.
- `electric_allocation_factor`
- `eaf_method`: the rule that set the factor, as described above

## Future Work, Known Issues, and Open Questions
- At CHP subplants, months with very little generation but all fuel reported as fuel for electricity will still have an electric allocation factor of 100%. For example, the University of Washington Power Plant reported 2 MWh of generation and 30,768 MMBtu of fuel for electricity at one subplant in September 2023.
- When EIA-923 data is allocated to generators, fuel can be allocated to a generator in months before its operating date or after its retirement date, in the year that it begins operating or retires (see [Known limitations](../Data%20Cleaning/EIA-923%20Data.md#allocating-generation-and-fuel-data) of the allocation, tracked in [catalyst-cooperative/pudl#5810](https://github.com/catalyst-cooperative/pudl/issues/5810)). These generators have fuel but no generation in those months, so their electric allocation factor is the reported ratio of fuel for electricity to total fuel, even though they produced no electricity. For example, at the University of Washington Power Plant, about 1.1 million MMBtu of fuel was allocated to TG3 from January to October 2023, before it began operating in November 2023.
- Update assumed efficiency factors for calculating the electric allocation factor ([details](https://github.com/singularity-energy/open-grid-emissions/issues/23))
- Update electric allocation factor calculation to consider topping vs bottoming cycles ([details](https://github.com/singularity-energy/open-grid-emissions/issues/23))
- Confirm how CEMS data reports fuel consumed for electricity ([details](https://github.com/singularity-energy/open-grid-emissions/issues/23)) and how to interpret reported steam load ([details](https://github.com/singularity-energy/open-grid-emissions/issues/103))
