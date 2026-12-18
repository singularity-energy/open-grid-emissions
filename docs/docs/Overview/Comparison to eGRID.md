---
stoplight-id: egrid_comparison
---

# Comparing Data to eGRID

The Open Grid Emissions (OGE) methodology is based on the U.S. EPA's [eGRID](https://www.epa.gov/egrid) methodology, and both datasets are built mostly from the same public data (EPA CAMD/CEMS, EIA-860, and EIA-923). This page compares the two in three parts:

1. **[What OGE provides that eGRID does not](#1-new-features-and-data-added-in-oge)**
2. **[Where both datasets report the same outputs, how and why the values differ](#2-how-does-oge-differ-from-egrid)**
3. **[What eGRID provides that OGE does not (yet)](#3-what-egrid-provides-that-oge-does-not-yet)**

**Versions compared.** All results are for data year 2023.

- **eGRID:** eGRID2023 (published June 2025), including the [eGRID2023 Technical Guide](https://www.epa.gov/egrid) and the [eGRID R production model](https://github.com/USEPA/egrid) at commit [`08eddc7`](https://github.com/USEPA/egrid/commit/08eddc7) (June 12, 2025).
- **OGE:** data release v0.8.0, with the methodology as of OGE commit [`b1ffdb0`](https://github.com/singularity-energy/open-grid-emissions/commit/b1ffdb0) (v0.8.0 plus later changes).

## 1. New features and data added in OGE

- **Hourly and monthly data.** eGRID publishes annual values only. OGE publishes hourly (2019 onward), monthly, and annual data for plants, subplants, and balancing areas, with timestamps in both UTC and local time.
- **A longer, consistent time series.** OGE covers 2005 to the present. Every release reprocesses all years with the current methodology, so years can be compared directly.
- **Consumption-based emission rates.** OGE calculates hourly, monthly, and annual *consumed* emission rates for each balancing area, using EIA-930 interchange data and a multi-region input-output model ([methodology](../Methodology/Emissions%20Calculations/Consumption-based%20Emissions.md)). eGRID only reports rates for generation within each region.
- **Subplant-level data.** OGE links CEMS units, EIA boilers, and EIA generators into "subplants" ([methodology](../Methodology/Data%20Aggregation/Subplant%20Aggregation.md)) and publishes data at that level. This sits between eGRID's unit/generator files and its plant file.
- **Every adjustment variant at every level.** For each pollutant OGE publishes unadjusted, CHP-adjusted (`_for_electricity`), biomass-adjusted (`_adjusted`), and both-adjusted values, for plants, subplants, and balancing areas. eGRID publishes unadjusted values only at the unit and plant level; its aggregated files are adjusted only.
- **Mercury at the subplant and plant level.** eGRID reports annual mercury (Hg) emissions only for individual units, and leaves its plant and regional Hg fields blank, because Hg data is not available for every unit at a plant. OGE publishes hourly unit-level Hg data, and hourly, monthly, and annual Hg data for subplants and plants wherever the Hg data from every unit that consumed fuel is complete ([methodology](../Methodology/Emissions%20Calculations/Hg%20Emissions.md)). Neither eGRID nor OGE estimates Hg for units that don't report it.
- **Energy storage detail.** OGE has a separate storage fuel category, storage charging and discharging (MWh), and a classification of each storage resource as standalone, co-located, or hybrid ([methodology](../Methodology/Data%20Aggregation/Energy%20Storage.md)).
- **Data quality metadata.** For each subplant-month, OGE records the input data source, hourly profile method, and gross-to-net method. It also publishes summary metrics such as the share of data from CEMS vs EIA, the share of EIA data from annual reporters, and CEMS measurement quality ([details](../Data%20Validation/Data%20Quality%20Metrics.md)).

## 2. How does OGE differ from eGRID?

### Summary of the 2023 comparison

Plants were matched on the eGRID plant ID (12,540 matched plants). Values are unadjusted unless noted.

| Metric | eGRID2023 | OGE 2023 | OGE vs eGRID | Plants within 1% |
|---|---|---|---|---|
| Net generation | 4,173 TWh | 4,170 TWh | −0.1% | 98.8% |
| Heat input | 35.24 B MMBtu | 35.24 B MMBtu | 0.0% | 98.2% |
| CO2 | 1,829 Mt | 1,857 Mt | +1.5% | 94.1% |
| NOx | 1.162 Mt | 1.252 Mt | +7.7% | 90.6% |
| SO2 | 0.908 Mt | 0.934 Mt | +2.9% | 81.2% |
| CH4 / N2O | — | — | +1.2% / +1.2% | 85.7% / 82.0% |
| CO2, biomass + CHP adjusted | 1,593 Mt | 1,601 Mt | +0.5% | 92.2% |
| NOx, biomass + CHP adjusted | 0.913 Mt | 1.038 Mt | +13.6% | 89.8% |

eGRID also includes 62 plants in Puerto Rico (17.5 TWh, 13.5 Mt CO2), which OGE did not yet cover when this comparison was made. OGE now includes Puerto Rico from 2018 onward, using the same EIA-923 and December EIA-860M data as eGRID.

In most cases, the OGE and eGRID data are identical. However, where the outputs differ, they are often driven by bug fixes and methodological enhancements introduced in the OGE dataset. Specific differences are described in the tables below, which fall into four groups:

- **[2a. Convention differences](#2a-convention-differences):** choices where neither approach is more accurate, such as IDs, fuel categories, and BA labels.
- **[2b. eGRID2023 bugs](#2b-egrid2023-bugs):** places where the eGRID code doesn't do what the Technical Guide describes or intends, or where both get something wrong.
- **[2c. OGE methodological enhancements](#2c-oge-methodological-enhancements):** places where eGRID's method is deliberate and OGE's is more accurate or complete.

In the tables below, **Effect** describes the implication of the methodological difference. **Observed impact** describes the overall impact of this difference on outputs between eGRID2023 and OGE 2023 data. **Example** lists a specific example of this difference.

### 2a. Convention differences

These differ between the datasets, but neither approach is more accurate.

| Topic | eGRID2023 | OGE | Effect | Observed impact (2023) | Example |
|---|---|---|---|---|---|
| Plant IDs | Some EIA plant IDs are changed to EPA IDs, and some plants are combined (eGRID Table C-5) | EIA plant IDs (`plant_id_eia`) | No effect on totals. | 23 plants matched through the crosswalk; 23 OGE plants (14.0 TWh, 9.3 Mt CO2) have no eGRID match, mostly because of 2023 ID changes or different exclusion lists | Indiana Harbor West + E 5 AC Station (10397 + 54995 in OGE): reported as 10474 in eGRID (4.4 Mt CO2) |
| Gross to net generation conversion limits | Uses raw EIA-923 net generation, even if gross-to-net ratio is anomalous | Uses EIA-923 net generation unless ratio is anomalous; backstops to fleet-average, EIA default. Implicitly trusts gross generation data from CEMS to ensure consistency with reported CEMS emissions. | Net generation may differ for some plants | 14 plants: 13.4 vs 12.7 TWh (OGE −4.8%); median plant difference 37%. Other CEMS plants: 96.9% within 0.5%. | Dearborn Industrial Generation (55088): 5.26 vs 3.30 TWh (OGE −37%) |
| Regional fuel totals | Each plant's generation by fuel comes from the net generation EIA-923 reports for each fuel (Generation and Fuel data), and is summed to regions. A plant that burns several fuels contributes to several categories. | BA fuel totals assign each subplant's entire generation to its primary fuel category | OGE reflects fuel totals based on generator fleet aggregation, which better aligns with how grid operators report this data; eGRID reports based on electricity generation from combustion of each fuel | Relative to EIA-923 fuel-level generation (eGRID's method) for the same plants: natural gas −6.7 TWh, petroleum −1.5 TWh, biomass +5.4 TWh, coal +3.4 TWh; other categories within 0.5 TWh. About 8.8 TWh (0.2% of US generation) moves between categories. | Mansfield Mill (54091): biomass 0.37 vs 0.60 TWh, natural gas 0.49 vs 0.28 TWh.<br>Edwardsport (1004), a coal gasification combined cycle plant: coal 2.09 vs 3.27 TWh, natural gas 1.18 vs 0 TWh. |
| Fuel categories | **Categories:**<br>gas<br>oil<br>other fossil<br>(none)<br>(none)<br><br>**Category mapping:** see table below | **Categories:**<br>natural_gas<br>petroleum<br>(none)<br>waste<br>storage<br><br>**Category mapping:** see table below | Convention difference; totals are unaffected. OGE's [`energy_source_groups.csv`](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/energy_source_groups.csv) includes an eGRID category column for comparisons. | Generation classified differently: 11.8 TWh (BFG/OG/PRG/SG), 7.4 TWh (TDF/MSN), 5.7 TWh (MSW/MSB) | US Steel Gary Works (50733): 0.64 TWh "other fossil" in eGRID, counted as natural_gas in OGE |

**Fuel category mapping.** Energy source codes that are categorized differently; all others map to equivalent categories.

| Energy source | eGRID category | OGE category |
|---|---|---|
| Propane Gas (PG) | gas | petroleum |
| Butane Gas (BU) | gas | petroleum |
| Blast Furnace Gas (BFG) | other fossil | natural_gas |
| Other Gas (OG) | other fossil | natural_gas |
| Process Gas (PRG) | other | natural_gas |
| Other Syngas (SG) | not categorized | natural_gas |
| Tire-derived Fuels (TDF) | other fossil | waste |
| Municipal Solid Waste, nonbiogenic (MSN) | other fossil | waste |
| Municipal Solid Waste (MSW) | biomass | waste |
| Municipal Solid Waste, biogenic (MSB) | biomass | waste |
| Energy Storage (MWH) | other | storage |
| Refinery Gas (RG) | not categorized | petroleum |
| Coal Synfuel (SC) | not categorized | coal |
| Digester Gas (DG) | not categorized | biomass |
| Hydrogen (H) | other | not categorized |

These differences come from how each dataset groups fuels. OGE follows EIA, which classifies propane and butane as petroleum products. eGRID groups them with natural gas, since plants burn them as a gas. eGRID puts manufactured and waste gases in other fossil (blast furnace gas and other gas) or other (process gas), while OGE counts them as natural_gas. OGE also keeps waste and storage as categories of their own: eGRID splits municipal solid waste between biomass (MSW, MSB) and other fossil (MSN, along with tire-derived fuel), and counts energy storage as other.

**Fuel columns in OGE's eGRID-format file.** OGE's eGRID-format workbook keeps eGRID's fuel columns and headers, but fills them from OGE's fuel categories. So the values follow OGE's definitions above, not eGRID's:

| eGRID column | OGE fuel categories |
|---|---|
| gas (`GENAGS`) | natural_gas |
| oil (`GENAOL`) | petroleum |
| other fossil (`GENAOF`) | waste |
| other unknown/purchased fuel (`GENAOP`) | other and storage |

Coal, nuclear, hydro, biomass, wind, solar, and geothermal map to the OGE category of the same name. The renewable, nonrenewable, combustion, and noncombustion totals are sums of these columns: nonrenewables are coal, oil, gas, other fossil, and nuclear; renewables are biomass, hydro, wind, solar, and geothermal; combustion is coal, oil, gas, other fossil, and biomass. Other unknown/purchased fuel is in neither group, as in eGRID. Because storage has negative net generation, the other unknown/purchased fuel columns can be negative.

### 2b. eGRID2023 bugs

Most of these bugs represent differences between the methodology described in the eGRID Technical Guide and the implemented [eGRID R production model](https://github.com/USEPA/egrid). Others, such as the capacity factor in leap years, are errors in both. 

| Topic | eGRID2023 | OGE | Effect | Observed impact (2023) | Example |
|---|---|---|---|---|---|
| Landfill gas non-CO2 adjustments: documentation vs code | The Technical Guide (section 2.2) says the eGRID2023 landfill gas adjustment "was updated to remove adjustments made to NOx, SO2, CH4, and N2O," leaving CO2 only. The code still adjusts all four (`plant_file_create.R`): NOx and SO2 by subtracting flaring baselines (0.08 and 0.0115 lb/MMBtu), and CH4 and N2O by subtracting landfill gas emissions. | NOx, SO2, CH4, and N2O are not adjusted, consistent with the documented eGRID2023 assumptions | OGE follows the eGRID assumption | 291 plants. | — |
| Landfill gas NOx flaring adjustment: Mismatched units | When adjusting NOx for the flaring baseline, eGRID subtracts biomass NOx in **lb** from unadjusted NOx in **short tons**. This results in an adjusted NOx value of zero at every plant that burns any landfill gas. | OGE does not adjust NOx, consistent with eGRID assumptions | eGRID values will be further off the actual values. | 291 plants. | Curtis H. Stanton Energy Center (564), a coal plant that co-fires landfill gas: adjusted NOx 0 vs 3,522 t |
| Missing CO2 and SO2 data for ozone-season CEMS reporters | For units that only report to CEMS during the ozone season (May–Sep), eGRID fills in their Oct–Apr fuel consumption and NOx from EIA-923 (see 2c), but never fills in CO2 and SO2 values for these months, meaning that these units are missing 7 months of CO2 and SO2 data. | Full-year CO2 and SO2: Oct–Apr from EIA-923 fuel × emission factors, May–Sep from CEMS | OGE is more accurate: eGRID understates annual CO2 and SO2 for these units | At the 80 plants with ozone-season reporters: CO2 61.2 vs 75.5 Mt (OGE +23%). Nearly all of the gap is at plants that also have zero-reported CO2 (2c); the other 22 plants differ by only 0.1 Mt. 47 of the 80 differ by more than 1%. | Eastman Chemical Company (50481): 9 ozone-season units; CO2 0 vs 2.43 Mt |
| Ozone-season CEMS reporters at plants with year-round units: ozone-season heat input subtracted twice | At plants that also have year-round CEMS units, eGRID fills in Oct–Apr heat input using the EIA-923 heat input left over after subtracting CEMS data. The code (`epa_q_oz_reporters_dist` in `unit_file_create.R`) subtracts the CEMS total, which already includes the ozone-season units' May–Sep heat input, and then also subtracts the EIA-923 May–Sep heat input for that plant and prime mover. Ozone-season heat input is removed twice, so the leftover is understated. When it's zero or negative, the unit isn't gap-filled. | No equivalent step (Oct–Apr months use each subplant's own EIA-923 data) | OGE is more complete, but the effect is small | 16 plant/prime-mover groups have ozone-season units alongside year-round units; eGRID gap-fills 3 of them. Removing the double subtraction would gap-fill 1–4 more small gas turbine groups (about 1.6k–23k MMBtu, depending on how the leftover is defined). The six coal steam groups would still have nothing to distribute, because their CEMS heat input already exceeds EIA-923 fuel use. | Kendall Green Energy (1595): leftover of −2,418 MMBtu, so the ozone-season turbine (S6) isn't gap-filled; without the double subtraction the leftover is +1,613 MMBtu |
| Boiler firing types in Puerto Rico | eGRID gets boiler firing types from CAMD unit types and EIA-860 boiler data. EIA-860 has no boiler data for Puerto Rico, and eGRID drops the EPA data for Puerto Rico plants, so none of its 214 Puerto Rico units has a firing type (`BOTFIRTY`). NOx is calculated with the factor for a missing firing type, even though eGRID's separate SO2 calculation for Puerto Rico coal assumes fluidized bed boilers. | Firing types from the EPA's CAMPD facility files: circulating fluidized bed for AES Puerto Rico and tangential firing for the PREPA steam units | OGE is more accurate: eGRID overstates NOx at these units | The missing-firing-type factors are 12 vs 5 lb/ton for bituminous coal in a fluidized bed boiler, and 1.974 vs 1.344 lb/barrel for residual fuel oil in a tangentially-fired boiler. Puerto Rico was not part of the 2023 comparison. | AES Puerto Rico (61082): NOx 8,068 short tons in eGRID2023, of which the fluidized bed factor would give 42% |
| Geothermal type table | The NREL table eGRID uses codes every non-binary plant as dry steam ("ST") and has no flash ("F") entries, although the emission factor table has flash factors. Flash plants therefore get dry-steam factors: CO2 26.0 vs 17.6 lb/MMBtu, SO2 0.00006 vs 0.103 lb/MMBtu (`geothermal_emission_factors.csv`). | Flash, dry steam (Geysers only), and binary types | OGE is more accurate: eGRID overstates CO2 and nearly eliminates SO2 at flash plants | 67 plants: CO2 499 vs 402 kt (OGE −19%); SO2 about 1 vs 924 t | Dixie Valley (52015), a flash plant coded as steam: CO2 20.9 vs 13.2 kt (OGE −37%); SO2 0.05 vs 77 t |
| Plant ID relabeled at R S Nelson | eGRID changes EIA plant 1393 (R S Nelson, a coal and natural gas plant in Louisiana) to EPA plant 50030, which is a different facility (Nelson Industrial Steam Company). R S Nelson reports its CEMS data under EPA plant 1393, so its CEMS data never joins to the plant: eGRID's unit file only lists plant 50030's own boilers, 1A and 2A, while its generator file lists R S Nelson's generators and their generation. | CEMS data for R S Nelson's units, reported under EPA plant 1393 | OGE is more accurate: eGRID reports R S Nelson's generation without the heat input or emissions of its coal unit | eGRID reports 1.74 TWh for plant 50030, with only the 2.6 M MMBtu of heat input of boilers 1A and 2A (and zero CO2). R S Nelson's coal unit 6 is missing: 18.3 M MMBtu, 1.74 Mt CO2, 1,309 t NOx, 4,166 t SO2, and 7.4 lb Hg in CEMS. | R S Nelson (1393), reported as plant 50030 in eGRID |
| Nonbaseload factor for biomass plants: documentation vs code | The Technical Guide (section 3.1.3.3) says that "generation from renewable fuels is not included in the nonbaseload calculations." The code (`plant_file_create.R`) only leaves out plants whose primary fuel is geothermal, energy storage, nuclear, purchased steam, solar, hydro, or wind, so biomass plants get a nonbaseload factor. | Follows eGRID's code: biomass plants get a nonbaseload factor | OGE matches eGRID's published nonbaseload values. Following the Technical Guide instead would lower nonbaseload generation and change nonbaseload rates in regions with biomass plants | 568 biomass plants: 19.6 TWh of 1,207.5 TWh of nonbaseload generation (1.6%) | Ashdown (54104), a black liquor plant: nonbaseload factor 0.73 |
| Capacity factor in leap years | Plant capacity factors divide annual net generation by nameplate capacity times 8,760 hours, as the Technical Guide also specifies (`CAPFAC`), even in leap years, which have 8,784 hours. So in leap years (e.g. 2020 and 2024), eGRID's capacity factors are about 0.3% too high. | Divides by the hours in the year, which is 8,784 in a leap year | OGE is more accurate. In leap years, eGRID's [nonbaseload factors](../Methodology/Emissions%20Calculations/Nonbaseload%20Emission%20Rates.md) are slightly too low for plants with capacity factors between 0.2 and 0.8 | None in 2023, which is not a leap year. In 2024, U.S. nonbaseload generation is 0.5% higher with 8,784 hours, and the U.S. nonbaseload CO2 rate is 0.07% lower | — |

**Nonbaseload values in eGRID2024 and eGRID2025.** eGRID's 2024 and 2025 data files (produced by Cornerstone, not EPA) are not internally consistent. For about half of their plants, the plant nonbaseload generation (`PLNGENNB`) is not the plant's net generation times its nonbaseload factor, as the Technical Guide and eGRID's code define it. Their regional nonbaseload rates divide emissions weighted by the plants' nonbaseload factors by the sum of that nonbaseload generation, which is about 16% lower than the generation weighted by the same factors. So their regional nonbaseload rates are about 18% higher than the rates calculated from their own plant data (for the U.S. in 2024, 1,622 vs. 1,368 lb CO2/MWh). EPA's eGRID files for 2019 to 2023 are consistent. OGE's nonbaseload factors match eGRID2024's closely, so compare OGE's regional nonbaseload rates with rates recalculated from eGRID's plant sheet rather than with its published regional rates for these years.


### 2c. OGE methodological enhancements

These are deliberate methodological choices in eGRID that OGE improves on.

#### CEMS data processing

| Topic | eGRID2023 | OGE | Effect | Observed impact (2023) | Example |
|---|---|---|---|---|---|
| CEMS data resolution | Annual totals from CAMD daily/quarterly data | Hourly CEMS data | OGE is more accurate: hourly data allows anomaly screening and hour-level gap filling | Unable to determine isolated impact | — |
| Zero-reported CO2 in CAMD data | eGRID's CO2 estimation step fills only missing (NA) values (`rows_patch` in `unit_file_create.R`), so units that report heat input with zero CO2 emissions keep zero CO2. This mostly affects units in NOx-only reporting programs (SIP NOx, CSAPR), which often report zero (rather than missing) CO2. | CO2 is treated as missing when it's zero but fuel use is positive, and is estimated from fuel-specific combustion emission factors | OGE is more accurate: these units' CO2 is missing from eGRID | 363 units at 140 plants; 379 M MMBtu of heat input; about 25 Mt of CO2 not counted in eGRID. At these plants OGE's unadjusted CO2 is 31.4 Mt higher and adjusted CO2 13.7 Mt higher. | US Steel Corp – Gary Works (50733): CO2 0 vs 5.07 Mt |
| Other missing CEMS values | Missing CO2 filled with the primary-fuel emission factor | Missing CO2 filled with fuel-specific emission factors; months where CEMS shows zero generation and fuel are filled from EIA-923 | Similar; OGE is slightly more complete | Unable to determine isolated impact | — |
| Units that report to CEMS only during the ozone season (May–Sep): gap-fill method | Oct–Apr heat input comes from EIA-923 plant/prime-mover heat input, split among the ozone-season units by their share of ozone-season heat input; | Each month without CEMS data uses that subplant's allocated EIA-923 fuel, generation, and emissions for all pollutants; May–Sep uses CEMS | OGE is more accurate and complete: all 12 months and all pollutants, allocated by generator rather than by ozone-season share | 80 plants: 86 gap-filled units and 70 never gap-filled. Heat input (−2%) and NOx (−1%) are similar in total. | Covanta Niagara (50472): eGRID assigns a natural gas boiler (BLR05) with 22k MMBtu of May–Sep CEMS heat input another 1.97M MMBtu for Oct–Apr, from a plant/prime-mover pool that includes fuel from the plant's non-CEMS municipal solid waste boilers. OGE doesn't include this boiler. |
| Steam-only CEMS units (units reporting heat input and steam output but no electricity) | Included in plant totals; only scaled down if the plant is flagged as CHP | Excluded if the unit isn't linked to an EIA generator | OGE is more accurate at industrial and district-steam facilities, where these boilers don't make electricity. eGRID may be more complete for startup/auxiliary boilers at power plants. | 19 plants, 46 units. eGRID includes 54.3 M MMBtu and 2,405 t NOx from 36 of them; at these plants OGE heat input is 3% lower and NOx 4% lower. | Purdue University–Wade Utility (50240): heat input 3.38 M vs 2.63 M MMBtu (OGE −22%) |
| Other CEMS unit filters | Excludes units listed as retired, future, or in long-term cold storage | Keeps any unit that reports data in the year | OGE is slightly more complete | Small: 8 CEMS units (7 M MMBtu) at eGRID plants are not in the eGRID unit file | — |

#### EIA-923 data allocation

| Topic | eGRID2023 | OGE | Effect | Observed impact (2023) | Example |
|---|---|---|---|---|---|
| Allocating EIA-923 generation and fuel to generators | **Generation:** from EIA-923 generator-level data where reported, otherwise plant/prime-mover generation distributed by nameplate capacity.<br><br>**Fuel:** not allocated to generators by fuel type. Each unit gets a single total heat input, summed across all fuels (EIA-923 boiler fuel for boilers; plant/prime-mover heat input distributed by nameplate capacity for other generators), and a single primary fuel. | **Generation and fuel:** allocated to each generator separately for each fuel it burns (one record per generator per energy source code per month), in proportion to reported generator- and boiler-level data, otherwise by nameplate capacity. | Plant totals are the same by design. OGE is more accurate at the generator level, and keeping each fuel separate is what allows fuel-specific emissions (see Fuel resolution below). | EIA-only plants: 92.4% match generation within 1%; the US total differs by 12 GWh | — |


#### Combining CEMS and EIA data

| Topic | eGRID2023 | OGE | Effect | Observed impact (2023) | Example |
|---|---|---|---|---|---|
| Subplant crosswalk | Not used | Links CEMS units, EIA boilers, and generators into subplants | OGE is more accurate: prevents double counting and gaps when combining CEMS and EIA data | Enables the next section; no separate impact | — |
| Plants where only some combustion units report to CEMS | Generators at CEMS-reporting plants are included only if they're wind, solar, hydro, nuclear, geothermal, or on a list of biomass units. Fuel and emissions from other non-CEMS units at these plants are not counted, although their generation is. | Fuel and emissions for non-CEMS subplants come from EIA-923 | OGE is more accurate: eGRID understates heat input, emissions, and emission rates at these plants | 176 plants. OGE adds 262 M MMBtu, 16.9 Mt CO2, and 22.3 TWh from non-CEMS units. Plant heat input +4.9% and CO2 +11% in OGE (higher at 81 plants, lower at 28). | APS West Phoenix (117): heat input 16.3 M vs 26.4 M MMBtu (OGE +62%); CO2 0.97 vs 1.56 Mt (OGE +61%) |
| Subplants where only some units report to CEMS | Only the reporting units are counted, using their CEMS values. As in the row above, non-reporting units at a CEMS plant are left out of the unit file, so their fuel and emissions are missing, but the generation they share with the reporting units is counted in full from EIA-923. | EIA-923 totals for the whole subplant, shaped by the partial CEMS data | OGE is more complete: eGRID understates heat input and emissions relative to generation, so emission rates are too low. eGRID's values for the measured units themselves are more precise. | Included in the row above | Polk (7242): heat input 39.8 M vs 41.7 M MMBtu (OGE +4.7%); CO2 2.37 vs 2.44 Mt (OGE +3.3%) |

#### Emissions estimates for units that don't report to CEMS

| Topic | eGRID2023 | OGE | Effect | Observed impact (2023) | Example |
|---|---|---|---|---|---|
| Fuel resolution | A unit's total heat input × the emission factor of its single primary fuel | Emissions calculated separately for each fuel burned by each generator | OGE is more accurate for units that burn more than one fuel | 197 multi-fuel EIA-only plants: totals nearly equal (8.01 vs 7.96 Mt), but 63% differ by more than 1% because the errors offset. At gas-primary plants, eGRID's CO2 per MMBtu equals the gas factor (0.0584 t) vs 0.0614 t in OGE, which includes oil burned. | West Riverside Energy Center (64020): CO2 1.65 vs 1.70 Mt (OGE +3.0%) |
| CH4 and N2O | Emissions for all plants calculated from EIA-923 fuel use × emission factors | For CEMS-reporting units, CH4 and N2O calculated from CEMS heat input × emission factors; all other units use EIA-923 fuel for calculation. | OGE is slightly more accurate for CEMS plants (consistent with measured heat input) | CEMS plants: OGE +1.1%. EIA-only single-fuel plants: within 0.4%. | — |
| SO2 emission estimates | Calculated for each unit's primary fuel only. Fuel sulfur content is the boiler's annual average from EIA-923; if missing, a state average for coal or a national average for other fuels. Removal efficiency is the highest value reported for the boiler in EIA-923. | Calculated for each fuel burned, by month, using the same emission factor sources. Fuel sulfur content is the boiler's month-specific reported value from EIA-923; if missing, a state-month average, then a national annual average, then the previous year's national average. Removal efficiency is weighted by each control device's operating hours, and fluidized bed boilers use factors that already include controls. | OGE is more precise: monthly, fuel-specific sulfur content and emissions from all fuels, not just the primary fuel | EIA-only single-fuel plants: SO2 +4.7% in total, mostly from different sulfur-content values | Bethel (6566): SO2 59 vs 107 t (OGE +81%) |
| Boiler firing type | Units that report to CAMD use the firing type of their CAMD unit type, and EIA-860 only where that is "other" or missing. Other units use EIA-860. | EIA-860, with the unit type in the CAMPD facility file used where EIA-860 does not report a firing type or a generator has no boilers in EIA-860 | Little difference for most boilers: where both sources report a firing type, they agree for about 93% of boilers | Unable to determine isolated impact | — |
| Geothermal type assignment | One geothermal type per plant | Geothermal type assigned to each generator: binary (`BT` prime mover), dry steam only at the Geysers, flash otherwise | OGE is more accurate for plants with more than one type | Not isolated from eGRID's geothermal table error (2c) | — |
| Fuel cells | CO2 set to zero. Fuel cells are also left out of CH4 and N2O emissions and out of combustion heat input (`plant_file_create.R`). | Fuel-specific emission factors for CO2, CH4, and N2O (most fuel cells run on natural gas) | OGE is more accurate | 151 plants: CO2 44 kt vs 1,102 kt. 130 plants differ by more than 1% for this reason alone. | Red Lion Energy Center (58433): no CO2 vs 71 kt |
| Municipal solid waste fuel codes | Biogenic and non-biogenic portions (MSB, MSN) are combined into MSW | MSB and MSN kept separate, each with its own biomass treatment | OGE is more precise for both total CO2 and for biogenic CO2 adjustments. | 59 plants have primary fuel MSW in eGRID and MSN in OGE | — |
| "Other" (OTH) fuel | Natural gas emission factor applied to OTH | OTH is reassigned to specific fuels based on heat content and plant type | OGE is more accurate for the reassigned plants | 13 reassigned plants: CO2 6.2 vs 8.9 Mt (OGE +43%) | Swift Creek Chemical Complex (50474): CO2 201 vs 353 kt (OGE +76%) |

#### Adjustments

| Topic | eGRID2023 | OGE | Effect | Observed impact (2023) | Example |
|---|---|---|---|---|---|
| Biomass CO2 adjustment at plants that don't report to CEMS | Plant level: CO2 from EIA-923 biomass fuel use is subtracted from total plant CO2, with a floor of zero | CO2 from each biomass fuel is set to zero for each generator prior to aggregation | OGE is more accurate. eGRID can over-subtract where its total CO2 was estimated from a fossil primary fuel (see fuel resolution). See the next row for CEMS plants. | 621 plants with biomass: CO2 removed 132.4 vs 136.4 Mt. 288 plants differ by more than 1%. | WestRock Covington (50900): unadjusted CO2 1.23 vs 2.66 Mt; adjusted 0 vs 0.78 Mt |
| Biomass CO2 adjustment at plants that report to CEMS | Plant level: CO2 from EIA-923 biomass fuel use is subtracted from total plant CO2, with a floor of zero | Hourly CEMS CO2 is reduced by the fraction of each subplant-month's EIA-923 CO2 that comes from biomass fuels | Similar totals. OGE keeps the CEMS-measured share where EIA-923 biomass CO2 is larger than CEMS CO2, which eGRID would reduce to zero, and removes all of the CO2 at biomass-only units where CEMS measures more CO2 than EIA-923 implies | Not yet rerun for 2023. In 2024 data, 33 CEMS plants with biomass: CO2 removed 6.85 Mt using eGRID's method vs 7.00 Mt. 27 plants differ by more than 1 kt. | Plant 60340: CO2 removed 628 vs 732 kt |
| CHP electric allocation | Applied to plants flagged as CHP, using one annual factor based on total plant generation | Applied to every subplant using monthly factors (hourly for CEMS data) based on each subplant's own generation | OGE is more accurate: the factor reflects the combustion units that produce the heat, and it doesn't depend on a CHP flag | 919 eGRID CHP plants: CO2 removed by the CHP adjustment 103.8 vs 119.8 Mt. Median allocation factor 0.44 vs 0.43; 43 plants differ by more than 0.05. 150 plants differ by more than 1% for this reason alone. | East River (2493): allocation factor 0.63 vs 0.36 |
| Global warming potentials for CO2e | IPCC AR5 without climate-carbon feedback. Earlier data years used other assessments; see table below. | IPCC AR6, with the non-fossil CH4 value that applies to combustion. Earlier data years used other assessments; see table below. | OGE is more current: it uses the most recent IPCC assessment available in each data year, while eGRID has lagged behind (eGRID follows the EPA GHG Inventory convention). The two datasets don't use the same GWPs in any data year. | US CO2e: +0.001%. Biomass plants: median +0.04%, up to +0.9%. | Kentucky Mills (55429): OGE CO2e is 2,133 t with AR5 vs 2,153 t with AR6 (+0.9%) |

**IPCC assessment report used for CO2e GWPs, by data year.** Year in parentheses indicates the year that the assessment report was published.

| Data years | eGRID | OGE |
|---|---|---|
| 2005–2006 | SAR (1995) | TAR (2001) |
| 2007–2013 | SAR (1995) | AR4 (2007) |
| 2014–2017 | SAR (1995) | AR5 (2014) with climate-carbon feedback |
| 2018–2020 | AR4 (2007) | AR5 (2014) with climate-carbon feedback |
| 2021–2022 | AR4 (2007) | AR6 (2021) |
| 2023 | AR5 (2014) without climate-carbon feedback | AR6 (2021) |

#### Classification and aggregation

| Topic | eGRID2023 | OGE | Effect | Observed impact (2023) | Example |
|---|---|---|---|---|---|
| Plant primary fuel | Each unit is assigned one primary fuel, and its entire heat input counts toward that fuel regardless of what it actually burned. For CEMS units this is CEMS-measured heat input and the generator's designated EIA-860 fuel. | EIA-923 fuel consumed for electricity, summed for each fuel actually burned | OGE is more accurate for multi-fuel units and plants. The two are equivalent for single-fuel units. | 173 plants differ (98.9% of EIA-only and 96.6% of CEMS plants agree): 59 MSW vs MSN labels, 39 natural gas vs distillate oil at dual-fuel plants, 9 PRG vs OG, 8 MWH vs SUN | West Lorain (2869): DFO vs NG |
| Balancing area assignment | Plants without a BA are assigned "NA" | Missing BAs are inferred from the BA name, utility, or transmission owner; plants outside a BA get state-based codes (e.g. AKMS). Hawaii plants are assigned to a BA for their island's grid (HECO for Oahu, MECO for Maui, HELC for Hawaii Island, and KIUC for Kauai, with Molokai and Lanai in HIMS; see [Hawaii](../Methodology/Data%20Aggregation/Aggregating%20Data%20to%20Balancing%20Authority.md#hawaii)) | Mostly labeling; OGE is slightly more complete, and separates Hawaii's island grids | 178 plants differ (7.1 TWh), nearly all Alaska and Hawaii plants labeled "NA" in eGRID; 18 are assigned to a named BA (HECO, CEA) in OGE. This was compared before OGE assigned Hawaii plants to island BAs, so every Hawaii plant now has a named BA in OGE | Hamakua Energy Plant (55369): "NA - HI" vs HELC |
| Capacity factor for plants that operate part of the year | Annual net generation divided by the plant's nameplate capacity times 8,760 hours, so every generator in the plant's nameplate capacity counts as available all year | Divides by each generator's capacity times the hours of the months in which it was operating according to its EIA-860 dates, or in which it generated, even before its commercial operation date (e.g. generators that are still testing) | OGE is more accurate for plants that started operating, retired, or were testing during the year. eGRID's capacity factors are too low for these plants, so they count as more nonbaseload than they are, and plants with testing generators can have capacity factors above 1 | Not compared for 2023. In 2024, with storage still included, the capacity factors of 591 plants and the nonbaseload factors of 25 plants change, which reduces U.S. nonbaseload generation by 4.4 TWh (0.4%) | Roseland Solar (65028): 0.22 vs 2.09 in 2024, from a 500 MW solar generator that was testing all year next to a 51.8 MW battery. Seminole (136): 0.61 vs 0.46 in 2024, after a 715 MW coal unit retired on January 1 |
| Energy storage in plant capacity factors | Plant capacity factors include the net generation and nameplate capacity of energy storage, and storage-only plants have capacity factors, almost always 0 because their net generation is negative | Leaves storage subplants' net generation and storage generators' capacity (including pumped storage) out of the capacity factor. Plants with only storage have a blank capacity factor. Nameplate capacity (`NAMEPCAP`) still includes storage | OGE is more accurate for plants with storage: storage net generation is mostly charging losses, so counting its capacity makes the plant's other generators look idle and more nonbaseload than they are | Not compared for 2023. In 2024, 366 storage-only plants have a blank capacity factor, and the nonbaseload factors of 14 plants with batteries change, which reduces U.S. nonbaseload generation by another 1.0 TWh on top of the part-year change | Moss Landing (260), with 750 MW of batteries and 1,398 MW of gas generators: capacity factor 0.33 vs 0.21, nonbaseload factor 0.79 vs 0.99 in 2024 |

#### Grid gross loss

eGRID's grid gross loss (GGL) comes from EIA's State Electricity Profiles, which estimate every state's losses with the same national loss ratio, so eGRID's GGL for each interconnection only differs from the national value because of its denominator. OGE calculates GGL directly from EIA-861, EIA-923, and EIA-111, splitting each utility's reported losses among the interconnections it serves ([methodology](../Methodology/Grid%20Gross%20Loss.md)). The national loss ratio that eGRID's values come from is based on the same reported losses, but spreads them across every state. So losses that look overstated, such as those that Pacific Gas & Electric and the California Department of Water Resources reported in some years, are counted in eGRID too, but in OGE they only raise the GGL of the interconnection they're reported in (see [Limitations and future work](../Methodology/Grid%20Gross%20Loss.md#limitations-and-future-work)).

OGE also has more regions: eGRID has the three interconnections of the contiguous U.S., Alaska, Hawaii, and the U.S., while OGE has the Alaska Railbelt, Southeast Alaska Power Agency, Alaska Juneau, and Alaska's isolated grids, and the grids of Oahu, Maui (with Molokai and Lanai), Hawaii Island, and Kauai. So the GGL sheet of OGE's eGRID-format workbook has a row for each of these grids instead of eGRID's `Alaska` and `Hawaii` rows.

OGE's eGRID-format workbook keeps eGRID's GGL columns, but fills them so that eGRID's formula, `ESTLOSS / (TOTDISP - DIRCTUSE)`, gives OGE's GGL:

| eGRID column | OGE values |
|---|---|
| Estimated losses (`ESTLOSS`) | Losses reported on EIA-861, plus the estimated losses of short-form utilities |
| Total disposition without exports (`TOTDISP`) | Net generation, plus imports from other countries and from other interconnections |
| Direct use and customer-sited sales (`DIRCTUSE`) | Self-supplied direct use, plus the sales of customer-sited plants, which never enter the grid |
| Grid gross loss (`GGRSLOSS`) | OGE's GGL, as a percentage with two decimals |

## 3. What eGRID provides that OGE does not (yet)

OGE publishes its annual results in an eGRID-format workbook (see [Using the Data](Using%20the%20Data.md#files)), with eGRID's sheets, columns, and column codes. The workbook fills 834 of eGRID2023's 1,114 data fields from OGE's data. Most of these are summed or calculated from OGE's results, such as state and NERC region totals, ozone season values, input and combustion emission rates, plant heat rates, capacity factors, resource mix, and nonbaseload values. The unit and generator sheets come from OGE's cleaned CEMS data and its EIA-923 data allocated to generators, and attributes that OGE doesn't otherwise publish, such as unit controls and plant utilities, come from EIA-860 (via PUDL) and EPA's CAMPD facility files.

Unit stack heights (`STACKHT`) come from the "Stack Flue" sheet of the raw EIA-860 environmental equipment file, which PUDL does not include, linked to boilers by PUDL's boiler-stack associations. As in eGRID, each boiler's height is the height of its tallest operating or standby stack, leaving out retired, cancelled, planned, and out-of-service stacks, and each unit gets the height of the boiler with the unit's ID. Where the unit's ID is not a boiler ID, OGE also uses the boilers of the unit's generators from its subplant crosswalk, such as the heat recovery steam generator (HRSG) that a combustion turbine exhausts through. EIA-860 links each combined cycle turbine to every boiler of its block, not only its own HRSG, so this is only used when all of those boilers have the same height; otherwise the unit is left blank. A boiler with two stacks of different heights, such as a main and a bypass stack, still counts as the taller one, as it does for a unit with a boiler of its own ID. In 2024 this gives the same height as eGRID for all 712 CEMS units that eGRID fills, and fills 634 more units that eGRID leaves blank, mostly combined cycle combustion turbines.

The other 280 fields are blank in the workbook:

- **eGRID subregion (SRL, 169 fields, plus each plant's subregion and subregion name):** these need a subregion for each plant. eGRID subregions are assigned by EPA and would need to be adopted or replicated. NERC regions, by contrast, are reported in EIA-860, and the NERC region sheet (NRL) sums OGE's subplant results by each plant's NERC region.
- **CHP values (3 fields):** useful thermal output, power to heat ratio, and electric allocation factor. OGE calculates useful thermal output and the electric allocation factor in its [CHP adjustment](../Methodology/Emissions%20Calculations/Adjusting%20Emissions%20for%20CHP.md), but doesn't publish them yet.
- **Mercury rates and regional mercury (39 fields, including the nonbaseload Hg rates):** these are also blank in eGRID2023. The plant sheet includes each plant's annual mercury, but only where the plant's mercury data is complete for the whole year, which no plant met in 2024 (see [Hg Emissions](../Methodology/Emissions%20Calculations/Hg%20Emissions.md)).
- **A few generator attributes (2 fields):** each generator's number of boilers and data source.
- **Demographics (DEMO, 65 fields):** EJScreen demographic indicators within 3 miles of each plant. The workbook doesn't include this sheet, which eGRID2025 also dropped.

eGRID also publishes supporting resources that OGE doesn't: summary tables, a PDF technical guide, the eGRID Explorer, and GIS files for subregions.
