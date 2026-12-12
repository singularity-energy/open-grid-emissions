---
stoplight-id: grid_gross_loss
---

## Grid gross loss

Some of the electricity that power plants put onto the grid never reaches end users: it is lost in transmission lines, transformers, and distribution wires on the way. **Grid gross loss (GGL)** is the share of the electricity entering the grid that is lost in transmission and distribution before it reaches an end user. It is used to convert between electricity delivered to customers and electricity generated, for example to estimate the emissions associated with electricity lost on the grid. EPA's eGRID publishes GGL values for this purpose.

**Highlights**
- OGE calculates GGL directly from the underlying EIA source data (Forms EIA-861, EIA-923, and EIA-111), rather than from EIA's State Electricity Profiles, which is what eGRID uses. Applying eGRID's formula to this data reproduces eGRID's national GGL to within 0.01 percentage points.
- OGE's GGL adds three improvements to eGRID's method: it estimates the losses of small utilities that don't report losses to EIA, it leaves out electricity that is generated and sold on a customer's own site, which never enters the grid, and it only subtracts the direct use that plants generate themselves, not the electricity they buy from the grid. Together, these raise the national GGL by 0.005–0.14 percentage points (for example, from 4.20% to 4.34% in 2023).
- GGL is calculated for the U.S. and for each grid interconnection, for 2016 onward, by splitting each utility's losses among the interconnections it serves. Values for balancing authorities and NERC regions are planned.

### Why OGE calculates GGL from the source data

eGRID calculates GGL for each grid interconnection from Table 10 (Supply and disposition of electricity) of EIA's [State Electricity Profiles](https://www.eia.gov/electricity/state/). OGE builds on eGRID's approach, but calculates GGL directly from the EIA data that the State Electricity Profiles are built from, for three reasons:

1. **Timeliness**: the State Electricity Profiles are published several months after the underlying EIA-861 and EIA-923 data, which delays the publication of GGL.
2. **Regional differences in losses**: reproducing the State Electricity Profiles' loss data from EIA-861 showed that they estimate each state's losses by multiplying the state's retail sales by a single national loss ratio. So eGRID's GGL for each interconnection carries no information about regional differences in losses. Interconnections only differ in their denominators (see [Comparison with eGRID2023](#comparison-with-egrid2023)). Working from utility-level data makes it possible to calculate losses for each region.
3. **Transparency and improvements**: calculating from the source data makes each step of the calculation visible, and lets OGE improve it where the State Electricity Profiles leave out or misclassify electricity.

## The method

### Formula

GGL divides the electricity lost on the grid by the electricity entering the grid:

```
grid gross loss = losses / energy entering the grid

losses                   = reported losses + estimated losses of short-form utilities
energy entering the grid = net generation + international imports − self-supplied direct use − customer-sited sales
```

The denominator is measured on the **supply side**: the electricity generated in the U.S. and imported from Canada and Mexico, minus the electricity that never enters the grid because it is used or sold on the same site where it is generated.

Since the supply and demand of electricity must balance, the same energy can also be measured on the **disposition side**, as the electricity that is delivered to end users, exported, or lost on the way:

```
energy entering the grid = net generation + international imports − self-supplied direct use − customer-sited sales  (supply)
                         = delivered energy + international exports + losses + unaccounted electricity                 (disposition)
```

The two sides would be equal without the last term if every use of the electricity were reported. In practice, the deliveries and losses that utilities report don't add up to the supply, so the disposition side includes **unaccounted electricity**, the difference between the two. Unaccounted electricity can't be measured directly: it can only be calculated as the supply minus everything else. So OGE measures the denominator on the supply side, which doesn't depend on how completely utilities report their deliveries and losses, and uses the disposition side to show where the energy entering the grid goes (see [How the energy entering the grid is used](#how-the-energy-entering-the-grid-is-used)).

### Losses

#### Reported losses

Utilities, power marketers, and other entities that file the full EIA-861 form report their **total energy losses** in their energy sources and disposition (Schedule 2, Part B). EIA's instructions define losses as electricity "lost from transmission, distribution, and/or unaccounted for", calculated as the difference between the respondent's total sources and all of its other dispositions (retail sales, sales for resale, and electricity furnished or consumed without charge). So reported losses are the residual of each respondent's energy accounts, not a direct measurement.

OGE sums the losses of every respondent, as EIA does, which includes entities without retail customers, such as wholesale power marketers, transmission companies and federal power marketing administrations (about 15 TWh of losses a year). Utilities report about 170–210 TWh of losses a year in total.

OGE uses these losses as reported, but the pipeline flags respondents whose losses are outside 0–20% of their total sources in a warning, to make possible reporting errors visible: 5–17 a year in 2016–2025, and 28 in 2019, when every utility filed the full form. Losses are compared with total sources rather than retail sales, so that entities that mostly sell for resale aren't listed. Some of the listed entities are legitimate, such as transmission companies, whose only disposition is losses.

#### Estimated losses of short-form utilities

About 1,700 small utilities file a short version of the form (EIA-861S), which only collects their sales, revenue, and number of customers, and not their losses. They sell 87–93 TWh a year (2020–2025), so leaving out their losses would understate GGL.

According to the [form's current instructions](https://www.eia.gov/survey/form/eia_861s/instructions.pdf), utilities can file the short form if they reported less than 200,000 MWh of sales on their last full form, only provide bundled service (both the electricity and its delivery), aren't needed for the quality of EIA's statistical estimates, and don't report on the monthly EIA-861M. Earlier instructions (for example, those approved through March 2020) set the threshold at 100,000 MWh of retail sales or less in the prior year. The data suggests that the higher threshold took effect with the 2020 data: about 580 utilities switched to the short form in 2020, more than half of which sold more than 100,000 MWh in 2019. EIA only offers the short form in seven out of every eight years. In the eighth year (most recently 2019), every utility files the full form, including losses. So almost every short-form utility has reported its losses in an earlier year, and OGE estimates each utility's losses as its short-form sales times its **loss rate** (losses ÷ retail sales) from the most recent year in which it filed the full form and reported losses (going back to 2005):

- **Reported zero losses are used as a 0% rate.** About 340 short-form utilities reported zero losses in 2019. EIA's raw 2019 data writes missing values as zero rather than blank, unlike other years, so some of these zeros may be losses that weren't reported. Treating them as missing instead would raise GGL by about 0.015 percentage points.
- **Negative losses are clipped to zero** (only two utility-years have negative losses).
- **Rates are otherwise used as reported, without capping.** About 40 short-form utilities a year have a rate above 20%. A few of these look like reporting errors, or reflect utilities that mostly sell wholesale, so their losses are large compared with their retail sales. For example, the City of Albion, Idaho reported purchases about 55 times its usual amount in 2019, and losses that balance them (6,189% of its retail sales, compared with 8–13% in 2005–2011), which adds 0.19–0.26 TWh a year in 2020–2025. Deseret Generation & Transmission's rate (395%) is high because it mostly sells for resale: its losses are only about 3% of its total sources, and add about 0.18 TWh a year. OGE doesn't cap these rates, since any threshold would be arbitrary, but the pipeline lists utilities whose losses were outside 0–20% of their total sources in a warning (17–22 a year), like it does for utilities that file the full form. This leaves out utilities like Deseret, whose losses are only high compared with their retail sales (see also reporting errors in [Limitations and future work](#limitations-and-future-work)).
- **Utilities that have never reported losses** (6–12 utilities a year since 2020, with 0.25–0.41 TWh of sales) get no estimated losses.

OGE's approach was tested by predicting each utility's 2019 losses, when all of them filed the full form, from their earlier filings. With a rate from 2018 or earlier (utilities that switched to the short form in 2020), total predicted losses were within 2% of reported losses. With a rate that was eight years old (utilities on the short form since 2012), total losses were 20% too high, mostly because of a few utilities that mostly sell wholesale, and 7% too high without rates above 20%. Since 2020, almost every short-form utility uses its rate from 2019.

These estimated losses add 2.1–2.2 TWh a year in 2016–2018 and 5.2–5.6 TWh a year in 2020–2025 (an average rate of about 6%, which is consistent with what these utilities reported when they last filed the full form). There are none in 2019, when every utility filed the full form.

### Energy entering the grid

#### Net generation

Net generation is the total net generation of all U.S. power plants in the 50 states and DC, from EIA-923. It includes **EIA's state-level estimates** (plant ID 99999, "State-Fuel Level Increment"), which are EIA's estimates for plants that didn't respond or whose data wasn't verified, rolled up by state, sector, and fuel. They add 4–12 TWh a year (2018–2025), and EIA includes them in its published totals. PUDL doesn't include these estimates, so they come from EIA's raw EIA-923 file, and the rest of net generation comes from PUDL. Puerto Rico is left out, since EIA-861 only covers the 50 states and DC.

#### International imports

International imports are the electricity imported from Canada and Mexico, which EIA collects on Form EIA-111 from the owners of facilities that cross the border, and publishes in [Table 7.1 of the Electric Power Monthly](https://www.eia.gov/electricity/monthly/epm_table_grapher.php?t=table_7_01). The table has annual totals from 2016 onward, which is why GGL is calculated from 2016.

EIA-930 also reports the interchange between U.S. balancing authorities and those in Canada and Mexico, but its totals are mostly lower than EIA-111's (for example, 35.7 TWh of imports in 2023, compared with 38.9 TWh from EIA-111), because each pair of balancing authorities reports one net value per hour, and because almost no imports from Mexico are reported. OGE uses EIA-111 for the national total, and plans to use EIA-930 to divide it between regions.

#### Direct use

**Direct use** is electricity that commercial and industrial facilities generate and use themselves, for example at a factory with its own cogeneration plant. It never enters the grid, so it is subtracted from net generation. Plants report direct use on EIA-923 Schedules 6 and 7 as all of the electricity used by their own processes, including electricity bought from the grid (which plants report separately as incoming electricity), which did travel over the grid.

EIA's State Electricity Profiles cap each plant's direct use at its gross generation. OGE reproduces this exactly in every year from 2016 to 2024 (about 135–144 TWh a year), and uses it to reproduce eGRID's GGL. But the cap still counts electricity that a plant bought, if the plant also generated at least as much. So for its own GGL, OGE uses **self-supplied direct use**: each plant's reported direct use minus its incoming electricity, capped at its gross generation (121–133 TWh a year, 10–15 TWh less than EIA's). For example, a plant that generates 100 MWh, buys 50 MWh and uses 120 MWh in its own processes (and sells the rest to the grid) supplied 70 MWh of its direct use itself, not the 100 MWh that EIA's cap counts. Plants without a state, which are mostly in Puerto Rico, are left out, as EIA does.

Self-supplied direct use also avoids counting battery charging twice. A battery's net generation is its discharge minus its charging, so charging is already subtracted from net generation. Some batteries also report their charging energy as both incoming electricity and direct use, so EIA's cap subtracts it a second time. For example, in 2024 the Kapolei Energy Storage plant on Oahu reported 206 GWh of charging as both, and 186 GWh of discharge, so EIA's cap subtracts 186 GWh that net generation had already left out. Direct use at plants with batteries has grown from 0.4 TWh in 2016 to 4.4 TWh in 2025 under EIA's definition. Batteries don't all report the same way: most standalone batteries report their charging as incoming electricity, and either no direct use or a smaller amount (likely their own auxiliary use). Self-supplied direct use doesn't catch batteries that charge from a solar or wind plant on the same site and report that charging as direct use, since none of it is incoming electricity. Solar and wind plants with batteries had 0.3–1.4 TWh a year of self-supplied direct use in 2021–2025, some of which is likely this charging, which would lower national GGL by less than 0.002 percentage points.

#### Customer-sited sales

**Customer-sited plants** are nonutility plants that sell electricity directly to a customer on the same site, for example a cogeneration plant at a factory, or solar panels on a building that are owned by a third party. This electricity is part of net generation, but it never enters the grid, so it can't be lost in transmission or distribution, and it is subtracted from the energy entering the grid (13–17 TWh a year). EIA collects these sales on Form EIA-923 and publishes them with the EIA-861 data (`Sales_Ult_Cust_CS_{year}.xlsx`), but PUDL doesn't include them, so they come from EIA's raw file.

#### Energy storage

Energy storage plants, such as batteries, are counted through their net generation, which is their discharge minus the electricity they use to charge (about −2.4 TWh for all batteries in 2024). So charging and discharging cancel out, and only the energy lost in storage reduces the energy entering the grid, in the same way as a power plant's own use of electricity. This energy isn't counted as grid losses, since it isn't lost in transmission or distribution. Charging isn't a retail sale, so it isn't part of delivered energy either. The losses on the wires that carry charging energy are real grid losses, and are part of the losses that utilities report.

### How the energy entering the grid is used

On the disposition side, the energy entering the grid is the energy delivered to customers, exported, or lost, plus electricity that isn't accounted for by any of these:

```
energy entering the grid = delivered energy + international exports + losses + unaccounted electricity
```

<!-- TODO: the values in this file's results tables (this table, "Results", "Results by interconnection", and the OGE row of "Reproducing eGRID's national GGL") were calculated before plants missing from the plant attributes table (mostly Frontera) were left out of grid gross loss. Recalculate them for 2016-2025 from the pipeline's grid_gross_loss.csv results once the pipeline has been rerun for each year. For example, 2024 national GGL is now 4.544% (energy entering the grid 4,200.7 TWh, unaccounted 26.7 TWh), Eastern 4.38%, and ERCOT 3.25%. -->

| TWh | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 |
|---|---|---|---|---|---|---|---|---|---|---|
| Delivered energy | 3,763.2 | 3,718.2 | 3,859.5 | 3,803.2 | 3,715.9 | 3,799.1 | 3,916.0 | 3,864.1 | 3,963.7 | 4,067.8 |
| International exports | 6.2 | 9.4 | 13.8 | 20.0 | 14.1 | 13.9 | 15.8 | 20.0 | 19.4 | 17.7 |
| Losses | 198.6 | 204.6 | 201.3 | 206.7 | 212.3 | 184.4 | 218.0 | 177.0 | 190.9 | 196.2 |
| Unaccounted electricity | 41.4 | 26.9 | 18.0 | 12.7 | −13.3 | 23.6 | −4.8 | 19.9 | 29.0 | 36.4 |
| **Energy entering the grid** | **4,009.3** | **3,959.1** | **4,092.5** | **4,042.6** | **3,929.0** | **4,020.9** | **4,145.0** | **4,081.0** | **4,203.0** | **4,318.1** |

These values don't change GGL, since its denominator is calculated from the supply side, but they show where the energy entering the grid goes, and how much of it utilities' reports don't account for.

#### Delivered energy

**Delivered energy** is the electricity delivered over the grid to end users:

```
delivered energy = retail sales − behind-the-meter sales − customer-sited sales
                   + electricity furnished or consumed without charge
```

- **Retail sales** are the sales to end users reported on EIA-861 (Schedule 4). In states with retail choice, a retailer (for example, a retail power marketer or community choice aggregator) sells the electricity, and the local utility delivers it, and both report the sale: the retailer as an energy-only sale (Part B) and the utility as a delivery-only sale (Part C). So delivery-only sales are left out, to avoid counting the same electricity twice, as EIA does. EIA's sales also include a state-level adjustment (utility 99999), which is mostly the sales of short-form utilities and customer-sited plants.
- **Behind-the-meter sales** are the sales of companies that own generating systems on their customers' premises (mostly rooftop solar, from companies such as Sunrun, Tesla, and Sunnova) and sell the output to those customers (5–12 TWh a year). This electricity never enters the grid, and isn't in net generation either, since these systems are too small to report to EIA-923.
- **Customer-sited sales** (above) are also part of EIA's retail sales, so they are left out of delivered energy too.
- **Electricity furnished or consumed without charge** is delivered over the grid without being sold (15–22 TWh a year), for example for street lighting, or for a water agency's pumping. Utilities report it in their energy sources and disposition.

#### International exports

International exports are the electricity exported to Canada and Mexico, from the same EIA-111 data as imports. Exports are part of the energy entering the grid, since the losses include the losses on transmitting them to the border.

#### Unaccounted electricity

**Unaccounted electricity** is the rest of the energy entering the grid, which isn't delivered, exported, or reported as lost. It is the same kind of residual that EIA reports as "Unaccounted" in its State Electricity Profiles. It ranged from −13 to +41 TWh in 2016–2025, but was positive in most years.

Like eGRID, the current method treats unaccounted electricity as energy that entered the grid but wasn't lost, so it is only part of the denominator. But some of it is likely losses that no one reports (see [Limitations and future work](#limitations-and-future-work)). If all of it were losses, national GGL would be up to about 1 percentage point higher, so OGE may revisit this treatment as it calculates unaccounted electricity for each region (see [Results by interconnection](#results-by-interconnection)).

### Results

| | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 |
|---|---|---|---|---|---|---|---|---|---|---|
| Losses (TWh) | 198.6 | 204.6 | 201.3 | 206.7 | 212.3 | 184.4 | 218.0 | 177.0 | 190.9 | 196.2 |
| Energy entering the grid (TWh) | 4,009.3 | 3,959.1 | 4,092.5 | 4,042.6 | 3,929.0 | 4,020.9 | 4,145.0 | 4,081.0 | 4,203.0 | 4,318.1 |
| **Grid gross loss** | **4.953%** | **5.168%** | **4.918%** | **5.112%** | **5.403%** | **4.587%** | **5.259%** | **4.336%** | **4.542%** | **4.544%** |

The year-to-year changes mostly reflect changes in reported losses, which are noisier than physical losses would be. For example, Pacific Gas & Electric reported 17–34 TWh of losses a year in 2019, 2020 and 2022, compared with about 4 TWh in other years, which accounts for much of the higher GGL in those years.

## Grid gross loss by interconnection

OGE calculates GGL for each interconnection, with the same formula and the same data as the national value. Each record in the source data (a utility's sales and losses, a plant's net generation and direct use, a state's estimates) is assigned to an interconnection, and the losses, sales, and energy entering the grid are summed for each interconnection. The national values are the sum of the interconnections' values, so the two are always consistent: the flows between interconnections are within the U.S., so they are left out of the national sum, and the national ratios are calculated from the national sums rather than averaged from the interconnections' ratios.

GGL is calculated for the three interconnections of the contiguous U.S. (Eastern, Western, and ERCOT), the Alaska Railbelt, Southeast Alaska Power Agency and Alaska Juneau grids, and the grids of Hawaii's four main islands (Oahu, Maui, Hawaii Island, and Kauai). Plants are assigned to the interconnection in OGE's plant attributes table (see [Assigning Plants to Interconnections](../Methodology/Data%20Aggregation/Assigning%20Plants%20to%20Interconnections.md)), with two changes, so that each plant's generation is in the same interconnection as the sales and losses of the utility that serves it:
- Alaska's small isolated grids, which aren't in an interconnection, are grouped together and treated as one interconnection (`alaska_isolated`), like eGRID's AKMS subregion. Each is a separate system, but EIA-861 can't separate their utilities' sales and losses by grid.
- Plants on Molokai and Lanai, which aren't in an interconnection, are in Maui's interconnection. Each island's grid is physically separate from Maui's, but Maui Electric serves all three islands and reports their sales and losses together, so they can't be separated. Maui's GGL is therefore slightly inconsistent with the other interconnections: it is the GGL of the three islands' grids combined.

### Assigning losses and sales

EIA-861 reports each utility's sales by state and balancing authority (BA), but its losses and its other energy accounts only as one total for the utility. So each utility's sales are summed by interconnection, and its losses (and its energy furnished or consumed without charge) are split in proportion to its sales in each interconnection. The estimated losses of short-form utilities follow their sales.

- **Sales**: each sales record's interconnection is the interconnection of its BA. EIA-861 doesn't report a BA for most sales in Alaska and Hawaii, so these are assigned by utility instead, from [the table of utilities on each grid](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/utility_interconnection.csv) that is also used to [assign Alaska plants](../Methodology/Data%20Aggregation/Assigning%20Plants%20to%20Interconnections.md), so a utility's plants and its sales are placed on the same grid. In Alaska, the utility is used for every sales record, since EIA-861 only reports BAs for two Railbelt utilities, and some utilities on isolated grids report one of them. Alaska utilities that aren't in the table serve isolated grids. The remaining sales without a known BA (0.1–0.25 TWh a year, mostly customer-sited plants, behind-the-meter providers, and EIA's adjustment records) are split by the state's sales in each interconnection.
- **Entities without retail sales**: wholesale power marketers, transmission companies, and generation and transmission cooperatives report losses but no retail sales, so their losses can't be split by sales. They report 14–24 TWh of losses a year. They are placed the same way as sales, using the NERC region that each reports in EIA-861 instead of a BA, since each NERC region lies within one interconnection: by utility in Alaska and Hawaii (which aren't in a NERC region), by NERC region elsewhere, and otherwise split by their state's sales.

### Assigning the energy entering the grid

- **Net generation and direct use**: each plant's net generation and direct use are assigned to the plant's interconnection. A few plants that EIA counts aren't in OGE's plant attributes table, and are left out, as they are from the rest of OGE's data. Most of them didn't generate any electricity, but OGE also leaves out plants that aren't connected to the U.S. grid, such as the Frontera plant in Texas, which exports its generation to Mexico (2.3 TWh in 2024). Its exports are still part of EIA-111's exports to Mexico, so leaving out its generation lowers unaccounted electricity by the same amount, and raises GGL slightly (by 0.003 percentage points nationally in 2024). EIA's state-level estimates of net generation (plant ID 99999) don't name the plants, so each estimate is split in proportion to the net generation of the state's plants that use the same fuel in each interconnection, or of all of the state's plants if none do. Splitting by fuel matters most in Alaska: in 2020, for example, almost all of Alaska's estimate was hydroelectric generation, which is mostly outside the Railbelt.
- **International trade**: each country's imports and exports from Form EIA-111 are split among interconnections in proportion to their flows with that country in EIA-930. The EIA-930 data is the data that OGE cleans for its hourly results, with corrected timestamps and reconciled values (see [EIA-930 Data](../Methodology/Data%20Cleaning/EIA-930%20Data.md) and [Physics-based Reconciliation](../Methodology/Data%20Cleaning/Physics-based%20Reconciliation.md)). EIA-930 can't be reconciled before July 2018, when it started reporting generation by energy source, so for 2016 to 2018 its timestamps are corrected the same way, but its values aren't reconciled. EIA-930 has the interconnections, but isn't metered at the border, so it is only used to split the EIA-111 totals, which keeps the national values the same.
- **Trade between interconnections**: the electricity that flows between interconnections comes from EIA-930, which reports each BA's hourly interchange with each neighboring BA. Each BA's interchange with BAs in other interconnections is summed by interconnection in each hour, which gives each interconnection's net exports to each other interconnection. Both interconnections report the flow between them. The reconciliation makes the two reports match, and before 2019, when the data isn't reconciled, the two reports are averaged. Each hour's net flow is then summed over the year, in each direction. An interconnection's imports from other interconnections are part of the energy entering its grid, and its exports to them are part of its disposition, like international trade. These flows are small (2–6 TWh a year, all over the DC ties between the Eastern interconnection and the Western and ERCOT interconnections), and change GGL by at most 0.035 percentage points.

### Results by interconnection

| | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 |
|---|---|---|---|---|---|---|---|---|---|---|
| Eastern | 4.56% | 4.74% | 4.60% | 4.48% | 4.31% | 4.49% | 4.62% | 4.20% | 4.37% | 4.36% |
| Western | 6.99% | 7.38% | 6.77% | 8.44% | 10.69% | 5.59% | 8.71% | 5.42% | 5.96% | 5.77% |
| ERCOT | 3.99% | 3.98% | 3.72% | 3.60% | 3.47% | 3.40% | 3.61% | 3.39% | 3.24% | 3.81% |
| Alaska Railbelt | 6.20% | 6.18% | 6.23% | 6.21% | 4.91% | 5.40% | 5.51% | 3.83% | 4.17% | 5.04% |
| Southeast Alaska Power Agency | 5.43% | 4.09% | 3.90% | 4.27% | 4.59% | 5.84% | 5.18% | 4.45% | 4.54% | 5.70% |
| Alaska Juneau | 4.33% | 3.50% | 4.46% | 4.58% | 3.59% | 5.35% | 4.52% | 4.03% | 5.19% | 7.18% |
| Alaska isolated grids | 6.22% | 6.74% | 6.88% | 5.85% | 7.00% | 6.58% | 6.32% | 6.64% | 6.58% | 6.41% |
| Oahu | 4.39% | 4.53% | 4.03% | 3.91% | 4.44% | 4.02% | 4.27% | 4.03% | 7.25% | 4.15% |
| Maui | 5.25% | 5.30% | 5.15% | 4.83% | 4.93% | 5.26% | 4.75% | 4.48% | 4.21% | 3.77% |
| Hawaii Island | 6.58% | 6.55% | 6.26% | 6.25% | 5.90% | 6.05% | 5.64% | 5.62% | 5.39% | 4.66% |
| Kauai | 4.59% | 3.68% | 4.48% | 0.00% | 4.87% | 5.03% | 5.38% | 4.66% | 4.52% | 4.35% |

These are first results, and several of them reflect reporting issues in individual utilities' losses rather than physical differences between grids, which OGE hasn't adjusted yet (see [Limitations and future work](#limitations-and-future-work)):
- **Western**: GGL is highest in 2019, 2020, and 2022 because of Pacific Gas & Electric's reported losses in those years, and is also raised in 2016–2020 by the California Department of Water Resources' reported losses (see [Limitations and future work](#limitations-and-future-work)). Western unaccounted electricity is negative in every year (−3 to −51 TWh), which suggests that some Western losses are overstated, while Eastern unaccounted electricity is positive in every year (+21 to +49 TWh).
- **ERCOT**: GGL is the lowest of the three large interconnections (3.2–4.0%), most likely because many of the losses on Texas's wires utilities' systems aren't reported (see [Limitations and future work](#limitations-and-future-work)), rather than because ERCOT's grid loses less. ERCOT's unaccounted electricity has been positive in every year since 2019 (about 3–11 TWh), which is consistent with unreported losses.
- **Oahu in 2024**: Hawaiian Electric's reported losses appear to include the electricity used to charge the Kapolei Energy Storage plant.
- **Kauai in 2019**: the Kauai Island Utility Cooperative's losses are zero in EIA's 2019 file, which may be a missing value, since that file writes missing values as zero.

## Comparison with eGRID2023

This section compares OGE's method with the method EPA used for eGRID2023, the most recent edition of eGRID published by EPA, as implemented in EPA's published eGRID code. The same formula also reproduces the national GGL that EPA published in eGRID2018 to eGRID2022.

### eGRID2023's method

eGRID2023 calculates GGL for each interconnection (Eastern, Western, ERCOT, Alaska, and Hawaii) and for the U.S. from Table 10 of each state's State Electricity Profile:

```
eGRID grid gross loss = estimated losses / (total disposition − net interstate exports − direct use)
```

eGRID describes the denominator as "total disposition without exports", but only net interstate exports are subtracted, and international exports stay in. Nationally, net interstate trade is zero, and Table 10's total disposition equals its total supply, so eGRID's national denominator is the same supply-side measure that OGE uses, but with EIA's direct use rather than self-supplied direct use, and without leaving out customer-sited sales:

```
total disposition − direct use = net generation + international imports − direct use
                               = retail sales + international exports + estimated losses + unaccounted
```

Each state's estimated losses in Table 10 are its retail sales times a single national ratio: all losses reported on EIA-861, divided by all retail sales (including EIA's state-level adjustment). OGE's calculation of this ratio from EIA-861 matches the ratio in Table 10 to four decimal places in every year from 2013 to 2024 (for example, 4.429% in 2023).

### Reproducing eGRID's national GGL

Applying eGRID2023's formula to the source data, with reported losses only, EIA's direct use, and without leaving out customer-sited sales, reproduces eGRID's national GGL. The table also shows OGE's full method, with its improvements (see [Differences from eGRID2023](#differences-from-egrid2023)):

| | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 |
|---|---|---|---|---|---|---|
| Published by EPA (eGRID2018 to eGRID2023) using SEP data inputs | 4.868% | 5.1% | 5.3% | 4.5% | 5.1% | 4.2% |
| eGRID2023 method using EIA source data directly | 4.860% | 5.107% | 5.265% | 4.450% | 5.121% | 4.200% |
| OGE method (with method enhancements) | 4.918% | 5.112% | 5.403% | 4.587% | 5.259% | 4.336% |

Rounded to the three decimal places that eGRID publishes (for example, 0.051), the recalculated values match the national GGL that EPA published in eGRID2019 to eGRID2023, and are 0.008 percentage points lower than eGRID2018's, which was published with more decimal places. The small differences don't come from the data: applying the same formula to the national totals in EIA's State Electricity Profiles gives the same values as the recalculation (except 0.001 percentage points in 2021, when EIA's table was published before a revision of the EIA-923 data). Instead, they come from how eGRID divides states between interconnections and then adds up the interconnections to get the U.S. value (see [Issues in eGRID2023's calculation](#issues-in-egrid2023s-calculation)).

### Differences from eGRID2023

| | eGRID2023 | OGE | Effect on national GGL |
|---|---|---|---|
| **Data sources** | EIA's State Electricity Profiles | EIA-861, EIA-923, and EIA-111 directly | None nationally, but available sooner, and allows regional losses |
| **Losses of short-form utilities** | Not included: their sales are in retail sales, but their losses aren't | Estimated from each utility's loss rate in the last year it filed the full form | +0.05 percentage points in 2016–2018, +0.12–0.14 in 2020–2025 (none in 2019) |
| **Customer-sited sales** | Included in the energy entering the grid | Left out, since this electricity never enters the grid | +0.016–0.019 percentage points |
| **Direct use** | Capped at each plant's gross generation, which still includes some electricity bought from the grid, and battery charging that is already netted out of net generation | Only the direct use that plants generate themselves (reported direct use minus incoming electricity, capped at gross generation) | −0.013 to −0.016 percentage points |
| **Regional losses** | One national loss ratio applied to every state's sales | Each utility's losses split among the interconnections it serves, by its sales | None nationally (see [Grid gross loss by interconnection](#grid-gross-loss-by-interconnection)) |

In 2023, for example, these changes raise national GGL from 4.20% to 4.34%. Leaving out behind-the-meter sales and adding electricity furnished or consumed without charge (see [Delivered energy](#delivered-energy)) don't change GGL, since they only change how the energy entering the grid is divided between delivered energy and unaccounted electricity.

### Issues in eGRID2023's calculation

Reproducing eGRID2023's calculation also showed two issues in it:

- **No regional information about losses**: since the State Electricity Profiles estimate every state's losses with the same national ratio, eGRID's GGL for each interconnection only differs from the national ratio because of differences in each interconnection's international exports and unaccounted electricity, relative to its sales.
- **States split between interconnections are undercounted**: eGRID divides the values of Montana, Nebraska, New Mexico, South Dakota, and Texas between interconnections by each interconnection's share of the state's net generation. The shares are calculated as a share of all of the state's generation, but only plants that match an EIA-860 plant and a pair of state and NERC region in eGRID's lookup table are counted, so the shares add up to less than 100%, and the rest of these states' losses and energy is left out of the interconnection and U.S. totals. Two things fall out: EIA's state-level estimates of net generation (plant ID 99999, for example 0.1–1.6 TWh of Texas generation a year), and New Mexico's plants in the Southwest Power Pool, which EIA-860 now lists in the MRO NERC region, a pairing that isn't in eGRID's lookup table. This is about 10 TWh, or a quarter of New Mexico's generation, in every year from 2018 to 2024, so eGRID's Eastern interconnection gets almost none of eastern New Mexico. In eGRID2018 to eGRID2023, the losses left out (0.33–0.42 TWh a year) exactly match the difference between eGRID's U.S. losses and EIA's national Table 10. Since each split state's losses and energy are scaled down together, the effect on eGRID's U.S. GGL is small (up to 0.008 percentage points).

## Limitations and future work

GGL currently has several known limitations, some of which OGE plans to address as it calculates GGL for regions:

- **National and interconnection values only**: GGL is currently calculated for the U.S. and for each interconnection. OGE plans to calculate it for each balancing authority and NERC region the same way, by assigning each utility's losses and sales to the regions it serves.
- **Losses that no one reports**: unaccounted electricity is mostly positive, and part of it is likely losses that aren't in any respondent's energy accounts, so the current method may understate GGL. For example:
  - **Texas's wires utilities** (Oncor, CenterPoint, AEP Texas, Texas-New Mexico Power, and Lubbock Power & Light) don't buy or sell electricity, so their energy accounts in EIA-861 are empty. EIA reports the electricity they deliver separately, in its Delivery Companies file (from 2020), which matches the retail electric providers' sales in ERCOT. Losses on their systems only show up in EIA-861 when retail electric providers report them: ERCOT's settlement adds transmission and distribution losses to each provider's load, so a provider buys more electricity than it sells, and reports the difference as losses. But 57–71% of the electricity that retail electric providers sold in ERCOT in 2016–2025 was sold by providers that reported purchases exactly equal to their sales, and no losses, including the largest, TXU Energy (65 TWh in 2024). The providers that do report losses report 4.9–5.8% of their sales, which is in line with ERCOT's loss factors (2–4% for transmission, plus distribution loss factors that differ by wires utility).
  - **Losses reported by an affiliate**: Luminant, Vistra's wholesale power marketer, has no retail sales but reports 2.4–3.9 TWh of losses a year, 5–7% of the sales of its retail affiliate TXU Energy in every year. These are most likely TXU Energy's losses, reported by the company that buys its electricity. Luminant reports no NERC region, so its losses are split by Texas's sales (see [Assigning losses and sales](#assigning-losses-and-sales)), which puts about 88% of them in ERCOT.
  - In other states with retail choice, a utility's energy accounts only include the electricity it buys itself, so its losses may not include the losses on electricity delivered for retailers. In 2023, the reported losses in the 16 states where delivery-only sales are more than 15% of sales add up to 3.8% of their sales, compared with 4.45% in other states. The loss rates of Ohio (2.2%), Illinois (2.3%), and Pennsylvania (2.9%) are lower than seems physically plausible.
  - Some transmission systems report no losses, for example the Bonneville Power Administration, which transmitted about 100 TWh for others in 2023.
  - Some utilities leave their losses blank in some years, either by reporting them as electricity consumed without charge instead (for example, Public Service Electric & Gas in 2024), or by leaving them out of their accounts altogether (for example, Duke Energy Ohio in 2024 and 2025).
  - Losses on electricity transmitted over other utilities' systems are only counted if the system that transmits it reports them, which it doesn't always do.

  OGE doesn't currently estimate these losses, since there is no reliable way to tell from EIA-861 alone how much of them is already counted elsewhere. Unaccounted electricity by interconnection (see [Results by interconnection](#results-by-interconnection)) is a first step toward showing how large they are. ERCOT, which has few connections to the rest of the U.S., is the clearest test case. With more investigation, ERCOT's GGL could be refined in a few ways, each with its own tradeoffs:
  - Assigning losses that an affiliate reports (such as Luminant's) to the retailer they belong to, so they're placed by the retailer's sales. This would need a table of these relationships, which EIA doesn't report.
  - Estimating the losses of retail electric providers that report none, from the loss rate of the providers that do, or from the loss factors that ERCOT publishes for each wires utility. Giving the providers other than TXU Energy the reporting providers' rate would add about 8 TWh of losses in 2024, and raise ERCOT's GGL from 3.2% to about 4.8%.
  - Counting unaccounted electricity as losses, which measures losses directly from the supply and deliveries, without relying on who reports them. But unaccounted electricity also includes every error in the supply and delivery data, so this gives 3.1–6.4% for ERCOT in 2016–2025, and negative values for several Alaska and Hawaii grids.
- **Pacific Gas & Electric's losses**: none of Pacific Gas & Electric's reported losses are a measurement, and the way they are reported changes between years:
  - In 2016–2022, its losses are the residual of its energy accounts, as EIA's instructions define them. The residual in its FERC Form 1 energy account has been 17–34 TWh in every year since 2019, and was negative before 2017, when its sales to ultimate consumers included the electricity it delivers for community choice aggregators and direct-access retailers. The residual grew as Pacific Gas & Electric's own retail sales fell from 69 TWh in 2016 to 24 TWh in 2025, while its generation and purchases didn't, so it most likely includes surplus energy that Pacific Gas & Electric sells into the CAISO market. Its FERC Form 1 says that it reports its CAISO market transactions "on a portfolio basis" (under FERC Order 668), which may be why these sales aren't in its sales for resale. In EIA-861, it reported the residual as losses in 2019, 2020 and 2022 (17.3, 33.7 and 26.3 TWh, 23–38% of its total sources), which makes the Western interconnection's GGL highest in those years.
  - In 2021, it reported the whole residual as sales for resale and left its losses blank, so it has no losses that year.
  - In 2023–2025, its losses are exactly 5% of its total sources, to the MWh, and the rest of the residual is in its sales for resale. So these losses are a fixed percentage, although EIA labels them as reported rather than imputed.

  OGE uses the reported values. With more investigation, they could be refined, for example by separating the surplus sales from the residual with the volumes that Pacific Gas & Electric reports selling from its Power Charge Indifference Adjustment portfolio in its filings with the California Public Utilities Commission, or by applying its 5% to the other years. Its delivery-only sales (the load of community choice aggregators and direct-access retailers) can't be used: the residual doesn't follow them, and treating them as sales for resale would make Pacific Gas & Electric's losses negative in 2019, 2023 and 2025.
- **Losses that may be overstated**: some reported losses may not be physical losses, or may be counted twice. For example, CPS Energy, San Antonio's utility, reported losses that were 4.6–6.1% of its retail sales from 2016 to 2023, but rose to 10.3% (2.6 TWh) in 2024 and 15.3% (3.9 TWh) in 2025, as its sales for resale doubled, which raises ERCOT's GGL in those years. The California Department of Water Resources, which runs the State Water Project, reported 3.5–12.7 TWh of losses a year from 2016 to 2020, 45–64% of its total sources, compared with about 1% or less in 2021–2025 (except in 2024, when it reported 0.8 TWh, or 14%). From 2021, it reports the electricity the project uses to pump water as electricity consumed without charge (1.3–4.7 TWh a year), and its purchases fell from 5–15 TWh a year to 0.5–1.2 TWh, so its earlier losses appear to include its pumping load, and possibly purchases that it no longer reports in full. These losses raise the Western interconnection's GGL by 0.5–1.7 percentage points in 2016–2020, and national GGL by 0.09–0.32 percentage points. Reclassifying them as electricity consumed without charge, which is delivered energy, would remove this without changing unaccounted electricity. In California, 8 community choice aggregators, all in Pacific Gas & Electric's territory, report losses (1.4–1.8 TWh a year) on electricity that Pacific Gas & Electric appears to report losses on too. Utilities that buy the output of a battery they don't own may also count the electricity used to charge it as losses, if they don't report it as a sale. For example, Hawaiian Electric reported 457 GWh of losses on Oahu in 2024, compared with 250–290 GWh in every other year from 2016 to 2025, and the difference is close to the 206 GWh used to charge the Kapolei Energy Storage plant that year. This will become more common as storage grows. OGE doesn't adjust these, since rules to identify over-reported losses would be arbitrary.
- **Losses of wholesale traders with a small retail business**: an entity's losses are split by its retail sales whenever it has any, even if most of its sales are for resale. So the losses of a national wholesale trader follow its small retail business. Morgan Stanley Capital Group, for example, sells 140–160 TWh a year for resale and reports up to 2.3 TWh of losses, but its retail sales (0.2–1.6 TWh) are only in Montana and Texas, so its losses are placed in the Western interconnection in 2018–2022 (2.3 TWh in 2019) and in ERCOT in 2025 (2.2 TWh, about 0.4 percentage points of ERCOT's GGL). Talen Energy Marketing, which mostly sells the output of its plants in PJM, has a similar pattern, with 0.6–0.9 TWh of its losses placed in the Western interconnection in 2023–2025 through its retail sales in Montana. This could be refined by splitting each entity's losses between its retail sales and its sales for resale, and placing the resale share by its NERC region, like the entities without retail sales. That would move 0.2–2.4 TWh a year from the Western interconnection to the Eastern interconnection, and 2.2 TWh from ERCOT in 2025, without changing national GGL. But a national trader's NERC region is where it's registered, not necessarily where it trades.
- **Reporting errors**: OGE uses EIA-861 as reported, and doesn't correct filings that look like reporting errors. Correcting them consistently would need a broader review of EIA-861, including the losses that utilities report directly, not only the loss rates of short-form utilities. The largest known error among short-form utilities is the City of Albion's 2019 filing (see [Estimated losses of short-form utilities](#estimated-losses-of-short-form-utilities)), which adds about 0.005 percentage points to the national GGL. Some full-form utilities' losses also jump in ways that may be errors in their energy accounts, although the cause hasn't been confirmed. Northern Indiana Public Service reported 3.5 TWh of losses in 2025 (18% of its total sources), compared with 0.4–1.3 TWh (3–8%) in 2016–2024, and Narragansett Electric reported 0.8 TWh in 2024 and 1.2 TWh in 2025 (20% and 27%), compared with 0.2–0.3 TWh (5–7%) in 2017–2023. Together, they raise national GGL by about 0.1 percentage points in 2025. Of these, only Narragansett's 2025 losses are above the 20% threshold of the pipeline's warning.
- **Years before 2016**: the Electric Power Monthly doesn't have annual international trade totals before 2016. Earlier years would also need different handling of customer-sited sales, which EIA only includes in its state-level sales adjustment from 2013.
- **Short-form utilities' loss rates**: since 2020, most short-form utilities' losses are estimated from their 2019 loss rate, which will be 8 years old by the next year in which every utility files the full form (2027, if EIA keeps the same cycle).
