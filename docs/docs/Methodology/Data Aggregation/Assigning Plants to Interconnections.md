---
title: Assigning Plants to Interconnections
label: interconnection_assignment
---

An interconnection is a synchronous grid: within it, generators run in step with each other and electricity can flow freely, while separate interconnections are linked only by DC ties, if at all. The lower 48 states are split between three interconnections, the Eastern Interconnection, the Western Interconnection, and the Electric Reliability Council of Texas (ERCOT). Alaska, Hawaii, and Puerto Rico each have one or more grids of their own. Some regional analyses, such as estimating the share of electricity lost on the grid (see [Grid Gross Loss](../Grid%20Gross%20Loss.md)), need to know which interconnection each plant is in.

However, EIA does not report a plant's interconnection. EIA-860 does report each plant's balancing authority (BA) and NERC region, and each of these lies within a single interconnection, so OGE assigns each plant's `interconnection` in the plant static attributes from these. The current method is described below.

### Lower 48 states

A balancing authority keeps supply and demand in balance on one synchronous grid, so every BA lies within a single interconnection. NERC's Regional Entities were also drawn so that none of them crosses an interconnection boundary in the U.S. Each BA's interconnection is in the `interconnection` column of the [BA reference table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/ba_reference.csv), and each NERC region's is in [this table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/nerc_region_interconnection.csv):

NERC region | Interconnection
---|---
WECC | `western`
TRE (reported as ERCOT through 2010) | `ercot`
MRO, NPCC, RFC, SERC, the former SPP and FRCC Regional Entities, and the former ECAR, MAAC, MAIN, and MAPP regions | `eastern`

A plant's interconnection is taken from its BA (`ba_code`), and its NERC region is used as a check. The two agree for more than 99% of plants. For example, in 2024, they disagree for 42 of 12,947 plants in the lower 48 states, which is almost always a reporting error in one of the two EIA-860 fields. Where they disagree, the BA's interconnection is used, and the plants are logged. The interconnection mapping currently uses the commercial BA (`ba_code`), because the physical BA (`ba_code_physical`) mapping (which may in theory more accurately map to the physical grid interconnection) has not yet been fully validated.

A plant's NERC region is only used to assign its interconnection when its BA doesn't have one. These are the BAs that OGE assigns to plants without a BA in Nebraska, South Dakota, and Texas (`NEMS`, `SDMS`, and `TXMS`), since each of these states is split between interconnections.

Canadian BAs are also mapped to their interconnection, including Hydro-Québec, which is its own interconnection (`quebec`), although no U.S. plants are in a Canadian BA. The BAs of Mexico and of Newfoundland and Labrador span more than one grid, so they don't have an interconnection.

(hawaii-interconnections)=
### Hawaii

The Hawaiian islands' grids are not connected to each other, so the grid of each of the four main islands is its own interconnection, named after the island: `oahu`, `maui`, `hawaii_island`, and `kauai`. Since EIA only reports one BA in Hawaii, OGE assigns each Hawaii plant to a BA for its island's grid, and the interconnection follows from the BA (see [Hawaii](Aggregating%20Data%20to%20Balancing%20Authority.md#hawaii) in the BA documentation). Molokai and Lanai each have their own small grid, similar in size to Alaska's small isolated grids, so, like those, their plants are not assigned an interconnection.

![Map of the Hawaii interconnections: Kauai, Oahu, Maui, and Hawaii Island each shaded as its own interconnection, and Molokai, Lanai, Niihau, and Kahoolawe without one](../../../assets/images/hawaii_interconnections.png)

### Alaska

Alaska has two regional grids, plus many small grids that serve a single community or a few nearby ones:

- **Alaska Railbelt** (`alaska_railbelt`), which runs from the Kenai Peninsula through Anchorage and the Matanuska-Susitna valley to Fairbanks, and serves about three-quarters of Alaskans.
- **Southeast Alaska Power Agency** (`southeast_alaska_power_agency`), the agency's grid, which connects Ketchikan, Wrangell, and Petersburg.
- **Alaska Juneau** (`alaska_juneau`), Juneau's grid, which is isolated, but serves more people than the Southeast Alaska Power Agency's grid and is assigned its own interconnection.

Plants on Alaska's other isolated grids, such as those of Kodiak, Sitka, Bethel, Nome, and dozens of villages, are not assigned an interconnection. Each of these grids is a separate system, so grouping them into a single interconnection wouldn't describe any real grid, while giving each its own interconnection would create many interconnections with only a few small plants. In 2024, 98 plants (542 MW) are on these grids, compared with 29 plants (2,144 MW) on the Railbelt, 8 (254 MW) in Juneau, and 9 (114 MW) on the Southeast Alaska Power Agency's grid.

The map below shows the approximate area of each of these grids. Each area is made up of the service territories of the grid's utilities, from the Electric Retail Service Territories dataset of the [Homeland Infrastructure Foundation-Level Data (HIFLD)](https://gii.dhs.gov/HIFLD) (2021), joined along the grid's main transmission lines. Some service territories cover a whole borough, so the areas include unpopulated land, such as the west side of Cook Inlet and the Juneau Icefield.

![Map of the Alaska interconnections: the Alaska Railbelt from the Kenai Peninsula through Anchorage to Fairbanks, and, in Southeast Alaska, Alaska Juneau and the Southeast Alaska Power Agency's grid from Petersburg and Wrangell to Ketchikan](../../../assets/images/alaska_interconnections.png)

EIA only reports BAs for two Railbelt utilities, Chugach Electric (`CEA`) and, until it was acquired by Chugach in 2020, Anchorage Municipal Light and Power (`AMPL`), so plants in these BAs are assigned to the Railbelt from their BA. Most Alaska plants have no BA, and OGE assigns them the catch-all `AKMS` code, which spans every Alaska grid. So instead, these plants are assigned the grid of the utility that owns the transmission or distribution system they connect to, as reported in EIA-860, or of the plant's operator if the transmission owner isn't a known Alaska utility. The utilities of the Railbelt, Southeast Alaska Power Agency, and Juneau grids are listed in [this table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/utility_interconnection.csv), and plants of any other utility are left without an interconnection. As with BA codes, missing utilities are filled from the plant's other EIA-860 records (EIA-860 didn't report transmission owners before 2007), and the utilities are taken from the plant's most recent record up to the data year.

The operator is used for plants whose transmission owner is clearly a reporting error. For example, the Sweetheart Lake hydroelectric facility near Juneau reports a Mississippi utility as its transmission owner, so it is placed on Juneau's grid from its operator, Juneau Hydropower.

### Puerto Rico

Puerto Rico has a single grid (`puerto_rico`). No Puerto Rico plants report a BA or NERC region, so all of them are assigned to the `PRMS` BA and the `PR` NERC region, both of which are mapped to `puerto_rico`.

### Future work

The current method has some known limitations:

- **Plants whose BA and NERC region disagree** are assigned the interconnection of their BA, which is wrong for about a third of them. These are planned to be addressed by improving how plants are assigned to BAs, using the generator inventories that BAs report in [EIA-930A](Aggregating%20Data%20to%20Balancing%20Authority.md#eia-930a-generator-inventories) and a better physical BA assignment.
- **Switchable generation resources**: a few plants near the edge of ERCOT, such as the Tenaska Frontier Generation Station, can connect each of their units to either ERCOT or the Eastern Interconnection. These plants are assigned the interconnection of their BA for the whole year. For Tenaska Frontier, this is ERCOT, which is also the only BA that includes the plant's generators in its EIA-930A inventory for 2023 and 2024. No public data that OGE uses shows which interconnection each unit was connected to in each hour.
- **Reporting errors in Alaska utilities**: the Unalakleet plant, which is on its own isolated grid, reports a Railbelt utility as its transmission owner for 2007 through 2014, so it is assigned to the Railbelt for 2005 through 2014.
