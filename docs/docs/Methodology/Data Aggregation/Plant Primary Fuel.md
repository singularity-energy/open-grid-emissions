---
stoplight-id: primary_fuel
---

## Assigning Plant Primary Fuel

The primary fuel of a plant is assigned based on the `energy_source_code` that has the highest annual volume of `fuel_consumed_for_electricity_mmbtu` (fuel consumed for electricity generation, which excludes fuel used for useful thermal output at combined heat and power plants), as reported in the EIA-923 generation and fuel table.

If no fuel consumption data is reported or if there are multiple fuels with the same volume of annual fuel consumption, the primary fuel is based on the `energy_source_code_1` associated with the highest combined generator nameplate capacity, as reported by the EIA-860 Generators file.

If multiple fuels are associated with the same amount of nameplate capacity at a plant, then the primary fuel is determined based on the energy source code that is associated with the highest annual volume of net generation.

If the preceding methods do not identify a primary fuel, the plant takes the most common primary fuel among its generators. Ties in generator count are broken alphabetically, with `MWH` (stored electricity) last. For example, an idle plant with one solar generator and one equally sized battery is assigned `SUN`. A battery-only plant keeps `MWH`.

The same methodology is used to assign a primary fuel to each subplant (see [subplant aggregation](Subplant%20Aggregation.md)), using only the generators that belong to that subplant.

## Assigning Generator Primary Fuel

In the [EIA-923 allocation process](../Data%20Cleaning/EIA-923%20Data.md#allocating-generation-and-fuel-data), generation and fuel data from EIA-923 is allocated to each generator and `energy_source_code`. To determine a primary fuel for each generator, the `energy_source_code` with the highest annual volume of allocated `fuel_consumed_for_electricity_mmbtu` is used.

If multiple fuels are associated with the same volume of fuel consumption, the primary fuel is the generator's `energy_source_code_1` from the EIA-860 Generators file. This most often happens for generators that don't consume any fuel themselves but list multiple energy source codes in EIA-860. For example, EIA-923 reports the fuel consumed by a combined cycle plant for the combustion turbines, so the steam turbine has zero fuel consumption for every fuel it lists. If none of the tied fuels match `energy_source_code_1`, the fuel that comes first alphabetically is used so that the result is consistent every time the data is generated.

The generator primary fuel is also used to assign a plant or subplant primary fuel in the rare cases described above where all other methods fail, and to identify the primary prime mover (see below).

## Assigning Primary Prime Mover

While most energy storage resources report an energy source code of `MWH`, not all do. For example, pumped storage hydroelectric plants typically report an energy source code of `WAT` (water). The primary fuel alone therefore cannot reliably identify energy storage, so we also assign a primary prime mover to each subplant and plant to assist with this identification.

The primary prime mover is assigned after the primary fuel, so that both describe the same generators. The primary prime mover is the `prime_mover_code` associated with the highest combined generator nameplate capacity at each subplant or plant, based on data from the EIA-860 Generators file, considering only the generators whose primary energy source code matches the primary fuel. For example, a hybrid solar plant whose battery storage capacity is greater than its PV capacity will have a primary fuel of `SUN` and a primary prime mover of `PV`.

If multiple prime movers are associated with the same amount of nameplate capacity, the prime mover associated with the greatest number of generators is used. If a tie still remains, the prime mover that comes first alphabetically is used so that the result is consistent every time the data is generated.

In some cases, no generator's energy source code matches the primary fuel. This can happen when the energy source code reported in EIA-923 differs from the one reported in EIA-860 (for example, a coal unit that reports burning subbituminous coal in EIA-923 but lists bituminous coal as its primary energy source in EIA-860). In these cases, the primary prime mover is the prime mover associated with the highest combined nameplate capacity across all generators at the subplant or plant.

## Assigning Fuel Categories

Each plant and subplant is assigned a `fuel_category` based on its primary fuel, using [this mapping table](https://github.com/singularity-energy/open-grid-emissions/blob/main/src/oge/reference_tables/energy_source_groups.csv). Any plant or subplant whose primary prime mover is one of the following energy storage prime movers is then assigned a `fuel_category` of `storage`, regardless of its primary fuel:

Prime mover code | Description
---------|---------
BA | Battery energy storage
CE | Compressed air energy storage
ES | Energy storage, other
FW | Flywheel energy storage
PS | Pumped storage hydroelectric

Compressed air energy storage (`CE`) is the exception. It is only assigned a `fuel_category` of `storage` if its primary fuel is `MWH`. Older compressed air storage plants burn natural gas to supplement the stored energy when discharging, so these keep the fuel category of their primary fuel (for example, `natural_gas`), and their emissions are reported with that fuel category. They are identified as `hybrid` storage instead (see [Energy Storage](Energy%20Storage.md)).

Plants and subplants with a primary fuel of `MWH` are assigned a `fuel_category` of `storage`, regardless of prime mover.

Plants and subplants that contain energy storage are also assigned a storage category (standalone, co-located, or hybrid), which is described in [Energy Storage](Energy%20Storage.md).

### EIA-930 fuel categories

To compare OGE data with the hourly generation by energy source reported in EIA-930, each subplant is also assigned the EIA-930 energy source that its generation is most likely reported in. `fuel_category_eia930` uses the original EIA-930 energy sources (coal, natural gas, nuclear, petroleum, hydro, solar, wind, and other). `fuel_category_eia930_expanded` uses the energy sources that EIA-930 introduced in 2024 (see [EIA-930 Data](../Data%20Cleaning/EIA-930%20Data.md#energy-sources)), which the primary fuel alone can't always tell apart:

`fuel_category_eia930_expanded` | Assigned to
---------|---------
`pumped_storage` | Primary prime mover `PS`
`battery_storage` | Primary prime mover `BA`, or a primary fuel of `MWH` with another prime mover not listed below
`other_energy_storage` | Primary prime mover `CE`, `ES`, or `FW` with a primary fuel of `MWH`
`geothermal` | Primary fuel `GEO`
`solar_w_integrated_battery_storage` | Primary fuel `SUN` at a plant with `hybrid` or `co_located` storage
`wind_w_integrated_battery_storage` | Primary fuel `WND` at a plant with `hybrid` or `co_located` storage

Everything else gets the same category as `fuel_category_eia930`. The EIA-930 instructions don't define integrated storage, but describe it as storage whose charging is subtracted from the generator's reported output. That suggests `hybrid` storage, which is metered together with its generator, but most BAs that report solar with integrated battery storage in 2025 have no solar at plants with `hybrid` storage. Their solar at plants with `co_located` storage matches the reported generation better (implied capacity factors of 16-27% in BPAT, EPE, LDWP, SOCO, TEC, TVA and WALC), so both are included. The storage at these plants keeps its own category (`battery_storage`).
