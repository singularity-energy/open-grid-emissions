"""Writes OGE annual results in the layout of EPA's eGRID data file.

The tables of each sheet are built from OGE's annual results and intermediate outputs,
using OGE's plants and balancing authorities and eGRID's fuel categories. Columns that OGE does not
calculate yet are left blank. The sheets and columns of the eGRID data file are defined
in `oge.egrid_schema`, and the workbooks are formatted and written by
`oge.egrid_workbook`.
"""

import os
import re

import numpy as np
import pandas as pd

from oge.column_checks import DATA_COLUMNS, HG_DATA_COLUMNS
from oge.constants import ConversionFactors
from oge.egrid_schema import (
    DATA_COLUMN_PREFIXES,
    EGRID_SHEETS,
    EMISSION_RATE_DENOMINATORS,
    EMISSION_RATE_MASSES,
    FUEL_TYPE_OUTPUT_RATE_CODES,
    GENERATION_BY_FUEL_CODES,
    GJ_UNITS,
    METRIC_UNITS,
    NONBASELOAD_GENERATION_CODES,
    NONBASELOAD_OZONE_NOX_RATE,
    NONBASELOAD_RATE_PREFIX,
    NONBASELOAD_RESOURCE_MIX_GENERATION,
    OZONE_COMBUSTION_GENERATION,
    OZONE_SEASON_MONTHS,
    PLANT_SOURCE_VALUES,
    REGION_SHEETS,
    RESOURCE_MIX_FUELS,
    RESOURCE_MIX_GENERATION,
    RESOURCE_MIX_GROUP_FUELS,
    SUBPLANT_CODES,
    get_egrid_columns,
    get_unit,
)
from oge.egrid_workbook import write_egrid_workbook
from oge.filepaths import outputs_folder, results_folder
from oge.grid_gross_loss import EARLIEST_GRID_GROSS_LOSS_YEAR, NATIONAL_REGION
from oge.helpers import assign_fuel_category_to_esc, flag_missing_hg
from oge.load_data import (
    load_ba_reference,
    load_campd_facility,
    load_egrid_subregion_crosswalk,
    load_pudl_table,
    load_raw_eia860_stack_heights,
    load_unit_to_boiler_associations,
)
from oge.logging_util import get_logger
from oge.output_data import calculate_capacity_factor

logger = get_logger(__name__)

# Each subplant and plant is assigned eGRID's fuel category of its primary fuel, from
# the fuel_category_egrid column of energy_source_groups.csv, instead of OGE's fuel
# category. eGRID's categories differ from OGE's: e.g. eGRID counts butane and propane
# as gas, blast furnace and other gases as other fossil, municipal solid waste as
# biomass, batteries as other unknown/purchased fuel, and pumped storage as hydro
EGRID_FUEL_CATEGORY = "fuel_category_egrid"
# eGRID's fuel categories, as in the fuel_category_egrid column
EGRID_FUEL_CATEGORIES = [
    "coal",
    "oil",
    "gas",
    "nuclear",
    "hydro",
    "biomass",
    "wind",
    "solar",
    "geothermal",
    "other_fossil",
    "other",
]
# eGRID fuel categories in each of eGRID's fuel groups. Each of the first eleven groups
# is one fuel category
EGRID_FUEL_GROUPS = {fuel: [fuel] for fuel in EGRID_FUEL_CATEGORIES}
EGRID_FUEL_GROUPS |= {
    "nonrenewable": [
        category
        for group in ["coal", "oil", "gas", "other_fossil", "nuclear"]
        for category in EGRID_FUEL_GROUPS[group]
    ],
    "renewable": [
        category
        for group in ["biomass", "hydro", "wind", "solar", "geothermal"]
        for category in EGRID_FUEL_GROUPS[group]
    ],
    "nonhydro_renewable": [
        category
        for group in ["biomass", "wind", "solar", "geothermal"]
        for category in EGRID_FUEL_GROUPS[group]
    ],
    "combustion": [
        category
        for group in ["coal", "oil", "gas", "other_fossil", "biomass"]
        for category in EGRID_FUEL_GROUPS[group]
    ],
    "noncombustion": [
        category
        for group in ["nuclear", "hydro", "wind", "solar", "geothermal"]
        for category in EGRID_FUEL_GROUPS[group]
    ],
    "fossil": [
        category
        for group in ["coal", "oil", "gas", "other_fossil"]
        for category in EGRID_FUEL_GROUPS[group]
    ],
}
# On the plant sheet, generation by fuel is split among the fuels that each subplant
# generated from in OGE's EIA-923 data, as eGRID sums each plant's EIA-923 generation
# by fuel. Column of the net generation of each fuel group of the generation by fuel
# columns, which include combustion generation
GENERATION_BY_FUEL_COLUMNS = {
    group: f"net_generation_mwh_{group}"
    for group in dict.fromkeys(GENERATION_BY_FUEL_CODES.values())
}
# eGRID label of each OGE data source, used in the source columns of the unit and
# plant sheets
DATA_SOURCE_LABELS = {"CEMS": "EPA/CAPD", "EIA": "EIA"}

# Emission rates by fuel type divide the emissions of a region's fuel categories in a
# fuel group by their net generation (output rates) or heat input (input rates).
# OGE column of each pollutant's mass, keyed by the pollutant's code
FUEL_TYPE_RATE_MASSES = {
    "NOX": "nox_mass_lb_for_electricity_adjusted",
    "SO2": "so2_mass_lb_for_electricity_adjusted",
    "CO2": "co2_mass_lb_for_electricity_adjusted",
    "CH4": "ch4_mass_lb_for_electricity_adjusted",
    "N2O": "n2o_mass_lb_for_electricity_adjusted",
    "C2E": "co2e_mass_lb_for_electricity_adjusted",
}

# OGE column for each column of the unit sheet that holds the same quantity, from the
# annual totals of OGE's cleaned hourly CEMS data for units that report to CEMS, and of
# OGE's EIA-923 data allocated to generators for the others
UNIT_DATA_SOURCES = {
    "PSTATABB": "state",
    "PNAME": "plant_name_eia",
    "ORISPL": "plant_id_eia",
    "UNITID": "unit_id",
    # not a column of the sheet: used to count and list each subplant's units, and
    # dropped when the sheets are reindexed to their columns
    "SUBPID": "subplant_id",
    "CAPDFLAG": "capd_flag",
    "FUELU1": "energy_source_code",
    "HRSOP": "operating_hours",
    "HTIAN": "fuel_consumed_mmbtu",
    "HTIOZ": "fuel_consumed_mmbtu_ozone_season",
    "NOXAN": "nox_mass_lb",
    "NOXOZ": "nox_mass_lb_ozone_season",
    "SO2AN": "so2_mass_lb",
    "CO2AN": "co2_mass_lb",
    "HGAN": "hg_mass_lb",
    # unit attributes from the CAMPD facility file, as eGRID codes
    "PRMVR": "prime_mover_code",
    "UNTOPST": "operating_status",
    "PRGCODE": "program_code_epa",
    "BOTFIRTY": "firing_type",
    "SO2CTLDV": "so2_controls",
    "NOXCTLDV": "nox_controls",
    "HGCTLDV": "hg_controls_flag",
    "UNTYRONL": "operating_year",
    # tallest operating stack of the unit's boilers, from EIA-860
    "STACKHT": "stack_height_ft",
    # generators of the unit in OGE's subplant crosswalk
    "NUMGEN": "generator_count",
    # sources of the emissions, from the CEMS measurement codes, and of the heat input
    "HTIANSRC": "fuel_consumed_mmbtu_source",
    "HTIOZSRC": "fuel_consumed_mmbtu_ozone_season_source",
    "NOXANSRC": "nox_mass_lb_source",
    "NOXOZSRC": "nox_mass_lb_ozone_season_source",
    "SO2SRC": "so2_mass_lb_source",
    "CO2SRC": "co2_mass_lb_source",
    "HGSRC": "hg_mass_lb_source",
}
# columns of the unit sheet's data from EIA-923, whose sources are "EIA" where positive
EIA_UNIT_DATA_COLUMNS = [
    "fuel_consumed_mmbtu",
    "nox_mass_lb",
    "so2_mass_lb",
    "co2_mass_lb",
]
# column of the CEMS measurement codes of each emissions column in the cleaned CEMS
# data, which are the sources of the unit sheet's emissions
UNIT_MEASUREMENT_CODES = {
    "nox_mass_lb": "nox_mass_measurement_code",
    "nox_mass_lb_ozone_season": "nox_mass_measurement_code",
    "so2_mass_lb": "so2_mass_measurement_code",
    "co2_mass_lb": "co2_mass_measurement_code",
    "hg_mass_lb": "hg_mass_measurement_code",
}
# EIA-860 statuses of the stacks whose heights are used for each unit's stack height.
# As in eGRID, retired, cancelled, planned and out-of-service stacks are left out
OPERATING_STACK_STATUS_CODES = ["OP", "SB"]
# eGRID codes for the unit attributes in the CAMPD facility file, from eGRID's
# crosswalks. Operating statuses are EIA status codes
CAMPD_OPERATING_STATUS_CODES = {
    "Operating": "OP",
    "Retired": "RE",
    "Long-term Cold Storage": "OS",
    "Future": "P",
}
CAMPD_UNIT_TYPE_CODES = {
    "Arch-fired boiler": "ARCH",
    "Bubbling fluidized bed boiler": "FLUIDIZED",
    "Cell burner boiler": "CELL",
    "Cement Kiln": "KILN",
    "Circulating fluidized bed boiler": "FLUIDIZED",
    "Combined cycle": "CC",
    "Combustion turbine": "CT",
    "Cyclone boiler": "CYCLONE",
    "Dry bottom turbo-fired boiler": "TURBO",
    "Dry bottom vertically-fired boiler": "VERTICAL",
    "Dry bottom wall-fired boiler": "WALL",
    "Integrated gasification combined cycle": "IGC",
    "Internal combustion engine": "ENGINE",
    "Other boiler": "OTHER BOILER",
    "Other turbine": "OTHER TURBINE",
    "Pressurized fluidized bed boiler": "FLUIDIZED",
    "Process Heater": "PROCESS",
    "Stoker": "STOKER",
    "Tangentially-fired": "TANGENTIAL",
    "Wet bottom turbo-fired boiler": "TURBO",
    "Wet bottom vertically-fired boiler": "VERTICAL",
    "Wet bottom wall-fired boiler": "WALL",
}
# EIA prime mover of each CAMPD unit type, as eGRID assigns it. One correction: eGRID's
# code groups arch-fired boilers with combustion turbines (GT), which looks like an
# error since they are boilers, so they are steam turbines (ST) here like other boilers
CAMPD_UNIT_TYPE_PRIME_MOVERS = {
    "Arch-fired boiler": "ST",
    "Bubbling fluidized bed boiler": "ST",
    "Cell burner boiler": "ST",
    "Cement Kiln": "ST",
    "Circulating fluidized bed boiler": "ST",
    "Combined cycle": "CT",
    "Combustion turbine": "GT",
    "Cyclone boiler": "ST",
    "Dry bottom turbo-fired boiler": "ST",
    "Dry bottom vertically-fired boiler": "ST",
    "Dry bottom wall-fired boiler": "ST",
    "Integrated gasification combined cycle": "ST",
    "Internal combustion engine": "IC",
    "Other boiler": "ST",
    "Other turbine": "OT",
    "Pressurized fluidized bed boiler": "ST",
    "Process Heater": "ST",
    "Stoker": "ST",
    "Tangentially-fired": "ST",
    "Wet bottom turbo-fired boiler": "ST",
    "Wet bottom vertically-fired boiler": "ST",
    "Wet bottom wall-fired boiler": "ST",
}
CAMPD_SO2_CONTROL_CODES = {
    "Dry Lime FGD": "DL",
    "Dry Sorbent Injection": "DSI",
    "Dual Alkali": "DA",
    "Fluidized Bed Limestone Injection": "FBL",
    "Other": "O",
    "Sodium Based": "SB",
    "Wet Lime FGD": "WL",
    "Wet Limestone": "WLS",
}
CAMPD_NOX_CONTROL_CODES = {
    "Ammonia Injection": "NH3",
    "Combustion Modification/Fuel Reburning": "CM",
    "Dry Low NOx Burners": "LNB",
    "Low NOx Burner Technology (Dry Bottom only)": "LNB",
    "Low NOx Burner Technology w/ Closed-coupled OFA": "LNC1",
    "Low NOx Burner Technology w/ Separated OFA": "LNC2",
    "Low NOx Burner Technology w/ Closed-coupled/Separated OFA": "LNC3",
    "Low NOx Burner Technology w/ Overfire Air": "LNBO",
    "Low NOx Cell Burner": "LNCB",
    "Other": "O",
    "Overfire Air": "OFA",
    "Selective Catalytic Reduction": "SCR",
    "Selective Non-catalytic Reduction": "SNCR",
    "Steam Injection": "STM",
    "Water Injection": "H2O",
}
# CAMPD notes when a status, unit type or control started or ended in the year, e.g.
# "Water Injection (Retired Jun 01, 2024)"
CAMPD_DATE_NOTE = r"\s*\((Began|Ended|Retired|Started)[^)]*\)"

# OGE column for each column of the generator sheet that holds the same quantity, from
# the annual totals of OGE's EIA-923 data allocated to generators
GENERATOR_DATA_SOURCES = {
    "PSTATABB": "state",
    "PNAME": "plant_name_eia",
    "ORISPL": "plant_id_eia",
    "GENID": "generator_id",
    # not a column of the sheet: used to count and list each subplant's generators,
    # and dropped when the sheets are reindexed to their columns
    "SUBPID": "subplant_id",
    "PRMVR": "prime_mover_code",
    "GENNTAN": "net_generation_mwh",
    "GENNTOZ": "net_generation_mwh_ozone_season",
    "GENYRONL": "generator_operating_year",
    "GENYRRET": "generator_retirement_year",
    # generator attributes from EIA-860
    "GENSTAT": "operational_status_code",
    "FUELG1": "energy_source_code_1",
    "NAMEPCAP": "capacity_mw",
    "NUMBLR": "boiler_count",
    "GENERSRC": "net_generation_mwh_source",
}
# source of every generator's net generation, in eGRID's wording: OGE's generator data
# is EIA-923's generation and fuel data allocated to generators by PUDL, which uses
# EIA-923's generator data only to allocate it
GENERATOR_GENERATION_SOURCE = "Distributed from EIA-923 Generation and Fuel"
# source of the boiler-generator associations that eGRID counts boilers from: the
# associations that EIA-860 reports. PUDL's inferred associations can list other
# generators, such as a combined cycle unit's combustion turbines, as boilers
EIA860_BOILER_GENERATOR_SOURCE = "eia860_org"

# OGE column for each column of the plant sheet that holds the same quantity. Plant
# attributes come from OGE's plant attributes, or from EIA-860 when OGE does not have
# them. OGE masses are in lb, and are converted to the units of each eGRID column
PLANT_DATA_SOURCES = {
    "PSTATABB": "state",
    "PNAME": "plant_name_eia",
    "ORISPL": "plant_id_eia",
    "OPRNAME": "transmission_distribution_owner_name",
    "OPRCODE": "transmission_distribution_owner_id",
    "UTLSRVNM": "utility_name_eia",
    "UTLSRVID": "utility_id_eia",
    "SECTOR": "sector",
    "BANAME": "ba_name",
    "BACODE": "ba_code",
    "NERC": "nerc_region",
    "SUBRGN": "egrid_subregion",
    "SRNAME": "egrid_subregion_name",
    "FIPSST": "state_id_fips",
    "FIPSCNTY": "county_id_fips",
    "CNTYNAME": "county",
    "LAT": "latitude",
    "LON": "longitude",
    "PLPRMFL": "plant_primary_fuel",
    "ISORTO": "iso_rto",
    "PLFUELCT": "plant_fuel_category_code",
    "COALFLAG": "coal_flag",
    "PSFLAG": "pumped_storage_flag",
    "NAMEPCAP": "capacity_mw",
    "CAPFAC": "capacity_factor",
    "NBFACTOR": "nonbaseload_factor",
    "PLHTIAN": "combustion_fuel_consumed_for_electricity_mmbtu",
    "PLHTIOZ": "combustion_fuel_consumed_for_electricity_mmbtu_ozone_season",
    "PLHTIANT": "fuel_consumed_for_electricity_mmbtu",
    "PLHTIOZT": "fuel_consumed_for_electricity_mmbtu_ozone_season",
    "PLNGENAN": "net_generation_mwh",
    "PLNGENOZ": "net_generation_mwh_ozone_season",
    "PLNOXOZ": "nox_mass_lb_for_electricity_adjusted_ozone_season",
    "PLCO2EQA": "co2e_mass_lb_for_electricity_adjusted",
    # not an eGRID column: used for the ozone season combustion output rate
    f"PL{OZONE_COMBUSTION_GENERATION}": "net_generation_mwh_combustion_ozone_season",
    "PLNOXAN": "nox_mass_lb_for_electricity_adjusted",
    "PLSO2AN": "so2_mass_lb_for_electricity_adjusted",
    "PLCO2AN": "co2_mass_lb_for_electricity_adjusted",
    "PLCH4AN": "ch4_mass_lb_for_electricity_adjusted",
    "PLN2OAN": "n2o_mass_lb_for_electricity_adjusted",
    "PLHGAN": "hg_mass_lb_for_electricity",
    "UNNOX": "nox_mass_lb",
    "UNNOXOZ": "nox_mass_lb_ozone_season",
    "UNSO2": "so2_mass_lb",
    "UNCO2": "co2_mass_lb",
    "UNCH4": "ch4_mass_lb",
    "UNN2O": "n2o_mass_lb",
    "UNHG": "hg_mass_lb",
    "UNCO2E": "co2e_mass_lb",
    "UNHTI": "combustion_fuel_consumed_mmbtu",
    "UNHTIOZ": "combustion_fuel_consumed_mmbtu_ozone_season",
    "UNHTIT": "fuel_consumed_mmbtu",
    "UNHTIOZT": "fuel_consumed_mmbtu_ozone_season",
    # adjustment values: the biomass adjustment is OGE's unadjusted value minus its
    # biomass-adjusted value, and the CHP adjustment is the biomass-adjusted value
    # minus the biomass- and CHP-adjusted value
    "BIONOX": "nox_mass_lb_biomass_adjustment",
    "BIONOXOZ": "nox_mass_lb_biomass_adjustment_ozone_season",
    "BIOSO2": "so2_mass_lb_biomass_adjustment",
    "BIOCO2": "co2_mass_lb_biomass_adjustment",
    "BIOCH4": "ch4_mass_lb_biomass_adjustment",
    "BION2O": "n2o_mass_lb_biomass_adjustment",
    "BIOCO2E": "co2e_mass_lb_biomass_adjustment",
    "CHPCHTI": "combustion_fuel_consumed_mmbtu_chp_adjustment",
    "CHPCHTIOZ": "combustion_fuel_consumed_mmbtu_chp_adjustment_ozone_season",
    "CHPNOX": "nox_mass_lb_chp_adjustment",
    "CHPNOXOZ": "nox_mass_lb_chp_adjustment_ozone_season",
    "CHPSO2": "so2_mass_lb_chp_adjustment",
    "CHPCO2": "co2_mass_lb_chp_adjustment",
    "CHPCH4": "ch4_mass_lb_chp_adjustment",
    "CHPN2O": "n2o_mass_lb_chp_adjustment",
    "CHPCO2E": "co2e_mass_lb_chp_adjustment",
    "RMBMFLAG": "biomass_adjustment_flag",
    "CHPFLAG": "chp_adjustment_flag",
    "USETHRMO": "gross_thermal_output_for_heating_mmbtu",
    "PWRTOHT": "power_to_heat_ratio",
    "ELCALLOC": "electric_allocation_factor",
    # sources of the unadjusted values, from OGE's plant metadata
    "UNNOXSRC": "nox_mass_lb_source",
    "UNNOZSRC": "nox_mass_lb_ozone_season_source",
    "UNSO2SRC": "so2_mass_lb_source",
    "UNCO2SRC": "co2_mass_lb_source",
    "UNCH4SRC": "ch4_mass_lb_source",
    "UNN2OSRC": "n2o_mass_lb_source",
    "UNC2ESRC": "co2e_mass_lb_source",
    "UNHGSRC": "hg_mass_lb_source",
    "UNHTISRC": "fuel_consumed_mmbtu_source",
    "UNHOZSRC": "fuel_consumed_mmbtu_ozone_season_source",
} | {
    f"PL{code}": GENERATION_BY_FUEL_COLUMNS[group]
    for code, group in GENERATION_BY_FUEL_CODES.items()
}
# OGE column for each column of the subplant sheet, from OGE's annual subplant data
# and attributes. The data columns hold the same quantities as on the plant sheet
SUBPLANT_DATA_SOURCES = (
    {
        "PSTATABB": "state",
        "PNAME": "plant_name_eia",
        "ORISPL": "plant_id_eia",
        "SUBPID": "subplant_id",
        "PRMVR": "subplant_primary_prime_mover_code",
        "SPPRMFL": "subplant_primary_fuel",
        "SPFUELCT": "subplant_fuel_category_code",
        "SPGENSRC": "net_generation_mwh_source",
        # not an eGRID column: used for the ozone season combustion output rate
        f"SP{OZONE_COMBUSTION_GENERATION}": PLANT_DATA_SOURCES[
            f"PL{OZONE_COMBUSTION_GENERATION}"
        ],
    }
    | {
        code: PLANT_DATA_SOURCES[code]
        for code in [
            "COALFLAG",
            "CAPFAC",
            "NAMEPCAP",
            "RMBMFLAG",
            "CHPFLAG",
            "USETHRMO",
            "PWRTOHT",
            "ELCALLOC",
        ]
    }
    | {
        SUBPLANT_CODES[code]: column
        for code, column in PLANT_DATA_SOURCES.items()
        if code in SUBPLANT_CODES
    }
)
# columns of OGE's annual plant results that are plant attributes rather than sums of
# the plant's subplants
PLANT_RESULT_ATTRIBUTES = [
    "plant_name_eia",
    "ba_code",
    "state",
    "county",
    "capacity_mw",
    "capacity_factor",
    "nonbaseload_factor",
]
# Source of each subplant's annual net generation. It is "EIA" where it matches the
# subplant's EIA-923 net generation, within 0.1% or 1 MWh. Otherwise it is "EPA/CAPD;
# EIA" where EIA-923 data were used, i.e. in months from EIA-923 or months whose CEMS
# gross generation was converted to net generation with the subplant's or plant's own
# EIA-923 data, and "EPA/CAPD" where it only comes from CEMS gross generation and
# ratios that do not use the plant's EIA-923 data
NET_GENERATION_MATCH_FRACTION = 0.001
NET_GENERATION_MATCH_MWH = 1
CEMS_ONLY_NET_GENERATION_METHODS = [
    "5_annual_fleet_ratio",
    "6_default_eia_ratio",
    "7_assumed_gtn_ratio",
]
# eGRID plant sector of each EIA sector ID
EIA_SECTORS = {
    1: "Electric Utility",
    2: "IPP Non-CHP",
    3: "IPP CHP",
    4: "Commercial Non-CHP",
    5: "Commercial CHP",
    6: "Industrial Non-CHP",
    7: "Industrial CHP",
}
# eGRID's ISO/RTO of each OGE BA that is an ISO or RTO
BA_ISO_RTO = {
    "CISO": "CAISO",
    "ERCO": "ERCOT",
    "ISNE": "ISONE",
    "MISO": "MISO",
    "NYIS": "NYISO",
    "PJM": "PJM",
    "SWPP": "SPP",
}
# eGRID's name of each NERC region that EIA-860 reports for plants since 2005, including
# historical regions that were later merged or dissolved. The names of ECAR, MAAC, MAIN
# and MAPP are from the eGRID 1996-2000 Technical Support Document, and the others from
# eGRID's NERC region sheets. Alaska, Hawaii and Puerto Rico are not in a NERC region,
# so, as in eGRID, their plants' region is their state (since 2020 for Alaska and
# Hawaii, which were ASCC and HICC before)
NERC_REGION_NAMES = {
    "AK": "Alaska",
    "ASCC": "Alaska Systems Coordinating Council",  # dissolved 2019 -> AK
    "ECAR": "East Central Area Reliability Coordination Agreement",  # dissolved 2005 -> RF
    "ERCOT": "Electric Reliability Council of Texas",  # legacy name for TRE
    "FRCC": "Florida Reliability Coordinating Council",  # dissolved 2019 -> SERC
    "HI": "Hawaii",
    "HICC": "Hawaiian Islands Coordinating Council",  # dissolved 2019 -> HI
    "MAAC": "Mid-Atlantic Area Council",  # dissolved 2005 -> RF
    "MAIN": "Mid-America Interconnected Network",  # dissolved 2005
    "MAPP": "Mid-Continent Area Power Pool",  # dissolved 2004 -> MRO
    "MRO": "Midwest Reliability Organization",
    "NPCC": "Northeast Power Coordinating Council",
    "PR": "Puerto Rico",
    "RFC": "Reliability First Corporation",  # aka RF / "ReliabilityFirst"
    "SERC": "SERC Reliability Corporation",
    "SPP": "Southwest Power Pool",  # legacy
    "TRE": "Texas Regional Entity",
    "WECC": "Western Electricity Coordinating Council",
}
# plant static attribute that each regional sheet sums plants by, and the sheet's column
# that identifies the region. The U.S. sheet sums the plants with a BA code, including
# the "NA" code of plants without a BA, as OGE's national power sector results do, and
# has no identifying column
REGION_ATTRIBUTES = {
    "ST": ("state", "PSTATABB"),
    "BA": ("ba_code", "BACODE"),
    "SRL": ("egrid_subregion", "SUBRGN"),
    "NRL": ("nerc_region", "NERC"),
    "US": ("ba_code", None),
}
# column of the plant sheet that identifies each plant's region on each regional sheet
# other than the U.S., which has every plant
REGION_KEYS = {
    sheet: code for sheet, (_, code) in REGION_ATTRIBUTES.items() if code is not None
}
# eGRID's code for the plant primary fuel category (PLFUELCT) of each eGRID fuel
# category
PLANT_FUEL_CATEGORIES = {
    "coal": "COAL",
    "oil": "OIL",
    "gas": "GAS",
    "nuclear": "NUCLEAR",
    "hydro": "HYDRO",
    "biomass": "BIOMASS",
    "wind": "WIND",
    "solar": "SOLAR",
    "geothermal": "GEOTHERMAL",
    "other_fossil": "OFSL",
    "other": "OTHF",
}
# prime mover of pumped storage subplants
PUMPED_STORAGE_PRIME_MOVER = "PS"
# pollutants whose plant adjustment values are filled, as in OGE's column names
ADJUSTED_POLLUTANTS = ["nox", "so2", "co2", "ch4", "n2o", "co2e"]

# eGRID fuel group (or "total"), column and season of each data column of the state,
# BA, eGRID subregion, NERC region and U.S. sheets that holds the same quantity, keyed
# by the code without the sheet's prefix. A fuel group sums the subplants whose primary
# fuel is in its fuel categories in EGRID_FUEL_GROUPS, so that regional values describe
# fleets, and the ozone season sums May to September from the monthly data
REGION_DATA_SOURCES = {
    "HTIAN": ("combustion", "fuel_consumed_for_electricity_mmbtu", "annual"),
    "HTIOZ": ("combustion", "fuel_consumed_for_electricity_mmbtu", "ozone"),
    "HTIANT": ("total", "fuel_consumed_for_electricity_mmbtu", "annual"),
    "HTIOZT": ("total", "fuel_consumed_for_electricity_mmbtu", "ozone"),
    "NGENAN": ("total", "net_generation_mwh", "annual"),
    "NGENOZ": ("total", "net_generation_mwh", "ozone"),
    "NOXAN": ("total", "nox_mass_lb_for_electricity_adjusted", "annual"),
    "NOXOZ": ("total", "nox_mass_lb_for_electricity_adjusted", "ozone"),
    "SO2AN": ("total", "so2_mass_lb_for_electricity_adjusted", "annual"),
    "CO2AN": ("total", "co2_mass_lb_for_electricity_adjusted", "annual"),
    "CH4AN": ("total", "ch4_mass_lb_for_electricity_adjusted", "annual"),
    "N2OAN": ("total", "n2o_mass_lb_for_electricity_adjusted", "annual"),
    "CO2EQA": ("total", "co2e_mass_lb_for_electricity_adjusted", "annual"),
    # not an eGRID column: used for the ozone season combustion output rate
    OZONE_COMBUSTION_GENERATION: ("combustion", "net_generation_mwh", "ozone"),
} | {
    code: (group, "net_generation_mwh", "annual")
    for code, group in GENERATION_BY_FUEL_CODES.items()
}

# name of each grid gross loss region on the grid gross loss sheet, in the sheet's
# order: the interconnections of the contiguous U.S., Alaska's and Hawaii's grids, and
# the U.S.
GRID_GROSS_LOSS_REGION_NAMES = {
    "eastern": "Eastern",
    "western": "Western",
    "ercot": "ERCOT",
    "alaska_railbelt": "Alaska Railbelt",
    "southeast_alaska_power_agency": "Southeast Alaska Power Agency",
    "alaska_juneau": "Alaska Juneau",
    "alaska_isolated": "Alaska isolated grids",
    "oahu": "Oahu",
    "maui": "Maui",
    "hawaii_island": "Hawaii Island",
    "kauai": "Kauai",
    NATIONAL_REGION: "U.S.",
}


########################################################################################
# Entry points
########################################################################################


def write_egrid_files(year: int, path_prefix: str, skip_outputs: bool = False):
    """Writes OGE's annual results in the layout of the eGRID data file, in U.S. units
    and in metric units, to the results/{path_prefix}eGRID/ folder.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the results folder of the year, e.g. "2024/".
        skip_outputs (bool, optional): if True, the files are not written. Defaults to
            False.
    """
    if skip_outputs:
        return
    tables = build_egrid_tables(year, path_prefix)
    metric_tables = {
        sheet: convert_to_metric(table, sheet, year) for sheet, table in tables.items()
    }
    os.makedirs(results_folder(f"{path_prefix}eGRID"), exist_ok=True)
    write_egrid_workbook(
        tables,
        year,
        results_folder(f"{path_prefix}eGRID/oge_egrid{year}_data.xlsx"),
        metric=False,
    )
    write_egrid_workbook(
        metric_tables,
        year,
        results_folder(f"{path_prefix}eGRID/oge_egrid{year}_data_metric.xlsx"),
        metric=True,
    )


def build_egrid_tables(year: int, path_prefix: str) -> dict[str, pd.DataFrame]:
    """Builds each sheet of the eGRID data file in U.S. units from OGE's annual results
    and intermediate outputs.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the results folder of the year, e.g. "2024/".

    Returns:
        dict[str, pd.DataFrame]: table of each sheet, keyed by its name in
            `EGRID_SHEETS`, with the columns of `get_egrid_columns()`.
    """
    # the subplant and plant sheets are both built from the subplant values, which
    # are loaded once
    subplants = load_subplant_values(year, path_prefix)
    tables = {
        "UNT": build_unit_table(year, path_prefix),
        "GEN": build_generator_table(year, path_prefix),
        "SUBP": build_subplant_table(year, path_prefix, subplants),
        "PLNT": build_plant_table(year, path_prefix, subplants),
    }
    for sheet in REGION_ATTRIBUTES:
        tables[sheet] = build_region_table(year, path_prefix, sheet)
    tables["GGL"] = build_grid_gross_loss_table(year, path_prefix)
    tables = add_regional_capacity(tables)
    tables = add_regional_nonbaseload_values(tables, year)
    tables = add_unit_and_generator_counts(tables)
    return {
        sheet: tables.get(sheet, pd.DataFrame()).reindex(
            columns=[code for code, _, _ in get_egrid_columns(sheet, year)]
        )
        for sheet in EGRID_SHEETS
    }


########################################################################################
# Unit sheet
########################################################################################


def build_unit_table(year: int, path_prefix: str) -> pd.DataFrame:
    """This is the coordinating function for building the unit sheet of the eGRID data
    file, from OGE's cleaned hourly CEMS data and OGE's EIA-923 data allocated to
    generators.

    As in eGRID, the sheet has the units that report to EPA's Clean Air Markets Division
    (CAMPD), with their annual CEMS data (see `load_cems_units`), and the units that
    don't, with their annual EIA-923 data (see `load_eia_units`). A generator is a
    unit of its own unless it is in a subplant with CAMPD units, whose data are on the
    CAMPD units' rows. Unlike eGRID, this includes the combustion generators of plants
    with CAMPD units that are not linked to those units, whose fuel and emissions
    eGRID leaves out of its unit and plant sheets.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the outputs and results folders of the year, e.g.
            "2024/".

    Returns:
        pd.DataFrame: one row for each CAMPD unit and each other generator, in U.S.
            units, with the columns of `UNIT_DATA_SOURCES`, the sequence number and
            the year.
    """
    cems_units = load_cems_units(year, path_prefix)
    # generators in subplants with CAMPD units are represented by those units
    campd_subplants = cems_units[["plant_id_eia", "subplant_id"]].dropna()
    campd_subplants = campd_subplants.drop_duplicates().assign(has_campd_units=True)
    eia_units = load_eia_units(year, path_prefix).merge(
        campd_subplants, on=["plant_id_eia", "subplant_id"], how="left", validate="m:1"
    )
    eia_units = eia_units[eia_units["has_campd_units"].isna()].drop(
        columns="has_campd_units"
    )
    units = pd.concat([cems_units, eia_units], ignore_index=True)
    units = units.merge(load_plant_names(path_prefix), on="plant_id_eia", how="left")
    table = build_sheet_rows(
        units,
        UNIT_DATA_SOURCES,
        year,
        "SEQUNT",
        ["state", "plant_name_eia", "plant_id_eia", "unit_id"],
    )
    return convert_mass_to_tons(table, "UNT", year)


def load_cems_units(year: int, path_prefix: str) -> pd.DataFrame:
    """Sums OGE's cleaned hourly CEMS data to each CEMS unit's annual and ozone season
    totals, with the unit's attributes in the CAMPD facility file.

    The sources of the emissions are the CEMS measurement codes of each unit, e.g.
    "Measured; Substitute", listed from the code covering the most emissions to the
    least. Hg is the sum of the hours with Hg data, as in eGRID, and is blank for units
    that do not report Hg. Stack heights come from EIA-860 (see
    `load_unit_stack_heights`).

    Args:
        year (int): data year.
        path_prefix (str): prefix of the outputs folder of the year, e.g. "2024/".

    Returns:
        pd.DataFrame: one row for each CEMS unit, in lb, with the OGE columns of
            `UNIT_DATA_SOURCES` except the plant's state and name.
    """
    keys = ["plant_id_eia", "emissions_unit_id_epa"]
    data_columns = [
        "fuel_consumed_mmbtu",
        "nox_mass_lb",
        "so2_mass_lb",
        "co2_mass_lb",
        "hg_mass_lb",
    ]
    cems = pd.read_csv(
        outputs_folder(f"{path_prefix}cems_cleaned_{year}.csv.zip"),
        usecols=keys
        + data_columns
        + list(UNIT_MEASUREMENT_CODES.values())
        + [
            "subplant_id",
            "energy_source_code",
            "operating_time_hours",
            "report_date",
        ],
        dtype={"emissions_unit_id_epa": "str", "energy_source_code": "str"}
        | {code_column: "str" for code_column in UNIT_MEASUREMENT_CODES.values()},
        parse_dates=["report_date"],
    )
    # ozone season NOx, used to list the measurement codes of the ozone season
    cems["nox_mass_lb_ozone_season"] = cems["nox_mass_lb"].where(
        cems["report_date"].dt.month.isin(OZONE_SEASON_MONTHS)
    )
    # hours in which a unit did not operate have no heat input or NOx, so their blanks
    # are zeros in the ozone season totals, which are otherwise blank when unknown
    seasonal_columns = ["fuel_consumed_mmbtu", "nox_mass_lb"]
    seasonal_data = cems.copy()[
        keys + ["report_date", "operating_time_hours"] + seasonal_columns
    ]
    not_operating = seasonal_data["operating_time_hours"] == 0
    seasonal_data.loc[not_operating, seasonal_columns] = seasonal_data.loc[
        not_operating, seasonal_columns
    ].fillna(0)
    units = (
        cems.groupby(keys)
        .agg(
            subplant_id=("subplant_id", "first"),
            energy_source_code=("energy_source_code", "first"),
            # eGRID counts the hours in which the unit operated, as CAMPD does
            operating_hours=("operating_time_hours", lambda hours: (hours > 0).sum()),
            **{
                column: (column, lambda values: values.sum(min_count=1))
                for column in data_columns
            },
        )
        .reset_index()
        .merge(
            sum_ozone_season_values(seasonal_data, keys, seasonal_columns),
            on=keys,
            how="left",
            validate="1:1",
        )
    )
    # a unit that did not operate in any hour of the year had no heat input or
    # emissions, so its blank annual totals are zeros, as its ozone season totals are.
    # Hg stays blank, since it is blank for units that do not report Hg
    idle = units["operating_hours"] == 0
    idle_columns = [column for column in data_columns if column != "hg_mass_lb"]
    units.loc[idle, idle_columns] = units.loc[idle, idle_columns].fillna(0)
    # the sources of each unit's heat input and emissions. Heat input from CEMS has no
    # measurement code, so its source is CEMS
    for column in ["fuel_consumed_mmbtu", "fuel_consumed_mmbtu_ozone_season"]:
        units[f"{column}_source"] = label_positive_values(
            units[column], DATA_SOURCE_LABELS["CEMS"]
        )
    for mass, code_column in UNIT_MEASUREMENT_CODES.items():
        units = units.merge(
            list_measurement_codes(cems, keys, mass, code_column), on=keys, how="left"
        )
    units = (
        units.merge(load_campd_unit_attributes(year), on=keys, how="left")
        .merge(count_unit_generators(path_prefix, year), on=keys, how="left")
        .merge(load_unit_stack_heights(year), on=keys, how="left", validate="1:1")
    )
    # every unit in OGE's CEMS data reports to EPA's Clean Air Markets Division
    units["capd_flag"] = "Yes"
    units["subplant_id"] = units["subplant_id"].astype("Int64")
    return units.rename(columns={"emissions_unit_id_epa": "unit_id"})


def load_eia_units(year: int, path_prefix: str) -> pd.DataFrame:
    """Sums OGE's EIA-923 data allocated to generators to each generator's annual and
    ozone season totals, with the generator's attributes in EIA-860.

    Each generator is a unit with the generator's ID, as eGRID does for generators
    without an EIA-923 boiler. The sources of the heat input and emissions are "EIA"
    where they are positive.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the outputs folder of the year, e.g. "2024/".

    Returns:
        pd.DataFrame: one row for each generator in OGE's allocated EIA-923 data, in
            lb, with the OGE columns of `UNIT_DATA_SOURCES` that EIA-923 and EIA-860
            have, except the plant's state and name.
    """
    keys = ["plant_id_eia", "generator_id"]
    allocated = pd.read_csv(
        outputs_folder(f"{path_prefix}eia923_allocated_{year}.csv.zip"),
        usecols=keys
        + EIA_UNIT_DATA_COLUMNS
        + ["report_date", "subplant_id", "prime_mover_code"],
        dtype={"generator_id": "str"},
        parse_dates=["report_date"],
    )
    dates = load_generator_dates(path_prefix, year)
    # months before a generator started operating or after it retired have no heat
    # input or NOx, so their blanks are zeros in the ozone season totals, which are
    # otherwise blank when unknown
    seasonal_columns = ["fuel_consumed_mmbtu", "nox_mass_lb"]
    seasonal_data = fill_zeros_when_not_operating(
        allocated.merge(dates, on=keys, how="left", validate="m:1"),
        seasonal_columns,
    )
    units = (
        allocated.groupby(keys)
        .agg(
            subplant_id=("subplant_id", "first"),
            prime_mover_code=("prime_mover_code", "first"),
            **{
                column: (column, lambda values: values.sum(min_count=1))
                for column in EIA_UNIT_DATA_COLUMNS
            },
        )
        .reset_index()
        .merge(
            sum_ozone_season_values(seasonal_data, keys, seasonal_columns),
            on=keys,
            how="left",
            validate="1:1",
        )
    )
    for column in EIA_UNIT_DATA_COLUMNS + [
        "fuel_consumed_mmbtu_ozone_season",
        "nox_mass_lb_ozone_season",
    ]:
        units[f"{column}_source"] = label_positive_values(
            units[column], DATA_SOURCE_LABELS["EIA"]
        )
    units = units.merge(
        dates[keys + ["generator_operating_year"]],
        on=keys,
        how="left",
        validate="1:1",
    ).merge(load_eia860_generator_attributes(year), on=keys, how="left", validate="1:1")
    units = units.rename(
        columns={
            "generator_id": "unit_id",
            "operational_status_code": "operating_status",
            "generator_operating_year": "operating_year",
        }
    )
    # the unit's fuel is the generator's primary fuel in EIA-860, and each unit is one
    # generator
    units["energy_source_code"] = units["energy_source_code_1"]
    units["generator_count"] = 1
    units["subplant_id"] = units["subplant_id"].astype("Int64")
    return units.drop(columns=["energy_source_code_1", "capacity_mw"])


def label_positive_values(values: pd.Series, label: str) -> pd.Series:
    """Labels the positive values of a column with their source, e.g. "EIA", leaving
    the other values blank.

    Args:
        values (pd.Series): values whose source is labeled.
        label (str): source of the positive values.

    Returns:
        pd.Series: the label where the value is positive, otherwise blank.
    """
    return values.gt(0).map({True: label}).astype("object")


def list_measurement_codes(
    cems: pd.DataFrame, keys: list[str], mass: str, code_column: str
) -> pd.DataFrame:
    """Lists the CEMS measurement codes of each unit's emissions of a pollutant, from
    the code covering the most emissions to the least, e.g. "Measured; Substitute".

    Args:
        cems (pd.DataFrame): hourly CEMS data with the keys, mass and code columns.
        keys (list[str]): columns identifying each unit.
        mass (str): emissions column.
        code_column (str): column of the measurement codes of the emissions.

    Returns:
        pd.DataFrame: the keys and the codes, in a column named after the mass column
            with "_source". Units without positive emissions are left out.
    """
    return (
        cems.loc[cems[mass] > 0]
        .groupby(keys + [code_column], observed=True)[mass]
        .sum()
        .reset_index()
        .sort_values(mass, ascending=False)
        .groupby(keys)[code_column]
        .agg(lambda codes: "; ".join(codes.astype(str)))
        .rename(f"{mass}_source")
        .reset_index()
    )


def count_unit_generators(path_prefix: str, year: int) -> pd.DataFrame:
    """Counts the generators of each CEMS unit in OGE's subplant crosswalk.

    Args:
        path_prefix (str): prefix of the outputs folder of the year, e.g. "2024/".
        year (int): data year.

    Returns:
        pd.DataFrame: plant_id_eia, emissions_unit_id_epa and generator_count.
    """
    keys = ["plant_id_eia", "emissions_unit_id_epa"]
    crosswalk = pd.read_csv(
        outputs_folder(f"{path_prefix}subplant_crosswalk_{year}.csv.zip"),
        usecols=keys + ["generator_id"],
        dtype={"emissions_unit_id_epa": "str", "generator_id": "str"},
    ).dropna()
    return (
        crosswalk.groupby(keys)["generator_id"]
        .nunique()
        .rename("generator_count")
        .reset_index()
    )


def load_campd_unit_attributes(year: int) -> pd.DataFrame:
    """Loads the attributes of each unit in the CAMPD facility file, translated to
    eGRID's codes.

    Args:
        year (int): data year.

    Returns:
        pd.DataFrame: plant_id_eia, emissions_unit_id_epa, prime mover, operating
            status, program codes, firing type, SO2 and NOx control codes, Hg control flag and year of
            commercial operation of each unit.
    """
    facility = load_campd_facility(year).drop_duplicates(
        subset=["plant_id_eia", "emissions_unit_id_epa"]
    )
    return pd.DataFrame(
        {
            "plant_id_eia": facility["plant_id_eia"],
            "emissions_unit_id_epa": facility["emissions_unit_id_epa"],
            "prime_mover_code": facility["unit_type_epa"].map(
                CAMPD_UNIT_TYPE_PRIME_MOVERS
            ),
            "operating_status": translate_campd_values(
                facility["operating_status_epa"], CAMPD_OPERATING_STATUS_CODES
            ),
            "program_code_epa": facility["program_code_epa"],
            "firing_type": translate_campd_values(
                facility["unit_type_epa"], CAMPD_UNIT_TYPE_CODES
            ),
            "so2_controls": translate_campd_values(
                facility["so2_controls_epa"], CAMPD_SO2_CONTROL_CODES
            ),
            "nox_controls": translate_campd_values(
                facility["nox_controls_epa"], CAMPD_NOX_CONTROL_CODES
            ),
            "hg_controls_flag": facility["hg_controls_epa"]
            .notna()
            .map({True: "Yes", False: pd.NA}),
            "operating_year": facility["commercial_operation_date_epa"].dt.year.astype(
                "Int64"
            ),
        }
    )


def translate_campd_values(values: pd.Series, codes: dict[str, str]) -> pd.Series:
    """Translates CAMPD descriptions to eGRID codes.

    CAMPD lists several values separated by "|" and notes when each started or ended
    in parentheses, e.g. "Water Injection (Retired Jun 01, 2024)|Selective Catalytic
    Reduction". Each value is translated, and the codes are joined by commas as in
    eGRID, e.g. "H2O,SCR". Values without a code are kept as they are.

    Args:
        values (pd.Series): CAMPD descriptions.
        codes (dict[str, str]): eGRID code of each CAMPD description.

    Returns:
        pd.Series: eGRID codes, blank where the description is blank.
    """
    return values.str.split("|").map(
        lambda descriptions: ",".join(
            codes.get(description, description)
            for description in (
                re.sub(CAMPD_DATE_NOTE, "", description).strip()
                for description in descriptions
            )
        ),
        na_action="ignore",
    )


def load_unit_stack_heights(year: int) -> pd.DataFrame:
    """Finds the stack height of each CEMS unit from the stacks and flues of its EIA-860
    boilers.

    Only operating and standby stacks are used, leaving out retired, cancelled, planned
    and out-of-service stacks, as eGRID does. Each boiler's height is the height of its
    tallest stack, as in eGRID, so a boiler with a main and a bypass stack counts as
    the taller of the two. Each unit's stack height comes from:

    1. the height of the boiler whose ID is the unit's ID, as in eGRID.
    2. the heights of the boilers of the unit's generators, from OGE's subplant
       crosswalk and the EIA-860 boiler-generator associations, if those boilers all
       have the same height. This fills units whose IDs are not boiler IDs, such as
       combustion turbines exhausting through a heat recovery steam generator (HRSG).
       For combined cycles, these associations link each turbine to every boiler of
       the block, not only its own HRSG, so units whose boilers have different heights
       are left blank rather than given another turbine's stack.

    Stack heights are blank before 2013, when the raw EIA-860 does not report them in
    this layout.

    Args:
        year (int): data year.

    Returns:
        pd.DataFrame: plant_id_eia, emissions_unit_id_epa and stack_height_ft of each
            unit that has an operating stack with a reported height.
    """
    keys = ["plant_id_eia", "emissions_unit_id_epa"]
    stacks = load_raw_eia860_stack_heights(year)
    stacks = stacks.loc[
        stacks["operational_status_code"].isin(OPERATING_STACK_STATUS_CODES),
        ["plant_id_eia", "stack_flue_id_eia", "stack_height_ft"],
    ]
    # the stacks of each boiler. Stacks shared by several boilers are listed for each
    boiler_stacks = load_pudl_table(
        "core_eia860__assn_boiler_stack_flue",
        year,
        columns=["plant_id_eia", "boiler_id", "stack_flue_id_eia"],
    )
    boiler_stacks = boiler_stacks.merge(
        stacks,
        on=["plant_id_eia", "stack_flue_id_eia"],
        how="inner",
        validate="m:1",
    )
    # each boiler's height is that of its tallest stack, as in eGRID
    boiler_heights = (
        boiler_stacks.groupby(["plant_id_eia", "boiler_id"], dropna=False)[
            "stack_height_ft"
        ]
        .max()
        .reset_index()
    )
    # 1. the boiler with the unit's ID
    heights_by_id = boiler_heights.rename(
        columns={"boiler_id": "emissions_unit_id_epa"}
    )
    # 2. the boilers of the unit's generators
    unit_boilers = load_unit_to_boiler_associations(year)
    unit_boilers = unit_boilers.dropna(subset=keys + ["boiler_id"]).drop_duplicates()
    unit_boilers = unit_boilers.merge(
        boiler_heights, on=["plant_id_eia", "boiler_id"], how="inner", validate="m:1"
    )
    # a combined cycle turbine is linked to every boiler of its block, so only use the
    # boilers' heights where they all agree
    heights_by_generator = (
        unit_boilers.groupby(keys, dropna=False)["stack_height_ft"]
        .agg(["min", "max"])
        .reset_index()
    )
    heights_by_generator = heights_by_generator.loc[
        heights_by_generator["min"] == heights_by_generator["max"], keys + ["max"]
    ].rename(columns={"max": "stack_height_ft"})
    heights = heights_by_id.merge(
        heights_by_generator,
        on=keys,
        how="outer",
        suffixes=("", "_from_generators"),
        validate="1:1",
    )
    heights["stack_height_ft"] = heights["stack_height_ft"].fillna(
        heights["stack_height_ft_from_generators"]
    )
    return heights[keys + ["stack_height_ft"]]


########################################################################################
# Generator sheet
########################################################################################


def build_generator_table(year: int, path_prefix: str) -> pd.DataFrame:
    """Builds the generator sheet of the eGRID data file from OGE's EIA-923 data
    allocated to generators and the generator attributes in EIA-860.

    The source of each generator's net generation is EIA-923's generation and fuel
    data, which PUDL allocates to generators, and is blank where the generator has no
    net generation. The number of associated boilers counts the boilers associated
    with the generator in EIA-860, and is blank for generators without any, as in
    eGRID.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the outputs and results folders of the year, e.g.
            "2024/".

    Returns:
        pd.DataFrame: one row for each generator in OGE's allocated EIA-923 data, with
            the columns of `GENERATOR_DATA_SOURCES`, the sequence number and the year.
    """
    keys = ["plant_id_eia", "generator_id"]
    allocated = pd.read_csv(
        outputs_folder(f"{path_prefix}eia923_allocated_{year}.csv.zip"),
        usecols=keys
        + ["subplant_id", "prime_mover_code", "net_generation_mwh", "report_date"],
        dtype={"generator_id": "str"},
        parse_dates=["report_date"],
    )
    dates = load_generator_dates(path_prefix, year)
    # months before a generator started operating or after it retired have no
    # generation, so their blanks are zeros in the ozone season totals, which are
    # otherwise blank when unknown
    seasonal_data = fill_zeros_when_not_operating(
        allocated.merge(dates, on=keys, how="left", validate="m:1"),
        ["net_generation_mwh"],
    )
    generators = (
        allocated.groupby(keys)
        .agg(
            subplant_id=("subplant_id", "first"),
            prime_mover_code=("prime_mover_code", "first"),
            net_generation_mwh=(
                "net_generation_mwh",
                lambda values: values.sum(min_count=1),
            ),
        )
        .reset_index()
        .merge(
            sum_ozone_season_values(seasonal_data, keys, ["net_generation_mwh"]),
            on=keys,
            how="left",
            validate="1:1",
        )
    )
    generators["subplant_id"] = generators["subplant_id"].astype("Int64")
    generators = generators.merge(
        dates[keys + ["generator_operating_year", "generator_retirement_year"]],
        on=keys,
        how="left",
    ).merge(load_plant_names(path_prefix), on="plant_id_eia", how="left")
    generators = generators.merge(
        load_eia860_generator_attributes(year), on=keys, how="left"
    )
    generators = generators.merge(
        count_generator_boilers(year), on=keys, how="left", validate="1:1"
    )
    generators["net_generation_mwh_source"] = GENERATOR_GENERATION_SOURCE
    generators["net_generation_mwh_source"] = generators[
        "net_generation_mwh_source"
    ].where(generators["net_generation_mwh"].notna())
    table = build_sheet_rows(
        generators,
        GENERATOR_DATA_SOURCES,
        year,
        "SEQGEN",
        ["state", "plant_name_eia", *keys],
    )
    table["CFACT"] = calculate_capacity_factor(
        table["GENNTAN"], table["NAMEPCAP"], year
    )
    return table


def count_generator_boilers(year: int) -> pd.DataFrame:
    """Counts the boilers associated with each generator in EIA-860's boiler-generator
    associations, as eGRID does.

    PUDL's association table adds associations that PUDL infers, and boilers that
    EIA-860 doesn't report, such as a combined cycle unit's combustion turbines listed
    as boilers of its steam turbine. Both are left out: the associations by their
    source, and the boilers because they have no status in EIA-860's boiler data.

    Args:
        year (int): data year.

    Returns:
        pd.DataFrame: plant_id_eia, generator_id and boiler_count of each generator
            with associated boilers.
    """
    keys = ["plant_id_eia", "generator_id"]
    associations = load_pudl_table(
        "core_eia860__assn_boiler_generator",
        year=year,
        columns=keys + ["boiler_id", "bga_source"],
    )
    associations = associations[
        associations["bga_source"] == EIA860_BOILER_GENERATOR_SOURCE
    ]
    boilers = load_pudl_table(
        "core_eia860__scd_boilers",
        year=year,
        columns=["plant_id_eia", "boiler_id", "boiler_status"],
    )
    boilers = boilers.loc[
        boilers["boiler_status"].notna(), ["plant_id_eia", "boiler_id"]
    ].drop_duplicates()
    associations = associations.merge(
        boilers, on=["plant_id_eia", "boiler_id"], how="inner", validate="m:1"
    )
    counts = (
        associations.groupby(keys, dropna=False)["boiler_id"]
        .nunique()
        .rename("boiler_count")
        .reset_index()
    )
    counts["boiler_count"] = counts["boiler_count"].astype("Int64")
    return counts


def load_generator_dates(path_prefix: str, year: int) -> pd.DataFrame:
    """Loads the dates and years that each generator started operating and retired,
    from OGE's subplant crosswalk.

    Args:
        path_prefix (str): prefix of the outputs folder of the year, e.g. "2024/".
        year (int): data year.

    Returns:
        pd.DataFrame: plant_id_eia, generator_id, generator_operating_date,
            generator_retirement_date, generator_operating_year and
            generator_retirement_year of each generator in the crosswalk.
    """
    keys = ["plant_id_eia", "generator_id"]
    dates = pd.read_csv(
        outputs_folder(f"{path_prefix}subplant_crosswalk_{year}.csv.zip"),
        usecols=keys + ["generator_operating_date", "generator_retirement_date"],
        dtype={"generator_id": "str"},
        parse_dates=["generator_operating_date", "generator_retirement_date"],
    ).drop_duplicates(subset=keys)
    dates["generator_operating_year"] = dates[
        "generator_operating_date"
    ].dt.year.astype("Int64")
    dates["generator_retirement_year"] = dates[
        "generator_retirement_date"
    ].dt.year.astype("Int64")
    return dates


def load_eia860_generator_attributes(year: int) -> pd.DataFrame:
    """Loads the status, primary fuel and nameplate capacity of each generator in
    EIA-860.

    Args:
        year (int): data year.

    Returns:
        pd.DataFrame: plant_id_eia, generator_id, operational_status_code (in upper
            case, as in eGRID), energy_source_code_1 and capacity_mw.
    """
    generators = load_pudl_table(
        "core_eia860__scd_generators",
        year=year,
        columns=[
            "plant_id_eia",
            "generator_id",
            "operational_status_code",
            "energy_source_code_1",
            "capacity_mw",
        ],
    )
    generators["operational_status_code"] = generators[
        "operational_status_code"
    ].str.upper()
    return generators


########################################################################################
# Subplant sheet
########################################################################################


def build_subplant_table(
    year: int, path_prefix: str, subplants: pd.DataFrame | None = None
) -> pd.DataFrame:
    """Builds the subplant sheet, which is not in eGRID's data file, from OGE's annual
    subplant data and attributes, with the same data columns as the plant sheet.

    Subplants are the smallest groups of a plant's units and generators whose CEMS and
    EIA data OGE can match without allocating them. The sheet has the subplants in
    OGE's results: subplants that did not operate in the year, and whose units and
    generators are on the unit and generator sheets with zero or blank data, have no
    row. The plant sheet is summed from the same values (see `build_plant_table`).

    Args:
        year (int): data year.
        path_prefix (str): prefix of the outputs and results folders of the year, e.g.
            "2024/".
        subplants (pd.DataFrame | None, optional): the values of
            `load_subplant_values`, which are loaded if not given. Defaults to None.

    Returns:
        pd.DataFrame: one row for each subplant in OGE's results, in U.S. units, with
            the columns of `SUBPLANT_DATA_SOURCES` and the sequence number and year.
    """
    if subplants is None:
        subplants = load_subplant_values(year, path_prefix)
    subplants = add_adjustment_values(subplants)
    subplants = add_chp_values(subplants)
    table = build_sheet_rows(
        subplants,
        SUBPLANT_DATA_SOURCES,
        year,
        "SEQSUBP",
        ["state", "plant_name_eia", "plant_id_eia", "subplant_id"],
    )
    for source_code, value_code in PLANT_SOURCE_VALUES.items():
        table[source_code] = table[source_code].where(table[value_code].notna())
    table = convert_mass_to_tons(table, "SUBP", year)
    table = add_emission_rates_and_resource_mix(table, "SUBP", year)
    return add_heat_rate(table, "SUBP")


def load_subplant_values(year: int, path_prefix: str) -> pd.DataFrame:
    """This is the coordinating function for loading the values of each subplant that
    the subplant and plant sheets are built from: OGE's annual subplant data and
    attributes, the generation by fuel, combustion heat input, ozone season totals and
    data sources of OGE's monthly subplant data, coal flags, thermal output and the
    source of the net generation.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the outputs and results folders of the year, e.g.
            "2024/".

    Returns:
        pd.DataFrame: one row for each subplant in OGE's results, in lb, with the
            columns that `add_adjustment_values` and `add_chp_values` need.
    """
    keys = ["plant_id_eia", "subplant_id"]
    subplant_data = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/annual/us_units/subplant_data.csv")
    )
    attributes = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/subplant_attributes.csv"),
        usecols=keys
        + [
            "subplant_primary_fuel",
            "subplant_primary_prime_mover_code",
            "capacity_mw",
        ],
    )
    # eGRID's fuel category of each subplant's primary fuel
    attributes = assign_fuel_category_to_esc(
        attributes,
        fuel_category_names=[EGRID_FUEL_CATEGORY],
        esc_column="subplant_primary_fuel",
    )
    attributes["subplant_fuel_category_code"] = attributes[EGRID_FUEL_CATEGORY].map(
        PLANT_FUEL_CATEGORIES
    )
    subplants = subplant_data.merge(attributes, on=keys, how="left", validate="1:1")
    subplants = subplants.merge(
        load_plant_names(path_prefix), on="plant_id_eia", how="left", validate="m:1"
    )
    subplants = subplants.merge(
        load_totals_from_subplant_months(path_prefix, year, keys),
        on=keys,
        how="left",
        validate="1:1",
    )
    subplants = subplants.merge(
        load_coal_flags(path_prefix, year, keys), on=keys, how="left", validate="1:1"
    )
    subplants = subplants.merge(
        load_thermal_output(path_prefix, year, keys),
        on=keys,
        how="left",
        validate="1:1",
    )
    subplants = subplants.merge(
        load_net_generation_sources(path_prefix, year, subplant_data),
        on=keys,
        how="left",
        validate="1:1",
    )
    subplants["capacity_factor"] = calculate_capacity_factor(
        subplants["net_generation_mwh"], subplants["capacity_mw"], year
    )
    return subplants


def load_net_generation_sources(
    path_prefix: str, year: int, subplant_data: pd.DataFrame
) -> pd.DataFrame:
    """Labels the source of each subplant's annual net generation, in eGRID's wording:
    "EIA" where it matches the subplant's EIA-923 net generation, "EPA/CAPD; EIA"
    where it does not but EIA-923 data were used, and "EPA/CAPD" where it only comes
    from CEMS gross generation (see `NET_GENERATION_MATCH_FRACTION`).

    EIA-923 data are used in months whose data come from EIA-923, and in CEMS months
    whose gross generation was converted to net generation with the subplant's or
    plant's own EIA-923 data, i.e. any gross-to-net method other than
    `CEMS_ONLY_NET_GENERATION_METHODS`. A subplant whose net generation matches
    EIA-923 is labeled "EIA" only if EIA-923 data were used, so that a subplant
    without EIA-923 data does not match by having none.

    Args:
        path_prefix (str): prefix of the outputs and results folders of the year, e.g.
            "2024/".
        year (int): data year.
        subplant_data (pd.DataFrame): OGE's annual subplant data, with plant_id_eia,
            subplant_id and net_generation_mwh.

    Returns:
        pd.DataFrame: plant_id_eia, subplant_id and net_generation_mwh_source of each
            subplant, blank where its net generation is blank.
    """
    keys = ["plant_id_eia", "subplant_id"]
    eia923 = (
        pd.read_csv(
            outputs_folder(f"{path_prefix}subplant_eia923_{year}.csv.zip"),
            usecols=keys + ["net_generation_mwh"],
        )
        .groupby(keys, dropna=False)["net_generation_mwh"]
        .sum(min_count=1)
        .rename("eia923_net_generation_mwh")
        .reset_index()
    )
    metadata = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/plant_metadata.csv"),
        usecols=keys + ["data_source", "net_generation_method"],
    )
    metadata["uses_eia923"] = (metadata["data_source"] == "EIA") | (
        metadata["net_generation_method"].notna()
        & ~metadata["net_generation_method"].isin(CEMS_ONLY_NET_GENERATION_METHODS)
    )
    uses_eia923 = (
        metadata.groupby(keys, dropna=False)["uses_eia923"].any().reset_index()
    )
    sources = subplant_data.copy()[keys + ["net_generation_mwh"]]
    sources = sources.merge(eia923, on=keys, how="left", validate="1:1")
    sources = sources.merge(uses_eia923, on=keys, how="left", validate="1:1")
    sources["uses_eia923"] = sources["uses_eia923"].eq(True)
    # a subplant without EIA-923 net generation has none, i.e. zero, to match
    difference = (
        sources["net_generation_mwh"] - sources["eia923_net_generation_mwh"].fillna(0)
    ).abs()
    tolerance = np.maximum(
        NET_GENERATION_MATCH_FRACTION * sources["eia923_net_generation_mwh"].abs(),
        NET_GENERATION_MATCH_MWH,
    ).fillna(NET_GENERATION_MATCH_MWH)
    matches_eia923 = sources["uses_eia923"] & (difference <= tolerance)
    cems = DATA_SOURCE_LABELS["CEMS"]
    eia = DATA_SOURCE_LABELS["EIA"]
    sources["net_generation_mwh_source"] = np.select(
        [matches_eia923, sources["uses_eia923"]], [eia, f"{cems}; {eia}"], cems
    )
    sources["net_generation_mwh_source"] = sources["net_generation_mwh_source"].where(
        sources["net_generation_mwh"].notna()
    )
    return sources[keys + ["net_generation_mwh_source"]]


########################################################################################
# Plant sheet
########################################################################################


def build_plant_table(
    year: int, path_prefix: str, subplants: pd.DataFrame | None = None
) -> pd.DataFrame:
    """Builds the plant sheet of the eGRID data file by summing the values of each
    plant's subplants, which are also on the subplant sheet, with the plant's
    attributes from OGE's plant results and EIA-860.

    The biomass and CHP adjustments, CHP values, rates, resource mix and heat rate are
    calculated from the plant's sums, as they are for subplants. The capacity factor
    and nonbaseload factor come from OGE's plant results, which calculate them for
    whole plants.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the results folder of the year, e.g. "2024/".
        subplants (pd.DataFrame | None, optional): the values of
            `load_subplant_values`, which are loaded if not given. Defaults to None.

    Returns:
        pd.DataFrame: one row for each plant in OGE's results, in U.S. units, with the
            columns of `PLANT_DATA_SOURCES` and the sequence number and year.
    """
    if subplants is None:
        subplants = load_subplant_values(year, path_prefix)
    plant_data = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/annual/us_units/plant_data.csv"),
        usecols=["plant_id_eia"] + PLANT_RESULT_ATTRIBUTES,
    )
    plant_attributes = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/plant_static_attributes.csv"),
        usecols=[
            "plant_id_eia",
            "latitude",
            "longitude",
            "plant_primary_fuel",
            "nerc_region",
            "egrid_subregion",
        ],
        dtype={"egrid_subregion": "string"},
    )
    plant_attributes = plant_attributes.merge(
        load_egrid_subregion_names(),
        on="egrid_subregion",
        how="left",
        validate="m:1",
    )
    # eGRID's fuel category of each plant's primary fuel
    plant_attributes = assign_fuel_category_to_esc(
        plant_attributes,
        fuel_category_names=[EGRID_FUEL_CATEGORY],
        esc_column="plant_primary_fuel",
    )
    plant_attributes["plant_fuel_category_code"] = plant_attributes[
        EGRID_FUEL_CATEGORY
    ].map(PLANT_FUEL_CATEGORIES)
    plants = sum_subplants_to_plants(subplants)
    plants = (
        plants.merge(plant_data, on="plant_id_eia", how="left", validate="1:1")
        .merge(plant_attributes, on="plant_id_eia", how="left")
        .merge(load_ba_reference()[["ba_code", "ba_name"]], on="ba_code", how="left")
        .merge(
            load_eia860_plant_attributes(year),
            on="plant_id_eia",
            how="left",
            suffixes=("", "_eia860"),
        )
    )
    # use the EIA-860 attributes where OGE does not have them
    for column in ["state", "plant_name_eia", "county", "latitude", "longitude"]:
        plants[column] = plants[column].fillna(plants[f"{column}_eia860"])
    plants["iso_rto"] = plants["ba_code"].map(BA_ISO_RTO)
    plants = add_adjustment_values(plants)
    plants = add_chp_values(plants)
    table = build_sheet_rows(
        plants,
        PLANT_DATA_SOURCES,
        year,
        "SEQPLT",
        ["state", "plant_name_eia", "plant_id_eia"],
    )
    for source_code, value_code in PLANT_SOURCE_VALUES.items():
        table[source_code] = table[source_code].where(table[value_code].notna())
    table = convert_mass_to_tons(table, "PLNT", year)
    table = add_emission_rates_and_resource_mix(table, "PLNT", year)
    # the regional nonbaseload values are summed from this column, so that each
    # region's nonbaseload generation matches the nonbaseload factors of its plants
    table["PLNGENNB"] = table["PLNGENAN"] * table["NBFACTOR"]
    return add_heat_rate(table, "PLNT")


def sum_subplants_to_plants(subplants: pd.DataFrame) -> pd.DataFrame:
    """Sums the values of each plant's subplants, combining their data sources and
    flags.

    The summed columns are OGE's data columns, generation by fuel, combustion and ozone
    season totals and thermal output. Hg is summed only where it is complete, as in
    OGE's plant results: a plant's Hg is blank if any of its subplants consumed fuel but
    has blank Hg, since a subplant's Hg is blank when it is incomplete. Subplants that
    consumed no fuel, such as solar, have blank Hg but don't make the plant's Hg
    incomplete. A plant is flagged for coal or pumped storage if any subplant is, and
    its data sources are all of its subplants' sources.

    Args:
        subplants (pd.DataFrame): the values of `load_subplant_values`.

    Returns:
        pd.DataFrame: one row for each plant with subplants, with plant_id_eia and the
            summed values, sources and flags.
    """
    summed_columns = [
        column
        for column in subplants.columns
        if not column.endswith("_source")
        and column not in HG_DATA_COLUMNS
        and (
            column in DATA_COLUMNS
            or column.startswith(("combustion_", "net_generation_mwh"))
            or column.endswith("_ozone_season")
            or column == "gross_thermal_output_for_heating_mmbtu"
        )
    ]
    source_columns = [
        column
        for column in subplants.columns
        if column.endswith("_source") and column != "net_generation_mwh_source"
    ]
    plants = (
        subplants.groupby("plant_id_eia", dropna=False)[summed_columns]
        .sum(min_count=1)
        .reset_index()
    )
    # Hg is blank where any subplant that consumed fuel has blank Hg, using the same
    # rule as OGE's plant results, so the sum covers all of the plant's fuel
    hg = (
        subplants.assign(missing_hg=flag_missing_hg(subplants))
        .groupby("plant_id_eia", dropna=False)[HG_DATA_COLUMNS + ["missing_hg"]]
        .sum(min_count=1)
    )
    hg.loc[hg["missing_hg"] > 0, HG_DATA_COLUMNS] = np.nan
    hg = hg.drop(columns="missing_hg")
    plants = plants.merge(hg.reset_index(), on="plant_id_eia", validate="1:1")
    flags = (
        subplants[["plant_id_eia", "coal_flag", "pumped_storage_flag"]]
        .set_index("plant_id_eia")
        .eq("Yes")
        .groupby("plant_id_eia", dropna=False)
        .any()
        .replace({True: "Yes", False: None})
        .reset_index()
    )
    plants = plants.merge(flags, on="plant_id_eia", validate="1:1")
    sources = subplants.groupby("plant_id_eia", dropna=False)[source_columns].agg(
        combine_data_sources
    )
    return plants.merge(sources.reset_index(), on="plant_id_eia", validate="1:1")


def combine_data_sources(sources: pd.Series) -> str | None:
    """Combines lists of data sources, e.g. "EPA/CAPD" and "EPA/CAPD; EIA", into one
    list in the order of `DATA_SOURCE_LABELS`.

    Args:
        sources (pd.Series): lists of sources separated by "; ", blank where a value
            has no source.

    Returns:
        str | None: the combined list, or None if no value has a source.
    """
    labels = set("; ".join(sources.dropna()).split("; ")) - {""}
    ordered = [label for label in DATA_SOURCE_LABELS.values() if label in labels]
    return "; ".join(ordered) or None


def load_totals_from_subplant_months(
    path_prefix: str, year: int, keys: list[str]
) -> pd.DataFrame:
    """Sums OGE's monthly subplant data to each plant's or subplant's generation by
    eGRID fuel group, combustion heat input and ozone season totals, and lists the
    data sources of its heat input and emissions.

    Each subplant's net generation is split among the fuels it generated from in
    EIA-923, and its heat input among the fuels it consumed in EIA-923 (see
    `split_by_eia923_fuel`), so that the plant sheet shows the fuels each plant
    actually used. Heat input measured by CEMS is all combustion. Plants without
    generation or heat input in a fuel group have zero in that group.

    Args:
        path_prefix (str): prefix of the outputs and results folders of the year, e.g.
            "2024/".
        year (int): data year.
        keys (list[str]): columns identifying each group to sum: ["plant_id_eia"] for
            plants, or ["plant_id_eia", "subplant_id"] for subplants.

    Returns:
        pd.DataFrame: the keys, the net generation of each fuel group of
            `GENERATION_BY_FUEL_CODES` (e.g. "net_generation_mwh_coal"), the
            combustion heat input (e.g. "combustion_fuel_consumed_mmbtu"), the ozone
            season totals of heat input, net generation, NOx and combustion heat input
            (with "_ozone_season" added to their column names), the data sources of
            the heat input and emissions (e.g. "nox_mass_lb_source"), and "Yes" in
            pumped_storage_flag for groups with a pumped storage subplant.
    """
    heat_input_columns = ["fuel_consumed_mmbtu", "fuel_consumed_for_electricity_mmbtu"]
    ozone_season_columns = heat_input_columns + [
        "net_generation_mwh",
        "nox_mass_lb",
        "nox_mass_lb_adjusted",
        "nox_mass_lb_for_electricity_adjusted",
    ]
    source_columns = [
        f"{pollutant}_mass_lb"
        for pollutant in ["so2", "co2", "ch4", "n2o", "co2e", "hg"]
    ]
    month_keys = ["plant_id_eia", "subplant_id", "report_date"]
    subplants = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/monthly/us_units/subplant_data.csv"),
        usecols=month_keys + ozone_season_columns + source_columns,
        parse_dates=["report_date"],
    ).merge(
        load_subplant_fuel_categories(path_prefix),
        on=["plant_id_eia", "subplant_id"],
        how="left",
        validate="m:1",
    )
    # generation is split by each fuel's share of EIA-923 net generation, and
    # combustion heat input by each fuel's share of EIA-923 fuel consumed
    subplants = split_by_eia923_fuel(
        subplants,
        calculate_eia923_fuel_shares(path_prefix, year, "net_generation_mwh"),
        "net_generation_mwh",
        GENERATION_BY_FUEL_COLUMNS,
    )
    generation_columns = list(GENERATION_BY_FUEL_COLUMNS.values())
    heat_input_shares = calculate_eia923_fuel_shares(
        path_prefix, year, "fuel_consumed_mmbtu"
    )
    # the data source of each subplant-month
    subplants = subplants.merge(
        pd.read_csv(
            results_folder(f"{path_prefix}plant_data/plant_metadata.csv"),
            usecols=month_keys + ["data_source"],
            parse_dates=["report_date"],
        ),
        on=month_keys,
        how="left",
        validate="1:1",
    )
    # CEMS only measures the fuel burned in combustion units, while EIA-923 also
    # reports the heat equivalent of noncombustion fuels such as solar thermal, so all
    # of a CEMS subplant-month's heat input is combustion
    cems = subplants["data_source"] == "CEMS"
    for column in heat_input_columns:
        subplants = split_by_eia923_fuel(
            subplants,
            heat_input_shares,
            column,
            {"combustion": f"combustion_{column}"},
        )
        subplants[f"combustion_{column}"] = subplants[f"combustion_{column}"].mask(
            cems, subplants[column]
        )
    seasonal_columns = (
        ozone_season_columns
        + [f"combustion_{column}" for column in heat_input_columns]
        + ["net_generation_mwh_combustion"]
    )
    totals = (
        subplants.groupby(keys, dropna=False)[
            generation_columns
            + [f"combustion_{column}" for column in heat_input_columns]
        ]
        .sum(min_count=1)
        .reset_index()
        .merge(
            sum_ozone_season_values(
                fill_zeros_when_not_operating(
                    subplants.merge(
                        load_subplant_operating_dates(path_prefix, year),
                        on=["plant_id_eia", "subplant_id"],
                        how="left",
                        validate="m:1",
                    ),
                    seasonal_columns,
                ),
                keys,
                seasonal_columns,
            ),
            on=keys,
            how="left",
            validate="1:1",
        )
    )
    # the data source of each subplant-month, as eGRID's labels
    subplants["data_source"] = subplants["data_source"].map(DATA_SOURCE_LABELS)
    # flag plants with a pumped storage subplant
    flags = (
        subplants.assign(
            pumped_storage_flag=subplants["subplant_primary_prime_mover_code"]
            == PUMPED_STORAGE_PRIME_MOVER,
        )
        .groupby(keys, dropna=False)[["pumped_storage_flag"]]
        .any()
    )
    totals = totals.merge(
        flags.replace({True: "Yes", False: None}).reset_index(),
        on=keys,
        how="left",
    )
    for column in ["nox_mass_lb", "fuel_consumed_mmbtu"] + source_columns:
        totals = totals.merge(
            list_data_sources(subplants, column, keys), on=keys, how="left"
        )
    ozone_season = subplants["report_date"].dt.month.isin(OZONE_SEASON_MONTHS)
    for column in ["nox_mass_lb", "fuel_consumed_mmbtu"]:
        totals = totals.merge(
            list_data_sources(
                subplants[ozone_season], column, keys, suffix="_ozone_season"
            ),
            on=keys,
            how="left",
        )
    return totals


def load_subplant_fuel_categories(path_prefix: str) -> pd.DataFrame:
    """Loads eGRID's fuel category of each subplant's primary fuel, and the subplant's
    primary prime mover, from OGE's subplant attributes.

    OGE's power sector results sum subplants by the OGE fuel category of the same
    primary fuel, so summing subplants by this category splits the same totals into
    eGRID's fuel categories instead.

    Args:
        path_prefix (str): prefix of the results folder of the year, e.g. "2024/".

    Returns:
        pd.DataFrame: plant_id_eia, subplant_id, subplant_primary_prime_mover_code and
            `EGRID_FUEL_CATEGORY` of each subplant.
    """
    subplants = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/subplant_attributes.csv"),
        usecols=[
            "plant_id_eia",
            "subplant_id",
            "subplant_primary_fuel",
            "subplant_primary_prime_mover_code",
        ],
    )
    subplants = assign_fuel_category_to_esc(
        subplants,
        fuel_category_names=[EGRID_FUEL_CATEGORY],
        esc_column="subplant_primary_fuel",
    )
    return subplants.drop(columns="subplant_primary_fuel")


def split_by_eia923_fuel(
    subplants: pd.DataFrame,
    shares: pd.DataFrame,
    column: str,
    output_columns: dict[str, str],
) -> pd.DataFrame:
    """Splits a column of OGE's monthly subplant data among the fuels that each
    subplant used in OGE's EIA-923 data, and sums the split values of each fuel group.

    eGRID sums each plant's EIA-923 generation and heat input by fuel, while OGE
    assigns all of a subplant's values to its primary fuel. Splitting OGE's values by
    the shares of each fuel in EIA-923 keeps OGE's totals, which can come from CEMS,
    while counting a subplant's secondary fuels toward their own fuel groups.
    Subplant-months without shares (see `calculate_eia923_fuel_shares`) are assigned
    to the eGRID fuel category of the subplant's primary fuel. A fuel group that a
    subplant-month did not use is zero, and a blank value stays blank only in the
    groups it is assigned to.

    Args:
        subplants (pd.DataFrame): OGE's monthly subplant data, with plant_id_eia,
            subplant_id, report_date, `column` and `EGRID_FUEL_CATEGORY`.
        shares (pd.DataFrame): share of each eGRID fuel category of each
            subplant-month, from `calculate_eia923_fuel_shares`.
        column (str): column of `subplants` to split, e.g. "net_generation_mwh".
        output_columns (dict[str, str]): name of the column to add for each fuel group
            of `EGRID_FUEL_GROUPS`, e.g. {"coal": "net_generation_mwh_coal"}.

    Returns:
        pd.DataFrame: the subplant data with the columns of `output_columns`.
    """
    keys = ["plant_id_eia", "subplant_id", "report_date"]
    share_columns = [f"share_{category}" for category in EGRID_FUEL_CATEGORIES]
    subplants = subplants.merge(shares, on=keys, how="left", validate="1:1")
    # subplant-months without EIA-923 shares are assigned to their primary fuel
    no_shares = subplants[share_columns].isna().all(axis=1)
    for category in EGRID_FUEL_CATEGORIES:
        subplants[f"share_{category}"] = subplants[f"share_{category}"].where(
            ~no_shares, (subplants[EGRID_FUEL_CATEGORY] == category).astype(float)
        )
    for group, output_column in output_columns.items():
        share = subplants[
            [f"share_{category}" for category in EGRID_FUEL_GROUPS[group]]
        ].sum(axis=1)
        # groups that the subplant-month did not use are zero, even where its value
        # is blank
        subplants[output_column] = (subplants[column] * share).where(share > 0, 0)
    return subplants.drop(columns=share_columns)


def calculate_eia923_fuel_shares(
    path_prefix: str, year: int, column: str
) -> pd.DataFrame:
    """Calculates the share of each subplant-month's EIA-923 net generation or fuel
    consumed from each eGRID fuel category, from OGE's EIA-923 data by subplant and
    energy source.

    Shares are only calculated for subplant-months with a positive total and no energy
    source with a negative value, since shares of a zero or negative total, or of
    fuels with opposite signs, would not split the subplant's values sensibly. The
    negative values are checked for each energy source, before they are summed by fuel
    category, so that a negative value isn't hidden by a positive value of the same
    category. Subplant-months with an energy source that has no eGRID fuel category are
    also left out.

    Args:
        path_prefix (str): prefix of the outputs folder of the year, e.g. "2024/".
        year (int): data year.
        column (str): "net_generation_mwh" or "fuel_consumed_mmbtu".

    Returns:
        pd.DataFrame: plant_id_eia, subplant_id, report_date and the share of each
            eGRID fuel category (e.g. "share_coal"), which add up to 1 for each
            subplant-month.
    """
    keys = ["plant_id_eia", "subplant_id", "report_date"]
    eia923 = pd.read_csv(
        outputs_folder(f"{path_prefix}subplant_eia923_{year}.csv.zip"),
        usecols=keys + ["energy_source_code", column],
        parse_dates=["report_date"],
    )
    eia923 = assign_fuel_category_to_esc(
        eia923, fuel_category_names=[EGRID_FUEL_CATEGORY]
    )
    # leave out subplant-months with an energy source that has no eGRID category
    unmapped = eia923[eia923[EGRID_FUEL_CATEGORY].isna()]
    if not unmapped.empty:
        logger.warning(
            "The following energy sources have no eGRID fuel category, so their "
            f"subplants' {column} is assigned to the subplants' primary fuel: "
            f"{sorted(unmapped['energy_source_code'].unique())}"
        )
        eia923 = eia923.merge(
            unmapped[keys].drop_duplicates(),
            on=keys,
            how="left",
            indicator=True,
            validate="m:1",
        )
        eia923 = eia923[eia923["_merge"] == "left_only"].drop(columns="_merge")
    # flag subplant-months with a negative energy source before summing by category,
    # where a positive energy source of the same category could cancel it out
    eia923["negative"] = eia923[column] < 0
    has_negative = eia923.groupby(keys, dropna=False)["negative"].any()
    # value of each subplant-month by eGRID fuel category
    by_fuel = (
        eia923.groupby(keys + [EGRID_FUEL_CATEGORY], dropna=False)[column]
        .sum(min_count=1)
        .reset_index()
    )
    by_fuel = by_fuel.pivot(
        index=keys, columns=EGRID_FUEL_CATEGORY, values=column
    ).reindex(columns=EGRID_FUEL_CATEGORIES)
    # only positive totals without negative energy sources are split; fuels with blank
    # values have no share
    total = by_fuel.sum(axis=1, min_count=1)
    splittable = (total > 0) & ~has_negative.reindex(by_fuel.index, fill_value=False)
    shares = by_fuel[splittable].fillna(0).div(total[splittable], axis=0)
    shares.columns = [f"share_{category}" for category in shares.columns]
    return shares.reset_index()


def load_subplant_operating_dates(path_prefix: str, year: int) -> pd.DataFrame:
    """Loads the dates that each subplant started operating and retired, from the
    operating and retirement dates of its generators.

    A subplant started operating when its first generator did, and retired when its
    last generator did. Subplants with a generator that has not retired have no
    retirement date.

    Args:
        path_prefix (str): prefix of the outputs folder of the year, e.g. "2024/".
        year (int): data year.

    Returns:
        pd.DataFrame: plant_id_eia, subplant_id, generator_operating_date and
            generator_retirement_date of each subplant.
    """
    generators = pd.read_csv(
        outputs_folder(f"{path_prefix}subplant_crosswalk_{year}.csv.zip"),
        usecols=[
            "plant_id_eia",
            "subplant_id",
            "generator_id",
            "generator_operating_date",
            "generator_retirement_date",
        ],
        dtype={"generator_id": "str"},
        parse_dates=["generator_operating_date", "generator_retirement_date"],
    ).drop_duplicates(subset=["plant_id_eia", "generator_id"])
    return (
        generators.groupby(["plant_id_eia", "subplant_id"], dropna=False)
        .agg(
            generator_operating_date=("generator_operating_date", "min"),
            # a generator without a retirement date has not retired, so neither has
            # its subplant
            generator_retirement_date=(
                "generator_retirement_date",
                lambda dates: dates.max() if dates.notna().all() else pd.NaT,
            ),
        )
        .reset_index()
    )


def load_coal_flags(path_prefix: str, year: int, keys: list[str]) -> pd.DataFrame:
    """Flags the plants or subplants that burned coal or generated electricity from
    coal in OGE's EIA-923 data by subplant and energy source, including those whose
    coal is not their primary fuel.

    Args:
        path_prefix (str): prefix of the outputs folder of the year, e.g. "2024/".
        year (int): data year.
        keys (list[str]): columns identifying each plant or subplant, e.g.
            ["plant_id_eia"].

    Returns:
        pd.DataFrame: the keys and coal_flag ("Yes") of each plant or subplant with
            coal.
    """
    eia923 = assign_fuel_category_to_esc(
        pd.read_csv(
            outputs_folder(f"{path_prefix}subplant_eia923_{year}.csv.zip"),
            usecols=keys
            + ["energy_source_code", "fuel_consumed_mmbtu", "net_generation_mwh"],
        ),
        fuel_category_names=[EGRID_FUEL_CATEGORY],
    )
    coal = eia923[
        eia923[EGRID_FUEL_CATEGORY].isin(EGRID_FUEL_GROUPS["coal"])
        & ((eia923["fuel_consumed_mmbtu"] > 0) | (eia923["net_generation_mwh"] > 0))
    ]
    return coal[keys].drop_duplicates().assign(coal_flag="Yes")


def load_thermal_output(path_prefix: str, year: int, keys: list[str]) -> pd.DataFrame:
    """Sums the gross thermal output of each CHP plant or subplant from OGE's electric
    allocation factors, which is eGRID's definition of useful thermal output: 80% of
    the fuel not consumed for electricity, from EIA-923 data.

    Args:
        path_prefix (str): prefix of the outputs folder of the year, e.g. "2024/".
        year (int): data year.
        keys (list[str]): columns identifying each plant or subplant, e.g.
            ["plant_id_eia"].

    Returns:
        pd.DataFrame: the keys and gross_thermal_output_for_heating_mmbtu of each
            plant or subplant in the electric allocation factors file, which has only
            CHP plants.
    """
    factors = pd.read_csv(
        outputs_folder(f"{path_prefix}electric_allocation_factors_{year}.csv.zip"),
        usecols=keys + ["gross_thermal_output_for_heating_mmbtu"],
    )
    thermal_output = (
        factors.groupby(keys, dropna=False)["gross_thermal_output_for_heating_mmbtu"]
        .sum(min_count=1)
        .reset_index()
    )
    return thermal_output


def list_data_sources(
    subplants: pd.DataFrame, column: str, keys: list[str], suffix: str = ""
) -> pd.DataFrame:
    """Lists the data sources of each plant's or subplant's value of a column, i.e. the
    sources of the subplant-months where the value is positive, e.g. "EPA/CAPD; EIA".

    Args:
        subplants (pd.DataFrame): monthly subplant data with the keys, the column and
            a "data_source" column of eGRID labels.
        column (str): column whose sources are listed.
        keys (list[str]): columns identifying each plant or subplant, e.g.
            ["plant_id_eia"].
        suffix (str, optional): added to the column name of the result, e.g.
            "_ozone_season". Defaults to "".

    Returns:
        pd.DataFrame: the keys and the sources, in a column named after the column
            with the suffix and "_source". Plants or subplants without a positive
            value are left out.
    """
    order = list(DATA_SOURCE_LABELS.values())
    return (
        subplants.loc[subplants[column] > 0]
        .groupby(keys)["data_source"]
        .agg(
            lambda sources: "; ".join(
                sorted(sources.dropna().unique(), key=order.index)
            )
        )
        .rename(f"{column}{suffix}_source")
        .reset_index()
    )


def load_eia860_plant_attributes(year: int) -> pd.DataFrame:
    """Loads the attributes of each plant reported in EIA-860.

    Args:
        year (int): data year.

    Returns:
        pd.DataFrame: plant_id_eia, name, state, county, location, state and county
            FIPS codes, transmission or distribution system owner, utility, eGRID
            sector of each plant. The county FIPS code is the three digits within the
            state, as in eGRID.
    """
    plants = load_pudl_table(
        "core_eia__entity_plants",
        columns=[
            "plant_id_eia",
            "plant_name_eia",
            "state",
            "county",
            "latitude",
            "longitude",
            "state_id_fips",
            "county_id_fips",
        ],
    ).merge(
        load_pudl_table(
            "core_eia860__scd_plants",
            year=year,
            columns=[
                "plant_id_eia",
                "transmission_distribution_owner_name",
                "transmission_distribution_owner_id",
                "utility_id_eia",
                "sector_id_eia",
            ],
        ).merge(
            load_pudl_table("core_eia__entity_utilities"),
            on="utility_id_eia",
            how="left",
        ),
        on="plant_id_eia",
        how="left",
    )
    plants["county_id_fips"] = plants["county_id_fips"].str[-3:]
    plants["sector"] = plants["sector_id_eia"].map(EIA_SECTORS)
    return plants.drop(columns="sector_id_eia")


def load_egrid_subregion_names() -> pd.DataFrame:
    """Loads the name of each eGRID subregion.

    Returns:
        pd.DataFrame: egrid_subregion and egrid_subregion_name of each subregion.
    """
    return load_egrid_subregion_crosswalk("egrid_nerc_subregions.csv")[
        ["egrid_subregion", "egrid_subregion_name"]
    ]


def add_adjustment_values(plants: pd.DataFrame) -> pd.DataFrame:
    """Adds the biomass and CHP adjustment values and flags of each plant, from OGE's
    unadjusted and adjusted values.

    The biomass adjustment is the unadjusted value minus the biomass-adjusted value,
    and the CHP adjustment is the biomass-adjusted value minus the biomass- and
    CHP-adjusted value, so that each plant's adjusted value is its unadjusted value
    minus both adjustments. A plant is flagged where OGE adjusted it.

    Args:
        plants (pd.DataFrame): annual plant or subplant data with OGE's unadjusted and adjusted
            columns, and the ozone season and combustion totals of
            `load_totals_from_subplant_months()`.

    Returns:
        pd.DataFrame: the data with the adjustment and flag columns of
            `PLANT_DATA_SOURCES`, for plants or subplants.
    """
    plants = plants.copy()
    for pollutant in ADJUSTED_POLLUTANTS:
        mass = f"{pollutant}_mass_lb"
        plants[f"{mass}_biomass_adjustment"] = plants[mass] - plants[f"{mass}_adjusted"]
        plants[f"{mass}_chp_adjustment"] = (
            plants[f"{mass}_adjusted"] - plants[f"{mass}_for_electricity_adjusted"]
        )
    plants["nox_mass_lb_biomass_adjustment_ozone_season"] = (
        plants["nox_mass_lb_ozone_season"] - plants["nox_mass_lb_adjusted_ozone_season"]
    )
    plants["nox_mass_lb_chp_adjustment_ozone_season"] = (
        plants["nox_mass_lb_adjusted_ozone_season"]
        - plants["nox_mass_lb_for_electricity_adjusted_ozone_season"]
    )
    for season in ["", "_ozone_season"]:
        plants[f"combustion_fuel_consumed_mmbtu_chp_adjustment{season}"] = (
            plants[f"combustion_fuel_consumed_mmbtu{season}"]
            - plants[f"combustion_fuel_consumed_for_electricity_mmbtu{season}"]
        )
    biomass_adjusted = (
        plants[[f"{p}_mass_lb_biomass_adjustment" for p in ADJUSTED_POLLUTANTS]] > 0
    ).any(axis=1)
    chp_adjusted = (
        plants["fuel_consumed_mmbtu"] > plants["fuel_consumed_for_electricity_mmbtu"]
    )
    plants["biomass_adjustment_flag"] = biomass_adjusted.map({True: "Yes"})
    plants["chp_adjustment_flag"] = chp_adjusted.map({True: "Yes"})
    return plants


def add_chp_values(plants: pd.DataFrame) -> pd.DataFrame:
    """Adds the useful thermal output, power to heat ratio and electric allocation
    factor of each CHP plant, blank for plants that are not flagged as CHP, as in
    eGRID.

    The useful thermal output is eGRID's definition (gross thermal output, from
    `load_thermal_output()`). The power to heat ratio is the plant's net
    generation in MMBtu divided by its useful thermal output, blank where the thermal
    output is zero or negative. The electric allocation factor is the share of the
    plant's fuel that OGE allocated to electricity, which is the fuel-weighted average
    of the factors OGE applied, so it is consistent with the plant's CHP-adjusted
    emissions. eGRID instead calculates one factor from each plant's annual totals.

    Args:
        plants (pd.DataFrame): annual plant or subplant data with the CHP flag of
            `add_adjustment_values()` and the gross thermal output of
            `load_thermal_output()`.

    Returns:
        pd.DataFrame: the data with the CHP columns of `PLANT_DATA_SOURCES`, for
            plants or subplants.
    """
    plants = plants.copy()
    chp = plants["chp_adjustment_flag"] == "Yes"
    thermal_output = plants["gross_thermal_output_for_heating_mmbtu"].where(chp)
    plants["gross_thermal_output_for_heating_mmbtu"] = thermal_output
    plants["power_to_heat_ratio"] = (
        plants["net_generation_mwh"]
        * ConversionFactors.mwh_to_mmbtu
        / thermal_output.where(thermal_output > 0)
    )
    fuel = plants["fuel_consumed_mmbtu"]
    plants["electric_allocation_factor"] = (
        plants["fuel_consumed_for_electricity_mmbtu"] / fuel.where(fuel > 0)
    ).where(chp)
    return plants


########################################################################################
# Regional sheets
########################################################################################


def build_region_table(year: int, path_prefix: str, sheet: str) -> pd.DataFrame:
    """Builds the state, BA, eGRID subregion, NERC region or U.S. sheet of the eGRID data
    file by summing OGE's monthly subplant results to each plant's region in OGE's plant
    static attributes, including the emission rates by fuel type.

    Subplants are summed by eGRID's fuel category of their primary fuel, so that the
    fuel columns describe fleets of subplants, as in OGE's power sector results, and
    the generation by fuel, heat input and emission rates by fuel type all group the
    same subplants. Unlike the plant sheet, a subplant's secondary fuels are not split
    out. The BA and U.S. totals equal OGE's power sector results, which sum the same
    subplants by OGE's fuel categories. Each region's data have one row for each fuel
    category and a total row, so that every regional sheet is calculated the same way.
    Generation and heat input from fuel groups that a region does not have are zero.
    Plants without a BA are in the "NA" BA, and so in the U.S. sheet, as they are in
    OGE's power sector results. Plants without a state, eGRID subregion or NERC region
    are left out, and if no plant has a region, the table has no rows.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the results folder of the year, e.g. "2024/".
        sheet (str): "ST", "BA", "SRL", "NRL" or "US".

    Returns:
        pd.DataFrame: one row for each region with plants in OGE's results, in U.S.
            units, with the year, the region's identifying columns (the state
            abbreviation and FIPS code, the BA code and name, or the eGRID subregion or
            NERC region acronym and name) and the columns of `REGION_DATA_SOURCES`.
    """
    attribute, code = REGION_ATTRIBUTES[sheet]
    data_columns = list(
        dict.fromkeys(
            [column for _, column, _ in REGION_DATA_SOURCES.values()]
            + list(FUEL_TYPE_RATE_MASSES.values())
        )
    )
    subplants = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/monthly/us_units/subplant_data.csv"),
        usecols=["plant_id_eia", "subplant_id", "report_date"] + data_columns,
        parse_dates=["report_date"],
    )
    subplants = subplants.merge(
        load_subplant_fuel_categories(path_prefix),
        on=["plant_id_eia", "subplant_id"],
        how="left",
        validate="m:1",
    )
    # only empty values are read as blank, so that plants without a BA keep their "NA"
    # BA code (see `helpers.assign_ba_code_to_plant`) and are in the BA and U.S. sheets,
    # as they are in OGE's power sector results
    regions = pd.read_csv(
        results_folder(f"{path_prefix}plant_data/plant_static_attributes.csv"),
        usecols=["plant_id_eia", attribute],
        keep_default_na=False,
        na_values=[""],
    ).rename(columns={attribute: "region"})
    subplants = subplants.merge(
        regions,
        on="plant_id_eia",
        how="left",
        validate="m:1",
    )
    # plants without a region are left out of the sheet
    subplants = subplants[subplants["region"].notna()]
    if subplants.empty:
        logger.warning(f"No plant has a {attribute}, so the {sheet} sheet is empty")
        return pd.DataFrame(columns=[c for c, _, _ in get_egrid_columns(sheet, year)])
    # the U.S. sheet is one region of every plant with a BA code
    if code is None:
        subplants["region"] = "US"
    # monthly data of each region by fuel category, with a total row for each month
    by_fuel = (
        subplants.groupby(["region", EGRID_FUEL_CATEGORY, "report_date"], dropna=False)[
            data_columns
        ]
        .sum(min_count=1)
        .reset_index()
    )
    totals = (
        subplants.groupby(["region", "report_date"], dropna=False)[data_columns]
        .sum(min_count=1)
        .reset_index()
        .assign(**{EGRID_FUEL_CATEGORY: "total"})
    )
    monthly = pd.concat([by_fuel, totals])
    annual = (
        monthly.groupby(["region", EGRID_FUEL_CATEGORY], dropna=False)[data_columns]
        .sum(min_count=1)
        .reset_index()
    )
    prefix = REGION_SHEETS[sheet][0]
    rows = [
        {"YEAR": year}
        | ({code: region} if code is not None else {})
        | calculate_region_values(
            prefix,
            annual[annual["region"] == region],
            monthly[monthly["region"] == region],
        )
        for region in sorted(subplants["region"].unique())
    ]
    table = pd.DataFrame(rows)
    if sheet == "ST":
        fips = load_pudl_table(
            "core_pudl__codes_subdivisions",
            columns=["country_code", "subdivision_code", "state_id_fips"],
        )
        table = table.merge(
            fips.loc[
                fips["country_code"] == "USA", ["subdivision_code", "state_id_fips"]
            ].rename(
                columns={"subdivision_code": "PSTATABB", "state_id_fips": "FIPSST"}
            ),
            on="PSTATABB",
            how="left",
            validate="1:1",
        )
    elif sheet == "BA":
        # BAs are sorted by name, as in eGRID
        table = table.merge(
            load_ba_reference()[["ba_code", "ba_name"]].rename(
                columns={"ba_code": "BACODE", "ba_name": "BANAME"}
            ),
            on="BACODE",
            how="left",
            validate="1:1",
        )
        table = table.sort_values("BANAME").reset_index(drop=True)
    elif sheet == "SRL":
        table = table.merge(
            load_egrid_subregion_names().rename(
                columns={"egrid_subregion": "SUBRGN", "egrid_subregion_name": "SRNAME"}
            ),
            on="SUBRGN",
            how="left",
            validate="1:1",
        )
    elif sheet == "NRL":
        table["NERCNAME"] = table["NERC"].map(NERC_REGION_NAMES)
        if table["NERCNAME"].isna().any():
            logger.warning(
                "The following NERC regions have no name: "
                f"{table.loc[table['NERCNAME'].isna(), 'NERC'].tolist()}"
            )
    table = convert_mass_to_tons(table, sheet, year)
    return add_emission_rates_and_resource_mix(table, sheet, year)


def calculate_region_values(
    prefix: str, annual: pd.DataFrame, monthly: pd.DataFrame
) -> dict[str, float]:
    """Calculates the columns of `REGION_DATA_SOURCES` and the emission rates by fuel
    type of one region from its data by eGRID fuel category, in lb.

    Args:
        prefix (str): prefix of the sheet's codes, e.g. "BA".
        annual (pd.DataFrame): annual data of the region, with one row for each eGRID
            fuel category (`EGRID_FUEL_CATEGORY`) and a "total" row.
        monthly (pd.DataFrame): monthly data of the region, with the same rows for
            each month and a report_date column.

    Returns:
        dict[str, float]: each value, keyed by its code with the sheet's prefix.
    """
    region_data = {
        "annual": annual.set_index(EGRID_FUEL_CATEGORY),
        "ozone": monthly[monthly["report_date"].dt.month.isin(OZONE_SEASON_MONTHS)]
        .groupby(EGRID_FUEL_CATEGORY, dropna=False)
        .sum(numeric_only=True, min_count=1),
    }
    values = {}
    for code, (fuel_category, column, season) in REGION_DATA_SOURCES.items():
        fuel_categories = EGRID_FUEL_GROUPS.get(fuel_category, [fuel_category])
        data = region_data[season]
        if data.index.isin(fuel_categories).any():
            values[prefix + code] = data.loc[
                data.index.isin(fuel_categories), column
            ].sum(min_count=1)
        elif fuel_category != "total":
            # the region has none of the fuel categories
            values[prefix + code] = 0
    return values | {
        prefix + code: rate
        for code, rate in calculate_fuel_type_rates(
            region_data["annual"], region_data["ozone"]
        ).items()
    }


########################################################################################
# Grid gross loss sheet
########################################################################################


def build_grid_gross_loss_table(year: int, path_prefix: str) -> pd.DataFrame:
    """Builds the grid gross loss sheet of the eGRID data file from OGE's grid gross
    loss results.

    The sheet has a row for each interconnection and one for the U.S., with OGE's grid
    gross loss. OGE's values fill eGRID's other columns so that eGRID's formula,
    ESTLOSS / (TOTDISP - DIRCTUSE), gives OGE's grid gross loss, and GGRSLOSS is
    calculated with that formula and rounded to a percentage with two decimals:
    - ESTLOSS is OGE's losses: the losses reported on EIA-861 plus the estimated losses
      of short-form utilities.
    - TOTDISP is the electricity supplied to the region: net generation plus imports
      from other countries and from other interconnections.
    - DIRCTUSE is the electricity generated in the region that never enters the grid:
      plants' self-supplied direct use and the sales of customer-sited plants.

    Grid gross loss is only calculated from `EARLIEST_GRID_GROSS_LOSS_YEAR`, so the
    sheet has no rows for earlier years.

    Args:
        year (int): data year.
        path_prefix (str): prefix of the results folder of the year, e.g. "2024/".

    Raises:
        ValueError: if a region of the results has no name in
            `GRID_GROSS_LOSS_REGION_NAMES`.

    Returns:
        pd.DataFrame: one row per region, in the order of
            `GRID_GROSS_LOSS_REGION_NAMES`, with the columns `YEAR`, `REGION`,
            `ESTLOSS`, `TOTDISP`, `DIRCTUSE` and `GGRSLOSS`.
    """
    if year < EARLIEST_GRID_GROSS_LOSS_YEAR:
        return pd.DataFrame()
    grid_gross_loss = pd.read_csv(
        results_folder(f"{path_prefix}grid_gross_loss/grid_gross_loss.csv")
    )
    # records that couldn't be placed in an interconnection are only part of the U.S.
    # row, so they don't get a row of their own
    grid_gross_loss = grid_gross_loss[grid_gross_loss["region"].notna()]
    unnamed = set(grid_gross_loss["region"]) - set(GRID_GROSS_LOSS_REGION_NAMES)
    if unnamed:
        raise ValueError(
            f"Grid gross loss regions {sorted(unnamed)} have no name on the eGRID grid "
            "gross loss sheet. Add them to GRID_GROSS_LOSS_REGION_NAMES."
        )

    table = pd.DataFrame(
        {
            "YEAR": year,
            "REGION": grid_gross_loss["region"].map(GRID_GROSS_LOSS_REGION_NAMES),
            "ESTLOSS": grid_gross_loss["losses_mwh"],
            "TOTDISP": grid_gross_loss["net_generation_mwh"]
            + grid_gross_loss["international_imports_mwh"]
            + grid_gross_loss["interregional_imports_mwh"],
            "DIRCTUSE": grid_gross_loss["self_supplied_direct_use_mwh"]
            + grid_gross_loss["customer_sited_sales_mwh"],
        }
    )
    # this is OGE's grid gross loss. It's calculated from the sheet's columns, since the
    # results round it, and then rounded to a percentage with two decimals (e.g. 4.38%)
    table["GGRSLOSS"] = table["ESTLOSS"] / (table["TOTDISP"] - table["DIRCTUSE"])
    table["GGRSLOSS"] = table["GGRSLOSS"].round(4)
    # the interconnections of the contiguous U.S. first, then Alaska and Hawaii, then
    # the U.S.
    region_order = list(GRID_GROSS_LOSS_REGION_NAMES.values())
    table = table.sort_values(
        "REGION", key=lambda names: names.map(region_order.index)
    ).reset_index(drop=True)

    return table


########################################################################################
# Values from more than one sheet
########################################################################################


def add_regional_capacity(tables: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    """Fills the nameplate capacity of the state, BA, eGRID subregion, NERC region and
    U.S. sheets with the sum of the nameplate capacity of their plants on the plant
    sheet.

    Args:
        tables (dict[str, pd.DataFrame]): tables of the sheets, including PLNT, ST, BA,
            SRL, NRL and US.

    Returns:
        dict[str, pd.DataFrame]: the tables, with the regional sheets' capacity.
    """
    tables = tables.copy()
    plants = tables["PLNT"]
    for sheet, key in REGION_KEYS.items():
        capacity = plants.groupby(key)["NAMEPCAP"].sum(min_count=1)
        tables[sheet] = tables[sheet].assign(
            **{f"{REGION_SHEETS[sheet][0]}NAMEPCAP": tables[sheet][key].map(capacity)}
        )
    tables["US"] = tables["US"].assign(USNAMEPCAP=plants["NAMEPCAP"].sum(min_count=1))
    return tables


def add_regional_nonbaseload_values(
    tables: dict[str, pd.DataFrame], year: int
) -> dict[str, pd.DataFrame]:
    """Fills the nonbaseload generation, output emission rates, generation by fuel type
    and resource mix of the state, BA, eGRID subregion, NERC region and U.S. sheets from
    the plants on the plant sheet, as in eGRID.

    Each plant's nonbaseload generation and emissions are its annual and ozone season
    values times its nonbaseload factor. A region's nonbaseload rates divide the sum of
    its plants' nonbaseload emissions by the sum of their nonbaseload generation, and
    its nonbaseload generation is the sum of the plant sheet's PLNGENNB, so the two are
    always consistent. Each plant's nonbaseload generation counts toward the fuel type of
    its plant fuel category. Regions without any plant with a nonbaseload factor have
    blank nonbaseload values, and the Hg rate is blank.

    Args:
        tables (dict[str, pd.DataFrame]): tables of the sheets, including PLNT, ST, BA,
            SRL, NRL and US, with the plant sheet's masses in the units of its columns.
        year (int): data year.

    Returns:
        dict[str, pd.DataFrame]: the tables, with the regional sheets' nonbaseload
            values.
    """
    tables = tables.copy()
    plants = convert_mass_to_lb(tables["PLNT"], "PLNT", year)
    factor = plants["NBFACTOR"]
    # nonbaseload values of each plant, keyed by their codes without the prefix
    nonbaseload = pd.DataFrame(
        {
            "NGENNB": plants["PLNGENNB"],
            "NGENOZ": plants["PLNGENOZ"] * factor,
            "NOXOZ": plants["PLNOXOZ"] * factor,
        }
        | {
            mass_code: plants[f"PL{mass_code}"] * factor
            for mass_code in EMISSION_RATE_MASSES.values()
        }
        | {
            generation_code: plants["PLNGENNB"].where(plants["PLFUELCT"] == category)
            for category, generation_code in NONBASELOAD_GENERATION_CODES.items()
        }
    )
    for sheet, key in REGION_KEYS.items():
        # plants without a state, BA, eGRID subregion or NERC region are only counted
        # in the U.S.
        values = calculate_nonbaseload_values(
            nonbaseload.groupby(plants[key], dropna=True).sum(min_count=1)
        )
        tables[sheet] = tables[sheet].assign(
            **{
                f"{REGION_SHEETS[sheet][0]}{code}": tables[sheet][key].map(values[code])
                for code in values.columns
            }
        )
    values = calculate_nonbaseload_values(nonbaseload.sum(min_count=1).to_frame().T)
    tables["US"] = tables["US"].assign(
        **{f"US{code}": values[code].iloc[0] for code in values.columns}
    )
    return tables


def calculate_nonbaseload_values(sums: pd.DataFrame) -> pd.DataFrame:
    """Calculates the nonbaseload values of regions from the sums of their plants'
    nonbaseload generation and emissions.

    Args:
        sums (pd.DataFrame): sums of each region's nonbaseload generation ("NGENNB"),
            ozone season generation ("NGENOZ"), emissions in lb (the masses of
            `EMISSION_RATE_MASSES` and "NOXOZ") and generation by fuel type (the
            columns of `NONBASELOAD_GENERATION_CODES`), indexed by region.

    Returns:
        pd.DataFrame: each region's nonbaseload generation, output emission rates in
            lb/MWh, generation by fuel type and resource mix, with their codes without
            the sheet's prefix as columns.
    """
    total = sums["NGENNB"]
    values = pd.DataFrame({"NGENNB": total}, index=sums.index)
    for pollutant, mass_code in EMISSION_RATE_MASSES.items():
        values[f"{NONBASELOAD_RATE_PREFIX}{pollutant}"] = sums[mass_code] / total.where(
            total > 0
        )
    values[NONBASELOAD_OZONE_NOX_RATE] = sums["NOXOZ"] / sums["NGENOZ"].where(
        sums["NGENOZ"] > 0
    )
    # regions with nonbaseload generation have zero generation in the fuel types none
    # of their nonbaseload plants are in
    for generation_code in NONBASELOAD_GENERATION_CODES.values():
        values[generation_code] = sums[generation_code].where(
            total.isna(), sums[generation_code].fillna(0)
        )
    for mix_code, generation_code in NONBASELOAD_RESOURCE_MIX_GENERATION.items():
        values[mix_code] = values[generation_code] / total.where(total > 0)
    return values


def add_unit_and_generator_counts(
    tables: dict[str, pd.DataFrame],
) -> dict[str, pd.DataFrame]:
    """Fills the values of the subplant and plant sheets that come from the unit and
    generator sheets: the number of units and generators, the CAPD flag, and on the
    subplant sheet, the IDs of the subplant's units and generators.

    As in eGRID, the units of a subplant include its CEMS units and the generators
    whose data come from EIA-923 (see `build_unit_table`). A subplant is flagged as
    reporting to EPA's Clean Air Markets Division if it has CEMS units, including
    subplants whose CEMS data only covers some months, whose values then come partly
    from EIA.

    The plant sheet's values are summed from the subplant sheet, like its data
    columns, so they leave out units and generators of subplants that have no row on
    the subplant sheet because they have no data in OGE's subplant results.

    Args:
        tables (dict[str, pd.DataFrame]): tables of the sheets, including UNT, GEN,
            SUBP and PLNT.

    Returns:
        dict[str, pd.DataFrame]: the tables, with the counts and CAPD flags of the
            subplant and plant sheets.
    """
    tables = tables.copy()
    keys = ["ORISPL", "SUBPID"]
    count_columns = ["NUMUNT", "NUMGEN", "UNITIDS", "GENIDS", "CAPDFLAG"]
    # list and count each subplant's rows on the unit sheet. The unit IDs are CAMPD
    # unit IDs for subplants with CAMPD units, and generator IDs for the others
    units = (
        tables["UNT"]
        .groupby(keys, dropna=False)
        .agg(
            NUMUNT=("UNITID", "size"),
            UNITIDS=("UNITID", list_ids),
            CAPDFLAG=("CAPDFLAG", lambda flags: (flags == "Yes").any()),
        )
        .reset_index()
    )
    # list and count each subplant's rows on the generator sheet
    generators = (
        tables["GEN"]
        .groupby(keys, dropna=False)
        .agg(NUMGEN=("GENID", "size"), GENIDS=("GENID", list_ids))
        .reset_index()
    )
    subplants = tables["SUBP"].drop(columns=count_columns, errors="ignore")
    subplants = subplants.merge(units, on=keys, how="left", validate="1:1")
    subplants = subplants.merge(generators, on=keys, how="left", validate="1:1")
    # subplants without units or generators on those sheets have none
    subplants[["NUMUNT", "NUMGEN"]] = subplants[["NUMUNT", "NUMGEN"]].fillna(0)
    subplants["CAPDFLAG"] = subplants["CAPDFLAG"].eq(True)

    # sum the subplants' counts and flags to their plants. Every plant on the plant
    # sheet has subplants, since its values are summed from them
    plant_counts = (
        subplants.groupby("ORISPL", dropna=False)
        .agg(
            NUMUNT=("NUMUNT", "sum"),
            NUMGEN=("NUMGEN", "sum"),
            CAPDFLAG=("CAPDFLAG", "any"),
        )
        .reset_index()
    )
    plants = tables["PLNT"].drop(columns=count_columns, errors="ignore")
    plants = plants.merge(plant_counts, on="ORISPL", how="left", validate="1:1")

    # the CAPD flag is "Yes" or blank, as in eGRID
    for sheet, rows in [("SUBP", subplants), ("PLNT", plants)]:
        rows["CAPDFLAG"] = rows["CAPDFLAG"].map({True: "Yes", False: None})
        tables[sheet] = rows
    return tables


def list_ids(ids: pd.Series) -> str | None:
    """Lists the IDs of a subplant's units or generators, e.g. "1, 2, 10, GT1", sorted
    with their numbers in numeric order.

    Args:
        ids (pd.Series): unit or generator IDs.

    Returns:
        str | None: the unique IDs, separated by ", ", or None if there are none.
    """
    listed = ", ".join(
        sorted(
            ids.dropna().astype(str).unique(),
            # splitting on digits alternates text and numbers, starting with text, so
            # the parts of any two IDs compare text to text and numbers to numbers
            key=lambda id_: [
                int(part) if part.isdigit() else part
                for part in re.split(r"(\d+)", id_)
            ],
        )
    )
    return listed or None


########################################################################################
# Calculations shared by the sheets
########################################################################################


def load_plant_names(path_prefix: str) -> pd.DataFrame:
    """Loads the state and name of each plant from OGE's plant static attributes.

    Args:
        path_prefix (str): prefix of the results folder of the year, e.g. "2024/".

    Returns:
        pd.DataFrame: plant_id_eia, state and plant_name_eia of each plant.
    """
    return pd.read_csv(
        results_folder(f"{path_prefix}plant_data/plant_static_attributes.csv"),
        usecols=["plant_id_eia", "state", "plant_name_eia"],
    )


def sum_ozone_season_values(
    df: pd.DataFrame, keys: list[str], columns: list[str]
) -> pd.DataFrame:
    """Sums the ozone season (May to September) values of each group, keeping blank
    the values that are unknown.

    A group's ozone season value is blank when all of its ozone season values are
    blank, so a missing measurement is not published as zero. A group with no ozone
    season records at all did not operate in the ozone season, so its value is zero
    wherever its annual value is known.

    Args:
        df (pd.DataFrame): data with the keys, the columns and report_date.
        keys (list[str]): columns identifying each group, e.g. ["plant_id_eia"].
        columns (list[str]): columns to sum.

    Returns:
        pd.DataFrame: the keys of each group in the data and its ozone season totals,
            with "_ozone_season" added to the column names.
    """
    annual = df.groupby(keys, dropna=False)[columns].sum(min_count=1)
    in_season = df[df["report_date"].dt.month.isin(OZONE_SEASON_MONTHS)]
    seasonal = (
        in_season.groupby(keys, dropna=False)[columns]
        .sum(min_count=1)
        .reindex(annual.index)
    )
    # groups without ozone season records did not operate in the ozone season, so
    # their value is zero, unless their annual value is unknown too
    has_season_records = (
        in_season.groupby(keys, dropna=False)
        .size()
        .reindex(annual.index, fill_value=0)
        .gt(0)
    )
    no_season = annual.loc[~has_season_records]
    seasonal.loc[~has_season_records] = no_season.where(no_season.isna(), 0)
    return seasonal.add_suffix("_ozone_season").reset_index()


def fill_zeros_when_not_operating(
    data: pd.DataFrame, columns: list[str]
) -> pd.DataFrame:
    """Fills blank values with zeros in months before a generator or subplant started
    operating or after it retired, since it had no generation, heat input or
    emissions in those months.

    Args:
        data (pd.DataFrame): monthly data with report_date, the columns,
            generator_operating_date and generator_retirement_date.
        columns (list[str]): columns to fill.

    Returns:
        pd.DataFrame: a copy of the data, with zeros in the blank values of the
            columns in months outside the operating period.
    """
    data = data.copy()
    month = data["report_date"].dt.to_period("M")
    not_operating = (month < data["generator_operating_date"].dt.to_period("M")) | (
        month > data["generator_retirement_date"].dt.to_period("M")
    )
    data.loc[not_operating, columns] = data.loc[not_operating, columns].fillna(0)
    return data


def build_sheet_rows(
    data: pd.DataFrame,
    sources: dict[str, str],
    year: int,
    sequence_code: str,
    sort_columns: list[str],
) -> pd.DataFrame:
    """Builds the rows of an eGRID sheet from OGE data, sorted and numbered as in eGRID.

    Args:
        data (pd.DataFrame): OGE data with one row for each row of the sheet.
        sources (dict[str, str]): OGE column for each eGRID column.
        year (int): data year.
        sequence_code (str): code of the sequence number column without the year,
            e.g. "SEQUNT".
        sort_columns (list[str]): OGE columns to sort the rows by.

    Returns:
        pd.DataFrame: the sequence number, year and columns of `sources`.
    """
    data = data.sort_values(sort_columns)
    table = pd.DataFrame(
        {code: data[column].to_numpy() for code, column in sources.items()}
    )
    table.insert(0, f"{sequence_code}{year % 100:02d}", range(1, len(table) + 1))
    table.insert(1, "YEAR", year)
    return table


def add_emission_rates_and_resource_mix(
    table: pd.DataFrame, sheet: str, year: int
) -> pd.DataFrame:
    """Adds the emission rates and resource mix to the plant, subplant or a regional
    sheet, from the sheet's emissions, heat input and generation.

    Rates are in lb per MWh or MMBtu, and are blank where the denominator is zero or
    negative, as in eGRID. Each fuel's share of the resource mix is its positive
    generation divided by the sum of the positive generation of every fuel, so that
    the shares of each row add up to 100%. The share of a group of fuels, such as
    renewables, is the sum of the positive generation of its fuels on the same basis.

    Args:
        table (pd.DataFrame): table of the sheet with masses in the units of eGRID's
            columns.
        sheet (str): a sheet of `DATA_COLUMN_PREFIXES`, e.g. "PLNT" or "BA".
        year (int): data year.

    Returns:
        pd.DataFrame: the table with the emission rate and resource mix columns.
    """
    table = table.copy()
    prefix = DATA_COLUMN_PREFIXES[sheet]
    masses_lb = convert_mass_to_lb(table, sheet, year)

    def rate(mass: pd.Series, denominator: pd.Series) -> pd.Series:
        return mass / denominator.where(denominator > 0)

    for rate_code, (
        annual,
        ozone_season,
        ozone_rate_code,
    ) in EMISSION_RATE_DENOMINATORS.items():
        for pollutant, mass_code in EMISSION_RATE_MASSES.items():
            table[f"{prefix}{pollutant}{rate_code}"] = rate(
                masses_lb[prefix + mass_code], table[prefix + annual]
            )
        table[f"{prefix}NOX{ozone_rate_code}"] = rate(
            masses_lb[f"{prefix}NOXOZ"], table[prefix + ozone_season]
        )

    total = (
        table[[prefix + code for code in RESOURCE_MIX_FUELS]]
        .clip(lower=0)
        .sum(axis=1, min_count=1)
    )
    for mix_code, generation_code in RESOURCE_MIX_GENERATION.items():
        fuels = RESOURCE_MIX_GROUP_FUELS.get(generation_code, [generation_code])
        positive_generation = (
            table[[prefix + fuel for fuel in fuels]]
            .clip(lower=0)
            .sum(axis=1, min_count=1)
        )
        table[prefix + mix_code] = positive_generation / total.where(total > 0)
    return table.drop(columns=f"{prefix}{OZONE_COMBUSTION_GENERATION}")


def add_heat_rate(table: pd.DataFrame, sheet: str) -> pd.DataFrame:
    """Adds the heat rate of the plant or subplant sheet: combustion heat input per kWh
    of combustion generation, in Btu/kWh, blank where either is zero or negative.

    Args:
        table (pd.DataFrame): table of the sheet, with its combustion heat input
            (e.g. PLHTIAN) and combustion generation (e.g. PLGENACY).
        sheet (str): "PLNT" or "SUBP".

    Returns:
        pd.DataFrame: the table with the heat rate column, e.g. PLHTRT.
    """
    table = table.copy()
    prefix = DATA_COLUMN_PREFIXES[sheet]
    heat_input = table[f"{prefix}HTIAN"]
    generation = table[f"{prefix}GENACY"]
    table[f"{prefix}HTRT"] = (
        heat_input.where(heat_input > 0) * 1000 / generation.where(generation > 0)
    )
    return table


def calculate_fuel_type_rates(
    annual: pd.DataFrame, ozone_season: pd.DataFrame
) -> dict[str, float]:
    """Calculates the emission rates by fuel type of a region from its data by eGRID
    fuel category.

    Each rate divides the emissions of the region's fuel categories in a fuel group by
    their net generation (output rates, lb/MWh) or heat input (input rates,
    lb/MMBtu). Rates are blank where the region has none of the fuel group's
    categories or the denominator is zero or negative.

    Args:
        annual (pd.DataFrame): annual data of the region, indexed by eGRID fuel
            category.
        ozone_season (pd.DataFrame): ozone season sums of the region's monthly data,
            indexed by eGRID fuel category.

    Returns:
        dict[str, float]: each rate, keyed by its code without the sheet's prefix.
    """
    rates = {}
    for pollutant, codes in FUEL_TYPE_OUTPUT_RATE_CODES.items():
        data = ozone_season if pollutant == "NOXOZ" else annual
        mass_column = FUEL_TYPE_RATE_MASSES[pollutant.removesuffix("OZ")]
        for group, output_code in codes.items():
            rows = data.loc[data.index.isin(EGRID_FUEL_GROUPS[group])]
            mass = rows[mass_column].sum(min_count=1)
            for code, denominator_column in [
                (output_code, "net_generation_mwh"),
                (output_code.removesuffix("T"), "fuel_consumed_for_electricity_mmbtu"),
            ]:
                denominator = rows[denominator_column].sum(min_count=1)
                rates[code] = mass / denominator if denominator > 0 else np.nan
    return rates


def convert_mass_to_tons(table: pd.DataFrame, sheet: str, year: int) -> pd.DataFrame:
    """Converts OGE masses in lb to short tons, in the columns of an eGRID sheet whose
    headers are in tons.

    Args:
        table (pd.DataFrame): table of an eGRID sheet, with masses in lb.
        sheet (str): sheet name without the year, one of `EGRID_SHEETS`.
        year (int): data year.

    Returns:
        pd.DataFrame: the table with masses in the units of the eGRID sheet.
    """
    table = table.copy()
    for code, header, _ in get_egrid_columns(sheet, year):
        if code in table and get_unit(header) == "tons":
            table[code] = table[code] / ConversionFactors.short_ton_to_lbs
    return table


def convert_mass_to_lb(table: pd.DataFrame, sheet: str, year: int) -> pd.DataFrame:
    """Converts the masses of an eGRID sheet's columns whose headers are in short tons
    back to lb, e.g. to calculate emission rates in lb/MWh.

    Args:
        table (pd.DataFrame): table of an eGRID sheet, with masses in the units of the
            sheet.
        sheet (str): sheet name without the year, one of `EGRID_SHEETS`.
        year (int): data year.

    Returns:
        pd.DataFrame: the table with masses in lb.
    """
    table = table.copy()
    for code, header, _ in get_egrid_columns(sheet, year):
        if code in table and get_unit(header) == "tons":
            table[code] = table[code] * ConversionFactors.short_ton_to_lbs
    return table


def convert_to_metric(table: pd.DataFrame, sheet: str, year: int) -> pd.DataFrame:
    """Converts a table of an eGRID sheet from U.S. units to metric units.

    Args:
        table (pd.DataFrame): table of an eGRID sheet in U.S. units, with the columns
            of `get_egrid_columns()`.
        sheet (str): sheet name without the year, one of `EGRID_SHEETS`.
        year (int): data year.

    Returns:
        pd.DataFrame: the table in metric units, with the columns of
            `get_egrid_columns(metric=True)`.
    """
    metric = {}
    for code, header, _ in get_egrid_columns(sheet, year):
        unit = get_unit(header)
        if unit in METRIC_UNITS:
            metric[code] = table[code] * METRIC_UNITS[unit][1]
        else:
            metric[code] = table[code]
        if unit in GJ_UNITS:
            metric[f"{code}2"] = table[code] * GJ_UNITS[unit][1]
    return pd.DataFrame(metric, index=table.index)
