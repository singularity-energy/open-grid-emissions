# eGRID subregion crosswalks

These files are the tables used to assign plants to eGRID subregions. They started as
copies of the static tables EPA used in eGRID2023 production, from
`data/static_tables/` in [USEPA/egrid](https://github.com/USEPA/egrid) at commit
`08eddc7` (2025-06-12). The files were last changed in that repository in commit
`5455d98` (2025-01-14). The repository is released under the MIT License.

As in EPA's process, plants that the tables do not cover are mapped by adding rows to
the tables by hand. `notebooks/manual_data/update_egrid_subregion_crosswalks.ipynb`
lists these plants for a given year and drafts their rows. Each crosswalk has a `source` column that records where a row came
from: `egrid2023` for rows from EPA's files, and `oge` for rows added by OGE.
`egrid_nerc_subregions.csv` lists the subregion names and has no `source` column.

## Changes from EPA's files

The columns are renamed to OGE's column names (e.g. `SUBRGN` to `egrid_subregion`,
`ORISPL` to `plant_id_eia`), with key columns first, and the empty `Flag` column of
`xwalk_balancing_authority.csv` is dropped. Missing keys are left blank, where EPA's
files use `NA` for a missing BA code or NERC region and `-9999` for a missing
transmission owner ID. A blank key matches plants that are missing that key.

These corrections keep `source` = `egrid2023`:

- `xwalk_subregion_transmission.csv`: the BA code `PS` (transmission owner 15466) is
  corrected to `PSCO`, and `IS` (transmission owner 59497) to `ISNE`.
- `xwalk_subregion_utility.csv`: the NERC region and BA code are swapped back in the
  two rows for utilities 6924 and 17698, which had NERC region `SWPP` and BA code
  `MRO`. EIA-860 reports these utilities' plants in NERC region MRO and BA SWPP.
- `nerc_assessment_areas_grouped_by_plant.csv`: 15 rows without a valid plant ID are
  removed: one row per assessment area with a blank plant ID, and one with the plant
  ID `5.43405E+14`.

The files also contain exact duplicate rows, and one utility key (NERC region SERC, no
BA, no transmission owner, utility 6529) that maps to both SRMV and SPSO. These are
left as they are: OGE drops duplicates and conflicting keys when it loads the files,
as EPA does.

## Files

| File | Key | Description |
|---|---|---|
| `egrid_nerc_subregions.csv` | `egrid_subregion` | eGRID subregion codes and names. |
| `xwalk_balancing_authority.csv` | `ba_code` | BAs located entirely within one subregion. Rows with a blank `egrid_subregion` are BAs that span more than one subregion. |
| `xwalk_subregion_transmission.csv` | `nerc_region`, `ba_code`, `transmission_distribution_owner_id` | Subregion for plants in multi-subregion BAs, by transmission or distribution system owner. |
| `xwalk_subregion_utility.csv` | `nerc_region`, `ba_code`, `transmission_distribution_owner_id`, `utility_id_eia` | Subregion for plants that the transmission owner alone does not resolve. |
| `xwalk_oris_subregion.csv` | `plant_id_eia`, `state` | Plant-level subregion assignments. |
| `nerc_assessment_areas_grouped_by_plant.csv` | `plant_id_eia` | NERC Long-Term Reliability Assessment area for each plant. |
| `xwalk_nerc_assessment.csv` | `nerc_assessment_area` | Subregion for each assessment area. Areas that span more than one subregion have a blank `egrid_subregion`. |

## Order

OGE (`helpers.add_plant_egrid_subregion`) applies the tables in the order described in
the eGRID technical guide (section 3.4.2). A later step only fills plants that are
still unassigned, except where noted.

1. Plants in NERC region TRE are assigned ERCT, plants in NERC region FRCC are
   assigned FRCC, and plants in Puerto Rico are assigned PRMS.
2. `xwalk_balancing_authority.csv`, by BA code.
3. `xwalk_subregion_transmission.csv`, by NERC region, BA code and transmission
   owner ID.
4. `xwalk_subregion_utility.csv`, by NERC region, BA code, transmission owner ID and
   utility ID. Keys that map to more than one subregion are dropped.
5. `xwalk_oris_subregion.csv`, by plant ID and state. This step replaces earlier
   assignments.
6. `nerc_assessment_areas_grouped_by_plant.csv` joined to `xwalk_nerc_assessment.csv`,
   by plant ID. Plants listed in more than one assessment area are dropped.

EPA's `scripts/plant_file_create.R` applies steps 3 and 4 in the opposite order.
