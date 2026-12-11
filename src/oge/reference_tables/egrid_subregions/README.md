# eGRID subregion crosswalks

These files are the tables used to assign plants to eGRID subregions. They started as
copies of the static tables EPA used in eGRID2023 production, from
`data/static_tables/` in [USEPA/egrid](https://github.com/USEPA/egrid) at commit
`08eddc7` (2025-06-12). The files were last changed in that repository in commit
`5455d98` (2025-01-14). The repository is released under the MIT License.

As in EPA's process, plants that the tables do not cover are mapped by adding rows to
the tables by hand. Each crosswalk has a `source` column that records where a row came
from: `egrid2023` for rows from EPA's files, and `oge` for rows added by OGE.
`egrid_nerc_subregions.csv` lists the subregion names and has no `source` column.

| File | Key | Description |
|---|---|---|
| `egrid_nerc_subregions.csv` | `SUBRGN` | eGRID subregion codes and names. |
| `xwalk_balancing_authority.csv` | `Balancing Authority Code` | BAs located entirely within one subregion. Rows with a blank `SUBRGN` are BAs that span more than one subregion. |
| `xwalk_subregion_transmission.csv` | NERC region, BA code, transmission or distribution system owner ID | Subregion for plants in multi-subregion BAs, by transmission owner. `-9999` means no owner ID was reported. |
| `xwalk_subregion_utility.csv` | NERC region, BA code, transmission owner ID, utility ID | Subregion for plants that the transmission owner alone does not resolve. |
| `xwalk_oris_subregion.csv` | `ORISPL` | Plant-level subregion assignments. |
| `nerc_assessment_areas_grouped_by_plant.csv` | `Plant Code` | NERC Long-Term Reliability Assessment area for each plant. |
| `xwalk_nerc_assessment.csv` | `Assessment Area` | Subregion for each assessment area. Areas that span more than one subregion have a blank `SUBRGN`. |

EPA's `scripts/plant_file_create.R` applies the tables in this order. A later step
only fills plants that are still unassigned, except where noted.

1. Plants in NERC region TRE are assigned ERCT, plants in NERC region FRCC are
   assigned FRCC, and plants in Puerto Rico are assigned PRMS.
2. `xwalk_balancing_authority.csv`, by BA code.
3. `xwalk_subregion_utility.csv`, by NERC region, BA code, transmission owner ID and
   utility ID. Keys that map to more than one subregion are dropped.
4. `xwalk_subregion_transmission.csv`, by NERC region, BA code and transmission
   owner ID.
5. `xwalk_oris_subregion.csv`, by plant ID and state. This step replaces earlier
   assignments.
6. `nerc_assessment_areas_grouped_by_plant.csv` joined to `xwalk_nerc_assessment.csv`,
   by plant ID. Plants listed in more than one assessment area are dropped.
