# SOC epigenetics workspace

VGLUT1 RNA and ATAC analyses of the basolateral amygdala (BLA) and posterior piriform cortex (pPC) in second-order conditioning. `PC` in filenames refers to pPC.

The manuscript uses software release v1.0.0 and sequencing dataset GSE280826. [Archived software on Zenodo](https://doi.org/10.5281/zenodo.25250565) · [Sequencing data in GEO](https://identifiers.org/geo:GSE280826)

## Start here

| Read | Purpose |
| --- | --- |
| [Results and report index](reports/README.md) | PDFs, spreadsheets, key tables and figures |
| [Reviewer core figures](reports/figures/reviewer_core_20261116/README.md) | Separate collection for accessibility by DEG class, Fos-stratified PR/UR comparisons and all-DEG versus GO motifs |
| [Exploratory trajectory report](reports/pdf/SOC_exploratory_trajectory_analysis_20261110.pdf) | RNA trajectories, animal-level condition tests, activity associations and stability checks |
| [All-peak motif report](reports/pdf/SOC_all_peaks_motif_enrichment_20261108.pdf) | All 106,444 BLA and 109,395 pPC peaks; separate from DEG-linked analyses |
| [Reviewer analysis report](reports/pdf/SOC_reviewer_analysis_results_20261108.pdf) | RNA/ATAC coordination, expanded DEG-linked motif tests and footprinting audit |

## Directory map

| Folder | Contents |
| --- | --- |
| `manuscript/` | Local manuscript and reviewer correspondence |
| [data/](data/README.md) | Library metadata and locations for the two local Seurat inputs |
| [scripts/](scripts/README.md) | Analysis entry points, report builders, original R scripts and footprinting shell pipeline |
| [results/](results/README.md) | Seven analysis bundles with tables, figures and run records |
| [reports/](reports/README.md) | Final PDFs and spreadsheets; links to selected tables and figure folders |
| [archive/organization_20261108/](archive/organization_20261108/README.md) | Previous workspace description and relocation records |
| `tmp/` | Temporary output and PDF render checks |

Run analysis scripts from this project root. Consult the [script index](scripts/README.md) and the relevant analysis bundle before choosing a workflow.

## Existing paths still work

To rerun models, place the two Seurat inputs in `data/rds/`. The root `BLA_VGLUT1.rds` and `PC_VGLUT1.rds` links point there. Both `output/` and `outputs/` link to `reports/`, and `reports/vglut1_dar_excel` links to `reports/spreadsheets/` for existing commands and checksum manifests.

## Preservation and HPC

The 8 November 2026 reorganization verified the original files by SHA256. Its manifests inventory the full local workspace, including manuscript materials, software installations and intermediate files. Git carries the analysis code, completed results, figures and run records.

- [Verification record](archive/organization_20261108/verification.json)
- [Original and current file locations](archive/organization_20261108/file_locations.tsv)
- [Ordered move log](archive/organization_20261108/moves.json)

The verified HPC copy of the all-peak analysis remains at `/gpfs/home/tqin/organized/projects/SOC_all_peaks_motifs_20261108`. Its computational paths are unchanged.
