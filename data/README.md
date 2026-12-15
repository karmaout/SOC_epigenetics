# Analysis inputs

| File | Role |
| --- | --- |
| `rds/BLA_VGLUT1.rds` | Local processed BLA VGLUT1 Seurat object |
| `rds/PC_VGLUT1.rds` | Local processed pPC VGLUT1 Seurat object |
| [library_read_counts.tsv](metadata/library_read_counts.tsv) | Original library read-count metadata |

These RDS files are processed inputs, not raw sequencing reads. Their contents were preserved during organization. Root-level RDS links keep the existing scripts and historical manifests usable.

The [direct RDS peak-universe check](../results/all_peaks_motifs_20261108/RDS_peak_universe_check.tsv) records 4,311 BLA and 9,241 pPC cells, with 106,444 and 109,395 ATAC peaks respectively. Analysis-specific copied annotations and sequence inputs remain inside their original result bundles.
