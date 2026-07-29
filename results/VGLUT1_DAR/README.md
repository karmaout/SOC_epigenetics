# VGLUT1 differential accessibility analysis

## Design

- Brain regions were analyzed separately: BLA and piriform cortex (PC).
- Acquisition contrast: `P_A - U_A`.
- Retrieval contrast: `P_R - U_R`.
- Each behavior group contains three biological-replicate libraries.
- ATAC peak counts were summed within each library (pseudobulk).
- Low-count peaks were removed with `edgeR::filterByExpr`.
- Library sizes were normalized with TMM.
- Differential accessibility was tested with edgeR's robust quasi-likelihood
  negative-binomial model.
- Positive log2 fold change means greater accessibility in the paired group.
- Volcano-plot significance requires FDR < 0.05 and absolute log2FC >= 0.5.
- Peak labels are the nearest annotated gene when available; proximity does not
  establish that a peak regulates that gene.

## Results

| Region | Contrast | Peaks tested | Higher in paired | Higher in unpaired |
|---|---:|---:|---:|---:|
| BLA | Acquisition | 67,677 | 2 | 0 |
| BLA | Retrieval | 73,869 | 0 | 0 |
| PC | Acquisition | 98,922 | 1 | 0 |
| PC | Retrieval | 97,776 | 0 | 0 |

The acquisition DARs in both regions are nearest to `Fam111a`. No retrieval
peaks pass the prespecified FDR and effect-size thresholds.

## Inputs

- `BLA_VGLUT1.rds`: MD5 `b6be3fa1c214e942d3eb7e34c47d288b`
- `PC_VGLUT1.rds`: MD5 `51af4ec2ba488ce3a73697f4e2b46b2c`

## Reproduce

From the repository root:

```sh
Rscript scripts/run_vglut1_dar.R \
  /Users/tianq/Desktop/BLA_VGLUT1.rds \
  /Users/tianq/Desktop/PC_VGLUT1.rds \
  results/VGLUT1_DAR
```

The `tables/` directory contains full tested-peak results, `qc/` contains
replicate cell and library-size summaries, and `plots/` contains individual
and combined volcano plots in PNG and PDF formats.
