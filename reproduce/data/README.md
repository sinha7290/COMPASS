# Data

Expression matrices have genes in rows and samples in columns. Signature files have two columns, Gene and Weight (1 = up, -1 = down). Large matrices are split in parts.

| Folder | Content | Source |
|---|---|---|
| `compass_scores/` | COMPASS scores of all analyses, StepMiner thresholds of the scores (`thresholds.csv`) | this study |
| `fig2/` | matrices, sample groups and signatures of Fig. 2 | GEO; signatures in Supplementary Data 1 |
| `fig6/` | signature-dataset pairs | Supplementary Table S3 |
| `sepsis_11gene/` | sepsis datasets, 11-gene signature | GEO; Sweeney 2015 |
| `GSE310929/` | sepsis dataset with survival, 12-gene mortality signature | GEO; Sweeney 2018 |
| `GSE83083/` | matrix, batch and condition | GEO |
| `TCGA_crossplatform/` | 529 tumors, RNA-seq and Agilent | UCSC Xena |
| `TCGA_BRCA/` | RNA-seq, clinical data, survival (TCGA-CDR) | UCSC Xena |
| `METABRIC/` | expression and clinical data | cBioPortal |
| `PAM50/` | PAM50 centroids and signed signatures | genefu |

METABRIC and Agilent values have six significant digits, with missing values filled with the gene median.
