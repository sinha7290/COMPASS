# Notebooks

One notebook per figure and supplementary table of the paper.

| Notebook | Content |
|---|---|
| `Fig1` | RNA-seq vs Agilent scores in TCGA, ComBat on GSE83083 |
| `Fig2` | published signatures in independent datasets |
| `Fig3`, `FigS3` | sepsis signature: GSVA, ssGSEA and COMPASS |
| `Fig4` | bootstrap comparison, sepsis and PAM50 |
| `Fig5` | sepsis mortality and breast cancer relapse |
| `Fig6` | countries, provenance and prior use of the 39 signature-dataset pairs |
| `FigS1` | results shown in the web application screenshots |
| `FigS2` | batch correction |
| `FigS4`, `FigS5`, `FigS6` | METABRIC survival analyses |
| `TableS1` to `TableS5` | supplementary tables |

The notebooks print the numbers of all panels and draw some of them. Shared functions are in `utils.py`, input files in `data/`.

## Run

Python 3.11. InMoose needs a C++ compiler.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt jupyterlab
jupyter lab
```

Most notebooks take less than a minute; `Fig4`, `Fig5` and `TableS4` take a few minutes because of GSVA.

## COMPASS scores

The scores of every analysis are in `data/compass_scores/`. The function that calculates them is not part of this repository. To score other data, use the web application: https://compass.health.ucsd.edu/

## Terms of the data

`LICENSE` covers the notebooks and the code. The datasets keep the terms of their sources; please cite the original publications.

- TCGA-BRCA: open-access data from UCSC Xena. Please acknowledge the TCGA Research Network (https://www.cancer.gov/ccg/research/genome-sequencing/tcga/using-tcga-data/citing).
- METABRIC: cBioPortal study brca_metabric (PMIDs 22522925, 27161491, 30867590), distributed under the Open Database License (https://opendatacommons.org/licenses/odbl/). The files here are an adapted copy (six significant digits, 16 missing values filled with the gene median, subsets) and are shared under the same license.
- GEO series: listed in Supplementary Table S3; the rights stay with the submitters.
