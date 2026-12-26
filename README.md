# COMPASS

COMPASS (COMPosite Activity Scoring System) projects signed gene signatures onto transcriptomic data and returns one interpretable score per sample, without training on outcomes. This repository holds the notebooks, data and scores behind the paper "COMPASS enables cross-cohort projection of gene signatures as digital biomarkers".

- Web application, to score your own data without code: https://compass.health.ucsd.edu/
- Archived copy of this repository: https://doi.org/10.5281/zenodo.25651676

## Contents

- `reproduce/`: one Jupyter notebook per figure and supplementary table, the input data and the COMPASS scores of every analysis
- `examples/`: expression matrices and gene signatures to try in the web application

The code of the web application and the function that calculates the composite score are not part of this repository. The Methods of the paper describe the score.

## Run the notebooks

```bash
cd reproduce
python3.11 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt jupyterlab
jupyter lab
```

## Preparing expression matrices

COMPASS-Prep (https://compassprep.precsn.com/) builds expression matrices from public repositories (https://github.com/sasinha7290/GEO2COMPASS) and from raw sequencing reads (https://github.com/sasinha7290/RAW-2-COMPASS).

## License

Free for educational, research and non-profit use; commercial use needs permission from the UC San Diego Office of Innovation and Commercialization (see `LICENSE`). The public datasets in `reproduce/` and `examples/` are not covered by `LICENSE`; they keep the terms of their sources, which `reproduce/README.md` lists under "Terms of the data".

## Citation

Please cite the paper and the archived copy (`CITATION.cff`).

Sinha S, Bhattacharjee R, Parthasarathy P, Ghosh P. COMPASS enables cross-cohort projection of gene signatures as digital biomarkers.
