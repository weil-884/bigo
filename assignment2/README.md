# Assignment 2 — CYP3A4 Inhibition Prediction

[github.com/weil-884](https://github.com/weil-884)

Binary classification of CYP3A4 inhibition from molecular structure, on the
**CYP3A4_Veith** benchmark (12,328 molecules) from Therapeutics Data Commons.

The main result is methodological: the random train/test split that ships with
the dataset is chemically leaky — 77.7% of test molecules have a close
structural analogue in training — so a Bemis-Murcko scaffold split was built
instead. It drops the measured ROC-AUC from 0.877 to 0.816, which is the honest
estimate of performance on new chemistry.

## Files

| File | |
|---|---|
| `assignment2.ipynb` | the full pipeline, Tasks 1–6 |
| `report.tex` / `report.pdf` | the written report |
| `report.md` | the same report in markdown |
| `explainer.md` | the ML concepts behind each step, written out at length |
| `figures/` | plots used by the report |

## Running it

```bash
pip install numpy pandas matplotlib seaborn scikit-learn umap-learn rdkit xgboost
pip install PyTDC==0.3.6 --no-deps
jupyter lab assignment2.ipynb
```

`PyTDC` must be pinned: 0.4+ depends on `tiledbsoma`, which needs a C++
toolchain and does not build on Windows. The dataset downloads itself into
`data/` on the first run. Fitting all four model/split combinations takes about
13 seconds on 8 cores; the UMAP projection is the slowest step.

## Results

| Model | Split | ROC-AUC | PR-AUC | Accuracy | Sensitivity | Specificity |
|---|---|---|---|---|---|---|
| RF | Random | 0.877 | 0.839 | 0.792 | 0.636 | 0.901 |
| XGB | Random | 0.872 | 0.835 | 0.789 | 0.689 | 0.859 |
| RF | Scaffold | 0.816 | 0.772 | 0.713 | 0.487 | 0.893 |
| XGB | Scaffold | 0.813 | 0.777 | 0.731 | 0.610 | 0.828 |

XGBoost is the recommended model: it keeps far more of its sensitivity when
moving to unseen scaffolds (0.610 vs the Random Forest's 0.487).
