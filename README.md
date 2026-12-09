# Introduction to Bioinformatics and Computational Genomics

Coursework for *Wstęp do Bioinformatyki i Genomiki Obliczeniowej*, Warsaw
University of Technology, 2026. Three assignments, each a self-contained
notebook with a written report.

| | Topic | Report |
|---|---|---|
| **[Assignment 1](assignment1/)** | Differential expression in GEO data, then BLAST, alignment and clustering of the resulting protein family | [report.pdf](assignment1/report.pdf) |
| **[Assignment 2](assignment2/)** | Predicting CYP3A4 inhibition from molecular structure; scaffold splits, Random Forest and XGBoost | [report.pdf](assignment2/report.pdf) |
| **[Assignment 3](assignment3/)** | Hi-C analysis: TAD detection, CTCF motif enrichment, integration with ChIP-seq and ATAC-seq | [report.pdf](assignment3/report.pdf) |

Assignment 1 is joint work with
[github.com/KacperPiotrowski3](https://github.com/KacperPiotrowski3);
Assignments 2 and 3 are mine.

All three were submitted and graded. Assignments 1 and 3 carry post-submission
code fixes, described in their READMEs and marked in the notebooks — the stored
cell outputs still come from the submitted run, so re-running will not reproduce
every number exactly.

## Layout

```
assignment1/   GEO expression data -> protein function and sequence relationships
assignment2/   CYP3A4 inhibition prediction
assignment3/   Hi-C analysis and 1D genomic data integration
```

Each folder holds its notebook, `report.tex` and `report.pdf`, a README, and the
`figures/` the report uses.

Lecture slides, the task handouts and the lecturer's lab repository are not
included here — they are not mine to redistribute. The labs are public at
[maciek-wisniewski/intro_to_bioinf_and_comp_gen_2026](https://github.com/maciek-wisniewski/intro_to_bioinf_and_comp_gen_2026).

## Running the notebooks

Python 3.11. Each assignment needs its own packages:

```bash
# Assignment 1
pip install numpy pandas matplotlib scipy scikit-learn umap-learn biotite biopython GEOparse

# Assignment 2  — pin PyTDC: 0.4+ needs tiledbsoma, which will not build on Windows
pip install numpy pandas matplotlib seaborn scikit-learn umap-learn rdkit xgboost
pip install PyTDC==0.3.6 --no-deps

# Assignment 3
pip install numpy pandas matplotlib seaborn scipy
```

Three packages commonly suggested for this course do **not** work on Windows and
are avoided throughout: `pyBigWig` and `pybedtools` (use BED/narrowPeak files
parsed with pandas instead) and `hic-straw` (it needs libcurl and MSVC).

## Data

Input data is not committed, only the figures produced from it.

* **Assignment 1** re-downloads its GEO series automatically. The BLASTp step
  queries NCBI over the network and takes several minutes.
* **Assignment 2** re-downloads its dataset through TDC automatically.
* **Assignment 3** needs six files fetched by hand — see
  [assignment3/README.md](assignment3/README.md) for the source of each.

## Rebuilding the reports

The reports are plain LaTeX with no bibliography, so a single pass with any
engine is enough:

```bash
tectonic -X compile report.tex     # or: pdflatex report.tex
```
