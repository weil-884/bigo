# Assignment 3 — Hi-C Data Analysis and 1D Integration

[github.com/weil-884](https://github.com/weil-884)

3D genome analysis of **chr19** in **GM12878** (hg19), from Rao et al. 2014
in-situ Hi-C at 25 kb resolution: contact heatmap, TAD detection by insulation
score, CTCF motif enrichment at boundaries, and integration with ENCODE CTCF
ChIP-seq and ATAC-seq peaks.

## Files

| File | |
|---|---|
| `assignment3.ipynb` | the full pipeline, Tasks 1–4 |
| `report.tex` / `report.pdf` | the written report |
| `figures/` | plots used by the report |

## What was done

| Task | Method | Result |
|---|---|---|
| 1. Hi-C visualisation | Dense KR matrix from a Juicer dump, `log1p` heatmap | Clear TAD blocks and compartment checkerboard |
| 2. TAD detection | Insulation score, 500 kb window, local minima below the 15th percentile | 42 boundaries; 39 of them (93%) within 50 kb of a Rao 2014 Arrowhead boundary, though those cover only 84/551 (15%) of the reference set |
| 3. CTCF motifs | PWM scan (JASPAR MA0139.1), ±50 kb around boundaries vs random windows, Mann-Whitney U | 1.7× enrichment, p = 0.012 — but see the threshold bug below |
| 4. 1D integration | ENCODE CTCF ChIP-seq and ATAC-seq narrowPeak, parsed with pandas | CTCF 1.10× (p = 0.32), ATAC 1.12× (p = 0.17); neither reaches significance |
| 5. Loops | — | Optional, not attempted |

## Running it

```bash
pip install numpy pandas matplotlib seaborn scipy
jupyter lab assignment3.ipynb
```

The input data is **not** in the repository, only the figures made from it.
Create a `data/` directory and fetch these six files first:

| File in `data/` | Source |
|---|---|
| `chr19_25kb_KR.txt` | Juicer Tools dump of the Rao 2014 GM12878 in-situ combined `.hic`:<br>`java -jar juicer_tools.jar dump observed KR https://hicfiles.s3.amazonaws.com/hiseq/gm12878/in-situ/combined.hic 19 19 BP 25000 chr19_25kb_KR.txt`<br>(the jar comes from the [aidenlab/juicer](https://github.com/aidenlab/juicer) releases) |
| `GM12878_Arrowhead_domainlist.txt.gz` | GEO [GSE63525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525), supplementary file `GSE63525_GM12878_primary+replicate_Arrowhead_domainlist.txt.gz` (rename it) |
| `chr19.fa.gz` | UCSC hg19: `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr19.fa.gz` |
| `CTCF.jaspar` | [JASPAR MA0139.1](https://jaspar.elixir.lu/matrix/MA0139.1/), in JASPAR format |
| `CTCF_GM12878_peaks.bed.gz` | ENCODE, GM12878 CTCF ChIP-seq narrowPeak (the exact accession was not recorded) |
| `ATAC_GM12878_peaks.bed.gz` | ENCODE `ENCFF748UZH`, GM12878 ATAC-seq narrowPeak (rename it) |

The first run builds a `.npy` cache of the contact matrix from the text dump, so
later runs start quickly.

## Notes on method

* **Insulation score over the directionality index** — simpler to implement and
  the more commonly used of the two.
* **Hi-C I/O on Windows** — `hic-straw` will not build (it needs libcurl and
  MSVC). `hictkpy` has wheels and works, but the final notebook simply reads a
  Juicer Tools text dump.
* **`pyBigWig` and `pybedtools` do not work on Windows** — use narrowPeak/BED
  files parsed with pandas rather than bigWig signal tracks.
* KR normalisation leaves NaN bins in low-mappability regions; they are dropped
  when the dense matrix is built.

## Post-submission fix

The CTCF motif scan in Task 3 used a score cut-off of `0.8 * max_score`. Since a
PWM's minimum score is strongly negative, that is a far harsher cut than the
conventional *relative* score, which rescales the achievable range to [0, 1]. It
matched only 116 sites across the whole chromosome — CTCF should give
thousands — which is why the mean motif count per window came out near 0.3. The
notebook now uses the relative score; re-run Task 3 for usable numbers. The
stored cell outputs, and the figures and numbers in the report, are still from
the submitted run.
