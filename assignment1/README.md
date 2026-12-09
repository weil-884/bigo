# Assignment 1 — From GEO Data to Protein Function and Sequence Relationships

[github.com/KacperPiotrowski3](https://github.com/KacperPiotrowski3), [github.com/weil-884](https://github.com/weil-884)

A pipeline from a public expression experiment to a protein family: find
differentially expressed genes in GEO series **GSE109169** (25 matched
breast tumour / adjacent normal pairs), pull the transcript of one of them from
NCBI, translate it, identify it with BLASTp, align it against its closest
homologs, and cluster 101 related proteins by pairwise alignment score.

The selected gene, **FIGF**, is confirmed as vascular endothelial growth factor D
(VEGF-D) and is strongly downregulated in tumour tissue.

## Files

| File | |
|---|---|
| `assignment1.ipynb` | the full pipeline, Tasks 1–6 |
| `tools_for_assignment1.py` | helper functions the notebook imports |
| `report.tex` / `report.pdf` | the written report |
| `figures/` | plots used by the report |
| `*_cds.fasta`, `*_protein.fasta` | sequences retrieved and translated in Tasks 2–3 |

## Running it

```bash
pip install numpy pandas matplotlib scipy scikit-learn umap-learn biotite biopython GEOparse
jupyter lab assignment1.ipynb
```

Everything downloads itself. Two cells are slow: the BLASTp query in Task 4
(a remote NCBI job, several minutes) and the 5050 pairwise alignments in Task 6.
The GEO series is cached in `geo_data/` after the first run.

## Post-submission fixes

The stored cell outputs are from the submitted run. Two bugs were corrected
afterwards, so re-running produces slightly different numbers:

* **log2 fold change.** It was computed as `log2(mean_cancer / mean_normal)`, but
  array values are already log2, so the correct statistic is the difference of
  means. The old formula understates the effect size; signs and the p-value
  ranking are unaffected.
* **Protein length.** The terminal stop-codon symbol was counted as a residue
  (FIGF reported as 355 aa instead of 354); it is now stripped.
