# Assignment 2 — CYP3A4 Inhibition Prediction
**Course:** Introduction to Bioinformatics and Computational Genomics  
**Dataset:** CYP3A4_Veith (TDC — ADME, single_pred)  
**Task type:** Binary Classification — Inhibitor (1) vs Non-inhibitor (0)

---

## 0. Introduction

Cytochrome P450 3A4 (CYP3A4) is one of the most important drug-metabolising enzymes in the human body, responsible for the breakdown of roughly 50% of all clinically used drugs. Predicting whether a new drug candidate inhibits CYP3A4 is a critical step in early-stage drug development: inhibition can cause dangerous drug–drug interactions when multiple medications are taken together. This assignment builds a machine learning pipeline to predict CYP3A4 inhibition from molecular structure alone, using the CYP3A4_Veith benchmark dataset.

The overall pipeline follows these steps: load and validate the data → analyse chemical space → design a chemically meaningful data split → explore structure–activity relationships → train and evaluate classifiers.

---

## 1. Dataset Description

**Source and access.** The dataset was downloaded using the Therapeutics Data Commons (TDC) Python library (`PyTDC v0.3.6`). TDC is a standardised resource for machine learning benchmarks in drug discovery. We installed `PyTDC==0.3.6` specifically (rather than the latest version) because newer versions depend on `tiledbsoma`, a package that requires C++ build tools and fails to compile on Windows without additional setup.

**Dataset contents.** The CYP3A4_Veith dataset contains 12,328 molecules represented as SMILES strings (Simplified Molecular Input Line Entry System — a text-based notation for molecular structure), each labelled as either a CYP3A4 inhibitor (Y=1) or non-inhibitor (Y=0).

| Split | Molecules |
|---|---|
| Train | 8,629 |
| Validation | 1,233 |
| Test | 2,466 |
| **Total** | **12,328** |

**Class balance:**
- Non-inhibitors (Y=0): 7,218 molecules (58.5%)
- Inhibitors (Y=1): 5,110 molecules (41.5%)

The dataset is moderately imbalanced, with roughly 3:2 non-inhibitors to inhibitors. This imbalance is mild enough not to require resampling, but it does mean accuracy alone is an insufficient metric — we also report sensitivity and specificity separately.

**Physicochemical descriptors.** We used RDKit (an open-source cheminformatics library) to compute four descriptors for each molecule:

| Descriptor | Non-inhibitors (mean) | Inhibitors (mean) |
|---|---|---|
| Molecular Weight (MW) | 329.85 Da | 390.13 Da |
| ALogP (lipophilicity) | 2.28 | 3.71 |
| Heavy Atom Count (HAC) | ~22 | ~28 |
| Ring Count | 2.77 | 3.60 |

Even from these simple descriptors, inhibitors are clearly larger and more lipophilic than non-inhibitors — consistent with what is known about the CYP3A4 binding pocket, which is large and hydrophobic.

---

## 2. Dataset Quality

### 2.1 SMILES Validation

All 12,328 SMILES strings were successfully parsed by RDKit (`Chem.MolFromSmiles`). A SMILES string that returns `None` from RDKit indicates a malformed or chemically invalid structure. Finding zero invalid SMILES means the dataset requires no molecule-level filtering.

### 2.2 Duplicate Detection

We computed canonical SMILES for every molecule (a unique, standardised string representation of a molecular graph, independent of how it was originally written) and checked for duplicates. We also checked whether any duplicate structures carried conflicting labels (one entry labelled inhibitor, another labelled non-inhibitor for the same molecule — this would indicate noisy measurement data).

**Result:** 0 duplicate structures found; 0 label conflicts. TDC had already deduplicated the dataset prior to release.

### 2.3 Stereochemistry Analysis

Stereochemistry describes the 3D arrangement of atoms. Many drug molecules have stereocenters (chiral atoms) or double bonds that can adopt different geometric configurations (E/Z), and these differences can dramatically change biological activity.

We used RDKit's `FindPotentialStereo` to identify molecules where stereochemistry is not fully specified:

- **1,752 molecules (14.2%)** have at least one unspecified stereocenter
- **392 molecules (3.2%)** have undefined E/Z double bond geometry

These ambiguities were distributed across both inhibitors and non-inhibitors, suggesting this is a data recording issue rather than a class-specific bias.

**Decision:** We retained all molecules with ambiguous stereochemistry. Removing ~17% of the dataset would significantly reduce training data, and since the ambiguity is spread uniformly across classes, it is unlikely to introduce systematic bias. However, this is a known limitation — models trained on this data cannot distinguish between stereoisomers, and predictions may be unreliable for molecules where stereochemistry matters for CYP3A4 binding.

**Technical note:** The undefined E/Z stereo (STEREOANY type) caused a `RuntimeError` in RDKit 2026.03.1 when computing Bemis-Murcko scaffolds. We worked around this by clearing problematic bond stereo flags before scaffold computation, catching exceptions with a try-except block.

---

## 3. Chemical Space Analysis

### 3.1 Molecular Fingerprints and UMAP

To visualise the chemical space of the dataset, we first needed to convert molecules into a numerical representation that a dimensionality reduction algorithm can process. We used **Morgan fingerprints** (also called ECFP — Extended Connectivity Fingerprints), generated with RDKit's `rdFingerprintGenerator.GetMorganGenerator` (radius=2, 2048 bits). 

Morgan fingerprints work by encoding the local chemical environment around each atom out to a given radius. Each molecule becomes a binary vector of 2048 bits, where each bit represents the presence or absence of a particular structural pattern. Radius 2 is the standard choice for drug-likeness tasks (roughly equivalent to ECFP4 in the literature).

We used the modern `rdFingerprintGenerator` API rather than the older `AllChem.GetMorganFingerprintAsBitVect`, which is deprecated in recent RDKit versions.

We then reduced the 2048-dimensional fingerprint space to 2 dimensions using **UMAP** (Uniform Manifold Approximation and Projection, `umap-learn` library). UMAP preserves the local neighbourhood structure of high-dimensional data, meaning molecules that are structurally similar in fingerprint space will appear close together in the 2D projection.

**[Figure 1: UMAP coloured by activity label — see `figures/umap_plots.png`]**

The UMAP plot reveals:
- Inhibitors (red) and non-inhibitors (blue) are **heavily intermixed** throughout chemical space. There is no region of the map that is exclusively one class. This confirms that the classification problem is not trivially separable by structural similarity alone.
- The dataset contains one large main cluster and several smaller satellite clusters, each containing both classes in similar proportions.
- The model will need to detect subtle structural patterns, not simply distinguish globally different chemical families.

### 3.2 Evaluating the Quality of the Provided Split

TDC provides a pre-defined random train/valid/test split. Before accepting it, we assessed whether this split is chemically meaningful — i.e., whether the test set contains genuinely new chemistry that the model has not encountered.

We computed the maximum Tanimoto similarity between each test molecule and all training molecules. Tanimoto similarity measures the overlap between two fingerprints: a value of 1.0 means identical, 0.0 means completely different, and ~0.4 is generally considered the threshold for "high structural similarity" in cheminformatics.

| Metric | Value |
|---|---|
| Mean max Tanimoto (test→train) | **0.565** |
| Median | 0.530 |
| Fraction with similarity > 0.4 | **77.7%** |

Nearly 78% of test molecules have a very close structural analogue in the training set. This means the model is being evaluated on molecules it has effectively "seen before" in a slightly different form, making the performance metrics artificially optimistic.

**[Figure 2: UMAP coloured by split (random) — see `figures/umap_plots.png`]**

The UMAP plot shows train, validation, and test molecules completely interleaved across the entire chemical space — consistent with the Tanimoto finding.

### 3.3 Scaffold Split — A More Honest Evaluation

To create a more chemically meaningful split, we implemented a **Bemis-Murcko scaffold split**. A Bemis-Murcko scaffold is the core ring system of a molecule with all side chains removed — the "skeleton." Molecules with the same scaffold belong to the same chemical series and are likely to have similar SAR (structure–activity relationships).

The scaffold split works by:
1. Computing the Murcko scaffold for each molecule using `rdkit.Chem.Scaffolds.MurckoScaffold`
2. Grouping molecules by scaffold
3. Assigning entire scaffold groups to train, validation, or test — never splitting a scaffold group across sets

This ensures that no molecule in the test set has a scaffold already seen in training.

**Results:**
- 7,428 unique scaffolds identified across 12,328 molecules
- ~60% of molecules have a unique scaffold (only one molecule with that skeleton)
- Scaffold split: Train 9,863 | Valid 1,233 | Test 1,232

| Metric | Random Split | Scaffold Split |
|---|---|---|
| Mean max Tanimoto (test→train) | 0.565 | **0.482** |
| Median | 0.530 | 0.453 |
| Fraction > 0.4 | 77.7% | **67.3%** |

The scaffold split reduces chemical overlap by approximately 15%. The improvement is moderate rather than dramatic, which is explained by the high scaffold diversity of this dataset: when 60% of molecules have a unique scaffold, those molecules will be assigned to train/valid/test at random regardless of scaffold constraints, limiting how much separation the method can achieve. In datasets with more repetitive scaffold families (e.g., dense analogue series), the improvement would be much larger.

**[Figure 3: UMAP side-by-side comparison of random vs scaffold split — see `figures/umap_splits_comparison.png`]**

The side-by-side UMAP shows visible cluster-level separation in the scaffold split: some of the satellite clusters appear predominantly in one partition, whereas the random split shows complete mixing everywhere.

---

## 4. Dataset Diversity and Structure–Activity Relationships

### 4.1 Descriptor Distributions

We visualised the distribution of four physicochemical descriptors separately for inhibitors and non-inhibitors.

**[Figure 4: Descriptor distributions by class — see `figures/diversity_distributions.png`]**

Across all four descriptors (MW, ALogP, Heavy Atom Count, Ring Count), the inhibitor distribution is shifted to higher values compared to non-inhibitors. The distributions overlap substantially, confirming the UMAP finding that this is not a trivially separable problem. However, the systematic shift across all descriptors provides real signal for the classifier.

This pattern is chemically interpretable: CYP3A4 has an unusually large, flexible binding pocket that preferentially accommodates larger, more lipophilic molecules. Smaller, more polar molecules tend not to bind and are therefore more likely to be non-inhibitors.

### 4.2 SAR Correlation Heatmap

We computed a Pearson correlation matrix between the four descriptors and the activity label (Y).

**[Figure 5: Descriptor–activity correlation heatmap — see `figures/sar_heatmap.png`]**

Key observations:
- **ALogP** is the strongest individual predictor of inhibition (r = 0.36). Lipophilicity is the most informative single descriptor — confirming the hydrophobic nature of CYP3A4 binding.
- MW, HAC, and ring count all weakly correlate with activity (r ≈ 0.27–0.30).
- **MW and HAC are nearly redundant** (r = 0.96 with each other) — they both measure molecular size. Using both in a model adds little extra information.
- The maximum single-descriptor correlation with activity is only 0.36. This means no single descriptor is sufficient for prediction on its own — the model must capture non-linear combinations of features. This is precisely why tree-based methods (Random Forest, XGBoost) are appropriate: they naturally capture feature interactions.

---

## 5. Model Training and Evaluation

### 5.1 Feature Representation

We used Morgan fingerprints (radius=2, 2048 bits) as the input features for all models. This is the same fingerprint used for UMAP, so the model operates on the same structural representation used throughout the analysis. Each molecule is represented as a 2048-dimensional binary vector. This is a standard, well-validated choice for molecular property prediction.

We chose not to include physicochemical descriptors (MW, ALogP, etc.) as additional features, because the correlation analysis showed they carry limited additional information beyond what is already encoded in the fingerprints.

### 5.2 Models

We trained two classifiers:

**Random Forest (RF):** An ensemble of 200 decision trees, each trained on a random subset of molecules and features. RF is robust, interpretable, and works well on binary fingerprint data with no feature scaling required. Implemented via `sklearn.ensemble.RandomForestClassifier`.

**XGBoost:** A gradient-boosted ensemble of 200 trees, trained sequentially where each tree corrects the errors of the previous. XGBoost often achieves slightly better generalisation than RF and handles class imbalance more gracefully. Implemented via `xgboost.XGBClassifier`.

Both models were trained on the training partition of both splits (random and scaffold), and evaluated on the corresponding test partition. The validation split was not used (we did not perform hyperparameter tuning, so no validation-based model selection was needed — a limitation noted below).

Training time was approximately 13 seconds for all four model-split combinations, using parallel CPU computation (`n_jobs=-1`, AMD Ryzen 7840S, 8 cores).

### 5.3 Results

| Model | Split | ROC-AUC | PR-AUC | Accuracy | Sensitivity | Specificity |
|---|---|---|---|---|---|---|
| RF  | Random   | 0.877 | 0.839 | 0.792 | 0.636 | 0.901 |
| XGB | Random   | 0.872 | 0.835 | 0.789 | 0.689 | 0.859 |
| RF  | Scaffold | 0.816 | 0.772 | 0.713 | 0.487 | 0.893 |
| XGB | Scaffold | 0.813 | 0.777 | 0.731 | 0.610 | 0.828 |

**Metrics explained:**
- **ROC-AUC:** Area under the Receiver Operating Characteristic curve. Measures the model's ability to rank inhibitors above non-inhibitors. 1.0 = perfect, 0.5 = random.
- **PR-AUC:** Area under the Precision-Recall curve. More informative than ROC-AUC when class imbalance is present.
- **Sensitivity (Recall):** Fraction of true inhibitors correctly identified. Low sensitivity = many inhibitors missed.
- **Specificity:** Fraction of true non-inhibitors correctly identified.

**[Figure 6: ROC curves for all four model-split combinations — see `figures/roc_curves.png`]**

### 5.4 Interpretation

**Random split is inflated.** As predicted by the Tanimoto analysis, performance on the random split is consistently higher than on the scaffold split across all metrics. The ROC-AUC drops ~6–7 points when moving to the scaffold split. This drop represents the "true cost" of the leaky random split: the model was getting credit for recognising near-duplicate molecules, not for genuine generalisation.

**Scaffold split gives the honest estimate.** ROC-AUC of 0.813–0.816 on the scaffold split is the more realistic estimate of how these models would perform on genuinely new chemical series. This is still a strong result — well above the 0.5 baseline.

**XGBoost generalises better than RF.** The most striking difference between models is in sensitivity on the scaffold split: RF drops from 0.636 to 0.487 (missing more than half of inhibitors), while XGBoost drops from 0.689 to 0.610. Random Forest appears to memorise scaffold-specific patterns more than XGBoost, which has better built-in regularisation.

**High specificity across all settings.** All models correctly identify non-inhibitors with ~88–90% specificity. The models are more reliable at "ruling out" inhibition than at "confirming" it — relevant for drug screening where false positives are costly.

**Recommended model:** XGBoost trained on the scaffold split (ROC-AUC 0.813) provides the most honest and practically useful performance estimate.

---

## 6. Limitations and Critical Discussion

### Stereochemistry

14.2% of molecules have unspecified stereocenters and 3.2% have undefined E/Z geometry. The model treats enantiomers and geometric isomers identically — two molecules that differ only in stereochemistry will produce the same fingerprint and the same prediction, even if their biological activities differ substantially. For a dataset this size, this is an accepted trade-off, but it should be declared.

### Validation Set Unused

TDC provides a three-way split (train/valid/test). We used the validation set only implicitly — it was included in the scaffold split's training portion. Ideally, the validation set would be used for hyperparameter tuning (e.g., choosing the number of trees, tree depth, or learning rate), with the test set used only once for final evaluation. Since we used default-ish hyperparameters without tuning, this did not introduce test set leakage, but the models may not be optimally configured.

### Feature Choice

We used only Morgan fingerprints. Including physicochemical descriptors (MW, ALogP, etc.) as additional features may marginally improve performance. More sophisticated descriptors computed with tools like `mordred` (a comprehensive descriptor library) could also be explored.

### Scaffold Split Limitations

With 60% of molecules having a unique scaffold, the scaffold split cannot guarantee chemical diversity in the test set for all molecules. True prospective performance (on molecules with genuinely new scaffolds) may be even lower than the 0.813 ROC-AUC we measured.

### Model Interpretability

Neither Random Forest nor XGBoost provides human-interpretable explanations of predictions in the way that simpler models (e.g., logistic regression) do. Tools like SHAP values could be used to identify which fingerprint bits are most influential, providing some post-hoc interpretability, but this was beyond the scope of this assignment.

---

## 7. Conclusions

We built a complete machine learning pipeline for CYP3A4 inhibition prediction from the CYP3A4_Veith benchmark dataset. The key findings were:

1. **The dataset is clean** — no invalid SMILES, no duplicate molecules, no label conflicts. However, ~17% of molecules have ambiguous stereochemistry, which is a limitation to declare.

2. **The default random split is chemically misleading.** 77.7% of test molecules have a highly similar analogue in training (Tanimoto > 0.4). A Bemis-Murcko scaffold split reduces this overlap to 67.3% and provides a more realistic evaluation.

3. **CYP3A4 inhibitors are larger and more lipophilic.** This is visible in descriptor distributions and confirmed by the SAR correlation analysis (ALogP is the strongest single predictor, r = 0.36).

4. **Both RF and XGBoost achieve ROC-AUC ~0.81–0.88,** depending on the evaluation split. The honest scaffold-split performance (AUC ~0.813) suggests these models genuinely learn CYP3A4 pharmacophore patterns from fingerprints alone, but with meaningful limitations in sensitivity.

5. **XGBoost is the recommended model** — it generalises better to new scaffolds, particularly in sensitivity (detecting actual inhibitors).

---

## Tools and Libraries Used

| Tool | Purpose |
|---|---|
| **PyTDC v0.3.6** | Dataset download and standard split |
| **RDKit** | SMILES validation, descriptor calculation, Morgan fingerprints, Murcko scaffolds |
| **UMAP (`umap-learn`)** | Chemical space dimensionality reduction |
| **scikit-learn** | Random Forest, evaluation metrics |
| **XGBoost v3.2.0** | Gradient-boosted tree classifier |
| **pandas / numpy** | Data manipulation |
| **matplotlib / seaborn** | Visualisation |
