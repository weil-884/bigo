# ML Pipeline Explainer — CYP3A4 Inhibition Prediction

This document explains **how and why** each step of the pipeline works, from raw molecular data to a trained classifier. Focus is on the ML/data science concepts, not the biology.

---

## The Big Picture

You have a dataset of ~12,000 molecules. Each molecule is either a **CYP3A4 inhibitor (label=1)** or **not (label=0)**. The goal is to train a model that, given a new molecule it has never seen, predicts which class it belongs to.

This is standard **binary classification**, but with an unusual input type: *molecules*. The core challenge is that ML models need numbers, and molecules are not numbers — so we need to convert them.

```
Raw molecule (SMILES string)
        ↓
Feature vector (numbers)
        ↓
Train classifier (Random Forest / XGBoost)
        ↓
Predict label for new molecules
```

---

## Step 1 — Representing Molecules as Numbers

### What is a SMILES string?

SMILES (Simplified Molecular Input Line Entry System) is a compact text encoding of a molecule's structure. Example:

```
CCO          → ethanol
c1ccccc1     → benzene
```

It encodes atoms, bonds, rings, and branches in a linear string. RDKit can parse these strings into a full molecular graph (atoms + bonds).

### The problem: ML needs fixed-size vectors

A SMILES string is variable-length text. You can't feed it directly into a Random Forest. You need to convert each molecule into a **fixed-length numeric vector** — a "fingerprint" or a set of **descriptors**.

---

### Option A: Morgan Fingerprints (the main approach here)

Morgan fingerprints are a type of **circular fingerprint**. The algorithm works like this:

1. For every atom in the molecule, look at its local neighbourhood up to radius `r` hops away.
2. Hash each neighbourhood into an integer.
3. Fold all integers into a **bit vector** of length `nBits` (e.g. 2048).

```
radius=2 means: for each atom, look at all atoms within 2 bonds
```

The result is a binary vector like:
```
[0, 1, 0, 0, 1, 1, 0, ..., 1]   ← 2048 entries
```

Each bit says "does this molecule contain this particular local substructure?" — essentially a bag-of-substructures representation.

**Why it works:** Molecules with similar functional groups and substructures will have similar fingerprints. Similar fingerprints → similar predictions. This captures the intuition that "similar molecules tend to have similar properties."

**Key parameters:**
- `radius=2` — captures 2-bond neighbourhoods (standard for property prediction)
- `nBits=2048` — larger = less hash collision, more memory

---

### Option B: Physicochemical Descriptors

These are single numerical properties computed from the molecular structure:

| Descriptor | What it captures |
|---|---|
| **MW** (Molecular Weight) | Overall size |
| **ALOGP** | Lipophilicity (how fat-soluble) |
| **Heavy atom count** | Size without hydrogens |
| **Ring count** | Cyclic complexity |
| **Rotatable bonds** | Molecular flexibility |

These are human-interpretable features — they connect to physical chemistry. You can use them alone or combined with fingerprints.

**Why use both?** Fingerprints capture structure; descriptors capture bulk properties. Together they give the model complementary information.

---

## Step 2 — Data Quality (Tasks 2 & 3)

Before training anything, you must audit the data. Garbage in → garbage out.

### Duplicates (Task 2)

**Problem:** The dataset may contain the same molecule twice, possibly with different labels (one record says it's an inhibitor, another says it's not). This is called **label noise** — it actively hurts model training because the model gets contradictory signals.

**Detection process:**
1. Exact string match on SMILES — catches trivial duplicates.
2. Canonical SMILES match — RDKit normalises any SMILES to a canonical form, so `CCO` and `OCC` (same molecule, different notation) become the same string. Catches representation variants.

**What to do with them:** Report them. Flag label-inconsistent ones as noisy. Depending on severity, you might drop one copy or drop both.

---

### Undefined Stereochemistry (Task 3)

**What is stereochemistry?** Some atoms in a molecule can have the same connectivity but different 3D arrangements — like left-hand vs right-hand versions of the same molecule (enantiomers). These are encoded in SMILES with `@` symbols.

**The problem:** If a molecule has stereocenters but they're unspecified (no `@`), then the SMILES represents an ambiguous mixture of both forms. The two forms might have completely different biological activity — one could be an inhibitor, the other not.

**For ML:** These ambiguous molecules are essentially mislabelled or under-specified data points. The model can't learn a reliable rule from them.

**Types to find:**
- **CHI_UNSPECIFIED** — a chiral atom with no specified handedness.
- **Undefined E/Z geometry** — a double bond with no cis/trans specification.

---

## Step 3 — Chemical Space Visualisation (Task 4.1)

### The problem: 2048-dimensional data

Morgan fingerprints are 2048-dimensional vectors. You can't plot 2048 dimensions. To see the "shape" of your dataset, you need to project it down to 2D while preserving structure.

### UMAP (Uniform Manifold Approximation and Projection)

UMAP is a **dimensionality reduction** algorithm (conceptually similar to t-SNE but faster and with better global structure preservation). It finds a 2D embedding where molecules that are similar in fingerprint space are placed close together.

```
2048-dim fingerprint space → UMAP → 2D scatter plot
```

**What to look for in the UMAP:**
- **Colour by label:** Are inhibitors and non-inhibitors in distinct regions? If yes → the features carry signal → model should work.
- **Colour by split:** Are train/test points interleaved everywhere, or is the test set in a separate corner? If test is in a separate corner → it's a harder, more realistic evaluation.

---

## Step 4 — Dataset Splitting (Tasks 4.2 & 4.3)

This is one of the most important — and most often misunderstood — steps in ML.

### Why splitting matters

You train on some data and evaluate on held-out data. The evaluation is only meaningful if the held-out data is **genuinely unseen** — i.e. the model could not have "memorised" patterns from the training set that also cover the test set.

### The problem with random splits

A random split takes molecules at random and puts 70% in train, 30% in test. The problem: **similar molecules end up in both sets**.

If molecule A is in the training set and molecule B (very similar structure) is in the test set, the model has effectively already seen molecule B. It just needs to interpolate. This gives **inflated test performance** — the model looks better than it actually is.

In drug discovery, you ultimately want to predict activity for *truly novel* chemical scaffolds. A random split doesn't test this.

### Tanimoto Similarity

Before even looking at UMAP, you can quantify overlap numerically:

```
Tanimoto(A, B) = |A ∩ B| / |A ∪ B|
```

Where A and B are the bit sets from two Morgan fingerprints. Result is between 0 (totally different) and 1 (identical).

- **High intra-train Tanimoto** = train set is redundant (lots of similar molecules)
- **High train-test Tanimoto** = test set is not truly held out

---

### Scaffold Split (Bemis-Murcko) — the better approach

A **Bemis-Murcko scaffold** is the core ring system of a molecule — its "skeleton" with all side chains removed.

```
Full molecule → strip side chains → core scaffold
```

The scaffold split works by:
1. Computing the scaffold of every molecule.
2. **Grouping molecules by scaffold.**
3. Assigning **whole scaffold groups** to either train or test — never splitting a scaffold group across both.

This means: if benzene-based molecules go to train, then all benzene-derivative test molecules are genuine out-of-distribution examples. The model has to generalise to new chemical scaffolds, which is a much harder and more realistic test.

**Trade-off:** Scaffold splits give lower (but more honest) test metrics. A model that scores 0.85 AUC on a scaffold split is more trustworthy than one scoring 0.92 on a random split.

---

## Step 5 — Diversity & SAR Analysis (Task 5)

### Diversity Analysis (5.1)

Before modelling, understand what the data looks like. Plot distributions of MW, ALOGP, ring count, etc., **separated by train/test split**. 

Key questions:
- Are the distributions similar between train and test? If not, the model may fail on test because it's in a different property range.
- Are inhibitors and non-inhibitors different in any property? This tells you whether there are "easy" features.

### Structure-Activity Relationships — SAR (5.2)

SAR is the correlation between molecular structure/properties and biological activity. Compute the **Pearson correlation** (or point-biserial, since label is binary) between each descriptor and the label. Plot as a heatmap.

**What you're looking for:**
- **High correlation descriptors** → potentially useful features. For example, if high MW strongly correlates with inhibition, MW is an informative feature.
- **Spurious correlations** → a descriptor might correlate with the label not because it's mechanistically relevant, but because of **dataset bias** (e.g. all large molecules happen to come from one chemist's dataset and are all labelled inhibitors). These will generalise poorly.

---

## Step 6 — Model Training (Task 6)

### Random Forest

A Random Forest is an **ensemble of decision trees**. Each tree is trained on a random bootstrap sample of the data, using a random subset of features at each split. Prediction is by majority vote.

**Why it works well for fingerprints:**
- Fingerprints are sparse binary vectors. Decision trees handle this natively (each split checks "is bit X = 1?").
- The ensemble averages out noise and overfitting.
- No feature scaling needed.
- Provides feature importance scores.

**Key hyperparameters:**
- `n_estimators` — number of trees (more = better but slower)
- `max_depth` — limits tree depth (prevents overfitting)
- `min_samples_leaf` — minimum samples per leaf

---

### XGBoost (Extreme Gradient Boosting)

XGBoost is a **gradient boosting** algorithm — it builds trees sequentially, where each new tree corrects the errors of the previous ones.

**vs Random Forest:**
- RF: trees in parallel, vote → good default, robust
- XGB: trees in sequence, residual correction → often better performance, but more hyperparameter-sensitive

**How gradient boosting works:**
1. Start with a trivial model (predict the mean).
2. Compute the **residuals** (how wrong was the prediction?).
3. Train a small tree to predict those residuals.
4. Add the tree to the model (with a small learning rate `η`).
5. Repeat for N iterations.

The "gradient" in gradient boosting: the residuals are literally the gradient of the loss function (e.g. log-loss for binary classification). So each step does one step of gradient descent in function space.

**Key hyperparameters:**
- `n_estimators` — number of boosting rounds
- `learning_rate` (η) — step size (small = slow but better)
- `max_depth` — tree depth (lower = less overfitting)
- `subsample` — fraction of data per tree (stochastic boosting)

---

## Step 7 — Evaluation Metrics (Task 6.2)

For binary classification, accuracy alone is **not sufficient**, especially with class imbalance (here: 59% non-inhibitors, 41% inhibitors). You need threshold-independent metrics.

### Confusion Matrix Vocabulary

```
                Predicted
              0 (neg)  1 (pos)
Actual 0 (neg)  TN       FP
Actual 1 (pos)  FN       TP
```

- **TP** — correctly predicted inhibitor
- **TN** — correctly predicted non-inhibitor
- **FP** — non-inhibitor predicted as inhibitor (false alarm)
- **FN** — inhibitor predicted as non-inhibitor (missed)

---

### Accuracy, Sensitivity, Specificity

```
Accuracy    = (TP + TN) / Total
Sensitivity = TP / (TP + FN)    ← "recall" — fraction of inhibitors caught
Specificity = TN / (TN + FP)    ← fraction of non-inhibitors correctly rejected
```

**Why sensitivity and specificity separately?**  
A model that always predicts "inhibitor" has 100% sensitivity but 0% specificity. Accuracy at ~41% — looks bad but masks the failure mode. Reporting both prevents this.

---

### ROC-AUC

Most classifiers output a **score/probability** (0 to 1), not a hard label. You choose a **threshold** to binarise it. Different thresholds give different TP/FP trade-offs.

The **ROC curve** plots:
- x-axis: False Positive Rate = FP / (FP + TN)
- y-axis: True Positive Rate (= Sensitivity) = TP / (TP + FN)

...for every possible threshold.

**AUC** (Area Under Curve) summarises the whole curve in one number:
- AUC = 1.0 → perfect classifier
- AUC = 0.5 → random/useless classifier
- AUC = 0.0 → perfectly wrong (flip its predictions)

**Interpretation:** AUC = 0.85 means "if you pick a random inhibitor and a random non-inhibitor, the model ranks the inhibitor higher 85% of the time."

---

### PR-AUC (Precision-Recall AUC)

For **imbalanced datasets**, ROC-AUC can be misleadingly optimistic. Even a bad model has many TN available, keeping FPR low.

The **PR curve** plots:
- x-axis: Recall = TP / (TP + FN) (same as sensitivity)
- y-axis: Precision = TP / (TP + FP)  ← of all predicted positives, how many are correct?

PR-AUC is harder to inflate when positives are rare. It directly measures how well the model finds true inhibitors without too many false alarms.

**Rule of thumb:** Always report both ROC-AUC and PR-AUC. If they diverge significantly, suspect class imbalance is masking a weakness.

---

## Summary: The Full Pipeline

```
Raw SMILES strings (12,328 molecules)
        │
        ▼
[Data Quality]
  ├── Validate SMILES with RDKit (can it be parsed?)
  ├── Detect duplicates (exact + canonical)
  └── Flag undefined stereochemistry

        │
        ▼
[Feature Engineering]
  ├── Morgan fingerprints (2048-bit, radius=2)
  └── Physicochemical descriptors (MW, ALOGP, HAC, rings, rotbonds)

        │
        ▼
[Chemical Space Analysis]
  ├── UMAP on fingerprints → 2D scatter (colour by label, colour by split)
  └── Tanimoto similarity → quantify train/test overlap

        │
        ▼
[Splitting]
  ├── Evaluate random split (likely inflated performance)
  └── Apply Bemis-Murcko scaffold split (more realistic)

        │
        ▼
[Diversity & SAR]
  ├── Property distributions (train vs test)
  └── Correlation heatmap (features vs label)

        │
        ▼
[Model Training]
  ├── Random Forest (baseline, robust)
  └── XGBoost (often stronger, more tuning needed)

        │
        ▼
[Evaluation]
  ├── ROC-AUC
  ├── PR-AUC
  ├── Accuracy / Sensitivity / Specificity
  └── PR curve + ROC curve plots

        │
        ▼
[Report]
  └── Markdown cells: dataset issues, split justification,
      diversity results, model performance, critical discussion
```

---

> [!TIP]
> The hardest conceptual leap in this assignment is understanding **why the split matters so much**. The whole pipeline is only trustworthy if the test set is genuinely out-of-distribution. Everything else (fingerprints, models, metrics) is standard — the split design is what makes the evaluation scientifically valid or not.

> [!NOTE]
> Morgan fingerprints + Random Forest is the baseline that essentially always works for ADMET property prediction. XGBoost usually improves it by a few AUC points. Deep learning (graph neural networks) can do better still but is out of scope here.
