
# ============================================================
# TCGA-COAD LABEL PERMUTATION TEST
# SCRIPT: 11_permutation_test.py
#
# PURPOSE:
# Evaluate whether tumour/normal classification performance
# exceeds performance obtained using randomised labels.
#
# METHOD:
# - 1,000 label permutations
# - Random label flipping within matched patient pairs
# - Patient-level 5-fold cross-validation
# - Feature selection inside each training fold
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.feature_selection import VarianceThreshold
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

# ------------------------------------------------------------
# 1. PATHS
# ------------------------------------------------------------

PROJECT_DIR = Path(__file__).resolve().parents[2]

DATA_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "TCGA_COAD_ML_expression_corrected.csv"
)

RESULTS_DIR = (
    PROJECT_DIR
    / "results"
    / "machine_learning"
    / "corrected"
)

FIGURES_DIR = (
    PROJECT_DIR
    / "figures"
    / "machine_learning_corrected"
)

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# 2. SETTINGS
# ------------------------------------------------------------

NUMBER_OF_PERMUTATIONS = 1000
RANDOM_SEED = 42
NUMBER_OF_FOLDS = 5
NUMBER_OF_GENES = 50

# ------------------------------------------------------------
# 3. LOAD DATA
# ------------------------------------------------------------

data = pd.read_csv(DATA_FILE)

metadata_columns = [
    "sample_id",
    "patient_id",
    "condition"
]

gene_columns = [
    column for column in data.columns
    if column not in metadata_columns
]

X = data[gene_columns].apply(
    pd.to_numeric,
    errors="coerce"
)

y = (
    data["condition"]
    .map({
        "Solid Tissue Normal": 0,
        "Primary Tumor": 1
    })
    .to_numpy()
)

groups = data["patient_id"].to_numpy()

# Confirm exactly one tumour and one normal sample per patient.
for patient in np.unique(groups):

    patient_labels = y[groups == patient]

    if len(patient_labels) != 2 or set(patient_labels) != {0, 1}:
        raise ValueError(
            f"Patient {patient} does not have exactly "
            "one tumour and one normal sample."
        )

print("Dataset loaded successfully.")
print("Samples:", len(y))
print("Genes:", X.shape[1])
print("Patients:", len(np.unique(groups)))
print("Permutations:", NUMBER_OF_PERMUTATIONS)

# ------------------------------------------------------------
# 4. CREATE MODEL
# ------------------------------------------------------------

def create_model():

    return Pipeline([
        (
            "imputer",
            SimpleImputer(strategy="median")
        ),
        (
            "constant_filter",
            VarianceThreshold(threshold=0.0)
        ),
        (
            "feature_selection",
            SelectKBest(
                score_func=f_classif,
                k=NUMBER_OF_GENES
            )
        ),
        (
            "scaler",
            StandardScaler()
        ),
        (
            "classifier",
            LogisticRegression(
                max_iter=5000,
                class_weight="balanced",
                random_state=RANDOM_SEED
            )
        )
    ])

# ------------------------------------------------------------
# 5. CROSS-VALIDATION FUNCTION
# ------------------------------------------------------------

def calculate_cv_auc(labels):

    cv = StratifiedGroupKFold(
        n_splits=NUMBER_OF_FOLDS,
        shuffle=True,
        random_state=RANDOM_SEED
    )

    true_labels = []
    probabilities = []

    for train_index, test_index in cv.split(
        X,
        labels,
        groups
    ):

        train_patients = set(groups[train_index])
        test_patients = set(groups[test_index])

        if train_patients.intersection(test_patients):
            raise ValueError("Patient leakage detected.")

        model = create_model()

        model.fit(
            X.iloc[train_index],
            labels[train_index]
        )

        fold_probabilities = model.predict_proba(
            X.iloc[test_index]
        )[:, 1]

        true_labels.extend(labels[test_index])
        probabilities.extend(fold_probabilities)

    return roc_auc_score(
        true_labels,
        probabilities
    )

# ------------------------------------------------------------
# 6. OBSERVED PERFORMANCE
# ------------------------------------------------------------

print("\nCalculating observed ROC-AUC...")

observed_auc = calculate_cv_auc(y)

print(
    "Observed ROC-AUC:",
    round(observed_auc, 4)
)

# ------------------------------------------------------------
# 7. PATIENT-PAIR LABEL PERMUTATION
# ------------------------------------------------------------

rng = np.random.default_rng(RANDOM_SEED)

permutation_aucs = []

print("\nStarting permutation test...")

for permutation in range(NUMBER_OF_PERMUTATIONS):

    permuted_labels = y.copy()

    # Randomly swap tumour/normal labels within each
    # patient's matched pair.
    for patient in np.unique(groups):

        patient_indices = np.where(
            groups == patient
        )[0]

        if rng.integers(0, 2) == 1:

            permuted_labels[patient_indices] = (
                1 - permuted_labels[patient_indices]
            )

    permutation_auc = calculate_cv_auc(
        permuted_labels
    )

    permutation_aucs.append(permutation_auc)

    if (permutation + 1) % 100 == 0:

        print(
            f"Completed {permutation + 1}/"
            f"{NUMBER_OF_PERMUTATIONS} permutations"
        )

# ------------------------------------------------------------
# 8. CALCULATE EMPIRICAL P-VALUE
# ------------------------------------------------------------

permutation_aucs = np.array(permutation_aucs)

p_value = (
    1 + np.sum(permutation_aucs >= observed_auc)
) / (
    NUMBER_OF_PERMUTATIONS + 1
)

mean_permuted_auc = np.mean(permutation_aucs)
minimum_permuted_auc = np.min(permutation_aucs)
maximum_permuted_auc = np.max(permutation_aucs)

print("\n====================================")
print("PERMUTATION TEST RESULTS")
print("====================================")

print(
    "Observed ROC-AUC:",
    round(observed_auc, 4)
)

print(
    "Mean permuted ROC-AUC:",
    round(mean_permuted_auc, 4)
)

print(
    "Minimum permuted ROC-AUC:",
    round(minimum_permuted_auc, 4)
)

print(
    "Maximum permuted ROC-AUC:",
    round(maximum_permuted_auc, 4)
)

print(
    "Empirical p-value:",
    round(p_value, 4)
)

# ------------------------------------------------------------
# 9. SAVE PERMUTATION RESULTS
# ------------------------------------------------------------

permutation_results = pd.DataFrame({
    "permutation": np.arange(
        1,
        NUMBER_OF_PERMUTATIONS + 1
    ),
    "roc_auc": permutation_aucs
})

permutation_results.to_csv(
    RESULTS_DIR / "TCGA_COAD_ML_permutation_results.csv",
    index=False
)

summary = pd.DataFrame([{
    "observed_roc_auc": observed_auc,
    "mean_permuted_roc_auc": mean_permuted_auc,
    "minimum_permuted_roc_auc": minimum_permuted_auc,
    "maximum_permuted_roc_auc": maximum_permuted_auc,
    "number_of_permutations": NUMBER_OF_PERMUTATIONS,
    "empirical_p_value": p_value
}])

summary.to_csv(
    RESULTS_DIR / "TCGA_COAD_ML_permutation_summary.csv",
    index=False
)

# ------------------------------------------------------------
# 10. PLOT PERMUTATION DISTRIBUTION
# ------------------------------------------------------------

plt.figure(figsize=(8, 5))

sns.histplot(
    permutation_aucs,
    bins=25,
    kde=True
)

plt.axvline(
    observed_auc,
    linestyle="--",
    linewidth=2,
    label=f"Observed ROC-AUC = {observed_auc:.3f}"
)

plt.xlabel("ROC-AUC from Permuted Labels")
plt.ylabel("Number of Permutations")

plt.title(
    "TCGA-COAD Label Permutation Test (1,000 Permutations)"
)

plt.legend()
plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "TCGA_COAD_ML_permutation_test.png",
    dpi=300
)

plt.close()

# ------------------------------------------------------------
# 11. FINISH
# ------------------------------------------------------------

print("\nPermutation test completed successfully.")

print("\nResults saved in:")
print("results/machine_learning/corrected/")

print("\nFigure saved in:")
print("figures/machine_learning_corrected/")
