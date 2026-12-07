
# ============================================================
# PROJECT: COLORECTAL CANCER TRANSCRIPTOMIC ANALYSIS
# DATASET: TCGA-COAD
# SCRIPT: 10_machine_learning.py
#
# CORRECTED EXPLORATORY MACHINE LEARNING
#
# - Design-independent VST input
# - Patient-level 5-fold cross-validation
# - Constant-gene filtering within training folds
# - Feature selection within training folds
# - Logistic Regression
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif, VarianceThreshold
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    confusion_matrix,
    classification_report
)

# ------------------------------------------------------------
# 1. PROJECT PATHS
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
# 2. LOAD DATASET
# ------------------------------------------------------------

data = pd.read_csv(DATA_FILE)

print("\nCorrected dataset loaded successfully.")
print("Dataset dimensions:", data.shape)

print("\nSample distribution:")
print(data["condition"].value_counts())

print("\nUnique patients:", data["patient_id"].nunique())

# ------------------------------------------------------------
# 3. PREPARE FEATURES AND LABELS
# ------------------------------------------------------------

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

if pd.isna(y).any():
    raise ValueError("Unexpected condition labels found.")

if pd.isna(groups).any():
    raise ValueError("Missing patient IDs found.")

print("\nTotal gene features:", X.shape[1])

# ------------------------------------------------------------
# 4. PATIENT-LEVEL CROSS-VALIDATION
# ------------------------------------------------------------

cv = StratifiedGroupKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

all_true = []
all_pred = []
all_probabilities = []

fold_results = []

# ------------------------------------------------------------
# 5. TRAIN AND EVALUATE MODEL
# ------------------------------------------------------------

for fold, (train_index, test_index) in enumerate(
    cv.split(X, y, groups),
    start=1
):

    X_train = X.iloc[train_index]
    X_test = X.iloc[test_index]

    y_train = y[train_index]
    y_test = y[test_index]

    train_patients = set(groups[train_index])
    test_patients = set(groups[test_index])

    # Confirm patient separation.
    if train_patients.intersection(test_patients):
        raise ValueError("Patient leakage detected.")

    # Build pipeline.
    # Every preprocessing step is fitted on training data only.
    model = Pipeline([
        (
            "imputer",
            SimpleImputer(
                strategy="median"
            )
        ),
        (
            "remove_constant_genes",
            VarianceThreshold(
                threshold=0.0
            )
        ),
        (
            "feature_selection",
            SelectKBest(
                score_func=f_classif,
                k=50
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
                random_state=42
            )
        )
    ])

    model.fit(X_train, y_train)

    predictions = model.predict(X_test)

    probabilities = model.predict_proba(X_test)[:, 1]

    all_true.extend(y_test)
    all_pred.extend(predictions)
    all_probabilities.extend(probabilities)

    fold_accuracy = accuracy_score(
        y_test,
        predictions
    )

    selected_features = (
        model.named_steps["feature_selection"].get_support().sum()
    )

    remaining_features = (
        model.named_steps["remove_constant_genes"].get_support().sum()
    )

    fold_results.append({
        "fold": fold,
        "training_patients": len(train_patients),
        "testing_patients": len(test_patients),
        "genes_after_constant_filter": remaining_features,
        "genes_selected": selected_features,
        "accuracy": fold_accuracy
    })

    print(f"\nFold {fold}")
    print("Training patients:", len(train_patients))
    print("Testing patients:", len(test_patients))
    print("Genes after constant filtering:", remaining_features)
    print("Genes selected:", selected_features)
    print("Accuracy:", round(fold_accuracy, 4))

# ------------------------------------------------------------
# 6. OVERALL PERFORMANCE
# ------------------------------------------------------------

accuracy = accuracy_score(all_true, all_pred)

precision = precision_score(
    all_true,
    all_pred,
    zero_division=0
)

recall = recall_score(
    all_true,
    all_pred,
    zero_division=0
)

f1 = f1_score(
    all_true,
    all_pred,
    zero_division=0
)

auc = roc_auc_score(
    all_true,
    all_probabilities
)

print("\n====================================")
print("CORRECTED MACHINE LEARNING RESULTS")
print("====================================")

print("Accuracy:", round(accuracy, 4))
print("Precision:", round(precision, 4))
print("Recall:", round(recall, 4))
print("F1-score:", round(f1, 4))
print("ROC-AUC:", round(auc, 4))

print("\nClassification report:")

print(
    classification_report(
        all_true,
        all_pred,
        target_names=[
            "Solid Tissue Normal",
            "Primary Tumor"
        ],
        zero_division=0
    )
)

# ------------------------------------------------------------
# 7. SAVE METRICS
# ------------------------------------------------------------

metrics = pd.DataFrame([{
    "model": "Logistic Regression",
    "accuracy": accuracy,
    "precision": precision,
    "recall": recall,
    "f1_score": f1,
    "roc_auc": auc
}])

metrics.to_csv(
    RESULTS_DIR / "TCGA_COAD_ML_corrected_metrics.csv",
    index=False
)

pd.DataFrame(fold_results).to_csv(
    RESULTS_DIR / "TCGA_COAD_ML_corrected_fold_results.csv",
    index=False
)

# ------------------------------------------------------------
# 8. CONFUSION MATRIX
# ------------------------------------------------------------

cm = confusion_matrix(
    all_true,
    all_pred,
    labels=[0, 1]
)

plt.figure(figsize=(7, 5))

sns.heatmap(
    cm,
    annot=True,
    fmt="d",
    cmap="Blues",
    xticklabels=["Normal", "Tumour"],
    yticklabels=["Normal", "Tumour"]
)

plt.title("TCGA-COAD Corrected ML Confusion Matrix")
plt.xlabel("Predicted Condition")
plt.ylabel("Actual Condition")
plt.tight_layout()

plt.savefig(
    FIGURES_DIR / "TCGA_COAD_ML_corrected_confusion_matrix.png",
    dpi=300
)

plt.close()

# ------------------------------------------------------------
# 9. SAVE PREDICTIONS
# ------------------------------------------------------------

predictions_df = data[
    ["sample_id", "patient_id", "condition"]
].copy()

predictions_df["actual_label"] = all_true
predictions_df["predicted_label"] = all_pred
predictions_df["tumour_probability"] = all_probabilities

predictions_df.to_csv(
    RESULTS_DIR / "TCGA_COAD_ML_corrected_predictions.csv",
    index=False
)

# ------------------------------------------------------------
# 10. FINISH
# ------------------------------------------------------------

print("\nCorrected machine learning analysis completed.")

print("\nResults folder:")
print("results/machine_learning/corrected/")

print("\nFigure:")
print("figures/machine_learning_corrected/")
