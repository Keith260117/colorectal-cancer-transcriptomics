
from pathlib import Path
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parents[2]

FILES = {
    "Differential expression": (
        PROJECT_DIR
        / "results"
        / "differential_expression"
        / "TCGA_COAD_DESeq2_annotated_results.csv"
    ),
    "Pathway enrichment": (
        PROJECT_DIR
        / "results"
        / "enrichment"
        / "TCGA_COAD_Hallmark_GSEA_results.csv"
    )
}

def inspect_results(title, filepath):

    print("\n" + "=" * 65)
    print(title.upper())
    print("=" * 65)

    if not filepath.exists():
        print("FILE NOT FOUND:", filepath)
        return

    df = pd.read_csv(filepath)

    print("\nNumber of rows:", len(df))
    print("\nAvailable columns:")
    print(list(df.columns))

    print("\nFirst five rows:")
    print(df.head().to_string(index=False))

    padj_column = next(
        (
            col for col in df.columns
            if col.lower() in ["padj", "adjusted_p_value", "fdr"]
        ),
        None
    )

    if padj_column is not None:

        significant = df[
            df[padj_column].notna()
            & (df[padj_column] < 0.05)
        ]

        print("\nSignificant results (adjusted p-value < 0.05):")
        print(len(significant))

        print("\nTop 10 results by adjusted p-value:")

        top = significant.sort_values(
            padj_column,
            ascending=True
        ).head(10)

        print(top.to_string(index=False))

for title, filepath in FILES.items():
    inspect_results(title, filepath)

print("\nRESULT INSPECTION COMPLETE.")
