#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
import plotly.express as px

def main():
    parser = argparse.ArgumentParser(description="Run PCA on a CSV file and output results (configurable number of components)")
    parser.add_argument("--input", "-i", required=True,
                        help="Input CSV file path (first column: population or sample labels; remaining columns: numeric features)")
    parser.add_argument("--output-dir", "-o", required=True,
                        help="Output directory; will be created automatically if it does not exist")
    parser.add_argument("--n-components", "-n", type=int, default=20,
                        help="Number of principal components to retain (default: 20)")
    args = parser.parse_args()

    input_csv    = args.input
    out_dir      = args.output_dir
    n_components = args.n_components

    # Automatically create output directory
    os.makedirs(out_dir, exist_ok=True)

    # Load data
    data = pd.read_csv(input_csv)
    # First column contains population or sample labels
    labels       = data.iloc[:, 0]
    numeric_data = data.iloc[:, 1:]

    # Run PCA
    pca = PCA(n_components=n_components)
    pcs = pca.fit_transform(numeric_data)
    evr = pca.explained_variance_ratio_

    # 1. Save explained variance ratios
    evr_file = os.path.join(out_dir, f"explained_variance_{n_components}.csv")
    with open(evr_file, "w", encoding="utf-8") as f:
        f.write(f"Explained Variance Ratio ({n_components} components):\n")
        for i, r in enumerate(evr, start=1):
            f.write(f"PC{i},{r:.6f}\n")

    # 2. Save PCA results
    cols = [f"PC{i}" for i in range(1, n_components+1)]
    df_pca = pd.DataFrame(pcs, columns=cols)
    df_pca.insert(0, data.columns[0], labels)
    results_file = os.path.join(out_dir, f"pca_results_{n_components}.csv")
    df_pca.to_csv(results_file, sep=",", index=False, encoding="utf-8")

    # 3. Plot the first two principal components using Seaborn
    plt.figure(figsize=(8, 6))
    sns.scatterplot(x="PC1", y="PC2", hue=data.columns[0], data=df_pca)
    plt.title(f"PCA (PC1 vs PC2, {n_components} components)")
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.legend(title=data.columns[0], bbox_to_anchor=(1.05, 1), loc="upper left")
    plot_file = os.path.join(out_dir, f"pca_plot_{n_components}.png")
    plt.tight_layout()
    plt.savefig(plot_file, dpi=300)
    plt.close()

    print("PCA complete. Results saved to:")
    print(f" - Explained variance: {evr_file}")
    print(f" - PCA coordinates:    {results_file}")
    print(f" - Scatter plot:       {plot_file}")

if __name__ == "__main__":
    main()
