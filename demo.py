# Self-contained demo: simulate batch + condition effects and compare corrections.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score

from correct_batches import mean_center, combat_style, pca_remove


def simulate(n_per_group=15, n_genes=200, seed=0):
    rng = np.random.default_rng(seed)
    n = n_per_group * 4
    condition = np.array(["ctrl", "treat"] * (n // 2))
    batch = np.array((["B1"] * n_per_group + ["B2"] * n_per_group) * 2)
    base = rng.normal(0, 1, size=(n, n_genes))
    # Biological effect: first 40 genes shift in treated samples.
    bio = np.zeros((n, n_genes))
    bio[condition == "treat", :40] += 2.0
    # Technical effect: batch B2 adds a strong additive + scale shift.
    tech = np.zeros((n, n_genes))
    tech[batch == "B2"] += rng.normal(3.0, 0.5, size=n_genes)
    tech[batch == "B2"] *= 1.5
    expr = base + bio + tech
    return expr, batch, condition


def scores(expr, batch, condition):
    p = PCA(n_components=2).fit_transform(expr - expr.mean(axis=0))
    sb = silhouette_score(p, batch)
    sc = silhouette_score(p, condition)
    return p, sb, sc


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)

    expr, batch, condition = simulate()

    methods = {
        "raw": expr,
        "mean_center": mean_center(expr, batch),
        "combat_style": combat_style(expr, batch),
        "pca_remove": pca_remove(expr, batch, n_remove=1),
    }

    rows = []
    fig, axes = plt.subplots(2, 4, figsize=(18, 9))
    for j, (name, mat) in enumerate(methods.items()):
        p, sb, sc = scores(mat, batch, condition)
        rows.append({"method": name, "silhouette_batch": round(sb, 3), "silhouette_condition": round(sc, 3)})

        ax_b = axes[0, j]
        for b in np.unique(batch):
            m = batch == b
            ax_b.scatter(p[m, 0], p[m, 1], label=b, alpha=0.7)
        ax_b.set_title(name + " (by batch)")
        ax_b.legend(fontsize=8)

        ax_c = axes[1, j]
        for c in np.unique(condition):
            m = condition == c
            ax_c.scatter(p[m, 0], p[m, 1], label=c, alpha=0.7)
        ax_c.set_title(name + " (by condition)")
        ax_c.legend(fontsize=8)

    fig.suptitle("PCA before/after batch correction: batch signal should shrink, condition should persist")
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig("figures/demo.png", dpi=120)

    summary = pd.DataFrame(rows)
    summary.to_csv("results/summary.csv", index=False)
    print(summary.to_string(index=False))
    print("\nLower silhouette_batch is better; silhouette_condition should stay high.")


if __name__ == "__main__":
    main()
