# Standalone batch-correction utilities used by the demo.
import numpy as np
import pandas as pd


def mean_center(expr, batch):
    # Subtract per-batch gene-wise mean, then add back global mean.
    expr = np.asarray(expr, dtype=float)
    out = expr.copy()
    global_mean = expr.mean(axis=0)
    for b in np.unique(batch):
        idx = batch == b
        out[idx] = expr[idx] - expr[idx].mean(axis=0) + global_mean
    return out


def combat_style(expr, batch):
    # Simplified empirical-Bayes location/scale adjustment per batch.
    expr = np.asarray(expr, dtype=float)
    grand_mean = expr.mean(axis=0)
    pooled_var = expr.var(axis=0) + 1e-8
    standardised = (expr - grand_mean) / np.sqrt(pooled_var)
    out = standardised.copy()
    for b in np.unique(batch):
        idx = batch == b
        gamma = standardised[idx].mean(axis=0)
        delta = standardised[idx].std(axis=0) + 1e-8
        # Shrink gamma and delta towards pooled priors (empirical Bayes flavour).
        gamma_prior = standardised.mean(axis=0)
        delta_prior = standardised.std(axis=0) + 1e-8
        n = idx.sum()
        w = n / (n + 1.0)
        gamma_star = w * gamma + (1 - w) * gamma_prior
        delta_star = w * delta + (1 - w) * delta_prior
        out[idx] = (standardised[idx] - gamma_star) / delta_star
    return out * np.sqrt(pooled_var) + grand_mean


def pca_remove(expr, batch, n_remove=1):
    # Remove principal components most associated with batch label.
    from sklearn.decomposition import PCA
    expr = np.asarray(expr, dtype=float)
    centred = expr - expr.mean(axis=0)
    p = PCA(n_components=min(10, centred.shape[1], centred.shape[0]))
    scores = p.fit_transform(centred)
    codes = pd.factorize(batch)[0].astype(float)
    corrs = []
    for k in range(scores.shape[1]):
        c = np.corrcoef(scores[:, k], codes)[0, 1]
        corrs.append(abs(c))
    order = np.argsort(corrs)[::-1][:n_remove]
    recon = scores.copy()
    recon[:, order] = 0.0
    cleaned = recon @ p.components_ + expr.mean(axis=0)
    return cleaned
