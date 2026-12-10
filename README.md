# batch-effect-correction-demo

Your PCA plot has two clusters. Congratulations — is that your biology, or is that the day you ran the second plate?

Batch effects are the quiet killers of genomics. They look exactly like signal until you correct for them, and then half your "discoveries" evaporate. This repo is a hands-on comparison of three correction strategies and, crucially, a way to *measure* whether correction actually worked.

## Demo Output

![Demo](figures/demo.png)

This figure was produced from simulated data by `demo.py`, showing PCA before and after correction coloured by batch and by condition.

## Why This Exists

Everyone tells you to "correct for batch effects". Almost nobody tells you how to check that the correction didn't also nuke your biology. Here we simulate expression with *known* batch and condition effects, apply three methods, and score residual batch signal with silhouette scores so you can see the trade-off directly.

The three methods compared:

- **Mean-centering per batch** — subtract each batch's gene-wise mean. Crude, fast, assumes additive shifts only.
- **Empirical-Bayes (ComBat-style)** — shrink per-batch location and scale estimates towards a pooled prior. Handles small batches gracefully.
- **PCA-based removal** — regress out the top principal components most associated with batch. Powerful but dangerous when batch and condition are correlated.

## When NOT to Use This

| Situation | Use correction? | Why |
|-----------|-----------------|-----|
| Batch perfectly confounded with condition | No | You cannot separate them; correction removes biology too |
| Batch is a known covariate you can model directly | Model it in limma/DESeq2 | Correcting then re-testing inflates false positives |
| Tiny batches (n<3) | Empirical Bayes only | Mean-centering is unstable with few samples |
| Downstream tool already models batch | No | Double-correction distorts variance |

## The Uncomfortable Truth

If your batch and your condition are correlated, no algorithm will save you. ComBat will happily "correct" away real biology because it cannot tell the difference. The silhouette-by-batch should drop; the silhouette-by-condition should *not*. If both collapse, you over-corrected. Watch both numbers, always.

## Running the Demo

```bash
pip install -r requirements.txt
python demo.py
```

This generates synthetic data, runs all three methods, writes `figures/demo.png` and `results/summary.csv`.

## Further Reading

- "Adjusting batch effects in microarray expression data using empirical Bayes methods" by W. Evan Johnson, Cheng Li and Ariel Rabinovic.
- "Tackling the widespread and critical impact of batch effects in high-throughput data" by Jeffrey T. Leek et al.
- "Normalizing single-cell RNA sequencing data: challenges and opportunities" by Catalina A. Vallejos et al.
