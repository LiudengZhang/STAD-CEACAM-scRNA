# Figure 5A

Preranked GSEA of the deposited post-treatment MoMac MAST DEG table using
sign(logFC) × −log10(P), Hallmark 2020, 1,000 permutations, seed 42, and gene-set
sizes 15–500.

With `STAD_PREPARED_INPUTS` set as in the repository README, run in a separate
Python 3.12 environment from this directory:

```bash
pip install -r requirements.txt
python recompute_gsea.py
```

The script checks the recomputed enrichment against the deposited table and
redraws the panel without changing the deposited inputs.
