# Methods and expected results

## CytosolQuant

Hedlund et al., *Single-cell quantification and dose-response of cytosolic siRNA
delivery*, Nature Communications 14:1075 (2023),
[DOI](https://doi.org/10.1038/s41467-023-36752-1).
Reconstruct Fig.5a,c,d from processed matrices, preserving the inactive-siRNA
control correction and checking compact arrays. Raw image processing is outside
this adapter. Endpoint fitting differs from the original shared-across-time
GraphPad fits.

At R2>0.3: 468/291 retained traces ; 10 h subsets 119/117 cells from 9/6 experiments.
AbsoluteIC50 is approximately 0.41/2.31 nM. Held-out macroMAE is approximately
0.177882/0.236597, versus 0.202107/0.296304 for the training-only mean.
The first sequence's R2>0.75 improvement interval includes zero. Public-matrix
counts differ from the published Fig.5b caption; thresholds are not adjusted
to force agreement. Bootstrap intervals are descriptive, with overlapping
training sets and limited experiment counts.

## RNA-seq

Nikan et al., *Single alkyl phosphonate modification of the siRNA backbone in
the seed region enhances specificity and therapeutic profile*, Nucleic Acids
Research 53(14):gkaf692 (2025),
[DOI](https://doi.org/10.1093/nar/gkaf692),
[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285764).

The primary model uses 20 of 32 related mouse liver samples. High-dose groups
have 4 animals each; lower-dose treatment groups have 2. All 32 enter the shared
filter. Ensembl96 gene aggregation and PyDESeq2 yield11,104 tested genes.
The anchor is a gene-level trend reconstruction of Fig.11A. Complete original
software/statistical settings are not supplied.

At 10 mg/kg, model-derived Marc1 expression is about 11.4668%/12.7046% of PBS;
non-target DEG counts are 319/13 at |log2FC|>1, raw P<0.01, BH FDR<0.1.
The direct target log2 contrast is about 0.1478899. All nine configured threshold
combinations retain fewer modified-chemistry DEGs. A retained parent high-dose
subgroup shows weaker target suppression; title-derived codes are not verified
batch IDs. Non-target DEGs include possible downstream/indirect responses.
The direct target difference test does not establish equivalence.

## Regression checks

`expected-results.json` retains numeric results from the completed source
analyses. `scripts/check_regression.py` compares exact gene/DEG counts and key
continuous metrics, using numerical tolerances. Investigate changes caused by
new package versions or choices rather than updating expectations to conceal
them. Each run exports two figures, source CSV/JSON, config hash, sources, seed
and installed dependency versions.
