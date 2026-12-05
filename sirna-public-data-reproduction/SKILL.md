---
name: sirna-public-data-reproduction
description: Reproduce public siRNA studies in Python from CytosolQuant processed matrices or gene/3-prime Salmon counts. Audit inputs, reconstruct a source figure and add experiment-held-out or transcriptome-sensitivity analysis. Use for siRNA dose-response and selectivity reanalysis, not raw-image processing or sequencing alignment.
---

# siRNA public-data reproduction

Produce an audited local analysis with one source-figure reconstruction, one
clearly labelled exploratory figure and their source tables.

## Choose an adapter

- `cytosolquant`: author-processed MATLAB matrices; dose-binned target
  trajectories, endpoint dose response and whole-experiment-held-out prediction.
- `rnaseq`: 3-prime Salmon NumReads plus matched GTF, or integer gene counts;
  target suppression, non-target expression and threshold/subgroup sensitivity.

Read the relevant section of [input-contracts.md](references/input-contracts.md).
The shipped configurations are worked examples. Confirm target, statistical
unit, sample assignments and source figure before adapting them. Unsupported
matrix structures need another adapter.

## Workflow

1. Define the question, main comparison, source anchor, exclusions and new
   exploratory question before analyzing. Copy a matching example configuration.
2. Run `python scripts/reproduce.py plan --config examples/cytosolquant.json`.
   Review bytes, storage and compute. Obtain authorization for a material new
   download; reuse previously authorized local data when appropriate.
3. Run `fetch` and `audit` with the same `--config` and `--data-root`. Verify byte
   counts, SHA256, available Git blob hashes and gzip CRC. Failed downloads give
   URLs and save paths. After manual download, rerun `audit`.
4. Run `run` with a new `--output` directory. Inspect `run_status.json`, input
   audit, frozen configuration and provenance. Commands are in [README.md](README.md).
5. Compare figure1 to its source anchor and record method differences. Inspect
   both figures and source tables. Read [methods-and-expected.md](references/methods-and-expected.md)
   for the validated examples and numerical regression checks.
6. Report the reproduced finding, new exploratory finding and the conditions
   affecting interpretation. Keep conclusions tied to measured endpoints.

## Scientific invariants

- Cells are nested in experiments. Hold out entire experiments; compute the
  mean baseline from training observations only. Retain all quality thresholds
  and equal-experiment metrics.
- RNA-seq samples represent independent biological units. Model pairing and
  recorded batches when present; title-derived subgroup codes alone do not
  establish batch identities. The example uses unpaired mouse samples.
- Freeze the filtering population and multiplicity settings. Non-target DEGs
  combine possible direct and indirect responses; assigning seed effects needs
  sequence and functional evidence. A nonsignificant difference is not an
  equivalence result.
- Preserve normalization checks, sample mapping and unfavorable sensitivity
  results. These adapters reconstruct processed-data trends, with explicit
  differences from source software and fitting procedures.

The package creates local analysis files. Publication and messaging are separate
user actions.
