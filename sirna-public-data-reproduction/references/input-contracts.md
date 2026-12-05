# Input contracts

Configuration paths (`manifest`, `samples`) are relative to the JSON file. Data
paths are relative to `--data-root`. Results require a new `--output`; failed
runs remain available for inspection, so use a new name when retrying.

## Shared fields

`adapter`: `cytosolquant`/`rnaseq`; `source`: DOI, anchor figure and method
differences; `seed`: random seed; `manifest`:JSON with `files`, each containing
`path`, `url`, `bytes`, `sha256`, optional `git_blob_sha1`.

Manifest paths use POSIX separators and stay inside the data root. URLs use
HTTPS. The download cap defaults to250,000,000 bytes; review a larger plan
before increasing it. Gzip CRC and content hashes are checked.

## CytosolQuant

The schema is the author's `loadmat(..., simplify_cells=True)` output:

- Trace/control MAT: `collectedData.timeShift.maskedData.bcTraces.eGFP`
  is frames×events. `collectedData.timeShift.ID` has experiment, position and
  cell in columns1,2,3 (zero-based Python indices).
- Fit MAT: `BIC`, `fitted_siRNA`, `R2_full` are events×models. Minimum BIC selects
  each event's dose and quality.
- Optional compact MAT: `siRNA_traces`, `eGFP_traces` are sorted retained doses
  and normalized traces. They are compared at the first configured quality
  threshold, tolerance 1e-8. If changing that threshold, provide corresponding
  arrays or omit `compact_file` and document the omitted check.

`control_file` and `sequences` supply file paths, filename-safe names and colors.
The plot adapter supports 1—2 sequences. The example normalizer uses an 11-frame
centered rolling control, release frame 499 and held corrections before frame 470
and from frame 559. These are source-specific preprocessing parameters. Indices
are zero-based and the missed-event window end is exclusive.

`frame_interval_minutes`, `endpoint_hours`, `pre_release_frames`, `dose_bins`,
`quality_thresholds` and `cv` control analysis. The endpoint must coincide with
an acquired frame. CV sets minimum held-out cells, training cells, training
experiments and bootstrap resamples. Whole experiments are held out. The
logistic model fixes the top at 1 and fits bottom, EC50 and Hill slope. Absolute
IC50 is the dose at response 0.5, distinct from the relative fitted EC50.

## RNA-seq

The sample CSV has unique `sample` IDs, plus:

| Column | Meaning |
| --- | --- |
| `file` | Relative quant file, required for Salmon input |
| `group` | Model factor level |
| `chemistry`, `dose_mgkg` | Report label and numeric plotting dose |
| `animal_group_code` | Explicit descriptive subgroup label |
| `primary_model` | true/false or 1/0, set before inspecting results |
| `title` | Optional original source title |

Extra columns remain available for a supported formula such as `~ batch + group`.
Use actual records to define batch/pairing. Each primary group needs at least
two independent biological samples; the program does not infer independence.

- `input.format=salmon_3prime`: gzipped GTF with gene/transcript entries and
  quant files with `Name`, `NumReads`. Optional version stripping splits names
  at the first dot. `minimum_mapping_fraction` tests mapped counts. Sum by gene
  and round once; this recipe matches the example's 3-prime counting design.
- `input.format=gene_counts`: `counts_file` is a gene×sample CSV with gene ID in
  the first column and nonnegative integer counts. TPM/FPKM/transformed values
  are not valid count inputs.

`target.gene_id` must match the count index; `target.symbol` labels figures.
`filter.min_count`/`min_samples` apply across all supplied samples, then all-zero
genes in the primary subset are removed. Record that filtering population.

`design` contains `group`. Each `contrasts` entry has a filename-safe name,
numerator, denominator, chemistry label and dose. `comparison` selects the two
main contrasts and three displayed groups. `colors` maps all chemistry and
display labels to Matplotlib colors.

Thresholds use strict `>` absolute log2FC, `<` raw P and `<` BH adjusted P. BH is
per contrast. Cook refitting is enabled; independent filtering is disabled.
Freeze `sensitivity` grids in advance. `reference_groups` and
`treated_subgroups` specify labels and code lists; keep at least one nonempty
group of each. Shared descriptive median-ratio normalization and 0.5 pseudocount
target log-ratios are separate from the primary count model.
