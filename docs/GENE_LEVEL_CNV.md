# Gene-level focal CN events and Timing-only reuse (branch `pdac-driver-gene-cnv`)

`--cn_peaks` rows can name one driver gene each instead of a GISTIC peak:

```text
chrom  start  end  AMP|DEL  q  GENE
```

With `--focal_gene_level` (Nextflow: `--focal_gene_level true`):

- rows are not merged; type must be `AMP` or `DEL`, the name column is required;
- the CN state is read from the gene body (`--focal_padding` default 0 here, 100 kb for peaks);
- events are named `Focal_gain_<GENE>`, `Focal_loss_<GENE>`, `Focal_homdel_<GENE>`
  (LeagueModel labels: `gain_<GENE>` …) instead of `Focal_gain_chrN:start-end`;
- a gene body holds too few SNVs to time on its own, so the clonal SNVs of the whole
  constant-CN segment carrying the gene are the timing evidence. The event keeps the gene
  coordinates; the segment is recorded in `evidence_segment`.

Event semantics are unchanged from the peak version: any gain/loss of the gene body relative to
the (WGD-aware) baseline emits an event, so a gene inside an arm-level gain also gets
`gain_<GENE>` with the arm's timing. Without the flag the behaviour is byte-for-byte the old one
(351/351 pairwise comparisons identical to the earlier run on a test tumour).

Timing-only reuse: manifest columns `cluster_ccf_path` and `mut_ccf_path` (both required together)
copy the Cluster posterior of an earlier run and skip Cluster. Arm-level comparisons then
reproduce the earlier run to 4e-16. The patched Python files in `overlay/` are laid over the pinned
image at run time (no new image needed).

## Cohort-only relaunch and specimens without pairs

* `--cohort_from <prefix>` (pipeline param) skips the per-specimen stage and runs `COHORT_LEAGUE` on the finished
  `*.run` folders under `<prefix>` (normally `<outdir>/samples`). Use it when only the cohort step failed;
  per-specimen results are not recomputed.
* A specimen with fewer than two timeable events has a header-only `*.comp.tsv` (no pairs). The default is still to
  refuse such a cohort. `--allow_empty_comparisons` (pipeline param `allow_empty_comparisons`) keeps the specimen in the
  group denominator (`--final_sample_list`) without pairs and lists it in `cohort_validation.json`
  (`samples_without_comparisons`) and in each `*.audit.json`.
