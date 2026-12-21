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

## Dropping arm-level events and marking events in the League figure

`COHORT_LEAGUE` forwards these LeagueModel options (Nextflow params, all default `null` = LeagueModel default):

- `max_num_cnv_arms`, `max_num_cnv_arm_gains`, `max_num_cnv_arm_losses`: `0` removes arm-level gain/loss events from
  the League itself (they are no longer in the final event list, so no pairs are formed with them). `WGD` is always kept.
  A value of `0` is passed on; only `null` is omitted.
- `max_num_cnv_focal`, `max_num_homdel`: caps on displayed gene-level events.
- `highlight_events`: `'event=Label;event2=Label 2'`. These events' axis labels are drawn in blue (with a footnote) and
  shown as `Label`; a bare `event` keeps its default label. Events absent from the final list are ignored.

A named region can be any interval, e.g. an `HLA-I` row `chr6 29941259 31357188 DEL NA HLA-I` gives `loss_HLA-I`.
With integer allele CN and a neutral baseline of 1/1, `loss` on a DEL row means an allele with CN 0 in the region (LOH or
homozygous deletion), so such a row is an allele-loss/LOH proxy.

### What the League can and cannot time (checked 2026-12-19 on the 42-gene run)

Only events whose `pi_dist` is informative enter pairwise ordering (`eligible()`; everything else is recorded as the
fully-unknown comparison `(0, 0, 1)`):

- **Homozygous deletions carry no timing information at all.** No mutation can sit in a homozygously deleted segment, so
  `homdel_*` gets a uniform `pi_dist` (`prior_only`, `homdel_no_local_evidence`). In the 42-gene run 0.00 of their
  comparisons were informative, so their rank and log-odds in the figure are not a timing result.
- Losses are timed only through the WGD rule (loss relative to WGD in WGD tumours); in non-WGD tumours they fall back to
  uniform. Only 4-14 % of the comparisons of `loss_*` events were informative.
- Gains with enough local clonal SNVs, SNVs (against WGD/gains) and WGD itself (73-79 % informative) carry the ordering.

## Custom-coordinate homozygous deletions and pooled point-mutation events

- **`HOMDEL` rows** (only with `--focal_gene_level`): a BED row of type `HOMDEL`, e.g. the type I interferon cluster
  `chr9 21077103 21482313 HOMDEL NA IFN-I` (IFNB1 start to IFNE end, GENCODE v38 hg38), yields **only** `homdel_IFN-I`:
  a sample is a carrier when the length-weighted modal CN of both alleles over the row (padded by 100 kb, as every
  focal row) is 0. No `loss_*`/`gain_*` event comes from such a row. A `DEL` row would also yield `loss_*` (an allele at
  CN 0 = LOH or homdel). Because the call is a majority-of-the-window rule, a deletion that covers only part of the
  region can still be called; check the call against the per-gene homdel evidence before interpreting the extent.
- `event_groups` (LeagueModel `--event_groups 'LABEL=GENE1,GENE2;LABEL2=GENE3'`, pipeline param `event_groups`):
  point-mutation events of the listed genes are pooled into one League event `LABEL` (label without `_`, `:` or
  spaces). A sample that carries several hits keeps the earliest one (the League's existing multi-hit rule); the
  per-gene identity stays in `*.event_label_map.tsv`. Copy-number events are never pooled. The genes must also be in
  the driver list passed to Timing (`driver_genes`), otherwise their mutations never become events.
  Use it for sets whose members are each below `--min_event_prevalence` (e.g. all immune-evasion genes).
- `figure_note`: short grey text at the bottom right of the positions/log-odds figures (e.g. to flag events that are
  shown for presence only).

`--exclude_snv_genes GENE1,GENE2` (League, also a Nextflow parameter `exclude_snv_genes`) drops every point-mutation event of the listed genes before the event list is built, e.g. a recurrent mapping artifact such as the HLA-A p.Leu180Ter calls in a hyperpolymorphic locus. It only touches point-mutation events (copy-number events, WGD and arm events are never excluded), and an excluded gene is also left out of an `--event_groups` pool. Without it such a gene shows up as its own event as soon as it reaches the prevalence floor.
