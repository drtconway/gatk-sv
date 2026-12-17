# Vendored GATK-SV scripts

Python scripts copied verbatim from GATK-SV's own `src/sv-pipeline/scripts/`,
vendored (not called from GATK-SV's `sv_pipeline_docker` image) so we
control the container these run in rather than depending on GATK-SV's
specific image build. See `nextflow/README.md` for the harmonisation design
these support.

| Script | Vendored from | Upstream commit |
|---|---|---|
| `bin/ploidy_table_from_ped.py` | `src/sv-pipeline/scripts/ploidy_table_from_ped.py` | `483973d6db3a8a9ba8fa72c5756a8ab53e7877f4` (2025-10-02) |
| `bin/format_svtk_vcf_for_gatk.py` | `src/sv-pipeline/scripts/format_svtk_vcf_for_gatk.py` | `483973d6db3a8a9ba8fa72c5756a8ab53e7877f4` (2025-10-02) |
| `bin/format_gatk_vcf_for_svtk.py` | `src/sv-pipeline/scripts/format_gatk_vcf_for_svtk.py` | `483973d6db3a8a9ba8fa72c5756a8ab53e7877f4` (2025-10-02) |
| `bin/medianCoverage.R` | `src/WGD/bin/medianCoverage.R` | `f091af0be6836446a9118f5db7cc3de9bde44fa6` (2025-09-02) — **adapted, not verbatim**, see below |
| `bin/aggregate.py` | `src/sv-pipeline/02_evidence_assessment/02e_metric_aggregation/scripts/aggregate.py` | `2d5d8a44802548a184d7e57bcc967d2e611e8349` (2025-12-18) — **adapted, not verbatim**, see below |
| `bin/adjudicate_sv.py` | `src/svtk/svtk/adjudicate/adjudicate_sv.py` | `2d5d8a44802548a184d7e57bcc967d2e611e8349` (2025-12-18) — **adapted, not verbatim**, see below |
| `bin/random_forest.py` | `src/svtk/svtk/adjudicate/random_forest.py` | `9c6fbf562f750002253a37873d132db030657f7c` (2022-06-10) |
| `bin/labelers.py` | `src/svtk/svtk/adjudicate/labelers.py` | `9c6fbf562f750002253a37873d132db030657f7c` (2022-06-10) |
| `bin/adjudicate.py` | `src/svtk/svtk/cli/adjudicate.py` | `9f5620c1e3a6c633bfe3eae3d24f973cea8e8d1e` (2021-11-04) — **adapted, not verbatim**, see below |
| `bin/extract_format_table.py` | `src/sv-pipeline/scripts/extract_format_table.py` | `797b760468d9dba80610c51aeaa9b71506363ab6` (2026-02-06) |
| `bin/rewrite_SR_coords.py` | `src/sv-pipeline/03_variant_filtering/scripts/rewrite_SR_coords.py` | `2d5d8a44802548a184d7e57bcc967d2e611e8349` (2025-12-18) |
| `bin/annotate_RF_evidence.py` | `src/sv-pipeline/03_variant_filtering/scripts/annotate_RF_evidence.py` | `9f5620c1e3a6c633bfe3eae3d24f973cea8e8d1e` (2021-11-04) |
| `bin/cleanvcf_preprocess.py` | `src/sv-pipeline/04_variant_resolution/scripts/cleanvcf_preprocess.py` | `76bc5526c526504de1cb36c46295d848b5b9584b` (2026-08-18) — see below |
| `bin/add_retro_del_filters.py` | `src/sv-pipeline/04_variant_resolution/scripts/add_retro_del_filters.py` | `76bc5526c526504de1cb36c46295d848b5b9584b` (2026-08-18) — see below |
| `bin/make_scramble_vcf.py` | `src/sv-pipeline/scripts/make_scramble_vcf.py` | `c4f44eadf7991dbed4a10e08cd449410dd0a10b3` (2025-08-11) |

Each commit above is the file's own last-touching commit (`git log -1 --
-- <path>`), not necessarily a shared commit across every row — re-sync
per file, not by pinning one commit for the whole table.

Since these are copies, not symlinks or a submodule, they will silently
drift from upstream if GATK-SV fixes a bug in them. Re-sync by diffing
against the commit above and re-copying if GATK-SV's `main` moves past it
in a way that matters (check `git log <upstream commit>..main --
src/sv-pipeline/scripts/<script>` from the repo root).

## `medianCoverage.R`: first vendored R script

Only third-party dependencies are CRAN packages (base R otherwise) — no
bioconductor or compiled genomics library needed, unlike GATK-SV's own
`sv_pipeline_qc_docker` (the large, general-purpose image this task runs
in upstream). Given its own container (`dockerfiles/median-coverage`,
`r-base` + CRAN packages), rather than pulling that image just for this
one script — same reasoning as the Python scripts above having their own
purpose-built container instead of GATK-SV's `sv-pipeline-virtual-env`.

### `medianCoverage.R`: adapted, not verbatim (memory-stability rewrite)

Upstream's own top-of-file comment already documents the risk: "loads
entire coverage matrix into memory... may pose a problem for large
matrices". On real HPC runs, this turned out to be worse than "loads the
matrix once" — see `nextflow/README.md`'s own "`MEDIAN_COVERAGE` OOM'd"
entries. The actual mechanism: `covPerSample()`'s three
`as.integer/as.numeric(apply(as.data.frame(cov[,-c(1:3)]), ...))` calls
(one to find all-zero bins, one each for the with-zeros/without-zeros
medians) each build a **fresh full copy** of the whole bin×sample matrix
via `as.data.frame()`, then `apply()` over a data.frame forces per-row
coercion (a data.frame is internally a list of columns; `apply` has to
rebind each row from that layout) on top of the copy itself. Combined
with upstream's own `read.table()` (which grows/copies internally as it
type-guesses each column), peak memory use was several times the raw
matrix size — and grew with cohort size (more sample columns) in a way
that kept outpacing every flat memory bump tried before this rewrite.

Adapted to keep the *same* algorithm (median-with-zeros,
median-without-zeros via all-zero-bin exclusion, same CLI/options/output
format, same positional-column/header-comment-char handling) but avoid
the repeated-copy cost: `data.table::fread()` in place of `read.table()`
(streams the file into columnar storage rather than incremental
per-column growth), and a single `as.matrix()` conversion reused across
`matrixStats::rowMedians()`/`colMedians()`/`colMads()`/`rowMads()` calls
(C-level, operate directly on a numeric matrix, no per-call data.frame
copy or `apply()` row-rebinding) in place of the three-plus repeated
`as.data.frame()`+`apply()` passes. `covPerBin()` (the `-b`/`--binwise`
path — not actually exercised by this pipeline's own
`modules/local/median_coverage` call site, which always passes `-H` and
never `-b`, but kept correct rather than left to silently regress) was
adapted the same way, with a `vapply` for the without-zeros row median
(no `matrixStats` row-conditional-subset primitive exists for "median of
just the positive values in this row").

Needs `data.table`/`matrixStats` added to `dockerfiles/median-coverage`
(now at image tag `0.2.0` — rebuild and push before deploying this
change to any real run, the running cluster won't pick up the new script
until the new image tag is actually pulled). **If re-syncing from
upstream**, diff against `src/WGD/bin/medianCoverage.R` directly —
`read.table`/`apply`/`as.data.frame` call sites will show as a diff
against this file's `fread`/matrix-based equivalents; that's expected,
not drift to fix. Re-check any upstream algorithm change (not just
formatting) still holds under the matrix-based rewrite before
re-vendoring verbatim over this file.

## `aggregate.py`: adapted, not verbatim

Upstream's `aggregate.py` imports `svtk.utils` for one function,
`get_called_samples` (~15 lines, pysam-only logic — walks a variant
record's genotypes and, for `CNV` records, non-diploid copy states).
Importing `svtk.utils` at all pulls in `pybedtools` as a module-level
import side effect, which in turn needs the `bedtools` binary — a real
container dependency for code this script itself never calls.
`get_called_samples`'s body (plus its one constant, `NULL_GT`) is inlined
directly into the vendored copy here instead, and the `import svtk.utils
as svu` line (and `svu.` prefix at its one call site) removed — everything
else is unchanged from upstream. This keeps the container to
`pysam`+`numpy`+`pandas`, consistent with this project's vendoring
rationale generally (control the container, don't replicate upstream's
image), rather than pulling in `svtk` as a whole dependency (with its own
`setup.py`, a Cython extension, and `pybedtools`/`bedtools`) for one small
function. **If re-syncing from upstream**, diff against
`src/sv-pipeline/02_evidence_assessment/02e_metric_aggregation/scripts/aggregate.py`
directly — the `svu.get_called_samples(variant)` call site will show as a
diff against this file's inlined `get_called_samples(variant)`; that's
expected, not drift to fix.

## `adjudicate.py`/`adjudicate_sv.py`: adapted, not verbatim (svtk adjudicate)

Wraps GATK-SV's `svtk adjudicate` (`wdl/FilterBatchSites.wdl`'s
`AdjudicateSV` task — the random-forest cutoff derivation genotyping needs,
see `nextflow/README.md`'s own "Path to genotyping" section). The actual
logic (`svtk/adjudicate/{adjudicate_sv,random_forest,labelers}.py`) has no
`pysam`/`pybedtools` dependency at all — only `pandas`/`numpy`/
`scikit-learn` — but invoking it via the real `svtk adjudicate` CLI would
still require installing the whole `svtk` package (its own `setup.py`,
Cython extension, `pybedtools`/`bedtools`), because `scripts/svtk`'s own
dispatcher (`import svtk.cli as cli`) eagerly imports every subcommand
module at startup, several of which do need those. Vendored the three
logic files verbatim (`adjudicate_sv.py`, `random_forest.py`,
`labelers.py`) plus a thin CLI wrapper (`adjudicate.py`, adapted from
`svtk/cli/adjudicate.py`'s own ~15 lines) instead — same rationale as
`aggregate.py`'s own adaptation, avoiding an unrelated dependency for code
that doesn't need it.

`adjudicate_sv.py`'s adaptations:

1. `from svtk.adjudicate import rf_classify, labelers` became `from
   random_forest import rf_classify` + `import labelers` (flat imports,
   since these are now sibling files rather than a real Python package).
2. No-depth-caller support. Upstream assumes depth calls (`_depth_` in the
   name) always exist. With none, `adjudicate_RD`'s depth DEL/DUP passes
   crash: `labeler.label()` on an empty frame returns a DataFrame, giving
   "Cannot set a DataFrame with multiple columns to the single column
   label". Also, `consolidate_score` indexes `min_svsize[0]` of an empty
   Depth-cutoffs table. The depth passes are now skipped when there are no
   depth calls, and `consolidate_score` falls back to the 5 kb size floor
   with no metric cutoffs. With depth calls present, output is unchanged.

`random_forest.py`/`labelers.py` needed no changes at all (no
cross-module imports beyond stdlib/numpy/pandas/sklearn).
`adjudicate.py`'s own CLI wrapper mirrors `svtk/cli/adjudicate.py`
directly, with the same import adaptation.

**If re-syncing `adjudicate_sv.py` from upstream**, diff against
`src/svtk/svtk/adjudicate/adjudicate_sv.py` directly — the `from
svtk.adjudicate import rf_classify, labelers` line will show as a diff
against this file's flat imports, which is expected. Re-apply the
no-depth-caller guards (marked by comments) until this pipeline has a
depth caller.

## Known gap: pysam version

`format_svtk_vcf_for_gatk.py` and `format_gatk_vcf_for_svtk.py` both import
`pysam`. GATK-SV's own container pins `pysam==0.15.4` specifically (see
`dockerfiles/sv-pipeline-virtual-env/Dockerfile`), built from source,
because newer pysam/htslib reject VCF records with `END < POS` — which
occurs for `BND`/`CTX` (breakend/translocation) records. Our container
(`environment.yml` in this directory) uses a current pysam instead, for
build simplicity, rather than replicating that old from-source build.

`format_svtk_vcf_for_gatk.py`'s `_parse_bnd_ends()` already works around
part of this by manually text-parsing `BND`/`CTX` records' `END` field
directly from the VCF file rather than trusting pysam's own parsed value —
so the *value* used for those records should be correct regardless of
pysam version. What's untested is whether current pysam's VCF *iteration*
itself raises before that manual parsing code path is ever reached (i.e.
whether opening/iterating a VCF containing an "invalid" END fails outright
on a modern pysam/htslib, independent of what the script does with that
record afterward).

**Test this empirically** against real Manta/Wham output (which does
produce `BND` records) before trusting this path's `BND` handling. If
current pysam does fail on `BND`/`CTX` records, options are: pin an older
pysam here too, or patch the vendored copy to open the VCF in a way that
tolerates it (e.g. reading start-to-finish as text where necessary, as
`_parse_bnd_ends` already partly does).

## `cleanvcf_preprocess.py`, `add_retro_del_filters.py`: newer than the image

Every other CleanVcf step calls its script from GATK-SV's sv-pipeline
image (`/opt/sv-pipeline`), as the WDL does. These two are vendored
because the pinned image (`sv-pipeline:2026-06-02-v1.1-24f0fd08`) predates
upstream commit `76bc5526` ("CleanVcf - PostHoc updates"), which changed
both scripts and the WDL that calls them, without a new image being
pinned. So upstream's own WDL at that commit fails against its pinned
image (`add_retro_del_filters.py: unrecognized arguments: --contig`; found
in this pipeline's real test). The newer versions are fixes: the old
`add_retro_del_filters.py` matched introns from every chromosome by
coordinates alone, and `cleanvcf_preprocess.py` recodes integer `EV`
values. Both are pure pysam and run in the sv-pipeline image. Drop them
once a newer sv-pipeline image is pinned.
