# Manuscript–code alignment review

Reviewed against `!HisTrader_STARProtocols_Manuscript_v4_merged-3.docx`
provided in the repository, on 17 December 2026. The DOCX was read without
modification. This report describes the manuscript-alignment changes.

## Changes made

| Area | Finding and resulting change |
|---|---|
| Optional variant step, 46–49 | The manuscript referenced missing `11_map_variants_to_nfr.sh` and `.py`. Integrated the existing prepared implementation from the adjacent `github_additions` package and reviewed it against the supplied manuscript. It reads the LD table, converts coordinates, retains every all-valley NFR overlap per condition, applies the r² cutoff and calculates both support ratios. |
| Variant configuration | Added all manuscript `VARIANT_*` settings to `resources/project.cfg`. Assembly is passed into mapping metadata. |
| Variant example resource | Added the supplied 624-variant `rs339331_ld.tsv`, its provenance metadata and expected candidate measurements. The resource hash matches the prepared metadata. |
| Plotting | Removed standalone figure scripts, their configuration helper, figure-only matrix calculations and calls from analysis wrappers, additional Pearson plots and DiffBind diagnostic plots at the user’s request. The manuscript’s step-11 deepTools Spearman correlation command remains because it supplies the required correlation matrix. |
| Variant boundary behavior | An empty NFR set in one condition is accepted, so valid support in the other condition is retained. Added tests for this case, strict thresholds and the requirement for both assays to support the same condition. |
| SEA, step 43 | Replaced `--text "${SEA_OUT}"` with the manuscript's `--oc "${SEA_OUT}"`. The existing script expected `sea.tsv` in an output directory, but supplied the directory as an argument after `--text`. Added shell failure propagation so failed commands cannot silently continue to old results. Updated the environment comment to describe the command now used. |
| Step references | Updated script headers and prerequisite messages to manuscript ranges: replicate agreement 9–11; peaks 12–17; HisTrader 18–21; peak comparison 22–26; NFR sets 27–32; ATAC 33–38; motifs 39–45. |
| Usage documentation | Added the ordered analysis script list and a variant guide in the README. Added variant input/output definitions, coordinate conventions and expected results. |

The core analysis commands already agree with the supplied manuscript:
nf-core versions/options and sample sheets; MACS2 broad peaks, fold-enrichment
filter, blacklist exclusion and SPMR tracks; merged/kept replicate branches;
HisTrader BOTH/all-valley/max-valley settings; overlap and DiffBind branches;
NFR category assignments; ATAC recovery denominator and summit support; and
the treated-specific/shared max-valley motif partition. Their analysis
parameters were retained. The installed-software versions listed in the
manuscript were not substituted for the environment's intentionally unpinned
packages.

## Validation performed

- Seven synthetic regression tests pass. They cover half-open BED boundaries,
  deletion spans and insertion anchors, r² versus D′, known signal ratios,
  empty candidate tables, an empty condition NFR set, assembly length
  mismatches, undefined nonlead LD, strict support thresholds and support in
  the same condition.
- Ran the integrated shell wrapper's mapping stage using the
  supplied LD table, both all-valley NFR BEDs and four signal bigWigs from
  the parent folder. Input overrides were confined to a temporary validation
  config; distributed defaults use manuscript paths.
- Results: 624 variants; 95 with r² ≥ 0.8; 16 variants with an NFR overlap;
  two strong-LD NFR candidates; one unique prioritized variant.
- rs339331 is supported in DHT and vehicle. rs1321372 overlaps a DHT NFR but
  does not pass ATAC support. All three candidate rows match the expected
  intervals, ratios, summit distances and support flags at 1e-12 tolerance.
- All Bash scripts pass `bash -n`; Python compilation and `git diff --check`
  pass. The LD SHA-256 matches its provenance record.

Validation used the existing adjacent Python environment. Its NumPy 1.26
build works with the cluster's compiled pyBigWig; the system Python's NumPy 2
build does not. This is a local environment limitation, not a change to the
protocol environment.

The full conda environment was not rebuilt. Sequencing download, alignment,
MACS2/HisTrader calling, DiffBind and SEA were not rerun. Upstream agreement
is based on a source comparison; no claim is made that all manuscript peak,
NFR, ATAC or motif counts were reproduced from raw reads. In particular,
SEA report generation still needs a run in the intended MEME environment;
the old environment comment mentioned builds missing HTML templates.

## Remaining manuscript issues

These are recorded for author review; the supplied DOCX is unchanged.

1. The manuscript says there are twelve major steps, while Table 2 has ten.
   Custom figure-generation code has been removed at the user’s request.
2. The manuscript's example config omits `THREADS`, while the optional downsampling script
   uses it. The repository retains `THREADS=8`.
3. The key resources table links `Histrader_Star_Protocol`, while cloning and
   data/code availability name `Histrader_Protocol`.
4. The manuscript's environment example still describes SEA `--text` in its
   comment, while method step 43 uses `--oc`. The code now follows step 43.
5. The quantification paragraph's ATAC support formula has an incomplete
   denominator; the code calculates supported NFRs / all NFRs as described
   in step 37. The stated median command selects the lower middle value for
   an even number of distances; this behavior is the same in the manuscript
   and code and was retained.
6. The described 200-bp motif windows can be shorter at chromosome boundaries
   because both manuscript and code truncate them. Decide whether to qualify
   the fixed-length claim or specify a policy for boundary NFRs.
7. The manuscript specifies GBR for LD, but the supplied export itself does
   not encode population, Ensembl release or download date. The metadata
   records the manuscript population separately and leaves unverified
   export provenance fields empty.
8. Author placeholders remain, including the LNCaP source confirmation and
   the “ref – UXS1” citation. The displayed software versions should be
   reconciled with a recorded environment from the final analysis run.

The original manuscript is an input excluded from this change. Large tracks and generated
validation outputs are excluded by the existing `.gitignore`. No HiChIP data,
external interaction files or machine-specific paths were added to the
tracked analysis defaults.
