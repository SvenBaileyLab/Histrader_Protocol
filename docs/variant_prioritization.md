# Variant prioritization (steps 46–49)

Run from the repository root with the `Histrader` environment active. The
settings are included in `resources/project.cfg`; no additional dependencies
are required beyond `scripts/00_setup/environment.yml`.

## Inputs

The LD TSV must contain `Variation ID`, `Location`, `r2` and `Phenotypes`.
The example `resources/rs339331_ld.tsv` contains 624 variants on hg38. The
manuscript describes a GWAS Catalog export using Ensembl LD and the GBR
population. The accompanying metadata records which export provenance fields
still need confirmation. To analyze another locus, download its LD table as
described in manuscript step 46 and update `VARIANT_LEAD`, `VARIANT_LD_TSV`,
`VARIANT_LOCUS` and `VARIANT_ASSEMBLY`.

| Input | Config or standard path |
|---|---|
| Chromosome sizes | `CHROM_SIZES` |
| All-valley NFRs for each condition | `VARIANT_NFR_DIR/${ANTIBODY}_${condition}.all.nfr.bed` |
| Condition-level H3K27ac signal | `VARIANT_H3_DIR/${ANTIBODY}_${condition}.condition.spmr.bw` |
| Matched ATAC signal | `VARIANT_ATAC_DIR/ATAC_${condition}.mRp.clN.bigWig` |

NFR BED column 4 must identify its enclosing peak as `chrom:start-end` in BED
coordinates, as written by HisTrader. All inputs must use the same assembly
and chromosome naming. The locus must contain every LD-table variant. The
script checks coordinate ranges and bigWig chromosome lengths; those checks
cannot independently establish the assembly or LD population.

## Commands

```bash
bash scripts/11_map_variants_to_nfr.sh resources/project.cfg map
head -4 results/07_variants/candidate_support.tsv
head -4 results/07_variants/prioritized_variants.tsv
```

The first argument can name an alternative config. The wrapper performs mapping
and signal-support calculations only; it does not generate figures.

## Calculations and outputs

Ensembl locations are 1-based inclusive and converted to zero-based,
half-open BED coordinates. Full reference spans are retained for multi-base
variants. Insertions with start = end + 1 use the preceding reference base as
an anchor. `coordinate_type` records this convention. The script uses `r2`,
not D′; only undefined self-LD for the lead variant is replaced by 1.

Every variant–NFR–condition overlap is kept. Candidates have
`r2 >= VARIANT_R2_MIN` (0.8). Within each condition:

- H3K27ac depletion = mean signal over the enclosing peak / mean inside the NFR.
- ATAC enrichment = mean inside the NFR / mean over the remainder of the peak.

Both ratios must strictly exceed their configured thresholds (1 by default)
in the same condition. Support in either condition is sufficient. Missing
bigWig bases count as zero; observed-base fractions are also reported. A
positive numerator over zero gives infinity; zero over zero is undefined and
does not pass a threshold. No pseudocount or significance test is used.

Outputs in `results/07_variants/`:

| File | Contents |
|---|---|
| `variants.bed`, `variants.tsv` | All LD variants with normalized coordinates |
| `variant_nfr_overlap.tsv` | Every NFR overlap and its signal measurements |
| `candidate_support.tsv` | Strong-LD NFR hits, including unsupported candidates |
| `prioritized_variants.tsv` | Candidate rows supported by both assays in the same condition |
| `run_metadata.json` | Parameters, declared assembly, input paths, LD SHA-256, software versions and counts |

Rows represent overlaps, so count unique variant IDs when reporting candidate
numbers. These criteria prioritize candidates for functional follow-up; they
do not establish causality.

## Example validation

Using the supplied tracks: 624 variants, 95 with r² ≥ 0.8, 16 variants with
NFR overlaps, two strong-LD NFR candidates and one supported variant.
rs339331 passes both signal criteria in DHT and vehicle. rs1321372 overlaps a
DHT NFR but fails the ATAC criterion. Exact interval and ratio expectations
are in [variant_expected_results.tsv](variant_expected_results.tsv).

Run the scientific boundary checks with:

```bash
python -m unittest discover -s tests -v
```
