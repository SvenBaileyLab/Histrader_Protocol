# HisTrader protocol: nucleosome-free regions from histone ChIP-seq

Scripts for the STAR Protocols paper *Protocol for mapping nucleosome-free
regions in histone modification ChIP-seq profiles with HisTrader to identify
enriched transcription factor motifs and prioritize noncoding variants*
(Esfehani, Kirbizakis, White, and Bailey; in preparation). The workflow aligns
histone-mark ChIP-seq reads, calls broad peaks, identifies nucleosome-free
regions (NFRs) inside them with [HisTrader](https://github.com/SvenBaileyLab/HisTrader)
1.1.0, compares two conditions, validates the NFRs with ATAC-seq, and tests
condition-specific NFRs for transcription factor motifs. An optional final step
prioritizes LD-linked noncoding variants using NFR overlap and matched signals.

The example uses H3K27ac ChIP-seq and ATAC-seq of LNCaP cells treated with DHT
or vehicle (GEO: [GSE205885](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205885)),
aligned to hg38. Every organism-, assembly-, mark-, and condition-specific
value is set in one file, `resources/project.cfg`, so the same scripts run on
other data.

The protocol paper gives every command, explains each option, and lists the
expected outcomes and troubleshooting. This README is a short guide to running
the scripts.

## Requirements

- Linux or macOS with bash
- [Miniforge](https://github.com/conda-forge/miniforge) (conda with mamba)
- Internet access for nf-core pipelines, reference files, and SRA downloads
- Paired-end FASTQ files; ChIP-seq without an input or IgG control is supported

CPU and memory limits for the nf-core pipelines are set in
`resources/nextflow.config`. The
example values (8 CPUs, 32 GB maximum memory) are those of the example run;
set them to the resources of your computer.


## Run the protocol

Activate `Histrader` and run every command from this folder. Follow the
manuscript's “Before you begin” for reference and FASTQ downloads and review
`resources/project.cfg` and the sample sheets before starting. See
[scripts/00_setup/README.md](scripts/00_setup/README.md) for installation.
The SRA Toolkit download step uses a separate `sra` environment.

| Manuscript steps | Command |
|---|---|
| 1–4: ChIP-seq alignment | `bash scripts/02_run_chipseq.sh` |
| 5–8: ATAC-seq alignment (optional validation) | `bash scripts/03_run_atacseq.sh` |
| 9–11: replicate agreement | `bash scripts/03b_assess_chipseq_replicates.sh` |
| 12–17: broad peaks and SPMR tracks | `bash scripts/04_call_h3k27ac_peaks.sh` |
| 18–21: all-valley and max-valley NFRs | `bash scripts/05_run_histrader.sh` |
| 22–26: gained, lost and shared peaks | `bash scripts/06_compare_h3k27ac.sh` |
| 27–32: NFR sets | `bash scripts/07_build_nfr_sets.sh` |
| 33–38: ATAC validation | `bash scripts/08_validate_with_atac.sh` |
| 39–45: motif enrichment | `bash scripts/09_run_motif_enrichment.sh` |
| 47–48: optional variant mapping (LD download is step 46) | `bash scripts/11_map_variants_to_nfr.sh resources/project.cfg map` |

After replicate assessment, choose `REPLICATE_MODE=merge` or `keep` in the
config before peak calling. DiffBind additionally requires `keep` and at least
three biological replicates per condition.

See [variant prioritization](docs/variant_prioritization.md) for the optional
final step, its inputs, outputs and expected example results.
The variant signal-support calculation requires matched ATAC-seq tracks.

The [manuscript alignment report](docs/manuscript_alignment.md) records the
changes, validation and remaining manuscript inconsistencies.


## Citation

If you use these scripts, please cite the protocol (reference to be added on
publication) and HisTrader:

Kirbizakis, E., Yan, Y., Gnanapragasam, A., Cavalcante de Moura, J., Zhang, X.,
and Bailey, S.D. (2026). Cell Rep. Methods, 101607.
https://doi.org/10.1016/j.crmeth.2026.101607

The example data are from GEO GSE205885.

## License

GNU General Public License v3.0, the same license as HisTrader (see `LICENSE`).
