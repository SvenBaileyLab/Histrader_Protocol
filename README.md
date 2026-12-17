# HisTrader protocol: nucleosome-free regions from histone ChIP-seq

Scripts for the STAR Protocols paper *Protocol for mapping nucleosome-free
regions in histone modification ChIP-seq profiles with HisTrader to identify
enriched transcription factor motifs and prioritize noncoding variants*
(Esfehani, Kirbizakis, White, and Bailey; in preparation). The workflow aligns
histone-mark ChIP-seq reads, calls broad peaks, identifies nucleosome-free
regions (NFRs) inside them with [HisTrader](https://github.com/SvenBaileyLab/HisTrader)
1.1.0, compares two conditions, validates the NFRs with ATAC-seq, and tests
condition-specific NFRs for transcription factor motifs.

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
`resources/nextflow.config` and `THREADS` in `resources/project.cfg`. The
example values (8 CPUs, 32 GB maximum memory) are those of the example run;
set them to the resources of your computer.


## Citation

If you use these scripts, please cite the protocol (reference to be added on
publication) and HisTrader:

Kirbizakis, E., Yan, Y., Gnanapragasam, A., Cavalcante de Moura, J., Zhang, X.,
and Bailey, S.D. (2026). Cell Rep. Methods, 101607.
https://doi.org/10.1016/j.crmeth.2026.101607

The example data are from GEO GSE205885.

## License

GNU General Public License v3.0, the same license as HisTrader (see `LICENSE`).
