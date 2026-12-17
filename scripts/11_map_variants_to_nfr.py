#!/usr/bin/env python3
"""Map an Ensembl LD table to HisTrader NFRs and quantify matched assay support."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys
import platform
import importlib.metadata

import numpy as np
import pandas as pd
import pyBigWig


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--variants', required=True, type=Path)
    p.add_argument('--lead', required=True)
    p.add_argument('--assembly', default='unspecified', help='Declared input assembly, recorded in metadata')
    p.add_argument('--locus', required=True, help='Chromosome:start-end; 1-based inclusive')
    p.add_argument('--chrom-sizes', required=True, type=Path)
    for name in ('nfr', 'h3', 'atac'):
        p.add_argument('--' + name, action='append', required=True, metavar='LABEL=PATH')
    p.add_argument('--r2-min', type=float, default=0.8)
    p.add_argument('--h3-depletion-min', type=float, default=1.0)
    p.add_argument('--atac-enrichment-min', type=float, default=1.0)
    p.add_argument('--out', type=Path, required=True)
    return p.parse_args()


def labelled(items):
    result = {}
    for item in items:
        label, sep, value = item.partition('=')
        if not sep or not label or not value or label in result:
            raise ValueError('Expected unique LABEL=PATH arguments')
        result[label] = Path(value)
    return result


def ratio(numerator, denominator):
    if denominator > 0:
        return numerator / denominator
    return np.inf if numerator > 0 else np.nan


def main():
    args = arguments()
    if not 0 <= args.r2_min <= 1:
        raise ValueError('--r2-min must be between 0 and 1')
    if args.h3_depletion_min < 0 or args.atac_enrichment_min < 0:
        raise ValueError('Support thresholds must be nonnegative')
    match = re.fullmatch(r'([^:]+):(\d+)-(\d+)', args.locus)
    if not match:
        raise ValueError('--locus must be chromosome:start-end')
    chrom, left, right = match[1], int(match[2]), int(match[3])
    sizes = dict(pd.read_csv(args.chrom_sizes, sep='\t', header=None).iloc[:, :2].itertuples(index=False, name=None))
    if chrom not in sizes or not 1 <= left < right <= sizes[chrom]:
        raise ValueError('Locus is outside the chromosome-size file')
    nfr, h3, atac = [labelled(getattr(args, key)) for key in ('nfr', 'h3', 'atac')]
    if set(nfr) != set(h3) or set(nfr) != set(atac):
        raise ValueError('NFR, H3K27ac and ATAC condition labels must match')
    v = pd.read_csv(args.variants, sep='\t', keep_default_na=False)
    required = ['Variation ID', 'Location', 'r2', 'Phenotypes']
    if not all(k in v for k in required):
        raise ValueError('Missing required LD columns: ' + ', '.join(required))
    if v['Variation ID'].duplicated().any():
        raise ValueError('Variant IDs must be unique')
    loc = v.Location.str.extract(r'^(?:chr)?([^:]+):(\d+)-(\d+)$')
    if loc.isna().any().any():
        raise ValueError('Invalid Location; expected chromosome:position-position')
    v['chrom'] = [c if c in sizes else 'chr' + c for c in loc[0]]
    v['start'] = loc[1].astype(int) - 1
    v['end'] = loc[2].astype(int)
    # Ensembl insertions have start=end+1; anchor them to the preceding reference base.
    insertions = v.end == v.start
    if (v.end < v.start).any():
        raise ValueError('Invalid variant interval (start exceeds end by more than one)')
    v.loc[insertions, 'start'] = v.loc[insertions, 'end'] - 1
    v['coordinate_type'] = np.where(insertions, 'insertion_left_anchor', np.where(v.end-v.start == 1, 'single_base', 'reference_interval'))
    for row in v.itertuples():
        if row.chrom not in sizes or not 0 <= row.start < row.end <= sizes[row.chrom]:
            raise ValueError('Variant outside chromosome sizes; check assembly and naming')
    v['r2'] = pd.to_numeric(v.r2, errors='coerce')
    lead = v['Variation ID'] == args.lead
    if lead.sum() != 1:
        raise ValueError('The LD table must contain the lead variant exactly once')
    v.loc[lead & v.r2.isna(), 'r2'] = 1.0
    if v.r2.isna().any() or not v.r2.between(0, 1).all():
        raise ValueError('Only the lead self-LD may be undefined; r2 must lie in [0,1]')
    if v.loc[lead, 'r2'].item() != 1:
        raise ValueError('The lead variant self-LD must be 1')
    if not ((v.chrom == chrom) & (v.start >= left-1) & (v.end <= right)).all():
        raise ValueError('Choose a locus containing every LD-table variant')
    v = v.sort_values(['chrom', 'start']).reset_index(drop=True)
    rows = []
    columns = ['variant', 'chrom', 'start', 'end', 'r2', 'condition', 'nfr_start', 'nfr_end', 'peak_start', 'peak_end', 'nfr_width', 'h3_nfr_mean', 'h3_peak_mean', 'h3_depletion', 'atac_nfr_mean', 'atac_rest_peak_mean', 'atac_enrichment', 'atac_summit_distance_bp', 'h3_coverage', 'atac_coverage']
    for condition in nfr:
        try:
            intervals = pd.read_csv(nfr[condition], sep='\t', header=None)
        except pd.errors.EmptyDataError:
            intervals = pd.DataFrame(columns=range(4))
        if intervals.shape[1] < 4:
            raise ValueError('HisTrader NFR BED requires parent peak in column four')
        intervals = intervals[intervals[0] == chrom].drop_duplicates([0, 1, 2, 3])
        with pyBigWig.open(str(h3[condition])) as h, pyBigWig.open(str(atac[condition])) as a:
            for track in (h, a):
                if track.chroms().get(chrom) != sizes[chrom]:
                    raise ValueError(f'bigWig chromosome length mismatch for {condition}; check assembly')
            for _, variant in v.iterrows():
                hits = intervals[(intervals[1] < variant.end) & (intervals[2] > variant.start)]
                for hit in hits.itertuples(index=False, name=None):
                    ns, ne = int(hit[1]), int(hit[2])
                    parent = re.fullmatch(r'([^:]+):(\d+)-(\d+)', str(hit[3]))
                    if parent is None or parent[1] != chrom:
                        raise ValueError(f'Invalid parent peak: {hit[3]}')
                    ps, pe = int(parent[2]), int(parent[3])
                    if not 0 <= ps <= ns < ne <= pe <= sizes[chrom] or ne-ns == pe-ps:
                        raise ValueError('NFR must be inside a larger, valid enclosing peak')
                    hv = np.asarray(h.values(chrom, ps, pe), dtype=float)
                    av = np.asarray(a.values(chrom, ps, pe), dtype=float)
                    if np.isinf(hv).any() or np.isinf(av).any() or (hv < 0).any() or (av < 0).any():
                        raise ValueError('Use nonnegative enrichment/pileup signals')
                    hc, ac = np.isfinite(hv).mean(), np.isfinite(av).mean()
                    hv, av = np.nan_to_num(hv), np.nan_to_num(av)
                    mask = np.zeros(pe-ps, dtype=bool)
                    mask[ns-ps:ne-ps] = True
                    hi, hp, ai, ao = hv[mask].mean(), hv.mean(), av[mask].mean(), av[~mask].mean()
                    summit = ns + int(np.argmax(av[mask])) if av[mask].max() > 0 else None
                    rows.append([variant['Variation ID'], chrom, variant.start, variant.end, variant.r2, condition, ns, ne, ps, pe, ne-ns, hi, hp, ratio(hp, hi), ai, ao, ratio(ai, ao), max(variant.start-summit, summit-(variant.end-1), 0) if summit is not None else np.nan, hc, ac])
    support = pd.DataFrame(rows, columns=columns)
    support['strong_ld'] = support.r2 >= args.r2_min
    support['supported'] = (support.h3_depletion > args.h3_depletion_min) & (support.atac_enrichment > args.atac_enrichment_min)
    candidates = support[support.strong_ld].copy()
    args.out.mkdir(parents=True, exist_ok=True)
    v[['chrom', 'start', 'end', 'Variation ID', 'r2']].to_csv(args.out/'variants.bed', sep='\t', index=False, header=False)
    v.to_csv(args.out/'variants.tsv', sep='\t', index=False)
    support.to_csv(args.out/'variant_nfr_overlap.tsv', sep='\t', index=False)
    candidates.to_csv(args.out/'candidate_support.tsv', sep='\t', index=False)
    candidates[candidates.supported].to_csv(args.out/'prioritized_variants.tsv', sep='\t', index=False)
    summary = dict(n_variants=len(v), span_bp=int(v.end.max()-v.end.min()), n_strong_ld=int((v.r2 >= args.r2_min).sum()), n_nfr_variants=int(support.variant.nunique()), n_candidates=int(candidates.variant.nunique()), n_prioritized=int(candidates[candidates.supported].variant.nunique()))
    metadata = dict(summary=summary, parameters={k: str(val) if isinstance(val, Path) else val for k, val in vars(args).items()}, ld_sha256=hashlib.sha256(args.variants.read_bytes()).hexdigest(), python=platform.python_version(), versions={k: importlib.metadata.version(k) for k in ('numpy','pandas','pyBigWig')})
    (args.out/'run_metadata.json').write_text(json.dumps(metadata, indent=2)+'\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError) as error:
        sys.exit(f'FATAL: {error}')
