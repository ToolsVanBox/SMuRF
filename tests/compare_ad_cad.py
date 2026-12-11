#!/usr/bin/env python3
"""
How would SMuRF's VAF-stage decisions change if the read counts came from GATK's FORMAT/AD instead of the BAMs?
Two alternatives are compared with the BAM counts (CAD): AD for every sample, and HYBRID = AD for the cells with the
BAM counts for the normal.

    python3 tests/compare_ad_cad.py <name>.SMuRF.vcf[.gz] -c <thresholds.ini of that run> -n <normal> > ad_cad.txt

Takes the records of a finished SMuRF run that reached the BAM check (they hold both AD and CAD) and runs SMuRF's own
genotype and VAF filters with CAD (must reproduce the run), AD and HYBRID. Prints counts only, no positions or
sample names. OverlappingIndelInControl cannot be derived from AD: it is taken from the run in both.
"""
import argparse
import collections
import os
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import SMuRF  # noqa: E402

def alt_bin(counts, names):
    """Variant reads in the normal(s): '0', '1', '2', '3+', or 'no count'."""
    found = [counts[n][0] for n in names if n in counts]
    if not found:
        return 'no count'
    return str(sum(found)) if sum(found) < 3 else '3+'


DEPTHS = [(0, 5, '<5'), (5, 10, '5-9'), (10, 20, '10-19'), (20, 10 ** 9, '>=20')]


def replay(record, s, normals, counts, overlap):
    """(FILTER set, cells called) with the given {sample: (variant, reference)} counts."""
    rec = record.copy()
    filters = []
    if not SMuRF.sample_quality_control(rec, filters, s, normals):
        return frozenset(filters), set()
    SMuRF.count_reads = lambda name, *_: counts.get(name, (0, 0)) + (int(overlap and name in normals), 0)
    SMuRF.calculate_vaf(rec, filters, s, normals, [(name, name) for name in rec.samples])
    called = set()
    if not filters:
        called = set(rec.info.get('CLONAL_SAMPLE_NAMES', ())) & set(rec.info.get('PASS_QC_SAMPLE_NAMES', ()))
    return frozenset(filters or ['PASS']), called - set(normals)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('vcf')
    parser.add_argument('-c', '--config', required=True)
    parser.add_argument('-n', '--normal', action='append', required=True)
    args = parser.parse_args()
    totals = collections.Counter()
    transitions = collections.Counter()
    calls = collections.Counter()
    sites = collections.Counter()
    normal_reads = collections.Counter()
    with pysam.VariantFile(args.vcf) as vcf:
        s = SMuRF.config_values(SMuRF.read_config(args.config), len(vcf.header.samples))
        # the replay injects the counts through count_reads: only BAM counting calls it for the cells (with AD, the
        # v5 default, calculate_vaf reads FORMAT/AD and every method would replay AD)
        s['cell_counts_snv'] = s['cell_counts_indel'] = 'BAM'
        missing = [n for n in args.normal if n not in vcf.header.samples]
        if missing:
            sys.exit('Normal sample not in the VCF')
        for record in vcf:
            if 'CAD' not in record.format:
                continue
            cad, ad = {}, {}
            for name, call in record.samples.items():
                value = call.get('CAD')
                if value and None not in value:
                    cad[name] = (value[1], value[0])
                value = call.get('AD')
                if value and len(value) > 1 and None not in value[:2]:
                    ad[name] = (value[1], value[0])
            if not cad:
                continue
            kind = 'SNV' if len(record.ref) == 1 and len(record.alts[0]) == 1 else 'indel'
            observed = frozenset(record.filter.keys())
            overlap = 'OverlappingIndelInControl' in observed
            hybrid = {name: value for name, value in ad.items() if name not in args.normal}
            hybrid.update({name: value for name, value in cad.items() if name in args.normal})
            results = {'CAD': replay(record, s, args.normal, cad, overlap),
                       'AD': replay(record, s, args.normal, ad, overlap),
                       'HYBRID': replay(record, s, args.normal, hybrid, overlap)}
            filt_cad, called_cad = results['CAD']
            totals[kind, 'records'] += 1
            totals[kind, 'replay differs from the run'] += filt_cad != observed
            normal_reads[kind, alt_bin(cad, args.normal), alt_bin(ad, args.normal)] += 1
            for method, (filt, called) in results.items():
                sites[kind, method] += filt == {'PASS'}
                if method == 'CAD':
                    continue
                transitions[method, kind, ';'.join(sorted(filt_cad)), ';'.join(sorted(filt))] += 1
                for name in called_cad | called:
                    depth = sum(cad.get(name, (0, 0)))
                    band = next(label for low, high, label in DEPTHS if low <= depth < high)
                    which = 'both' if name in called_cad and name in called else \
                        'CAD only' if name in called_cad else 'other only'
                    calls[method, kind, band, which] += 1

    print('## Records that reached the BAM check')
    for (kind, what), n in sorted(totals.items()):
        print(kind, what, n, sep='\t')
    print('\n## Sites passing: kind, method, records')
    for (kind, method), n in sorted(sites.items()):
        print(kind, method, n, sep='\t')
    print('\n## Variant reads in the normal: kind, in the BAM (CAD), in AD, records')
    for (kind, in_cad, in_ad), n in sorted(normal_reads.items()):
        print(kind, in_cad, in_ad, n, sep='\t')
    for method in ('AD', 'HYBRID'):
        print('\n## {}: site FILTER: kind, with CAD, with {}, records'.format(method, method))
        for (m, kind, a, b), n in sorted(transitions.items(), key=lambda x: (x[0][1], -x[1])):
            if m == method:
                print(kind, a, b, n, sep='\t')
        print('\n## {}: calls per cell (cell x site) by the cell\'s BAM depth: kind, depth, both, CAD only, {} only'
              .format(method, method))
        for kind in ('SNV', 'indel'):
            for _, _, band in DEPTHS:
                print(kind, band, *(calls[method, kind, band, w] for w in ('both', 'CAD only', 'other only')), sep='\t')


if __name__ == '__main__':
    main()
