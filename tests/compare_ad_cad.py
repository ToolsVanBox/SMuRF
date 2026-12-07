#!/usr/bin/env python3
"""
How would SMuRF's VAF-stage decisions change if the read counts came from GATK's FORMAT/AD instead of the BAMs?

    python3 tests/compare_ad_cad.py <name>.SMuRF.vcf[.gz] -c <thresholds.ini of that run> -n <normal> > ad_cad.txt

Takes the records of a finished SMuRF run that reached the BAM check (they hold both AD and CAD) and runs SMuRF's own
genotype and VAF filters twice: with CAD (must reproduce the run) and with AD. Prints counts only, no positions or
sample names. OverlappingIndelInControl cannot be derived from AD: it is taken from the run in both.
"""
import argparse
import collections
import os
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import SMuRF  # noqa: E402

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
    with pysam.VariantFile(args.vcf) as vcf:
        s = SMuRF.config_values(SMuRF.read_config(args.config), len(vcf.header.samples))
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
            filt_cad, called_cad = replay(record, s, args.normal, cad, overlap)
            filt_ad, called_ad = replay(record, s, args.normal, ad, overlap)
            totals[kind, 'records'] += 1
            totals[kind, 'replay differs from the run'] += filt_cad != observed
            transitions[kind, ';'.join(sorted(filt_cad)), ';'.join(sorted(filt_ad))] += 1
            for name in called_cad | called_ad:
                depth = sum(cad.get(name, (0, 0)))
                band = next(label for low, high, label in DEPTHS if low <= depth < high)
                which = 'both' if name in called_cad and name in called_ad else \
                    'CAD only' if name in called_cad else 'AD only'
                calls[kind, band, which] += 1

    print('## Records that reached the BAM check')
    for (kind, what), n in sorted(totals.items()):
        print(kind, what, n, sep='\t')
    print('\n## Site FILTER: kind, with CAD, with AD, records')
    for (kind, a, b), n in sorted(transitions.items(), key=lambda x: (x[0][0], -x[1])):
        print(kind, a, b, n, sep='\t')
    print('\n## Calls per cell (cell x site), by the cell\'s BAM depth: kind, depth, both, CAD only, AD only')
    for kind in ('SNV', 'indel'):
        for _, _, band in DEPTHS:
            print(kind, band, *(calls[kind, band, w] for w in ('both', 'CAD only', 'AD only')), sep='\t')


if __name__ == '__main__':
    main()
