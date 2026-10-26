#!/usr/bin/env python3
"""
compare_counts.py - compare two SMuRF outputs of the SAME input (e.g. v3 production vs v4) on real data, streaming,
and print aggregate counts only (no positions, no sample names) - the output can be shared.

    python3 tests/compare_counts.py <v3>.SMuRF.vcf <v4>.SMuRF.vcf
    python3 tests/compare_counts.py --cells <v3_dir> <v4_dir> <prefix>     # per-cell <prefix>_<cell>.SMuRF.filtered.vcf

Same equality rules as vcfcompare.py (numbers as numbers, FILTER as a set, a missing value = absent). SMuRF writes
every input record in input order, so the two files are read side by side; the first site mismatch stops the run.
Expected for v4 at v3 settings: no differences, except FILTER changes involving OverlappingIndelInControl (v3 used
the last BAM / last VCF column; fixed in v4, S3).
"""
import collections
import glob
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vcfcompare import DEF, IGNORED_META, _missing, _norm_value  # noqa: E402


def _open(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def records(path):
    """(defs, samples, generator of parsed records)"""
    fh = _open(path)
    defs, samples = set(), []
    for line in fh:
        if line.startswith('##'):
            m = DEF.match(line)
            if m and not line.startswith(IGNORED_META):
                defs.add(m.groups())
            continue
        if line.startswith('#CHROM'):
            samples = line.rstrip('\n').split('\t')[9:]
            break

    def gen():
        for line in fh:
            cols = line.rstrip('\n').split('\t')
            info = {}
            if cols[7] != '.':
                for item in cols[7].split(';'):
                    key, _, value = item.partition('=')
                    if '=' not in item:
                        info[key] = True
                    elif not _missing(value):
                        info[key] = _norm_value(value)
            calls = []
            if len(cols) > 8:
                keys = cols[8].split(':')
                for data in cols[9:]:
                    calls.append({k: _norm_value(v) for k, v in zip(keys, data.split(':')) if not _missing(v)})
            yield ((cols[0], cols[1], cols[3], cols[4]), cols[2], cols[5], frozenset(cols[6].split(';')), info, calls)
        fh.close()
    return defs, samples, gen()


def compare(a_path, b_path):
    a_defs, a_samples, a_recs = records(a_path)
    b_defs, b_samples, b_recs = records(b_path)
    out = collections.Counter()
    filt = collections.Counter()
    info_keys = collections.Counter()
    fmt_keys = collections.Counter()
    info_examples = collections.defaultdict(list)
    print("comparison\tA = %s, B = %s" % (os.path.basename(a_path), os.path.basename(b_path)))
    print("samples_equal\t%s\t(%d samples)" % (a_samples == b_samples, len(a_samples)))
    for d in sorted(a_defs - b_defs):
        print("header_only_in_A\t%s\t%s" % (d[0], d[1]))
    for d in sorted(b_defs - a_defs):
        print("header_only_in_B\t%s\t%s" % (d[0], d[1]))
    for ra, rb in zip(a_recs, b_recs):
        out['records'] += 1
        if ra[0] != rb[0]:
            print("ERROR\tsite order differs at record %d - stop (inputs not the same?)" % out['records'])
            return 1
        same = True
        if ra[1] != rb[1]:
            out['ID_differs'] += 1; same = False
        if (ra[2] != rb[2]) and not (ra[2] != '.' and rb[2] != '.' and abs(float(ra[2]) - float(rb[2])) < 0.01):
            out['QUAL_differs'] += 1; same = False
        if ra[3] != rb[3]:
            filt[(';'.join(sorted(ra[3])), ';'.join(sorted(rb[3])))] += 1; same = False
        if ra[4] != rb[4]:
            same = False
            for k in set(ra[4]) | set(rb[4]):
                if ra[4].get(k) != rb[4].get(k):
                    info_keys[k] += 1
                    if len(info_examples[k]) < 5:       # values only, no position
                        info_examples[k].append((ra[4].get(k), rb[4].get(k)))
        if ra[5] != rb[5]:
            same = False
            for ca, cb in zip(ra[5], rb[5]):
                for k in set(ca) | set(cb):
                    if ca.get(k) != cb.get(k):
                        fmt_keys[k] += 1
        out['equal' if same else 'differ'] += 1
    rest_a = sum(1 for _ in a_recs)
    rest_b = sum(1 for _ in b_recs)
    print("records_compared\t%d" % out['records'])
    print("records_equal\t%d" % out['equal'])
    print("records_differ\t%d" % out['differ'])
    print("records_only_in_A\t%d" % rest_a)
    print("records_only_in_B\t%d" % rest_b)
    print("ID_differs\t%d\nQUAL_differs\t%d" % (out['ID_differs'], out['QUAL_differs']))
    print("FILTER_change\tA\tB\trecords")
    for (fa, fb), n in filt.most_common():
        print("FILTER_change\t%s\t%s\t%d" % (fa, fb, n))
    for k, n in info_keys.most_common():
        print("INFO_key_differs\t%s\t%d" % (k, n))
        for va, vb in info_examples[k]:
            print("INFO_example\t%s\tA=%s\tB=%s" % (k, va, vb))
    for k, n in fmt_keys.most_common():
        print("FORMAT_key_differs\t%s\t%d\t(sample values)" % (k, n))
    return 0 if out['differ'] == 0 and rest_a == 0 and rest_b == 0 else 2


def compare_cells(a_dir, b_dir, prefix):
    a_files = {os.path.basename(f)[len(prefix) + 1:-len('.SMuRF.filtered.vcf')]: f
               for f in glob.glob(os.path.join(a_dir, prefix + '_*.SMuRF.filtered.vcf'))}
    b_files = {os.path.basename(f)[len(prefix) + 1:-len('.SMuRF.filtered.vcf')]: f
               for f in glob.glob(os.path.join(b_dir, prefix + '_*.SMuRF.filtered.vcf'))}
    print("cells_only_in_A\t%d\ncells_only_in_B\t%d" % (len(set(a_files) - set(b_files)), len(set(b_files) - set(a_files))))
    print("cell\trecords_A\trecords_B\tin_both\tonly_A\tonly_B")
    for i, cell in enumerate(sorted(set(a_files) & set(b_files)), 1):
        sa = {r[0] for r in records(a_files[cell])[2]}
        sb = {r[0] for r in records(b_files[cell])[2]}
        print("Cell_%02d\t%d\t%d\t%d\t%d\t%d" % (i, len(sa), len(sb), len(sa & sb), len(sa - sb), len(sb - sa)))


if __name__ == '__main__':
    if len(sys.argv) == 3:
        sys.exit(compare(sys.argv[1], sys.argv[2]))
    if len(sys.argv) == 5 and sys.argv[1] == '--cells':
        compare_cells(*sys.argv[2:])
        sys.exit(0)
    sys.exit(__doc__)
