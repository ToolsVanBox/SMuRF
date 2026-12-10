"""
Compare two VCF files by content, not by text (PyVCF and htslib format numbers differently, e.g. MQ=60.0 vs MQ=60).

Equal means: same samples; same INFO/FORMAT/FILTER definitions (ID, Number, Type); and per record the same CHROM, POS,
ID, REF, ALT, QUAL, FILTER set, INFO values and per-sample FORMAT values. A missing value ('.', empty, or the key
absent) counts as one and the same thing; numbers are compared as numbers.
"""
import gzip
import math
import re

DEF = re.compile(r'^##(INFO|FORMAT|FILTER)=<ID=([^,>]+)(?:,Number=([^,]+))?(?:,Type=([^,]+))?')
# ##FORMAT=<ID=CS: added in v5 (where CAD and VAF come from); not in the v3 reference output
IGNORED_META = ("##fileformat", "##SMuRFCmd", "##SMuRFVersion", "##source", "##bcftools", "##contig", "##FILTER=<ID=PASS",
                "##FORMAT=<ID=CS,")


def _open(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def _missing(value):
    return value is None or value in ('', '.') or all(v in ('', '.') for v in value.split(','))


def _norm_value(value):
    out = []
    for v in value.split(','):
        try:
            f = float(v)
            # NaN (e.g. GATK's InbreedingCoeff=NaN) is not equal to itself: compare it as a label
            out.append('nan' if math.isnan(f) else round(f, 6))
        except ValueError:
            out.append(v)
    return tuple(out)


def read_vcf(path):
    defs, samples, records = set(), [], []
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('##'):
                m = DEF.match(line)
                if m and not line.startswith(IGNORED_META):
                    defs.add(m.groups())
                continue
            if line.startswith('#CHROM'):
                samples = line.split('\t')[9:]
                continue
            cols = line.split('\t')
            info = {}
            if cols[7] != '.':
                for item in cols[7].split(';'):
                    key, _, value = item.partition('=')
                    if '=' not in item:
                        info[key] = True
                    elif not _missing(value):
                        info[key] = _norm_value(value)
            calls = {}
            if len(cols) > 8:
                keys = cols[8].split(':')
                for name, data in zip(samples, cols[9:]):
                    values = data.split(':')
                    calls[name] = {k: _norm_value(v) for k, v in zip(keys, values) if not _missing(v) and k != 'CS'}
            records.append({
                'site': (cols[0], int(cols[1]), cols[3], cols[4]),
                'ID': None if cols[2] == '.' else cols[2],
                'QUAL': None if cols[5] == '.' else round(float(cols[5]), 2),
                'FILTER': frozenset(cols[6].split(';')),
                'INFO': info,
                'FORMAT': calls,
            })
    return defs, samples, records


def compare(expected_path, actual_path, max_diffs=50):
    """List of differences (empty = equal)."""
    e_defs, e_samples, e_recs = read_vcf(expected_path)
    a_defs, a_samples, a_recs = read_vcf(actual_path)
    diffs = []
    if e_samples != a_samples:
        diffs.append('samples: {} != {}'.format(e_samples, a_samples))
    for d in sorted(e_defs - a_defs):
        diffs.append('header definition missing: {}'.format(d))
    for d in sorted(a_defs - e_defs):
        diffs.append('header definition extra: {}'.format(d))
    e_sites = [r['site'] for r in e_recs]
    a_sites = [r['site'] for r in a_recs]
    if e_sites != a_sites:
        diffs.append('records differ: expected {} records, got {}; first difference at {}'.format(
            len(e_sites), len(a_sites),
            next(((e, a) for e, a in zip(e_sites, a_sites) if e != a), 'end of file')))
    for e, a in zip(e_recs, a_recs):
        if e['site'] != a['site']:
            break
        for field in ('ID', 'QUAL', 'FILTER', 'INFO'):
            if e[field] != a[field]:
                diffs.append('{} {}: {} != {}'.format(e['site'], field, e[field], a[field]))
        for name in e_samples:
            ec, ac = e['FORMAT'].get(name, {}), a['FORMAT'].get(name, {})
            if ec != ac:
                diffs.append('{} FORMAT {}: {} != {}'.format(e['site'], name, ec, ac))
        if len(diffs) >= max_diffs:
            break
    return diffs
