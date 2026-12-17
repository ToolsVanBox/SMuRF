#!/usr/bin/env python3
"""
SMuRF - Somatic Mutation Rechecker and Filtering.

Re-checks the somatic candidates of a multi-sample VCF in the BAM files of the samples and filters them.

    python SMuRF.py -i <input.vcf.gz> -b <sample.bam> [-b ...] -n <control sample> -t <threads> -c <config.ini>

Outputs (in the working directory): <input>.SMuRF.vcf.gz + .tbi (all records, with filters), <input>.SMuRF.filtered.vcf
(PASS records), <input>.SMuRF.vafplot.pdf and SMuRF_config.ini (the settings used); with --split_samples also
<input>_<sample>.SMuRF.filtered.vcf per non-control sample.

v4.1.0: compressed all-records VCF; only contigs with records are processed and each gets only its own blacklist
positions; timing per run on stderr. Same records as v4.0.1.
v4.2.0: count_fragments option; a read with the site at its first base is used (records can differ).
v5.0.0: cell_counts_snv / cell_counts_indel (default AD, BAM = as before) take the cells' counts from GATK's
FORMAT/AD; only the controls, and SNV cells with exactly min_alt_reads variant reads, are read in the BAMs.
FORMAT/CS records where CAD and VAF come from. Results change.
  A worker that dies (killed, e.g. out of memory, or a crash) stops the run with an error instead of a hang; exit 137
  if it was killed (SIGKILL), so a scheduler can retry with more memory. With AD counting, a VCF whose header has no
  FORMAT/AD stops at the start (every cell call would be lost).

v4.0.0: VCF handling with pysam (PyVCF 0.6.8 is unmaintained and does not install on current Python). The filter
logic is the same as v3.0.3 (tests/test_equivalence.py); known v3 issues are kept on purpose and marked "v3:" -
they are fixed one by one in later commits, each with its own test.
"""
import argparse
import collections
import math
import configparser
import gzip
import multiprocessing as mp
import os
import re
import shutil
import sys
import time
import warnings

import pysam

__version__ = 'v5.0.0'

# Defaults for every setting: the 30x configuration (config_15cov.ini or PTATO's thresholds.ini override it)
DEFAULT_CONFIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'config_30cov.ini')

TMP_DIR = 'SMuRF_tmp'

# the empty block that ends every BGZF file (SAM specification)
BGZF_EOF = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')

# INFO fields that some annotation tools declared as Integer although the values can be strings (e.g. "2|2").
# v3 retyped them to String; htslib would otherwise silently read "2|2" as 2.
STRING_INFO_FIELDS = {
    'dbNSFP_clinvar_clnsig': "Field 'clinvar_clnsig' from dbNSFP",
    'dbNSFP_clinvar_golden_stars': "Field 'clinvar_golden_stars' from dbNSFP",
    'dbNSFP_hg18_chr': "Field 'hg18_chr' from dbNSFP",
    'dbNSFP_hg19_chr': "Field 'hg19_chr' from dbNSFP",
}

NEW_FORMATS = [
    ('VAF', 'Float', 'Variant Allele Frequency calculated from the BAM file'),
    ('CAD', 'Integer', 'Calculated Allelic Depth, used for VAF calculation'),
    ('CS', 'String', 'Source of CAD and VAF: AD (GATK FORMAT/AD) or BAM (counted by SMuRF)'),
    ('FT', 'String', 'Sample filter'),
]

NEW_INFOS = [
    ('ABSENT_SAMPLES', 1, 'Integer', 'Number of samples without the variant'),
    ('SUBCLONAL_SAMPLES', 1, 'Integer', 'Number of samples with a subclonal variant'),
    ('CLONAL_SAMPLES', 1, 'Integer', 'Number of samples with a clonal variant'),
    ('ABSENT_CONTROLS', 1, 'Integer', 'Number of controls without the variant'),
    ('SUBCLONAL_CONTROLS', 1, 'Integer', 'Number of controls with a subclonal variant'),
    ('CLONAL_CONTROLS', 1, 'Integer', 'Number of controls with a clonal variant'),
    ('ABSENT_SAMPLE_NAMES', '.', 'String', 'Samples without the variant'),
    ('SUBCLONAL_SAMPLE_NAMES', '.', 'String', 'Samples with a subclonal variant'),
    ('CLONAL_SAMPLE_NAMES', '.', 'String', 'Samples with a clonal variant'),
    ('ABSENT_CONTROL_NAMES', '.', 'String', 'Controls without the variant'),
    ('SUBCLONAL_CONTROL_NAMES', '.', 'String', 'Controls with a subclonal variant'),
    ('CLONAL_CONTROL_NAMES', '.', 'String', 'Controls with a clonal variant'),
    ('PASS_QC_SAMPLES', 1, 'Integer', 'Number of samples which pass all quality control filters'),
    ('PASS_QC_CONTROLS', 1, 'Integer', 'Number of controls which pass all quality control filters'),
    ('FAIL_QC_SAMPLES', 1, 'Integer', 'Number of samples which failed one or multiple quality control filters'),
    ('FAIL_QC_CONTROLS', 1, 'Integer', 'Number of controls which failed one or multiple quality control filters'),
    ('PASS_QC_SAMPLE_NAMES', '.', 'String', 'Samples which pass all quality control filters'),
    ('PASS_QC_CONTROL_NAMES', '.', 'String', 'Controls which pass all quality control filters'),
    ('FAIL_QC_SAMPLE_NAMES', '.', 'String', 'Samples which failed one or multiple quality control filters'),
    ('FAIL_QC_CONTROL_NAMES', '.', 'String', 'Controls which failed one or multiple quality control filters'),
]


def new_filters(cfg):
    s = cfg['SMuRF']
    unit = 'fragments' if s['count_fragments'] else 'reads'
    return [
        ('KnownVariant', 'Known population variant (' + s['known_variant_desc'] + ')'),
        ('BadMQ', 'Variant with MQ <' + str(s['mq'])),
        ('BadQual', 'Variant with a QUAL <' + str(s['qual_min'])),
        ('MultiAllelic', 'Variant has multiple alternative alleles'),
        ('BlackList', 'Variant exists in a blacklist'),
        ('Indel', 'Variant is an indel'),
        ('ControlEvidence', 'Variant is also found in a control based on the GT'),
        ('NoSampleEvidence', 'Variant is not found in any of the samples based on the GT'),
        ('AllSamplesFailedQC', 'All samples failed the quality control'),
        ('AllControlsFailedQC', 'All controls failed the quality control'),
        ('ControlSubclonal', 'Variant is found as subclonal in a control based on the recalculated VAF'),
        ('ControlClonal', 'Variant is found as clonal in a control based on the recalculated VAF'),
        ('NoClonalSample', 'Variant is not found as clonal in any of the samples based on the recalculated VAF'),
        ('OverlappingIndelInControl', 'Overlapping indel found in control'),
        ('NoMQtag', 'No MQ tag found in info field'),
        ('FlankingControlEvidence', 'Flanking indel found in control'),
        # Sample filters (used in FORMAT/FT)
        ('LowCov', 'Variant has a coverage <' + str(s['coverage']) + ' in this sample/control'),
        ('NoGenoType', 'Genotype is empty for this sample/control'),
        ('isRef', 'Genotype is a reference (i.e. reference 0/0)'),
        ('isVariant', 'Genotype is a variant (i.e. not reference 0/0)'),
        ('LowGQ', 'Variant has a low genome quality for this sample/control'),
    ] + ([('LowAltReads', 'Sample has fewer than ' + str(s['min_alt_reads']) + ' ' + unit + ' with the variant (sample only)'
             + ('; split multi-allelic records: ' + str(max(s['min_alt_reads'], s['ma_min_alt_reads']))
                if s['ma_rescue'] else ''))]
         if s['min_alt_reads'] > 0 or s['ma_rescue'] else []) + (
        [('SpanningDeletion', 'Split multi-allelic record of a spanning deletion allele (*)'),
         ('OtherAllele', 'Split multi-allelic record: sample has more than ' + str(s['ma_max_other_reads']) +
          ' ' + unit + ' with another allele (sample only)')] if s['ma_rescue'] else [])


# ---------------------------------------------------------------------------------------------------------------
# Command line and config
# ---------------------------------------------------------------------------------------------------------------
def parse_args(argv=None):
    parser = argparse.ArgumentParser(description='SMuRF: re-check and filter somatic variants in the BAM files.')
    parser.add_argument('-i', '--input', type=str, help='Input indexed vcf.gz file', required=True)
    parser.add_argument('-b', '--bam', action='append', nargs="*", type=str, help='Input bam file', required=True)
    parser.add_argument('-n', '--normal', action='append', type=str, help='Normal sample name')
    parser.add_argument('-t', '--threads', type=int, help='Number of threads', default=8, required=False)
    parser.add_argument('-c', '--config', default=DEFAULT_CONFIG, type=str,
                        help='Give the full path to your own ini file (default: %(default)s)')
    parser.add_argument('--blacklist', type=str,
                        help='Blacklist file(s) (.bed or .vcf, comma separated); overrides `blacklist` in the config, '
                             'so the config can be the same on every system')
    parser.add_argument('-s', '--split_samples', action='store_true',
                        help='Also write one VCF per (non-control) sample: <input>_<sample>.SMuRF.filtered.vcf with the '
                             'PASS records in which the sample is clonal and passed QC')
    parser.add_argument('-v', '--version', action='version', version=__version__)
    args = parser.parse_args(argv)
    args.bam = [x for sub in args.bam for x in sub]           # flatten
    if not args.normal:
        args.normal = [None]
    return args


def read_config(path):
    """
    The package config_30cov.ini gives the defaults, a user config overrides them. Values may refer to environment
    variables as %(NAME)s (e.g. PTATO's %(projectDir)s), as in v3.
    """
    default = DEFAULT_CONFIG
    if not os.path.exists(path):
        sys.exit("Config file " + path + " does not exists")
    # v3 passed os.environ as is: it crashed when two variables differ only in case (NO_PROXY / no_proxy) or a
    # referenced value contains '%'. Keys are case-insensitive in configparser: first one wins, '%' kept literally.
    env = {}
    for key, value in os.environ.items():
        env.setdefault(key.lower(), value.replace('%', '%%'))
    cfg = configparser.ConfigParser(defaults=env)
    cfg.read([default, path] if path != default else [path])
    return cfg


def write_config(cfg, path):
    """The settings used, without the environment (v3 also wrote every environment variable into this file)."""
    out = configparser.ConfigParser(interpolation=None)
    env = set(cfg.defaults())
    for section in cfg.sections():
        out.add_section(section)
        for key, value in cfg.items(section, raw=True):
            if key in env and key not in cfg._sections[section]:
                continue
            out.set(section, key, value)
    with open(path, 'w') as fh:
        out.write(fh)


def config_values(cfg, n_samples):
    """
    Plain dict of the [SMuRF] settings (picklable for the worker processes), plus the derived values:
    - qual_min: with `qual_ref`, the batch-size-adjusted site QUAL cutoff qual_ref - 10 x log10(N samples in the
      VCF); without it, `qual` (v3 behaviour);
    - min_alt_reads: minimum reads with the variant for a sample to count as a carrier (0 = no minimum, v3).
    """
    s = {key: cfg['SMuRF'][key] for key in cfg._sections['SMuRF']}
    if s.get('qual_ref', '').strip():
        s['qual_min'] = round(float(s['qual_ref']) - 10 * math.log10(max(1, n_samples)), 2)
    else:
        s['qual_min'] = float(s['qual'])
    s['min_alt_reads'] = int(s.get('min_alt_reads', '0') or 0)
    s['count_fragments'] = as_bool(s.get('count_fragments', 'False'))
    for kind in ('snv', 'indel'):
        source = (s.get('cell_counts_' + kind, 'AD') or 'AD').strip().upper()
        if source not in ('BAM', 'AD'):
            raise ValueError('cell_counts_{} must be BAM or AD, not {}'.format(kind, source))
        s['cell_counts_' + kind] = source
    s['ma_rescue'] = as_bool(s.get('multiallelic_rescue', 'False'))
    s['ma_min_alt_reads'] = int(s.get('ma_min_alt_reads', '2') or 0)
    s['ma_max_other_reads'] = int(s.get('ma_max_other_reads', '0') or 0)
    if s.get('known_variant_info', '').strip():
        s['known_variant_desc'] = 'INFO/{} >= {}'.format(s['known_variant_info'].strip(), s.get('known_variant_min', '1'))
    else:
        s['known_variant_desc'] = 'variant has already an ID, excluding COSMIC_IDs'
    return s


def get_command_line(args):
    cmdline = [sys.argv[0]]
    for arg in vars(args):
        if type(getattr(args, arg)) is list:
            for a in getattr(args, arg):
                cmdline.append('--{} {}'.format(arg, str(a)))
        else:
            cmdline.append('--{} {}'.format(arg, str(getattr(args, arg))))
    return '"{}"'.format(" ".join(cmdline))


# ---------------------------------------------------------------------------------------------------------------
# Input, header, blacklist
# ---------------------------------------------------------------------------------------------------------------
def prepare_input(vcf_path):
    """
    Use the input as it is, unless it declares one of STRING_INFO_FIELDS with a non-String type: then write a copy
    with those header lines retyped to String (htslib parses values with the declared type).
    """
    with pysam.VariantFile(vcf_path) as vcf:
        wrong = [k for k in STRING_INFO_FIELDS if k in vcf.header.info and vcf.header.info[k].type != 'String']
    if not wrong:
        return vcf_path
    fixed = os.path.join(TMP_DIR, 'input.retyped.vcf.gz')
    pattern = re.compile(r'^##INFO=<ID=(' + '|'.join(map(re.escape, wrong)) + r'),')
    with gzip.open(vcf_path, 'rt', encoding='utf-8') as fin, pysam.BGZFile(fixed, 'wb') as fout:
        for line in fin:
            m = pattern.match(line)
            if m:
                line = '##INFO=<ID={},Number=1,Type=String,Description="{}">\n'.format(
                    m.group(1), STRING_INFO_FIELDS[m.group(1)])
            fout.write(line.encode('utf-8'))
    pysam.tabix_index(fixed, preset='vcf', force=True)
    return fixed


def add_header_lines(header, cfg, cmdline):
    """The header changes of v3 (fix_vcf_header + add_vcf_header)."""
    for key, desc in STRING_INFO_FIELDS.items():
        if key not in header.info:
            header.info.add(key, 1, 'String', desc)
    header.add_meta('SMuRFVersion', __version__)
    header.add_meta('SMuRFCmd', cmdline)
    header.add_meta('SMuRFQualMin', str(cfg['SMuRF']['qual_min']))
    header.add_meta('SMuRFCellCounts', 'SNV:{},indel:{}'.format(cfg['SMuRF']['cell_counts_snv'],
                                                              cfg['SMuRF']['cell_counts_indel']))
    header.add_meta('SMuRFCountUnit', 'fragment' if cfg['SMuRF']['count_fragments'] else 'read')
    for key, typ, desc in NEW_FORMATS:
        if key not in header.formats:
            header.formats.add(key, '.', typ, desc)
    for key, desc in new_filters(cfg):
        if key not in header.filters:
            header.filters.add(key, None, None, desc)
    for key, number, typ, desc in NEW_INFOS:
        if key not in header.info:
            header.info.add(key, number, typ, desc)
    if cfg['SMuRF']['ma_rescue'] and 'MA_RESCUED' not in header.info:
        header.info.add('MA_RESCUED', 0, 'Flag', 'Allele of a split multi-allelic record that passed the per-allele '
                        'evidence rules (rule R1)')


def create_blacklist(blacklist_setting):
    """{chromosome without chr/chrom prefix, lower case: set of 1-based positions}"""
    blacklist = collections.defaultdict(set)
    for bl in blacklist_setting.split(","):
        is_bed = bl.endswith(".bed")
        if not is_bed and not bl.endswith(".vcf"):
            warnings.warn("""The blacklist: {0} is not a .vcf or .bed file. Continuing with the following assumptions:\n
                          Column 1: Chromosome\n
                          Column 2: 1-based position\n
                          Header/Comments: #""".format(bl))
        with open(bl) as fh:
            for line in fh:
                line = line.split('#', 1)[0]       # comment="#" in v3 (pandas)
                if not line.strip():
                    continue
                cols = line.rstrip('\n').split('\t')
                pos = int(cols[1]) + (1 if is_bed else 0)   # BED is 0-based
                blacklist[normalise_chrom(cols[0])].add(pos)
    return dict(blacklist)


def as_bool(value):
    """ini boolean (True/False, yes/no, on/off, 1/0); an invalid value stops SMuRF."""
    states = configparser.ConfigParser.BOOLEAN_STATES
    if str(value).strip().lower() not in states:
        sys.exit("Not a boolean in the config: {!r}".format(value))
    return states[str(value).strip().lower()]


def normalise_chrom(chrom):
    return re.sub("chr|chrom", "", chrom.lower())


def get_sample_name(bam_path):
    """SM of the first read group, or False without one."""
    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        header = bam.header.to_dict()
    rg = header.get('RG')
    if not rg:
        return False
    return rg[0]['SM'] if type(rg) is list else rg['SM']


# ---------------------------------------------------------------------------------------------------------------
# Per-record logic (same order and decisions as v3)
# ---------------------------------------------------------------------------------------------------------------
def gt_string(sample):
    """The GT as written in the VCF ('0/1', '0|1', './.', '.')."""
    alleles = sample['GT'] if 'GT' in sample else None
    if alleles is None:
        return None
    sep = '|' if sample.phased else '/'
    return sep.join('.' if a is None else str(a) for a in alleles)


def check_vep_csq(header, f_ids, f_values, record):
    description = header.info['CSQ'].description.split("|")
    f_idx = [None] * len(f_ids)
    for i in range(0, len(f_ids)):
        if f_ids[i] in description:
            f_idx[i] = description.index(f_ids[i])
    csq = record.info['CSQ'][0].split("|")
    for i in range(0, len(f_values)):
        if f_idx[i]:                                       # v3: index 0 is never used
            if csq[f_idx[i]] and float(csq[f_idx[i]]) > float(f_values[i]):
                return True
    return False


def is_split_multiallelic(record):
    """
    One allele of a multi-allelic record split by `bcftools norm -m -any --old-rec-tag MA_ORIG`: MA_ORIG holds the
    original record (CHROM|POS|REF|ALT[|allele]) and its ALT has more than one allele.
    """
    if 'MA_ORIG' not in record.info:
        return False
    value = record.info['MA_ORIG']
    if isinstance(value, (tuple, list)):      # pysam splits the value at the commas of the original ALT list
        value = ','.join(str(v) for v in value)
    parts = str(value).split('|')
    return len(parts) > 3 and ',' in parts[3]


def gq_from_pl(call):
    """GQ from the (split) record's own PL: second-lowest minus lowest, capped at 99 as GATK; None without PL."""
    pl = call['PL'] if 'PL' in call else None
    if not pl or any(v is None for v in pl) or len(pl) < 2:
        return None
    lowest = sorted(pl)
    return min(99, lowest[1] - lowest[0])


def first_value(value):
    return value[0] if isinstance(value, (tuple, list)) else value


def id_rule(s):
    """
    v3's 'a record with an ID (not COSMIC) is a known variant': active only when known_variant_flag_ids is present
    and empty, and no population-frequency key (known_variant_info) is set. v3 crashed with a KeyError on a record
    with an ID when the key was absent; now an absent key means the rule is off.
    """
    return not s.get('known_variant_info', '').strip() and s.get('known_variant_flag_ids') == ''


def site_filters(record, header, s, blacklist):
    """Site-level checks of v3 (the if/elif chain); returns the filter list, empty = continue to sample QC."""
    filters = []
    known = False
    chrom = normalise_chrom(record.chrom)
    # v3: only active with a key 'known_variant_flag_values'; the production ini has 'know_variant_flag_values'
    if 'known_variant_flag_ids' in s and 'known_variant_flag_values' in s:
        flag_ids = s['known_variant_flag_ids'].split(" ")
        flag_values = s['known_variant_flag_values'].split(" ")
        if 'CSQ' in record.info:
            if check_vep_csq(header, flag_ids, flag_values, record):
                known = True
        for i in range(0, len(flag_ids)):
            if flag_ids[i] in record.info and first_value(record.info[flag_ids[i]]) > float(flag_values[i]):
                known = True
                break
    # S7: population-frequency marker in INFO, e.g. GNOMAD_COMMON (Number=A, 1 = common allele) from ASAP's
    # gnomAD module; the value for the first ALT (multi-allelic records are filtered below)
    key = s.get('known_variant_info', '').strip()
    if key and key in record.info:
        value = first_value(record.info[key])
        if value is not None and float(value) >= float(s.get('known_variant_min', '1')):
            known = True
    is_indel = len(record.alts[0]) > 1 or len(record.ref) > 1
    split_ma = is_split_multiallelic(record)
    if known:
        filters.append("KnownVariant")
    elif "MQ" not in record.info:
        filters.append("NoMQtag")
    elif record.id and "COSM" not in record.id and id_rule(s):
        filters.append('KnownVariant')
    elif record.qual < s['qual_min']:
        filters.append('BadQual')
    elif len(record.alts) > 1 or (split_ma and not s['ma_rescue']):
        filters.append('MultiAllelic')         # S9: a split record counts as multi-allelic unless rescue is on
    elif split_ma and record.alts[0] == '*':
        filters.append('SpanningDeletion')
    elif record.info['MQ'] < int(s['mq']):
        filters.append('BadMQ')
    elif chrom in blacklist and record.pos in blacklist[chrom]:
        filters.append("BlackList")
    elif is_indel and not as_bool(s['indel']):            # v3 tested the string: 'False' is true, never filtered
        filters.append("Indel")
    return filters


def sample_quality_control(record, filters, s, normals, ma=False):
    """
    Genotype-based QC per sample (v3 sample_quality_control). Sets FORMAT/FT, may add a filter and INFO fields.
    Returns True if the record goes on to the BAM check.
    ma (S9, one allele of a split multi-allelic record): a genotype with a missing allele (another allele, '0/.')
    counts as NoGenoType - so a control carrying another allele removes the record - and GQ comes from the
    record's own PL instead of the GQ inherited from the original record.
    """
    qc = collections.defaultdict(dict)
    no_sample_evidence = 0
    control_evidence = False
    check = True
    indel = len(record.ref) > 1 or len(record.alts[0]) > 1

    def gq_low(gq, indel_key, snv_key):
        return not gq or gq < int(s[indel_key if indel else snv_key])

    for name, call in record.samples.items():
        call['FT'] = '.'
        is_sample = name not in normals
        gt = gt_string(call)
        dp = call['DP'] if 'DP' in call else None
        gq = call['GQ'] if 'GQ' in call else None
        if ma:
            gq = gq_from_pl(call)
        if gt == './.' or gt == '.|.' or (ma and gt is not None and '.' in gt):
            qc[is_sample][name] = 'NoGenoType'
        elif dp is None or dp < int(s['coverage']):
            qc[is_sample][name] = 'LowCov'
        elif is_sample:
            if gt == '0/0' or gt == '0|0':
                no_sample_evidence += 1
                qc[is_sample][name] = 'LowGQ' if gq_low(gq, 'indel_gq_homref', 'sample_gq_homref') else 'PASS'
            elif gt == '1/1' or gt == '1|1':
                qc[is_sample][name] = 'LowGQ' if gq_low(gq, 'indel_gq_homozygous', 'sample_gq_homozygous') else 'PASS'
            elif gt == '0/1' or gt == '0|1':
                qc[is_sample][name] = 'LowGQ' if gq_low(gq, 'indel_gq_heterozygous', 'sample_gq_heterozygous') else 'PASS'
        else:
            if gt == '0/1' or gt == '0|1':
                control_evidence = True
                qc[is_sample][name] = 'LowGQ' if gq_low(gq, 'indel_gq_heterozygous', 'control_gq_heterozygous') else 'isVariant'
            elif gt == '1/1' or gt == '1|1':
                control_evidence = True
                qc[is_sample][name] = 'LowGQ' if gq_low(gq, 'indel_gq_homozygous', 'control_gq_homozygous') else 'isVariant'
            elif gt == '0/0' or gt == '0|0':
                qc[is_sample][name] = 'LowGQ' if gq_low(gq, 'indel_gq_homref', 'control_gq_homref') else 'PASS'
        if name in qc[is_sample]:
            call['FT'] = qc[is_sample][name]

    if control_evidence:
        filters.append('ControlEvidence')
        check = False
    elif len(qc[True]) == no_sample_evidence:
        filters.append('NoSampleEvidence')
        check = False
    elif len(qc[False]) > 0 and list(qc[False].values()).count('PASS') == 0:
        filters.append('AllControlsFailedQC')
        check = False
    elif list(qc[True].values()).count('PASS') == 0:
        filters.append('AllSamplesFailedQC')
        check = False
    else:
        set_qc_info(record, qc)
    return check


def set_info(record, key, value):
    """Empty name lists are left out (v3 wrote 'KEY=')."""
    if isinstance(value, list) and not value:
        if key in record.info:
            del record.info[key]
        return
    record.info[key] = value


def set_qc_info(record, qc):
    samples, controls = qc[True], qc[False]
    set_info(record, 'PASS_QC_SAMPLES', list(samples.values()).count('PASS'))
    set_info(record, 'FAIL_QC_SAMPLES', len(samples) - list(samples.values()).count('PASS'))
    set_info(record, 'PASS_QC_SAMPLE_NAMES', [n for n, v in samples.items() if v == 'PASS'])
    set_info(record, 'FAIL_QC_SAMPLE_NAMES', [n for n, v in samples.items() if v != 'PASS'])
    if len(controls) > 0:
        set_info(record, 'PASS_QC_CONTROLS', list(controls.values()).count('PASS'))
        set_info(record, 'FAIL_QC_CONTROLS', len(controls) - list(controls.values()).count('PASS'))
        set_info(record, 'PASS_QC_CONTROL_NAMES', [n for n, v in controls.items() if v == 'PASS'])
        set_info(record, 'FAIL_QC_CONTROL_NAMES', [n for n, v in controls.items() if v != 'PASS'])


def get_ft(call):
    """FORMAT/FT as a string ('.' when missing); FT is Number=. so pysam returns a tuple."""
    ft = call['FT'] if 'FT' in call else None
    if isinstance(ft, tuple):
        ft = ','.join(v for v in ft if v is not None)
    return '.' if ft in (None, '') else ft


def check_pileupread(pileupread, s):
    """True if the read is used."""
    if pileupread.alignment.is_duplicate:
        return False
    if pileupread.is_del:
        return False
    if pileupread.is_refskip:
        return False
    if pileupread.query_position is None:                  # v3 also skipped query position 0 (first base)
        return False
    if pileupread.alignment.mapping_quality < int(s['mapq']):
        return False
    if pileupread.alignment.query_qualities[pileupread.query_position] < int(s['base_phred_quality']):
        return False
    return True


def classify_read(read, ref, alt):
    """The read's allele at the site: 'v' variant, 'r' reference, 'o' another base (SNV), 'x' another indel."""
    if len(ref) == 1 and len(alt) == 1:               # SNV
        base = read.alignment.query_sequence[read.query_position]
        return 'r' if base == ref else 'v' if base == alt else 'o'
    if len(ref) > 1 and len(alt) == 1:                # deletion
        is_alt = read.indel * -1 == len(ref) - 1
    elif len(ref) == 1 and len(alt) > 1:              # insertion
        is_alt = read.indel == len(alt) - 1
    else:                                             # other indel
        is_alt = read.indel == len(alt) - len(ref)
    return 'v' if is_alt else 'r' if read.indel == 0 else 'x'


def count_reads(bam, record, s):
    """
    (dv, dr, dx, do): reads with the variant, with the reference, with another indel at the position (indels),
    with another base (SNVs).
    With count_fragments, reads with the same name (the two mates, supplementary alignments) are one DNA molecule and
    count once. A fragment whose reads disagree counts as neither variant nor reference; it still counts in dx if one
    of its reads has another indel (OverlappingIndelInControl), else in do.
    """
    counts = dict.fromkeys('vrxo', 0)
    fragments = collections.defaultdict(set)
    ref = record.ref
    alt = record.alts[0]
    for column in bam.pileup(record.chrom, record.pos - 1, record.pos, truncate=True, stepper='nofilter',
                             min_base_quality=int(s['base_phred_quality'])):
        for read in column.pileups:
            if not check_pileupread(read, s):
                continue
            if s['count_fragments']:
                fragments[read.alignment.query_name].add(classify_read(read, ref, alt))
            else:
                counts[classify_read(read, ref, alt)] += 1
    for alleles in fragments.values():
        if len(alleles) == 1:
            counts[next(iter(alleles))] += 1
        else:
            counts['x' if 'x' in alleles else 'o'] += 1
    return counts['v'], counts['r'], counts['x'], counts['o']


def allele_depths(call):
    """(variant reads, reference reads) from FORMAT/AD of the first alternative allele, or None."""
    ad = call['AD'] if 'AD' in call else None
    if not ad or len(ad) < 2 or ad[0] is None or ad[1] is None:
        return None
    return ad[1], ad[0]


def calculate_vaf(record, filters, s, normals, bams, ma=False, stats=None):
    """
    BAM-based VAF per sample (v3 calculate_vaf). bams: list of (AlignmentFile, read-group sample name).
    Results are applied in VCF column order, so the output does not depend on the order of the BAMs.
    ma (S9): reads with another allele count in the VAF denominator (allele-aware VAF), a carrier needs at least
    max(min_alt_reads, ma_min_alt_reads) variant reads and at most ma_max_other_reads reads of another allele.
    cell_counts_snv / cell_counts_indel = AD (default from v5): the cells' counts come from GATK's FORMAT/AD, which is made
    after local reassembly; only the controls are counted in the BAM (their gVCF reference blocks hold no counts for
    the allele). AD counts reads, and one fragment gives at most two, so with count_fragments and min_alt_reads = m
    a cell with fewer than m variant reads is no carrier and one with at least 2m - 1 certainly has m fragments.
    In between: SNVs count that cell in the BAM by fragments; indels do not (matching by length in the BAM is what
    AD avoids), the cell is no carrier (LowAltReads). Not combined with the multi-allelic rescue (BAM counts).
    """
    record_vaf = {}
    vaf_info = collections.defaultdict(lambda: collections.defaultdict(list))
    qc = collections.defaultdict(dict)
    absent = float(s['absent_threshold'])
    clonal = float(s['clonal_threshold'])

    counts = {}
    control_dx = 0
    is_indel = len(record.ref) > 1 or len(record.alts[0]) > 1
    use_ad = s['cell_counts_indel' if is_indel else 'cell_counts_snv'] == 'AD' and not ma
    needed = s['min_alt_reads']
    unsure = set()                                  # AD cells that need more than AD to say if they are carriers
    source = {}                                     # where each sample's counts come from
    for bam, sample_name in bams:
        if use_ad and sample_name not in normals and sample_name in record.samples:
            depths = allele_depths(record.samples[sample_name])
            if depths is None:
                continue
            bam_counted = False
            if s['count_fragments'] and needed > 1 and needed <= depths[0] < 2 * needed - 1:
                if is_indel:
                    unsure.add(sample_name)
                else:
                    if stats is not None:
                        stats['cell_bam_lookups'] += 1
                    depths = count_reads(bam, record, s)[:2]
                    bam_counted = True
            if depths[0] + depths[1] > 0:
                counts[sample_name] = (depths[0], depths[1], 0)
                source[sample_name] = 'BAM' if bam_counted else 'AD'
            continue
        dv, dr, dx, do = count_reads(bam, record, s)
        if sample_name in normals:
            control_dx += dx        # reads with another indel at the position, in the control BAM(s) only
        other = (dx + do) if ma else 0
        if dv + dr + other > 0:
            counts[sample_name] = (dv, dr, other)
            source[sample_name] = 'BAM'
    min_alt = max(s['min_alt_reads'], s['ma_min_alt_reads']) if ma else s['min_alt_reads']

    for name, call in record.samples.items():
        call['VAF'] = None
        call['CAD'] = None
        call['CS'] = None
        if name not in counts:
            continue
        dv, dr, other = counts[name]
        sample = name not in normals
        depth = dv + dr + other
        vaf = float("{0:.2f}".format(dv / float(depth)))
        if vaf > absent and sample:
            record_vaf[name] = vaf
        ft = get_ft(call)
        if float(depth) < int(s['coverage']):
            ft = 'LowCov'
            qc[sample][name] = 'LowCov'
        elif sample and (0 < dv < min_alt or name in unsure):
            ft = 'LowAltReads'                # S10: too few variant reads to count the cell as a carrier
            qc[sample][name] = 'LowAltReads'
        elif ma and sample and dv > 0 and other > s['ma_max_other_reads']:
            ft = 'OtherAllele'                # S9: the carrier also shows another allele
            qc[sample][name] = 'OtherAllele'
        else:
            qc[sample][name] = ft
        call['VAF'] = vaf
        call['CAD'] = (dr, dv)
        call['CS'] = source[name]
        call['FT'] = ft
        if vaf <= absent:
            vaf_info[sample]['ABSENT'].append(name)
        elif vaf < clonal:
            vaf_info[sample]['SUBCLONAL'].append(name)
        else:
            vaf_info[sample]['CLONAL'].append(name)

    # v3 used the count of the LAST BAM given and only if the LAST VCF column was a control (S3)
    if control_dx > 0:
        filters.append('OverlappingIndelInControl')
    if len(qc[False]) > 0 and list(qc[False].values()).count('PASS') == 0:
        filters.append('AllControlsFailedQC')
    elif list(qc[True].values()).count('PASS') == 0:
        filters.append('AllSamplesFailedQC')
    else:
        set_qc_info(record, qc)
        set_info(record, 'ABSENT_SAMPLES', len(vaf_info[True]['ABSENT']))
        set_info(record, 'SUBCLONAL_SAMPLES', len(vaf_info[True]['SUBCLONAL']))
        set_info(record, 'CLONAL_SAMPLES', len(vaf_info[True]['CLONAL']))
        set_info(record, 'ABSENT_CONTROLS', len(vaf_info[False]['ABSENT']))
        set_info(record, 'SUBCLONAL_CONTROLS', len(vaf_info[False]['SUBCLONAL']))
        set_info(record, 'CLONAL_CONTROLS', len(vaf_info[False]['CLONAL']))
        set_info(record, 'ABSENT_SAMPLE_NAMES', vaf_info[True]['ABSENT'])
        set_info(record, 'SUBCLONAL_SAMPLE_NAMES', vaf_info[True]['SUBCLONAL'])
        set_info(record, 'CLONAL_SAMPLE_NAMES', vaf_info[True]['CLONAL'])
        set_info(record, 'ABSENT_CONTROL_NAMES', vaf_info[False]['ABSENT'])
        set_info(record, 'SUBCLONAL_CONTROL_NAMES', vaf_info[False]['SUBCLONAL'])
        set_info(record, 'CLONAL_CONTROL_NAMES', vaf_info[False]['CLONAL'])
        if len(vaf_info[False]['SUBCLONAL']) > 0:
            filters.append('ControlSubclonal')
        elif len(vaf_info[False]['CLONAL']) > 0:
            filters.append('ControlClonal')
        elif len(vaf_info[True]['CLONAL']) == 0:
            filters.append('NoClonalSample')
    return record_vaf


def set_filters(record, filters):
    record.filter.clear()
    for f in (filters or ['PASS']):
        record.filter.add(f)


def tmp_path(contig, suffix):
    return os.path.join(TMP_DIR, '{}.{}'.format(contig, suffix))


def compress_records(contig):
    """The records (no header) of a contig's VCF as BGZF, so the parts can be joined without recompressing."""
    with open(tmp_path(contig, 'SMuRF.vcf'), 'rb') as fin, pysam.BGZFile(tmp_path(contig, 'records.gz'), 'wb') as out:
        for line in fin:
            if not line.startswith(b'#'):
                out.write(line)
    os.remove(tmp_path(contig, 'SMuRF.vcf'))


def parse_contig(task):
    """
    Worker: filter one contig into SMuRF_tmp/<contig>.SMuRF.vcf and its records, BGZF-compressed, into
    <contig>.records.gz. Returns (contig, {sample: [VAF, ...]}, timing).
    """
    started = time.time()
    stats = {'records': 0, 'bam_checked': 0, 'bam_seconds': 0.0, 'cell_bam_lookups': 0}
    contig, vcf_path, cfg_values, cfg_filters, cmdline, normals, bam_list, blacklist = task
    if os.environ.get('SMURF_TEST_KILL_CONTIG') == contig:         # tests only: a worker killed as by the OOM killer
        os.kill(os.getpid(), 9)
    s = cfg_values
    contig_vaf = collections.defaultdict(list)
    vcf = pysam.VariantFile(vcf_path)
    add_header_lines(vcf.header, cfg_filters, cmdline)
    out = pysam.VariantFile(os.path.join(TMP_DIR, '{}.SMuRF.vcf'.format(contig)), 'w', header=vcf.header)
    bams = [(pysam.AlignmentFile(path, 'rb'), name) for path, name in bam_list]   # once per contig, not per record
    try:
        for record in vcf.fetch(contig):
            stats['records'] += 1
            filters = [f for f in record.filter.keys() if f != 'PASS']
            if not filters:
                filters = site_filters(record, vcf.header, s, blacklist)
                ma = s['ma_rescue'] and is_split_multiallelic(record)
                if not filters and sample_quality_control(record, filters, s, normals, ma):
                    before = time.time()
                    record_vaf = calculate_vaf(record, filters, s, normals, bams, ma, stats)
                    stats['bam_checked'] += 1
                    stats['bam_seconds'] += time.time() - before
                    if ma and not filters:
                        # S9 rule R1: rescued only with a clonal carrier that passed every per-allele check
                        clonal = set(record.info.get('CLONAL_SAMPLE_NAMES', ()))
                        passed = set(record.info.get('PASS_QC_SAMPLE_NAMES', ()))
                        if clonal & passed:
                            record.info['MA_RESCUED'] = True
                        else:
                            filters.append('MultiAllelic')
                    for sample, vaf in record_vaf.items():
                        if not filters or filters == ['NoClonalSample']:
                            contig_vaf[sample].append(vaf)
                set_filters(record, filters)
            out.write(record)
    finally:
        for bam, _ in bams:
            bam.close()
        out.close()
        vcf.close()
    compress_records(contig)
    stats['seconds'] = time.time() - started
    return contig, dict(contig_vaf), stats


# ---------------------------------------------------------------------------------------------------------------
# VAF plot (output only; v3 computed per-VAF responsibilities for FORMAT/PC but never matched them - see below)
# ---------------------------------------------------------------------------------------------------------------
def gmm(X, s):
    import numpy as np
    from sklearn.mixture import GaussianMixture
    X = np.reshape(np.array(X), [len(X), 1])
    N = np.arange(int(s['min_components']), int(s['max_components']))
    models = [GaussianMixture(n).fit(X) for n in N]
    AIC = [m.aic(X) for m in models]
    x = np.linspace(0.01, 1, 100).reshape([100, 1])
    M_best = models[int(np.argmin(AIC))]
    means = M_best.means_
    n = M_best.n_components
    std_devs = [np.sqrt(np.trace(M_best.covariances_[i]) / n) for i in range(0, n)]
    logprob = M_best.score_samples(x)
    responsibilities = M_best.predict_proba(x)
    p = np.exp(logprob)
    p_individual = responsibilities * p[:, np.newaxis]
    return x, p, p_individual, means, std_devs


def solve(m1, m2, std1, std2):
    """Intersection points of two normal distributions."""
    import numpy as np
    m1, m2, std1, std2 = (float(np.ravel(v)[0]) for v in (m1, m2, std1, std2))
    a = 1 / (2 * std1 ** 2) - 1 / (2 * std2 ** 2)
    b = m2 / (std2 ** 2) - m1 / (std1 ** 2)
    c = m1 ** 2 / (2 * std1 ** 2) - m2 ** 2 / (2 * std2 ** 2) - np.log(std2 / std1)
    return np.roots([a, b, c])


def create_vaf_plot(vaf_dict, s, vcf_name):
    import matplotlib
    matplotlib.use('pdf')
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(vcf_name + '.SMuRF.vafplot.pdf') as pdf:
        for sample in vaf_dict:
            if len(vaf_dict[sample]) <= 1:
                continue
            plt.figure(figsize=(30, 10))
            x, p, p_individual, means, std_devs = gmm(vaf_dict[sample], s)
            ax0 = plt.subplot(1, 2, 1)
            ax0.hist(vaf_dict[sample], bins=50)
            ax1 = plt.subplot(1, 2, 2)
            ax1.plot(x, p_individual, '--', color='lightgray', linewidth=0.5)
            ax1.plot(x, p, '-k')
            ax1.axvline(x=0.5)
            ax1.axvline(x=0.3)
            means = np.ravel(means)
            if len(means) > 1:
                for r in solve(means[0], means[1], std_devs[0], std_devs[1]):
                    if np.isreal(r) and 0.0 < np.real(r) <= 1.0:
                        means = np.append(means, np.real(r))
            mu = []
            for m in means:
                mu.append("{0:.2f}".format(float(m)))
                ax1.axvline(x=m, linestyle='dashed', color='lightgray', linewidth=0.5)
            plt.title(sample)
            plt.ylabel('p(VAF)')
            ax2 = ax1.twiny()
            ax2.xaxis.set_tick_params(length=15)
            ax2.set_xticks(means)
            ax2.set_xticklabels(mu)
            ax2.xaxis.set_ticks_position('bottom')
            ax2.xaxis.set_label_position('bottom')
            ax2.set_xlim(ax1.get_xlim())
            pdf.savefig()
            plt.close()


# ---------------------------------------------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------------------------------------------
def merge_tmp_vcfs(contigs, vcf_name, header):
    """
    <vcf_name>.SMuRF.vcf.gz + .tbi: the header, then the per-contig records in header contig order. BGZF files can be
    concatenated; the empty end-of-file block of every part but the last is left out.
    """
    out_path = vcf_name + '.SMuRF.vcf.gz'
    header_path = os.path.join(TMP_DIR, 'header.gz')
    with pysam.BGZFile(header_path, 'wb') as fh:
        fh.write(header.encode('utf-8'))
    parts = [header_path] + [tmp_path(contig, 'records.gz') for contig in contigs]
    with open(out_path, 'wb') as out:
        for part in parts:
            with open(part, 'rb') as fh:
                shutil.copyfileobj(fh, out, 1 << 24)
            out.seek(-len(BGZF_EOF), os.SEEK_END)
            out.truncate()
        out.write(BGZF_EOF)
    pysam.tabix_index(out_path, preset='vcf', force=True)
    return out_path


def write_filtered(all_vcf, vcf_name):
    """PASS records, with the FORMAT/PC header line of v3 (v3 never filled PC: its VAF lookup never matched)."""
    with pysam.VariantFile(all_vcf) as vcf:
        vcf.header.formats.add('PC', '.', 'Float', 'Probability of each component')
        with pysam.VariantFile(vcf_name + '.SMuRF.filtered.vcf', 'w', header=vcf.header) as out:
            for record in vcf:
                if list(record.filter.keys()) == ['PASS']:
                    out.write(record)


def write_sample_vcfs(filtered_vcf, vcf_name, samples):
    """
    Per-sample VCFs (replaces scripts/split_in_single_sample_vcfs.sh): a record goes to a sample's file if the
    sample is in both CLONAL_SAMPLE_NAMES and PASS_QC_SAMPLE_NAMES - exact names (the script's regex also matched a
    name inside a longer name ending in it, e.g. Cell1 in PTA_Cell1).
    """
    outs = {}
    with open(filtered_vcf) as fh:
        meta = []
        for line in fh:
            if line.startswith('##'):
                meta.append(line)
                continue
            cols = line.rstrip('\n').split('\t')
            if line.startswith('#CHROM'):
                index = {name: i for i, name in enumerate(cols) if i >= 9}
                for sample in samples:
                    out = open('{}_{}.SMuRF.filtered.vcf'.format(vcf_name, sample), 'w')
                    out.writelines(meta)
                    out.write('\t'.join(cols[:9] + [sample]) + '\n')
                    outs[sample] = out
                continue
            info = dict(item.partition('=')[::2] for item in cols[7].split(';'))
            clonal = set(info.get('CLONAL_SAMPLE_NAMES', '').split(','))
            passed = set(info.get('PASS_QC_SAMPLE_NAMES', '').split(','))
            for sample in samples:
                if sample in clonal and sample in passed:
                    outs[sample].write('\t'.join(cols[:9] + [cols[index[sample]]]) + '\n')
    for out in outs.values():
        out.close()


def run_tasks(pool, tasks, poll=2.0):
    """parse_contig over the tasks with an mp.Pool, results as they finish. mp.Pool replaces a worker that dies (killed
    when out of memory, a segfault) and waits for its result forever; so the workers are watched while waiting: if one
    dies, the run stops - exit 137 if it was killed with SIGKILL (the out-of-memory killer; lets a scheduler retry with
    more memory), 1 otherwise. An exception inside a worker is raised here as before."""
    workers = {}
    results = pool.imap_unordered(parse_contig, tasks)
    for _ in range(len(tasks)):
        while True:
            for process in list(pool._pool):        # the pool's worker processes (replacements included)
                workers.setdefault(process.pid, process)
            try:
                item = results.next(timeout=poll)
                break
            except mp.TimeoutError:
                died = sorted({p.exitcode for p in workers.values() if p.exitcode not in (None, 0)})
                if died:
                    killed = -9 in died
                    print('SMuRF: a worker process died{} (exit codes {}); stopping'.format(
                        ' (killed with SIGKILL, usually out of memory)' if killed else '', died), file=sys.stderr)
                    sys.exit(137 if killed else 1)
        yield item


def main(argv=None):
    args = parse_args(argv)
    cfg = read_config(args.config)
    write_config(cfg, 'SMuRF_config.ini')
    vcf_name = os.path.basename(args.input).replace(".vcf.gz", "")
    os.makedirs(TMP_DIR, exist_ok=True)

    vcf_path = prepare_input(args.input)
    with pysam.VariantFile(vcf_path) as vcf:
        n_samples = len(vcf.header.samples)
        has_ad = 'AD' in vcf.header.formats
    s = config_values(cfg, n_samples)
    ad_kinds = [kind for kind in ('snv', 'indel') if s['cell_counts_' + kind] == 'AD']
    if ad_kinds and not has_ad:
        sys.exit('SMuRF: cell_counts_{} = AD, but the VCF header declares no FORMAT/AD: no cell could be counted. '
                 'Set cell_counts_snv / cell_counts_indel = BAM in the config to count the reads in the BAMs.'
                 .format(' / cell_counts_'.join(ad_kinds)))
    blacklist = create_blacklist(args.blacklist or s['blacklist'])
    bam_list = [(bam, get_sample_name(bam)) for bam in args.bam]
    cmdline = get_command_line(args)
    # only the contigs with records (a hg38 header has thousands), in header order
    with pysam.TabixFile(vcf_path) as index:
        with_records = set(index.contigs)
    with pysam.VariantFile(vcf_path) as vcf:
        contigs = [(name, contig.length or 0) for name, contig in vcf.header.contigs.items() if name in with_records]
    by_size = [name for name, _ in sorted(contigs, key=lambda c: c[1], reverse=True)]

    cfg_filters = {'SMuRF': {k: s[k] for k in ('mq', 'qual_min', 'coverage', 'min_alt_reads', 'known_variant_desc',
                                               'ma_rescue', 'ma_min_alt_reads', 'ma_max_other_reads',
                                               'count_fragments', 'cell_counts_snv', 'cell_counts_indel')}}
    # each task gets only its own contig's blacklist positions
    tasks = [(contig, vcf_path, s, cfg_filters, cmdline, args.normal, bam_list,
              {key: blacklist[key] for key in [normalise_chrom(contig)] if key in blacklist}) for contig in by_size]
    vaf_dict = collections.defaultdict(list)
    # A failing worker stops the run (v3 could hang or silently miss a contig): an exception raises here, and a worker
    # that dies (killed when out of memory, a segfault) is noticed by run_tasks (mp.Pool alone would wait forever).
    with mp.Pool(processes=max(1, int(args.threads))) as pool:
        started = time.time()
        totals = collections.Counter()
        for contig, contig_vaf, stats in run_tasks(pool, tasks):
            totals.update(stats)
            print('SMuRF timing: contig {} records {} bam_checked {} seconds {:.0f} bam_seconds {:.0f}'.format(
                contig, stats['records'], stats['bam_checked'], stats['seconds'], stats['bam_seconds']),
                file=sys.stderr)
            for sample, vafs in contig_vaf.items():
                vaf_dict[sample].extend(vafs)

    print('SMuRF timing: all contigs records {} bam_checked {} worker_seconds {:.0f} bam_seconds {:.0f} '
          'wall_seconds {:.0f} cell_bam_lookups {}'.format(totals['records'], totals['bam_checked'],
                                                       totals['seconds'], totals['bam_seconds'],
                                                       time.time() - started, totals['cell_bam_lookups']),
          file=sys.stderr)

    started = time.time()
    create_vaf_plot(vaf_dict, s, vcf_name)
    with pysam.VariantFile(vcf_path) as vcf:
        add_header_lines(vcf.header, cfg_filters, cmdline)
        header = str(vcf.header)
    all_vcf = merge_tmp_vcfs([name for name, _ in contigs], vcf_name, header)
    write_filtered(all_vcf, vcf_name)
    if args.split_samples:
        with pysam.VariantFile(all_vcf) as vcf:
            samples = [name for name in vcf.header.samples if name not in args.normal]
        write_sample_vcfs(vcf_name + '.SMuRF.filtered.vcf', vcf_name, samples)
    shutil.rmtree(TMP_DIR)
    print('SMuRF timing: plot, merge and per-sample files {:.0f} seconds'.format(time.time() - started),
          file=sys.stderr)


if __name__ == "__main__":
    main()
