#!/usr/bin/env python3
"""
Build a small synthetic SMuRF test dataset (no real data): a random reference, one BAM per sample and a
multi-sample VCF whose records are designed to hit every filter branch of SMuRF.

    python tests/make_test_data.py <out_dir>

Writes <out_dir>/ref.fa(.fai), <sample>.bam(.bai), test.vcf.gz(.tbi) (input of the v3 reference),
fixes.vcf.gz(.tbi) (records for the tests of the v4 fixes), blacklist.bed and config.ini.
Everything is deterministic (fixed random seed), so the same files are made on every machine.
"""
import os
import random
import sys

import pysam

SEED = 20261019
CONTIGS = [("1", 3000), ("2", 1500), ("3", 500)]   # contig 3: in the header, no records
CELLS = ["Cell1", "Cell10", "Cell2"]                  # Cell1 / Cell10: exact name matching
NORMAL = "NORMAL"
SAMPLES = CELLS + [NORMAL]                            # VCF column order (normal last)
READ_LEN = 60
BASES = "ACGT"

# Default genotype per sample: (GT, DP, GQ, reads) with reads = (n_ref, n_alt, n_other)
CELL_DEFAULT = ("0/0", 20, 40, (20, 0, 0))
NORMAL_DEFAULT = ("0/0", 30, 60, (30, 0, 0))
HET = ("0/1", 20, 99, (10, 10, 0))


def rec(contig, pos, kind="snv", qual=500, mq=60.0, vid=".", filt="PASS", extra_info=None, **samples):
    """kind: snv | del<N> | ins<N> | complex | multi.  samples: name=(GT, DP, GQ, reads)."""
    gts = {s: CELL_DEFAULT for s in CELLS}
    gts[NORMAL] = NORMAL_DEFAULT
    gts.update(samples)
    return dict(contig=contig, pos=pos, kind=kind, qual=qual, mq=mq, id=vid, filter=filt,
                extra_info=extra_info or [], gts=gts)


RECORDS = [
    rec("1", 100, Cell1=HET),                                                    # PASS
    rec("1", 200, Cell1=HET, Cell10=HET, Cell2=("0/0", 20, 40, (18, 2, 0))),     # PASS, Cell2 subclonal
    rec("1", 300, qual=50, Cell1=HET),                                           # BadQual
    rec("1", 400, mq=None, Cell1=HET),                                           # NoMQtag
    rec("1", 500, mq=40.0, Cell1=HET),                                           # BadMQ
    rec("1", 600, kind="multi", Cell1=HET, Cell10=("0/2", 20, 99, (10, 0, 10))), # MultiAllelic
    rec("1", 700, Cell1=HET),                                                    # BlackList
    rec("1", 800, Cell1=HET, NORMAL=("0/1", 30, 99, (15, 15, 0))),               # ControlEvidence
    rec("1", 900),                                                               # NoSampleEvidence
    rec("1", 1000, Cell1=HET, NORMAL=("0/0", 3, 60, (3, 0, 0))),                 # AllControlsFailedQC (LowCov)
    rec("1", 1100, Cell1=("0/1", 20, 50, (10, 10, 0)),
        Cell10=("./.", None, None, (0, 0, 0)), Cell2=("./.", None, None, (0, 0, 0))),  # AllSamplesFailedQC
    rec("1", 1200, Cell1=HET, NORMAL=("0/0", 30, 60, (27, 3, 0))),               # ControlSubclonal
    rec("1", 1300, Cell1=HET, NORMAL=("0/0", 30, 60, (21, 9, 0))),               # ControlClonal
    rec("1", 1400, Cell1=("0/1", 20, 99, (18, 2, 0))),                           # NoClonalSample
    rec("1", 1500, Cell1=("0/1", 20, 99, (2, 2, 0))),                            # LowCov from the BAM
    rec("1", 1600, kind="del2", Cell1=HET),                                      # deletion PASS
    rec("1", 1700, kind="ins3", Cell10=HET),                                     # insertion PASS
    rec("1", 1800, kind="del1", Cell1=HET, NORMAL=("0/0", 30, 60, (25, 0, 5))),  # OverlappingIndelInControl
    rec("1", 1900, Cell1=("0|1", 20, 99, (10, 10, 0))),                          # phased PASS
    rec("1", 2000, filt="LowQual", Cell1=HET),                                   # input FILTER kept
    rec("1", 2100, vid="rs123", Cell1=HET),                                      # has an ID
    rec("1", 2200, Cell2=("1/1", 20, 15, (0, 20, 0))),                           # hom-alt PASS
    rec("1", 2300, Cell1=("0/1", 20, None, (10, 10, 0))),                        # GQ missing -> LowGQ
    rec("1", 2400, kind="complex", Cell1=HET),                                   # REF 3 / ALT 2 indel
    rec("1", 2500, Cell1=HET, extra_info=["dbNSFP_clinvar_clnsig=2|2"]),         # Integer header, string value
    rec("1", 2600, Cell1=("0/1", 20, 99, (8, 8, 4))),                            # third base in reads
    rec("2", 100, Cell2=HET),                                                    # PASS on contig 2
    rec("2", 300, Cell1=HET, Cell10=("0/1", 20, 98, (10, 10, 0))),               # PASS, Cell10 LowGQ
    rec("2", 500, Cell1=HET, NORMAL=("./.", None, None, (0, 0, 0))),             # normal no genotype
    rec("2", 700, kind="ins2", Cell1=HET, NORMAL=("0/0", 30, 60, (25, 0, 5))),   # insertion, other indel in normal
    rec("2", 900, Cell1=HET, Cell10=HET, Cell2=HET),                             # PASS in all cells
]

# Records for the tests of the v4 fixes, written to fixes.vcf.gz (test.vcf.gz stays the v3 reference input).
# Their reads are in the same BAMs, far enough from the RECORDS positions not to overlap them.
FIX_RECORDS = [
    rec("2", 1100, kind="del1", Cell1=HET, Cell2=("0/0", 20, 40, (15, 0, 5))),   # other indel in a CELL only
    rec("2", 1300, kind="ins2", Cell1=HET, NORMAL=("0/0", 30, 60, (25, 0, 5))),  # other indel in the control
    rec("1", 2800, Cell1=("0/1", 20, 99, (4, 1, 0))),                            # clonal (VAF 0.2) with 1 ALT read
    rec("1", 2900, qual=101, Cell1=HET),           # QUAL 101.25: >= 100, < 110 - 10 x log10(4) = 103.98
    rec("2", 1450, qual=105, Cell1=HET),           # QUAL 105.25: passes both
    rec("2", 1200, Cell1=HET, extra_info=["GNOMAD_COMMON=1"]),                   # common population allele
    rec("1", 2700, Cell1=HET, extra_info=["GNOMAD_COMMON=0"]),                   # 0 = another allele is common
]
FIX_HEADER = ['##INFO=<ID=GNOMAD_COMMON,Number=A,Type=Integer,Description="1 = allele in the gnomAD common resource">',
              '##INFO=<ID=MA_ORIG,Number=1,Type=String,Description="Original record (bcftools norm --old-rec-tag)">',
              '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods">']

# Multi-allelic sites (S9) as PTATO gives them to SMuRF: split with `bcftools norm -m -any --multi-overlaps .
# --old-rec-tag MA_ORIG` - one line per ALT allele, other alleles' genotypes missing ('0/.'), PL subset to the
# allele, GQ inherited from the original record. `reads` per sample: (REF, allele 1, allele 2) in the BAMs.
# lines: (allele index, {sample: (GT, DP, GQ, PL)}); samples not given: hom-ref.
MA_SITES = [
    # class B (main target): Cell1 carries allele 1; 1 read of allele 2 in Cell10 (noise). Inherited GQ 30 < 99,
    # the allele's own PL gives 99.
    dict(rec=rec("3", 100, kind="multi", Cell1=("", 0, 0, (10, 10, 0)), Cell10=("", 0, 0, (19, 0, 1))),
         lines=[(1, {"Cell1": ("0/1", 20, 30, "300,0,300"), "Cell10": ("0/.", 20, 20, ".")}),
                (2, {"Cell1": ("0/.", 20, 30, "."), "Cell10": ("0/1", 20, 20, "20,0,300")})]),
    # class D: germline het allele 1 in the normal, a new allele 2 in Cell1 (never rescued)
    dict(rec=rec("3", 200, kind="multi", NORMAL=("", 0, 0, (15, 15, 0)), Cell1=("", 0, 0, (0, 10, 10))),
         lines=[(1, {"NORMAL": ("0/1", 30, 99, "300,0,300"), "Cell1": ("1/.", 20, 50, ".")}),
                (2, {"NORMAL": ("0/.", 30, 99, "."), "Cell1": ("./1", 20, 50, ".")})]),
    # class C: SNV in Cell1 + spanning deletion (*) in Cell2
    dict(rec=rec("3", 300, kind="multi", Cell1=("", 0, 0, (10, 10, 0))), star=True,
         lines=[(1, {"Cell1": ("0/1", 20, 30, "300,0,300"), "Cell2": ("0/.", 20, 40, ".")}),
                (2, {"Cell1": ("0/.", 20, 30, "."), "Cell2": ("0/1", 20, 40, "40,0,400")})]),
    # carrier with reads of the other allele as well (4 of 20)
    dict(rec=rec("3", 400, kind="multi", Cell1=("", 0, 0, (8, 8, 4)), Cell10=("", 0, 0, (19, 0, 1))),
         lines=[(1, {"Cell1": ("0/1", 20, 99, "300,0,300"), "Cell10": ("0/.", 20, 20, ".")}),
                (2, {"Cell1": ("0/.", 20, 99, "."), "Cell10": ("0/1", 20, 20, "20,0,300")})]),
]


def ma_lines(site, ref_allele, alts):
    """(contig, pos, VCF line) per allele of a split multi-allelic site."""
    r = site["rec"]
    allele = {1: alts[0], 2: "*" if site.get("star") else alts[1]}
    orig = "{}|{}|{}|{},{}".format(r["contig"], r["pos"], ref_allele, allele[1], allele[2])
    out = []
    for idx, given in site["lines"]:
        calls, dp = [], 0
        for s in SAMPLES:
            default = ("0/0", 30, 60, "0,90,900") if s == NORMAL else ("0/0", 20, 40, "0,60,600")
            gt, sdp, gq, pl = given.get(s, default)
            reads = r["gts"][s][3]
            dp += sdp
            calls.append(":".join([gt, "{},{}".format(reads[0], reads[idx] if allele[idx] != "*" else 0),
                                   str(sdp), str(gq), pl]))
        info = "DP={};MQ=60.00;MA_ORIG={}|{}".format(dp, orig, idx)
        out.append((r["contig"], r["pos"], "\t".join([r["contig"], str(r["pos"]), ".", ref_allele, allele[idx],
                                                     "500.25", "PASS", info, "GT:AD:DP:GQ:PL"] + calls)))
    return out

BLACKLIST = [("1", 700)]


def make_reference(rng):
    return {name: "".join(rng.choice(BASES) for _ in range(length)) for name, length in CONTIGS}


def alleles(ref_seq, r, rng):
    """REF/ALT (1-based POS) plus the read edits for alt and 'other' reads."""
    p = r["pos"] - 1
    kind = r["kind"]
    ref_base = ref_seq[p]
    if kind in ("snv", "multi"):
        alts = [b for b in BASES if b != ref_base]
        rng.shuffle(alts)
        if kind == "multi":
            return ref_base, alts[:2], ("snv", alts[0]), ("snv", alts[1])
        return ref_base, [alts[0]], ("snv", alts[0]), ("snv", alts[1])
    if kind.startswith("del"):
        n = int(kind[3:])
        other = 1 if n != 1 else 2
        return ref_seq[p:p + n + 1], [ref_base], ("del", n), ("del", other)
    if kind.startswith("ins"):
        n = int(kind[3:])
        ins = "".join(rng.choice(BASES) for _ in range(n))
        other = "".join(rng.choice(BASES) for _ in range(n + 1))
        return ref_base, [ref_base + ins], ("ins", ins), ("ins", other)
    if kind == "complex":   # REF 3 bases -> ALT 2 bases (net -1), counted with pileupread.indel == -1
        return ref_seq[p:p + 3], [ref_seq[p] + ref_seq[p + 2]], ("del", 1), ("del", 2)
    raise ValueError(kind)


def make_read(ref_seq, p, start, edit):
    """Read of READ_LEN bases starting at 0-based start, with an optional edit at 0-based p."""
    if edit is None:
        return ref_seq[start:start + READ_LEN], [(0, READ_LEN)]
    kind, val = edit
    left = p - start + 1                              # bases up to and including the anchor/variant base
    if kind == "snv":
        seq = ref_seq[start:p] + val + ref_seq[p + 1:start + READ_LEN]
        return seq, [(0, READ_LEN)]
    if kind == "del":
        right = READ_LEN - left
        seq = ref_seq[start:p + 1] + ref_seq[p + 1 + val:p + 1 + val + right]
        return seq, [(0, left), (2, val), (0, right)]
    if kind == "ins":
        right = READ_LEN - left - len(val)
        seq = ref_seq[start:p + 1] + val + ref_seq[p + 1:p + 1 + right]
        return seq, [(0, left), (1, len(val)), (0, right)]
    raise ValueError(kind)


def write_bams(out_dir, ref, records, edits):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": l} for n, l in CONTIGS]}
    tid = {n: i for i, (n, _) in enumerate(CONTIGS)}
    for sample in SAMPLES:
        h = dict(header, RG=[{"ID": sample, "SM": sample}])
        unsorted = os.path.join(out_dir, sample + ".unsorted.bam")
        with pysam.AlignmentFile(unsorted, "wb", header=h) as bam:
            for r, (alt_edit, other_edit) in zip(records, edits):
                n_ref, n_alt, n_other = r["gts"][sample][3]
                p = r["pos"] - 1
                kinds = [None] * n_ref + [alt_edit] * n_alt + [other_edit] * n_other
                for i, edit in enumerate(kinds):
                    start = p - 20 - (i % 15)          # variant at read position 20-34, never 0
                    seq, cigar = make_read(ref[r["contig"]], p, start, edit)
                    a = pysam.AlignedSegment()
                    a.query_name = "{}_{}_{}_{}".format(sample, r["contig"], r["pos"], i)
                    a.query_sequence = seq
                    a.flag = 16 if i % 2 else 0
                    a.reference_id = tid[r["contig"]]
                    a.reference_start = start
                    a.mapping_quality = 60
                    a.cigartuples = cigar
                    a.query_qualities = pysam.qualitystring_to_array("?" * len(seq))
                    a.set_tag("RG", sample)
                    bam.write(a)
        out = os.path.join(out_dir, sample + ".bam")
        pysam.sort("-o", out, unsorted)
        pysam.index(out)
        os.remove(unsorted)


def fmt(v):
    return "." if v is None else str(v)


def write_vcf(out_dir, records, allele_list, name="test", extra_header=(), extra_rows=()):
    lines = ["##fileformat=VCFv4.2",
             '##FILTER=<ID=PASS,Description="All filters passed">',
             '##FILTER=<ID=LowQual,Description="Low quality">']
    for n, l in CONTIGS:
        lines.append("##contig=<ID={},length={}>".format(n, l))
    lines += ['##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
              '##INFO=<ID=MQ,Number=1,Type=Float,Description="RMS mapping quality">',
              '##INFO=<ID=dbNSFP_clinvar_clnsig,Number=1,Type=Integer,Description="Wrongly typed field">',
              ] + list(extra_header) + [
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
              '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
              "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + SAMPLES)]
    order = {n: i for i, (n, _) in enumerate(CONTIGS)}
    body = []
    for r, (ref_allele, alt_alleles) in zip(records, allele_list):
        dp = sum((g[1] or 0) for g in r["gts"].values())
        info = ["DP={}".format(dp)]
        if r["mq"] is not None:
            info.append("MQ={:.2f}".format(r["mq"]))
        info += r["extra_info"]
        calls = []
        for s in SAMPLES:
            gt, sdp, gq, reads = r["gts"][s]
            if gt.startswith("."):
                ad = "."
            else:
                ad = ",".join(str(x) for x in ([reads[0], reads[1]] + ([reads[2]] if len(alt_alleles) > 1 else [])))
            calls.append(":".join([gt, ad, fmt(sdp), fmt(gq)]))
        body.append((r["contig"], r["pos"], "\t".join([r["contig"], str(r["pos"]), r["id"], ref_allele,
                                                      ",".join(alt_alleles), str(r["qual"]) + ".25", r["filter"],
                                                      ";".join(info), "GT:AD:DP:GQ"] + calls)))
    body += list(extra_rows)
    lines += [row for _, _, row in sorted(body, key=lambda x: (order[x[0]], x[1]))]   # stable: tabix needs order
    plain = os.path.join(out_dir, name + ".vcf")
    with open(plain, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    pysam.tabix_compress(plain, plain + ".gz", force=True)
    pysam.tabix_index(plain + ".gz", preset="vcf", force=True)
    os.remove(plain)


def write_blacklist_and_config(out_dir):
    bed = os.path.join(out_dir, "blacklist.bed")
    with open(bed, "w") as fh:
        for c, pos in BLACKLIST:
            fh.write("{}\t{}\t{}\n".format(c, pos - 1, pos))
    # Same values as PTATO's config_15cov.ini (incl. the 'know_variant_flag_values' typo of the production file)
    cfg = """[SMuRF]
threads = 2
blacklist = {bed}
qual = 100
mq = 55
sample_gq_homozygous = 10
sample_gq_heterozygous = 99
sample_gq_homref = 10
control_gq_homozygous = 10
control_gq_heterozygous = 99
control_gq_homref = 10
indel_gq_homozygous = 99
indel_gq_heterozygous = 99
indel_gq_homref = 20
coverage = 5
clonal_threshold = 0.15
absent_threshold = 0.0
mapq = 0
base_phred_quality = 0
min_components = 2
max_components = 3
indel = True
indel_flank = 100
cell_counts_snv = BAM
cell_counts_indel = BAM
known_variant_flag_ids = dbNSFP_ExAC_AF dbNSFP_1000Gp3_AF GoNLv5AF
know_variant_flag_values = 0.1 0.1 0.1
""".format(bed=bed)
    with open(os.path.join(out_dir, "config.ini"), "w") as fh:
        fh.write(cfg)


def main(out_dir):
    out_dir = os.path.abspath(out_dir)          # config.ini holds the blacklist path: valid from any working dir
    os.makedirs(out_dir, exist_ok=True)
    rng = random.Random(SEED)
    ref = make_reference(rng)
    with open(os.path.join(out_dir, "ref.fa"), "w") as fh:
        for n, _ in CONTIGS:
            fh.write(">{}\n{}\n".format(n, ref[n]))
    pysam.faidx(os.path.join(out_dir, "ref.fa"))
    allele_list, edits = [], []
    ma_records = [site["rec"] for site in MA_SITES]
    for r in RECORDS + FIX_RECORDS + ma_records:   # RECORDS first: their random draws do not change
        ref_allele, alt_alleles, alt_edit, other_edit = alleles(ref[r["contig"]], r, rng)
        allele_list.append((ref_allele, alt_alleles))
        edits.append((alt_edit, other_edit))
    write_bams(out_dir, ref, RECORDS + FIX_RECORDS + ma_records, edits)
    n_fix = len(RECORDS) + len(FIX_RECORDS)
    ma_rows = [row for site, (ref_allele, alts) in zip(MA_SITES, allele_list[n_fix:])
               for row in ma_lines(site, ref_allele, alts)]
    write_vcf(out_dir, RECORDS, allele_list[:len(RECORDS)])
    write_vcf(out_dir, FIX_RECORDS, allele_list[len(RECORDS):n_fix], name="fixes", extra_header=FIX_HEADER,
              extra_rows=ma_rows)
    write_blacklist_and_config(out_dir)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
