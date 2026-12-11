"""
SMuRF tests on synthetic data (tests/make_test_data.py). Run from the repository root:  python -m pytest tests

- test_equivalence: output equals the v3.0.3 output (tests/expected/, made with tests/run_legacy.py), at 1 and 3 threads.
- test_worker_error_stops_run: a failing worker stops SMuRF with an error (v3 could hang).
- test_bam_order_*: OverlappingIndelInControl from the control BAM(s) only, independent of the BAM order (S3).
- test_indel_switch: indel = False filters indels (S4).
- test_split_samples: per-sample VCFs with exact name matching (S2).
- test_qual_* / test_min_alt_reads: batch-size-adjusted site QUAL and minimum variant reads per carrier (S10).
- test_blacklist_option: --blacklist overrides the config's blacklist (S1).
- test_known_variant_*: KnownVariant from a population-frequency INFO key such as GNOMAD_COMMON (S7).
- test_multiallelic_*: split multi-allelic records, rescue rule R1 (S9).
- test_compressed_output: the all-records VCF is BGZF with a tabix index.
- test_count_fragments / test_first_base: one DNA molecule counts once; a site at a read's first base is counted.
- test_ad_*: cells counted from FORMAT/AD (cell_counts_snv / cell_counts_indel = AD), the controls always in the BAM;
  SNV cells with exactly min_alt_reads variant reads are counted in the BAM, indel cells are not carriers then.
- test_config_environment: environment variables differing only in case do not crash SMuRF, and the environment is
  not copied into SMuRF_config.ini.
"""
import gzip
import os
import re
import shutil
import subprocess
import sys

import pysam
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, REPO)

import make_test_data  # noqa: E402
import vcfcompare  # noqa: E402

SAMPLE_BAMS = [s + ".bam" for s in make_test_data.SAMPLES]


@pytest.fixture(scope="session")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("data")
    make_test_data.main(str(d))
    return d


def run_smurf(data, workdir, threads=2, bams=None, env_extra=None, timeout=300, vcf="test.vcf.gz", config=None,
              extra_args=()):
    env = dict(os.environ, MPLCONFIGDIR=str(workdir / "mpl"))
    env.update(env_extra or {})
    cmd = [sys.executable, os.path.join(REPO, "SMuRF.py"), "-i", str(data / vcf)]
    for bam in (bams or [str(data / b) for b in SAMPLE_BAMS]):
        cmd += ["-b", bam]
    cmd += ["-n", make_test_data.NORMAL, "-t", str(threads), "-c", str(config or data / "config.ini")]
    cmd += list(extra_args)
    return subprocess.run(cmd, cwd=workdir, env=env, capture_output=True, text=True, timeout=timeout)


def filters_by_pos(path):
    """{(contig, pos): set of FILTER values}"""
    _, _, records = vcfcompare.read_vcf(str(path))
    return {r["site"][:2]: set(r["FILTER"]) for r in records}


@pytest.mark.parametrize("threads", [1, 3])
def test_equivalence(data, tmp_path, threads):
    result = run_smurf(data, tmp_path, threads=threads)
    assert result.returncode == 0, result.stderr
    for name in ("test.SMuRF.vcf", "test.SMuRF.filtered.vcf"):
        out = name if "filtered" in name else name + ".gz"
        diffs = vcfcompare.compare(os.path.join(HERE, "expected", name), str(tmp_path / out))
        assert not diffs, "\n".join([name] + diffs)
    assert not (tmp_path / "SMuRF_tmp").exists()


def test_worker_error_stops_run(data, tmp_path):
    # A BAM without contig 2: the pile-up of a contig-2 record raises in the worker
    bad = str(tmp_path / "Cell2.bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 3000}],
              "RG": [{"ID": "Cell2", "SM": "Cell2"}]}
    with pysam.AlignmentFile(bad, "wb", header=header):
        pass
    pysam.index(bad)
    bams = [str(data / b) for b in SAMPLE_BAMS if b != "Cell2.bam"] + [bad]
    result = run_smurf(data, tmp_path, bams=bams, timeout=120)     # v3: hangs here
    assert result.returncode != 0
    assert "Traceback" in result.stderr


def test_killed_worker_stops_run(data, tmp_path):
    # a worker killed with SIGKILL (as by the out-of-memory killer): mp.Pool alone waits forever; SMuRF exits 137
    result = run_smurf(data, tmp_path, env_extra={"SMURF_TEST_KILL_CONTIG": "2"}, timeout=120)
    assert result.returncode == 137, result.stderr
    assert "killed with SIGKILL" in result.stderr


def test_vcf_without_ad_stops_with_ad_counting(data, tmp_path):
    # a caller that writes no FORMAT/AD: with AD counting every cell call would be lost; with BAM counting it runs
    lines = []
    with gzip.open(data / "test.vcf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("##FORMAT=<ID=AD,"):
                continue
            if not line.startswith("#"):
                cols = line.rstrip("\n").split("\t")
                keep = [i for i, k in enumerate(cols[8].split(":")) if k != "AD"]
                cols[8:] = [":".join(v.split(":")[i] for i in keep if i < len(v.split(":"))) for v in cols[8:]]
                line = "\t".join(cols) + "\n"
            lines.append(line)
    plain = tmp_path / "noad.vcf"
    plain.write_text("".join(lines))
    pysam.tabix_index(str(plain), preset="vcf", force=True)
    result = run_smurf(data, tmp_path, vcf=str(tmp_path / "noad.vcf.gz"), config=config_with(data, tmp_path, AD_CONFIG))
    assert result.returncode != 0 and "declares no FORMAT/AD" in result.stderr, result.stderr
    bam = tmp_path / "bam"
    bam.mkdir()
    result = run_smurf(data, bam, vcf=str(tmp_path / "noad.vcf.gz"),
                       config=config_with(data, bam, "cell_counts_snv = BAM\ncell_counts_indel = BAM\n"))
    assert result.returncode == 0, result.stderr


def test_config_environment(data, tmp_path):
    result = run_smurf(data, tmp_path, env_extra={"SMURF_TEST_VAR": "a", "smurf_test_var": "b",
                                                  "SMURF_TEST_SECRET": "do-not-copy"})
    assert result.returncode == 0, result.stderr
    written = (tmp_path / "SMuRF_config.ini").read_text()
    assert "do-not-copy" not in written
    assert "[SMuRF]" in written and "clonal_threshold = 0.15" in written


def test_bam_order_does_not_change_output(data, tmp_path):
    # v3: with the normal BAM not given last, 1:1800 lost OverlappingIndelInControl and name lists changed order
    bams = [str(data / b) for b in reversed(SAMPLE_BAMS)]
    result = run_smurf(data, tmp_path, bams=bams)
    assert result.returncode == 0, result.stderr
    for name in ("test.SMuRF.vcf", "test.SMuRF.filtered.vcf"):
        out = name if "filtered" in name else name + ".gz"
        diffs = vcfcompare.compare(os.path.join(HERE, "expected", name), str(tmp_path / out))
        assert not diffs, "\n".join([name] + diffs)


@pytest.mark.parametrize("order", ["normal_last", "normal_first", "cell2_last"])
def test_bam_order_overlapping_indel_in_control(data, tmp_path, order):
    bams = [str(data / b) for b in SAMPLE_BAMS]
    if order == "normal_first":
        bams = bams[-1:] + bams[:-1]
    elif order == "cell2_last":
        bams = [b for b in bams if not b.endswith("Cell2.bam")] + [str(data / "Cell2.bam")]
    result = run_smurf(data, tmp_path, bams=bams, vcf="fixes.vcf.gz")
    assert result.returncode == 0, result.stderr
    filters = filters_by_pos(tmp_path / "fixes.SMuRF.vcf.gz")
    assert filters[("2", 1100)] == {"PASS"}                       # other indel only in a cell (v3: flagged if last BAM)
    assert filters[("2", 1300)] == {"OverlappingIndelInControl"}  # other indel in the control


def test_indel_switch(data, tmp_path):
    config = tmp_path / "config_no_indels.ini"
    config.write_text((data / "config.ini").read_text().replace("indel = True", "indel = False"))
    result = run_smurf(data, tmp_path, config=config)
    assert result.returncode == 0, result.stderr
    expected = filters_by_pos(os.path.join(HERE, "expected", "test.SMuRF.vcf"))
    got = filters_by_pos(tmp_path / "test.SMuRF.vcf.gz")
    _, _, records = vcfcompare.read_vcf(str(tmp_path / "test.SMuRF.vcf.gz"))
    indels = {r["site"][:2] for r in records if len(r["site"][2]) > 1 or len(r["site"][3].split(",")[0]) > 1}
    for pos, filt in expected.items():
        earlier = filt & {"KnownVariant", "NoMQtag", "BadQual", "MultiAllelic", "BadMQ", "BlackList", "LowQual"}
        if pos in indels and not earlier:
            assert got[pos] == {"Indel"}, pos          # v3: never, the switch was read as a non-empty string
        else:
            assert got[pos] == filt, pos
    assert any(got[p] == {"Indel"} for p in indels)


def test_split_samples(data, tmp_path):
    result = run_smurf(data, tmp_path, extra_args=["--split_samples"])
    assert result.returncode == 0, result.stderr
    _, _, records = vcfcompare.read_vcf(str(tmp_path / "test.SMuRF.filtered.vcf"))
    assert not (tmp_path / "test_NORMAL.SMuRF.filtered.vcf").exists()
    for cell in make_test_data.CELLS:
        path = tmp_path / "test_{}.SMuRF.filtered.vcf".format(cell)
        _, samples, cell_records = vcfcompare.read_vcf(str(path))
        assert samples == [cell]
        want = [r["site"] for r in records
                if cell in r["INFO"].get("CLONAL_SAMPLE_NAMES", ()) and cell in r["INFO"].get("PASS_QC_SAMPLE_NAMES", ())]
        assert [r["site"] for r in cell_records] == want, cell
        assert want, cell
        for r in cell_records:
            full = next(x for x in records if x["site"] == r["site"])
            assert r["FORMAT"][cell] == full["FORMAT"][cell]
    # 1:1500 is clonal in Cell1 but Cell1 failed QC there (BAM coverage 4): not in Cell1's file
    _, _, cell1 = vcfcompare.read_vcf(str(tmp_path / "test_Cell1.SMuRF.filtered.vcf"))
    assert ("1", 1500) not in {r["site"][:2] for r in cell1}


def config_with(data, tmp_path, extra):
    """Copy of the test config with extra [SMuRF] lines."""
    path = tmp_path / "config_extra.ini"
    keys = {line.split("=")[0].strip() for line in extra.splitlines() if "=" in line}
    kept = [line for line in (data / "config.ini").read_text().splitlines(True)
            if line.split("=")[0].strip() not in keys]            # the test config's own value gives way
    path.write_text("".join(kept).replace("qual = 100\n", "qual = 100\n" + extra))
    return path


def info_of(path, site):
    _, _, records = vcfcompare.read_vcf(str(path))
    return next(r for r in records if r["site"][:2] == site)


def test_s10_defaults_unchanged(data, tmp_path):
    result = run_smurf(data, tmp_path, vcf="fixes.vcf.gz")
    assert result.returncode == 0, result.stderr
    filters = filters_by_pos(tmp_path / "fixes.SMuRF.vcf.gz")
    assert filters[("1", 2900)] == {"PASS"} and filters[("2", 1450)] == {"PASS"}   # fixed qual = 100
    r = info_of(tmp_path / "fixes.SMuRF.vcf.gz", ("1", 2800))
    assert filters[("1", 2800)] == {"PASS"} and "Cell1" in r["INFO"]["PASS_QC_SAMPLE_NAMES"]


def test_qual_batch_adjusted(data, tmp_path):
    result = run_smurf(data, tmp_path, vcf="fixes.vcf.gz", config=config_with(data, tmp_path, "qual_ref = 110\n"))
    assert result.returncode == 0, result.stderr
    filters = filters_by_pos(tmp_path / "fixes.SMuRF.vcf.gz")
    assert filters[("1", 2900)] == {"BadQual"}       # 101.25 < 110 - 10 x log10(4 samples) = 103.98
    assert filters[("2", 1450)] == {"PASS"}          # 105.25
    assert "##SMuRFQualMin=103.98" in gzip.open(tmp_path / "fixes.SMuRF.vcf.gz", "rt").read()


def test_min_alt_reads(data, tmp_path):
    result = run_smurf(data, tmp_path, vcf="fixes.vcf.gz", config=config_with(data, tmp_path, "min_alt_reads = 2\n"),
                       extra_args=["--split_samples"])
    assert result.returncode == 0, result.stderr
    r = info_of(tmp_path / "fixes.SMuRF.vcf.gz", ("1", 2800))
    assert r["FILTER"] == {"PASS"}                               # the site itself still passes (other cells PASS)
    assert r["FORMAT"]["Cell1"]["FT"] == ("LowAltReads",)
    assert "Cell1" not in r["INFO"].get("PASS_QC_SAMPLE_NAMES", ())
    assert "Cell1" in r["INFO"]["CLONAL_SAMPLE_NAMES"]           # VAF classes unchanged
    _, _, cell1 = vcfcompare.read_vcf(str(tmp_path / "fixes_Cell1.SMuRF.filtered.vcf"))
    sites = {x["site"][:2] for x in cell1}
    assert ("1", 2800) not in sites and ("2", 1450) in sites    # 1 variant read: not a carrier; 10 reads: carrier


def test_blacklist_option(data, tmp_path):
    bed = tmp_path / "other_blacklist.bed"
    bed.write_text("1\t899\t900\n")
    result = run_smurf(data, tmp_path, extra_args=["--blacklist", str(bed)])
    assert result.returncode == 0, result.stderr
    filters = filters_by_pos(tmp_path / "test.SMuRF.vcf.gz")
    assert filters[("1", 900)] == {"BlackList"}      # was NoSampleEvidence
    assert filters[("1", 700)] == {"PASS"}           # was BlackList with the config's blacklist


def test_known_variant_default_off(data, tmp_path):
    result = run_smurf(data, tmp_path, vcf="fixes.vcf.gz")
    assert result.returncode == 0, result.stderr
    filters = filters_by_pos(tmp_path / "fixes.SMuRF.vcf.gz")
    assert filters[("2", 1200)] == {"PASS"} and filters[("1", 2700)] == {"PASS"}


def test_known_variant_gnomad_common(data, tmp_path):
    config = config_with(data, tmp_path, "known_variant_info = GNOMAD_COMMON\nknown_variant_min = 1\n")
    result = run_smurf(data, tmp_path, vcf="fixes.vcf.gz", config=config)
    assert result.returncode == 0, result.stderr
    filters = filters_by_pos(tmp_path / "fixes.SMuRF.vcf.gz")
    assert filters[("2", 1200)] == {"KnownVariant"}  # GNOMAD_COMMON=1
    assert filters[("1", 2700)] == {"PASS"}          # GNOMAD_COMMON=0
    assert filters[("2", 1450)] == {"PASS"}          # no GNOMAD_COMMON


def records_by_allele(path):
    """{(contig, pos, alt): record}"""
    _, _, records = vcfcompare.read_vcf(str(path))
    return {(r["site"][0], r["site"][1], r["site"][3]): r for r in records}


def ma_records(path):
    return {k: v for k, v in records_by_allele(path).items() if k[0] == "3"}


def test_multiallelic_default_not_rescued(data, tmp_path):
    result = run_smurf(data, tmp_path, vcf="fixes.vcf.gz")
    assert result.returncode == 0, result.stderr
    recs = ma_records(tmp_path / "fixes.SMuRF.vcf.gz")
    assert len(recs) == 8
    assert all(r["FILTER"] == {"MultiAllelic"} for r in recs.values())    # as v3 for an unsplit record


def test_multiallelic_rescue(data, tmp_path):
    config = config_with(data, tmp_path, "multiallelic_rescue = True\n")
    result = run_smurf(data, tmp_path, vcf="fixes.vcf.gz", config=config, extra_args=["--split_samples"])
    assert result.returncode == 0, result.stderr
    by_pos = {}
    for (c, pos, alt), r in ma_records(tmp_path / "fixes.SMuRF.vcf.gz").items():
        by_pos.setdefault(pos, []).append((alt, r))
    first = {pos: rs[0][1] for pos, rs in by_pos.items()}        # allele 1 (lines are in allele order)
    second = {pos: rs[1][1] for pos, rs in by_pos.items()}
    # class B: allele 1 rescued (GQ from its own PL, 99, not the inherited 30); allele 2 = 1 read of noise
    assert first[100]["FILTER"] == {"PASS"} and first[100]["INFO"]["MA_RESCUED"] is True
    assert "Cell1" in first[100]["INFO"]["PASS_QC_SAMPLE_NAMES"]
    assert second[100]["FILTER"] == {"NoClonalSample"} and "MA_RESCUED" not in second[100]["INFO"]
    # class D: germline het in the normal; the new allele is removed because the normal carries another allele
    assert first[200]["FILTER"] == {"ControlEvidence"}
    assert second[200]["FILTER"] == {"AllControlsFailedQC"}
    # class C: SNV rescued, the spanning-deletion allele filtered
    assert first[300]["FILTER"] == {"PASS"} and first[300]["INFO"]["MA_RESCUED"] is True
    assert second[300]["FILTER"] == {"SpanningDeletion"}
    # carrier with 4 reads of the other allele: not a carrier, so not rescued; allele-aware VAF 8/20
    assert first[400]["FILTER"] == {"MultiAllelic"}
    assert first[400]["FORMAT"]["Cell1"]["FT"] == ("OtherAllele",)
    assert first[400]["FORMAT"]["Cell1"]["VAF"] == (0.4,)
    assert second[400]["FILTER"] == {"MultiAllelic"}
    # the unsplit multi-allelic record of test.vcf stays MultiAllelic with rescue on
    result = run_smurf(data, tmp_path, config=config)
    assert filters_by_pos(tmp_path / "test.SMuRF.vcf.gz")[("1", 600)] == {"MultiAllelic"}
    # rescued alleles reach the per-sample VCF of their carrier
    _, _, cell1 = vcfcompare.read_vcf(str(tmp_path / "fixes_Cell1.SMuRF.filtered.vcf"))
    assert {("3", 100), ("3", 300)} <= {r["site"][:2] for r in cell1}


def test_id_rule_without_known_variant_keys(data, tmp_path):
    # thresholds.ini-style config without the v3 known_variant_* keys: a record with an ID must not crash SMuRF
    # (v3: KeyError) and is not filtered for its ID
    path = tmp_path / "config_no_known.ini"
    text = (data / "config.ini").read_text()
    text = "\n".join(l for l in text.splitlines() if not l.startswith(("known_variant_flag_ids", "know_variant"))) + "\n"
    path.write_text(text)
    result = run_smurf(data, tmp_path, config=path)
    assert result.returncode == 0, result.stderr
    assert filters_by_pos(tmp_path / "test.SMuRF.vcf.gz")[("1", 2100)] == {"PASS"}       # ID rs123


def test_id_rule_explicitly_on(data, tmp_path):
    path = tmp_path / "config_id_rule.ini"
    path.write_text((data / "config.ini").read_text().replace(
        "known_variant_flag_ids = dbNSFP_ExAC_AF dbNSFP_1000Gp3_AF GoNLv5AF", "known_variant_flag_ids ="))
    result = run_smurf(data, tmp_path, config=path)
    assert result.returncode == 0, result.stderr
    assert filters_by_pos(tmp_path / "test.SMuRF.vcf.gz")[("1", 2100)] == {"KnownVariant"}  # v3 behaviour, key empty


def test_compressed_output(data, tmp_path):
    result = run_smurf(data, tmp_path)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "test.SMuRF.vcf.gz.tbi").exists() and not (tmp_path / "test.SMuRF.vcf").exists()
    with pysam.VariantFile(str(tmp_path / "test.SMuRF.vcf.gz")) as vcf:
        everything = [(r.chrom, r.pos) for r in vcf]
    with pysam.VariantFile(str(tmp_path / "test.SMuRF.vcf.gz")) as vcf:
        by_contig = [(r.chrom, r.pos) for c in ("1", "2") for r in vcf.fetch(c)]      # through the index
    assert everything == by_contig and len(everything) == len(make_test_data.RECORDS)


def pileup_counts(tmp_path, reads, ref="A", alt="C", fragments=False):
    """reads: (name, start, base at 0-based position 100); 50 bp reads."""
    import SMuRF
    path = str(tmp_path / "f.bam")
    with pysam.AlignmentFile(path, "wb", header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "1", "LN": 1000}]}) as bam:
        for name, start, base in sorted(reads, key=lambda r: r[1]):
            a = pysam.AlignedSegment()
            a.query_name, a.reference_id, a.reference_start, a.mapping_quality = name, 0, start, 60
            a.query_sequence = "".join(base if start + i == 100 else "G" for i in range(50))
            a.cigartuples = [(0, 50)]
            a.query_qualities = pysam.qualitystring_to_array("?" * 50)
            bam.write(a)
    pysam.index(path)
    record = type("R", (), {"chrom": "1", "pos": 101, "ref": ref, "alts": (alt,)})
    with pysam.AlignmentFile(path) as bam:
        return SMuRF.count_reads(bam, record, {"mapq": 0, "base_phred_quality": 0, "count_fragments": fragments})


def test_count_fragments(tmp_path):
    reads = [("agree", 70, "C"), ("agree", 80, "C"),          # both mates variant
             ("differ", 71, "C"), ("differ", 81, "A"),        # mates disagree
             ("single", 72, "A")]
    assert pileup_counts(tmp_path, reads) == (3, 2, 0, 0)                      # (variant, ref, other indel, other)
    assert pileup_counts(tmp_path, reads, fragments=True) == (1, 1, 0, 1)


def test_first_base(tmp_path):
    assert pileup_counts(tmp_path, [("first", 100, "C")]) == (1, 0, 0, 0)     # v3: not counted


def test_count_fragments_run(data, tmp_path):
    # the test data has no read pairs: the same calls with and without the option
    result = run_smurf(data, tmp_path, config=config_with(data, tmp_path, "count_fragments = True\n"))
    assert result.returncode == 0, result.stderr
    diffs = vcfcompare.compare(os.path.join(HERE, "expected", "test.SMuRF.vcf"), str(tmp_path / "test.SMuRF.vcf.gz"))
    assert not diffs, "\n".join(diffs)


AD_CONFIG = "min_alt_reads = 2\ncount_fragments = True\ncell_counts_snv = AD\ncell_counts_indel = AD\n"


def tweaked_vcf(data, tmp_path, changes):
    """test.vcf.gz with FORMAT/AD replaced: changes = {(contig, pos, sample): "ref,alt"}. The BAMs stay as they are."""
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + make_test_data.SAMPLES
    rows = []
    with gzip.open(data / "test.vcf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                rows.append(line.rstrip("\n"))
                continue
            cols = line.rstrip("\n").split("\t")
            for (contig, pos, sample), ad in changes.items():
                if cols[0] == contig and cols[1] == str(pos):
                    i = columns.index(sample)
                    call = cols[i].split(":")
                    call[1] = ad
                    cols[i] = ":".join(call)
            rows.append("\t".join(cols))
    plain = tmp_path / "tweaked.vcf"
    plain.write_text("\n".join(rows) + "\n")
    pysam.tabix_index(str(plain), preset="vcf", force=True)
    return "tweaked.vcf.gz"


def cell_call(path, site, sample):
    with pysam.VariantFile(str(path)) as vcf:
        for r in vcf:
            if (r.chrom, str(r.pos)) == site:
                return r.filter.keys(), dict(r.samples[sample])
    raise KeyError(site)


def run_tweaked(data, tmp_path, changes, extra=AD_CONFIG):
    """Run SMuRF on the tweaked VCF in tmp_path; returns (result, output path)."""
    vcf = tweaked_vcf(data, tmp_path, changes)
    result = run_smurf(data, tmp_path, vcf=str(tmp_path / vcf), config=config_with(data, tmp_path, extra))
    assert result.returncode == 0, result.stderr
    return result, tmp_path / "tweaked.SMuRF.vcf.gz"


def test_ad_cells_follow_ad(data, tmp_path):
    # BAM: Cell1 has 10 variant reads at 1:100. AD says none.
    _, out = run_tweaked(data, tmp_path, {("1", 100, "Cell1"): "10,0"})
    assert cell_call(out, ("1", "100"), "Cell1")[1]["CAD"] == (10, 0)
    assert filters_by_pos(out)[("1", 100)] == {"NoClonalSample"}
    bam = tmp_path / "bam"
    bam.mkdir()
    _, out_bam = run_tweaked(data, bam, {("1", 100, "Cell1"): "10,0"},
                             extra="min_alt_reads = 2\ncell_counts_snv = BAM\n")
    assert filters_by_pos(out_bam)[("1", 100)] == {"PASS"}                   # BAM counts, AD ignored
    assert cell_call(out_bam, ("1", "100"), "Cell1")[1]["CS"] == ("BAM",)
    assert cell_call(out, ("1", "100"), "Cell1")[1]["CS"] == ("AD",)


def test_ad_exactly_min_alt_reads_snv_is_counted_in_bam(data, tmp_path):
    result, out = run_tweaked(data, tmp_path, {("1", 100, "Cell1"): "9,2"})   # BAM: 10 and 10
    assert cell_call(out, ("1", "100"), "Cell1")[1]["CAD"] == (10, 10)
    lookups = int(re.search(r"cell_bam_lookups (\d+)", result.stderr).group(1))
    sure = tmp_path / "sure"
    sure.mkdir()
    result, out = run_tweaked(data, sure, {("1", 100, "Cell1"): "7,3"})       # 3 reads: two fragments for sure
    assert int(re.search(r"cell_bam_lookups (\d+)", result.stderr).group(1)) == lookups - 1   # this cell no longer
    assert cell_call(out, ("1", "100"), "Cell1")[1]["CAD"] == (7, 3)          # AD, no BAM lookup


def test_ad_indel_with_exactly_min_alt_reads_is_no_carrier(data, tmp_path):
    _, out = run_tweaked(data, tmp_path, {("1", 1600, "Cell1"): "18,2"})
    filters, call = cell_call(out, ("1", "1600"), "Cell1")
    assert call["FT"] == ("LowAltReads",) and call["CAD"] == (18, 2)
    sure = tmp_path / "sure"
    sure.mkdir()
    _, out = run_tweaked(data, sure, {("1", 1600, "Cell1"): "17,3"})
    filters, call = cell_call(out, ("1", "1600"), "Cell1")
    assert filters == ["PASS"] and call["FT"] == ("PASS",)


def test_ad_normal_is_counted_in_the_bam(data, tmp_path):
    # the normal's AD shows no variant read at 1:1200, its BAM has 3
    _, out = run_tweaked(data, tmp_path, {("1", 1200, "NORMAL"): "30,0"})
    assert filters_by_pos(out)[("1", 1200)] == {"ControlSubclonal"}


def test_ad_setting_is_checked_and_recorded(data, tmp_path):
    result = run_smurf(data, tmp_path, config=config_with(data, tmp_path, "cell_counts_snv = FASTQ\n"))
    assert result.returncode != 0
    ok = tmp_path / "ok"
    ok.mkdir()
    result = run_smurf(data, ok, config=config_with(data, ok, "cell_counts_indel = ad\n"))
    assert result.returncode == 0, result.stderr
    assert "##SMuRFCellCounts=SNV:BAM,indel:AD" in gzip.open(ok / "test.SMuRF.vcf.gz", "rt").read()
    # traceability: the SMuRF version that wrote the file
    assert "##SMuRFVersion=v5." in gzip.open(ok / "test.SMuRF.vcf.gz", "rt").read()


def test_ad_is_the_default(data, tmp_path):
    config = tmp_path / "config_nokeys.ini"
    config.write_text("".join(line for line in (data / "config.ini").read_text().splitlines(True)
                              if not line.startswith("cell_counts")))
    result = run_smurf(data, tmp_path, config=config)
    assert result.returncode == 0, result.stderr
    assert "##SMuRFCellCounts=SNV:AD,indel:AD" in gzip.open(tmp_path / "test.SMuRF.vcf.gz", "rt").read()
