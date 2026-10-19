"""
SMuRF tests on synthetic data (tests/make_test_data.py). Run from the repository root:  python -m pytest tests

- test_equivalence: output equals the v3.0.3 output (tests/expected/, made with tests/run_legacy.py), at 1 and 3 threads.
- test_worker_error_stops_run: a failing worker stops SMuRF with an error (v3 could hang).
- test_bam_order_*: OverlappingIndelInControl from the control BAM(s) only, independent of the BAM order (S3).
- test_indel_switch: indel = False filters indels (S4).
- test_split_samples: per-sample VCFs with exact name matching (S2).
- test_config_environment: environment variables differing only in case do not crash SMuRF, and the environment is
  not copied into SMuRF_config.ini.
"""
import os
import shutil
import subprocess
import sys

import pysam
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)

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
        diffs = vcfcompare.compare(os.path.join(HERE, "expected", name), str(tmp_path / name))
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
        diffs = vcfcompare.compare(os.path.join(HERE, "expected", name), str(tmp_path / name))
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
    filters = filters_by_pos(tmp_path / "fixes.SMuRF.vcf")
    assert filters[("2", 1100)] == {"PASS"}                       # other indel only in a cell (v3: flagged if last BAM)
    assert filters[("2", 1300)] == {"OverlappingIndelInControl"}  # other indel in the control


def test_indel_switch(data, tmp_path):
    config = tmp_path / "config_no_indels.ini"
    config.write_text((data / "config.ini").read_text().replace("indel = True", "indel = False"))
    result = run_smurf(data, tmp_path, config=config)
    assert result.returncode == 0, result.stderr
    expected = filters_by_pos(os.path.join(HERE, "expected", "test.SMuRF.vcf"))
    got = filters_by_pos(tmp_path / "test.SMuRF.vcf")
    _, _, records = vcfcompare.read_vcf(str(tmp_path / "test.SMuRF.vcf"))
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
