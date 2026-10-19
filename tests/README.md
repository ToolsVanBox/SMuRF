# SMuRF tests

All test data is synthetic (`make_test_data.py`: random reference, one BAM per sample, a VCF whose 31 records hit
every filter branch). Nothing here uses real data.

## Run

```bash
pip install -r requirements.txt pytest
python -m pytest tests
```

| Test | Checks |
|---|---|
| `test_equivalence` | `SMuRF.py` output equals the v3.0.3 output in `tests/expected/` (compared by content with `vcfcompare.py`: numbers as numbers, FILTER as a set, a missing value = absent), at 1 and 3 threads |
| `test_worker_error_stops_run` | a failing worker stops SMuRF with an error (v3 could hang) |
| `test_config_environment` | environment variables that differ only in case do not crash SMuRF; the environment is not written to `SMuRF_config.ini` |

## The reference output (`tests/expected/`)

Already in the repository - only needed again if the test data (`RECORDS` in `make_test_data.py`) changes.
Made with the PyVCF version of SMuRF (master `6751ce4`, v3.0.3; same filter logic as the v3.0.2 code in the
`smurf:3.0.5` image) on a current Python:

```bash
pip install pysam numpy scikit-learn matplotlib fissix
python tests/make_test_data.py data/
python tests/setup_legacy_pyvcf.py pyvcf068/          # PyVCF 0.6.8, converted with lib2to3 as its setup.py did
git show 6751ce4:SMuRF.py > SMuRF_legacy.py
PY=$(command -v python)                              # full path: env -i below clears PATH (conda, modules)
mkdir run && cd run
env -i PATH=/usr/bin:/bin:/usr/sbin PYTHONPATH=../pyvcf068 "$PY" ../tests/run_legacy.py ../SMuRF_legacy.py \
    -i ../data/test.vcf.gz -b ../data/Cell1.bam -b ../data/Cell10.bam -b ../data/Cell2.bam -b ../data/NORMAL.bam \
    -n NORMAL -t 2 -c ../data/config.ini
grep -v '^##SMuRFCmd' test.SMuRF.vcf > ../tests/expected/test.SMuRF.vcf
grep -v '^##SMuRFCmd' test.SMuRF.filtered.vcf > ../tests/expected/test.SMuRF.filtered.vcf
```

`run_legacy.py` only adds compatibility shims (listed in the file); none of them changes a filter decision.
`env -i`: v3 copies every environment variable into its config parser and crashes on variables that differ only in case.

## Check the reference against the production image (once, on the HPC; run from the repository root)

The v3.0.2 code in the production image, on the same synthetic data, must give the same records:

```bash
IMG=docker://vanboxtelbioinformatics/smurf:3.0.5
singularity exec $IMG python tests/make_test_data.py data/      # same files on every machine (fixed seed)
mkdir run_img && cd run_img
singularity exec --cleanenv $IMG python /smurf/SMuRF.py -i ../data/test.vcf.gz -b ../data/Cell1.bam \
    -b ../data/Cell10.bam -b ../data/Cell2.bam -b ../data/NORMAL.bam -n NORMAL -t 2 -c ../data/config.ini
cd .. && singularity exec $IMG python -c "import sys; sys.path.insert(0, 'tests'); import vcfcompare
for f in ['test.SMuRF.vcf', 'test.SMuRF.filtered.vcf']:
    d = vcfcompare.compare('tests/expected/' + f, 'run_img/' + f); print(f, 'EQUAL' if not d else d)"
```

Expected: both EQUAL, except that the image's header lacks the FILTER definitions `OverlappingIndelInControl`,
`NoMQtag` and `FlankingControlEvidence` (added in master after v3.0.2), which `compare` reports as missing.
