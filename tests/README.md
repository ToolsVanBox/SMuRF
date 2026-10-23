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

## Check on real data (HPC, before the v4.0.0 release)

v4 at the v3 settings must reproduce a production run of the same batch. No image needed: a Python environment.

```bash
# once: Python >= 3.11 environment with SMuRF v4's packages (from the SMuRF v4 clone)
python3 -m venv ~/smurf_v4_env
~/smurf_v4_env/bin/pip install -r requirements.txt

# the baseline PTATO v1 run of one batch
V1=<baseline_out>/intermediate/short_variants/SMuRF/<donor>   # holds <name>.SMuRF.vcf and <name>_<cell>.SMuRF.filtered.vcf
NAME=<name>                                                    # as in <name>.SMuRF.vcf
VCF=<the input VCF of that run>                                # + .tbi next to it
INI=<the SMuRF ini of that run>                                # e.g. config_15cov.ini
NORMAL=<normal sample name>
export projectDir=<the PTATO v1 checkout of that run>          # the ini refers to %(projectDir)s for the blacklists
SMURF=<path to the SMuRF v4 clone>

mkdir -p v4_check && cd v4_check
ln -sf $VCF $NAME.vcf.gz && ln -sf $VCF.tbi $NAME.vcf.gz.tbi
BAMS=""; for b in <all BAMs of the batch, cells and normal>; do BAMS="$BAMS -b $b"; done
# as a job (8 cpus, ~20 GB, hours as production SMuRF):
~/smurf_v4_env/bin/python $SMURF/SMuRF.py -i $NAME.vcf.gz $BAMS -n $NORMAL -t 8 -c $INI --split_samples

# compare (aggregate counts only - shareable)
python3 $SMURF/tests/compare_counts.py $V1/$NAME.SMuRF.vcf $NAME.SMuRF.vcf                   > compare_all.txt
python3 $SMURF/tests/compare_counts.py $V1/$NAME.SMuRF.filtered.vcf $NAME.SMuRF.filtered.vcf > compare_filtered.txt
python3 $SMURF/tests/compare_counts.py --cells $V1 . $NAME                                   > compare_cells.txt
```
Expected: `records_differ 0` - except FILTER changes involving `OverlappingIndelInControl` (v3 used the last BAM and
the last VCF column, fixed in v4) and, per cell, records of cells whose name ends another cell's name (v3's split
regex). Any other difference: send the three files.

Merged blacklist: run once more in a second folder with `--blacklist <merged file>` added and compare that run with
the first v4 run: all counts must be equal (the merged file holds the same positions).
