![Alt text](https://github.com/ToolsVanBox/SMuRF/blob/master/SMuRF2.png)

Somatic Mutations Rechecker and Filtering

# How to run

## Input
The vcf file must be zipped by bgzip and indexed by tabix
```
> /hpc/local/CentOS7/pmc_vanboxtel/bin/samtools-bcftools-htslib-1.0_x64-linux/bin/bgzip /path/to/<file.vcf>
```
```
/hpc/local/CentOS7/pmc_vanboxtel/bin/samtools-bcftools-htslib-1.0_x64-linux/bin/tabix /path/to/<file.vcf.gz>
```

## Virtual environment

### Create new venv
If you need to create a new virtual environment
```
> virtualenv venv_3.6 -p /hpc/local/CentOS7/common/lang/python/3.6.1/bin/python
```

### Load venv
Before you run SMuRF, you need load the virtual environment
```
> . /hpc/pmc_vanboxtel/tools/SMuRF/venv_3.6/bin/activate
```

### Install python modules
If you created a new virtual environment, install the required modules
```
> pip install -r requirements.txt
```

## Run SMuRF
Run SMuRF
```
> python /hpc/pmc_vanboxtel/tools/SMuRF/SMuRF.py -i /path/to/<file.vcf.gz> -b /path/to/*.bam -n <NAME_OF_NORMAL> -c <CONFIG_FILE>

```

## Known issues

### UnicodedDecodeError
Check the encoding of your file
```
file -bi [FILE]
```
Convert your vcf file to requested character encoding
```
> iconv -f iso-8859-1 -t utf8 [FILE] > [OUTPUT]
```

## v4.2.0

**Results change:**
- A read with the site at its first base is now counted (a bug since v3).
- New ini option `count_fragments = True`: reads with the same name (mates, supplementary alignments) count once, so
  `min_alt_reads = 2` needs two DNA molecules. Reads of one fragment that disagree count as neither variant nor
  reference. Default `False` (count reads, as before).

## v4.1.0

**Output change:** the all-records VCF is now `<input>.SMuRF.vcf.gz` with `.tbi` (was an uncompressed `.SMuRF.vcf`).
The filtered and per-sample VCFs are unchanged. **Records are the same as v4.0.1.**

**Speed:** only contigs with records are processed, and each gets only its own blacklist positions. Timing per contig
is printed on stderr (`SMuRF timing:`).

On the HPC without Docker: `singularity build --fakeroot <name>.img smurf.def` (runs the tests during the build).

## v4 (branch `pysam-port`)

VCF handling with pysam (Python 3.13); the filter logic equals v3 (tests in `tests/`, see `tests/README.md`).
New options, all optional - without them the output is the same as v3:

| Where | Option | Effect |
|---|---|---|
| command line | `--blacklist <file[,file]>` | blacklist(s), `.bed` or `.vcf`; overrides `blacklist` in the ini |
| command line | `-s / --split_samples` | also write `<input>_<sample>.SMuRF.filtered.vcf` per non-control sample (records where the sample is in CLONAL_SAMPLE_NAMES and PASS_QC_SAMPLE_NAMES, exact names) |
| ini `[SMuRF]` | `qual_ref = 110` | site QUAL cutoff `qual_ref - 10 x log10(N samples)` instead of the fixed `qual` |
| ini `[SMuRF]` | `min_alt_reads = 2` | a sample with fewer variant reads gets FT `LowAltReads` (not a carrier) |
| ini `[SMuRF]` | `known_variant_info = GNOMAD_COMMON`, `known_variant_min = 1` | FILTER `KnownVariant` from a population-frequency INFO key |
| ini `[SMuRF]` | `multiallelic_rescue = True` (`ma_min_alt_reads = 2`, `ma_max_other_reads = 0`) | allele-aware evaluation of split multi-allelic records (`bcftools norm -m -any --multi-overlaps . --old-rec-tag MA_ORIG`); rescued alleles get INFO `MA_RESCUED` |

Also fixed: `indel = False` works; OverlappingIndelInControl uses the control BAM(s) in any order; a failing
worker stops the run; `SMuRF_config.ini` no longer contains the environment.

### v4.0.1
Image only: no ENTRYPOINT (with Docker, Nextflow's own command was appended to it and SMuRF stopped with exit 2 on
Google Batch). Code identical to v4.0.0. Run the image as `docker run <image> python /smurf/SMuRF.py ...`.

### Release v4.0.0 (after the real-data check, tests/README.md)

```bash
git clone -b pysam-port <smurf_full.bundle or the GitHub repo> SMuRF_v4 && cd SMuRF_v4
# set __version__ = 'v4.0.0' in SMuRF.py, commit, tag v4.0.0
docker build -t vanboxtelbioinformatics/smurf:4.0.0 .     # 4.0.1: same steps with 4.0.1
docker run --rm --entrypoint sh vanboxtelbioinformatics/smurf:4.0.0 -c "pip install -q pytest && python -m pytest -q tests"   # all pass
docker push vanboxtelbioinformatics/smurf:4.0.0
docker tag vanboxtelbioinformatics/smurf:4.0.0 <artifact_registry_path>/smurf:4.0.0      # the shared GCP registry
docker push <artifact_registry_path>/smurf:4.0.0
```
PTATO 2.0.0 (branch smurf-v4) uses `smurf:4.0.0`: Singularity pulls it from Docker Hub, GCP from the registry.
