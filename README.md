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

## Example job and helper scripts
`scripts/qsub_example_script.sh` is an example SGE job for v5; `scripts/split_mutation_type.sh` splits a VCF into SNVs
and indels. The v3-era wrapper (`SMuRF_pipeline.sh`) and helper scripts (driver filter, VAF plot, merging, re-annotation,
VCFs for trees) are in `legacy/`: they need PyVCF and v3 output and do **not** work with v5 (`legacy/README.md`).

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

## Configuration files

| File | For |
|---|---|
| `config_30cov.ini` (was `config.ini`) | 30x WGS, e.g. clonal expansions; also the default for every setting |
| `config_15cov.ini` | 15x PTA; `[SMuRF]` has the values of PTATO's `assets/thresholds.ini` (keep them in step) |

PTATO passes its own `thresholds.ini` with `-c`. The number of worker processes is `-t`; `threads` in an ini is not read.

## v5.0.0

**Results change: the cells' counts now come from GATK's `FORMAT/AD` by default.** Use `cell_counts_snv = BAM` and
`cell_counts_indel = BAM` for the v4 behaviour.

| Option | Default | Effect |
|---|---|---|
| `cell_counts_snv` | `AD` | where the cells' variant and reference read counts of SNVs come from: `AD` or `BAM` |
| `cell_counts_indel` | `AD` | the same for indels |

Why: AD comes from HaplotypeCaller's local reassembly; counting reads by length at one position in the original
alignments misses indel reads that were aligned differently (germline het indels found in the cells, 16 bp or longer:
about 35% by BAM, 59% by AD; shorter: similar). The controls are **always** counted in the BAM: their gVCF holds
reference blocks without counts for an allele a cell introduces (96% of SNV and 91% of indel sites where the BAM
shows variant reads and AD none). That count is exact by length at the position, so it can also miss realigned reads. Known limitation, kept on purpose (2026-12-09): a wider window around indels in the controls would also reject
true somatic indels next to germline ones and in repeats.

AD counts reads, and one DNA fragment gives at most two. With `count_fragments = True` and `min_alt_reads = m`: a cell
with fewer than m variant reads in AD is not a carrier, one with at least 2m - 1 certainly has m fragments. In between
(exactly 2 for m = 2) an **SNV** cell is counted in the BAM by fragments; an **indel** cell is not a carrier
(`LowAltReads`), because matching by length in the BAM is what AD is meant to avoid. The number of such BAM lookups is
`cell_bam_lookups` in the `SMuRF timing:` line. Not used with `multiallelic_rescue` (BAM counts).

**Output:** `FORMAT/CAD` (reference, variant) and `FORMAT/VAF` are the counts that were used, whichever the source; the
new `FORMAT/CS` says which (`AD` or `BAM`) per sample. The header records the settings (`##SMuRFCellCounts`).
Cell genotype filters (GQ; the indel GQ is separate: `indel_gq_*`) are unchanged.

**Workers:** a worker process that dies (killed when out of memory, a crash) stops the run with an error instead of
a hang; the exit status is 137 when it was killed with SIGKILL, so a scheduler (Nextflow) can retry with more memory.

Effects to expect: a cell GATK called 0/0 with variant reads in the BAM is no longer rescued by VAF; a cell without
an AD value is not counted; a VCF whose header has no `FORMAT/AD` stops at the start (set `cell_counts_* = BAM` for
callers without AD). On one batch (5 December run, per-read counting) AD for the cells and BAM for the
control changed SNV sites by +1% and indel sites by +26%.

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
