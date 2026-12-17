![SMuRF](SMuRF2.png)

# SMuRF - Somatic Mutation Rechecker and Filtering

SMuRF re-checks the variants of a multi-sample VCF (cells or clones of one individual plus one or more control samples)
in the BAM files and keeps the candidates that look somatic: present in at least one sample, absent from the controls.
It is the candidate-selection step of [PTATO](https://github.com/ToolsVanBox/PTATO_2). Current version: **v5.0.0**
(Python 3.13, pysam).

**What it checks**
- **Per site (FILTER):** QUAL (fixed `qual`, or `qual_ref - 10 x log10(N samples)`), MQ, blacklist positions,
  multi-allelic records, optionally known population variants (`KnownVariant`); evidence in a control (`ControlEvidence`,
  `ControlClonal`, `ControlSubclonal`; for indels also `OverlappingIndelInControl`, `FlankingControlEvidence`); no sample
  that carries it clonally (`NoClonalSample`).
- **Per sample (FORMAT/FT):** genotype quality (`LowGQ`, separate thresholds for indels and for controls), depth
  (`LowCov`), variant read or fragment count (`LowAltReads`), genotype (`NoGenoType`, `isRef`, `isVariant`).
- **Read counts:** the cells' counts come from GATK's `FORMAT/AD` (default since v5) or from SMuRF's own count in the
  BAM; the controls are always counted in the BAM. `FORMAT/CAD`, `VAF` and `CS` record the counts used and their source.
- **Clonality:** a sample is clonal at `VAF >= clonal_threshold`; the INFO fields `CLONAL_SAMPLES`,
  `PASS_QC_SAMPLE_NAMES`, ... list the samples per class.

# Install

The input VCF must be bgzipped and tabix-indexed, and the BAMs indexed. The BAM read-group sample names (`SM`) must
match the VCF sample names.

**Docker image** (the image has no ENTRYPOINT; call the script):
```bash
docker run --rm -v "$PWD":/data -w /data vanboxtelbioinformatics/smurf:5.0.0 python /smurf/SMuRF.py --version
```

**Singularity / Apptainer** (HPC): pull the Docker image, or build from this repository (the build runs the tests):
```bash
singularity pull smurf_5.0.0.sif docker://vanboxtelbioinformatics/smurf:5.0.0
singularity build --fakeroot smurf_5.0.0.sif smurf.def
```

**Without a container** (Python 3.13):
```bash
python3.13 -m venv venv && . venv/bin/activate
pip install -r requirements.txt
```

# Run

```bash
python SMuRF.py -i <input.vcf.gz> -b <sample1.bam> -b <sample2.bam> ... -n <control sample> -c <config.ini> -t 8
```

| Option | Meaning |
|---|---|
| `-i, --input` | bgzipped, tabix-indexed multi-sample VCF (GATK HaplotypeCaller; `FORMAT/AD` needed with the default `cell_counts_* = AD`) |
| `-b, --bam` | BAM of every sample in the VCF, cells and controls (repeat `-b`, or several files after one `-b`) |
| `-n, --normal` | sample name of a control; repeat for several controls |
| `-c, --config` | ini file (default `config_30cov.ini` next to SMuRF.py); see [Configuration files](#configuration-files) |
| `-t, --threads` | number of worker processes (default 8) |
| `--blacklist` | blacklist file(s), `.bed` or `.vcf`, comma separated; overrides `blacklist` in the ini |
| `-s, --split_samples` | also write one PASS VCF per non-control sample |
| `-v, --version` | print the version |

**Output** (in the working directory):

| File | Content |
|---|---|
| `<input>.SMuRF.vcf.gz` + `.tbi` | every record, with SMuRF's FILTER, INFO and FORMAT fields |
| `<input>.SMuRF.filtered.vcf` | PASS records only |
| `<input>_<sample>.SMuRF.filtered.vcf` | with `--split_samples`: PASS records where the sample is clonal and passed QC |
| `<input>.SMuRF.vafplot.pdf` | VAF distribution per sample (Gaussian mixture fit) |
| `SMuRF_config.ini` | the settings used |

The VCF header records the version, command and main settings (`##SMuRFVersion`, `##SMuRFCmd`, `##SMuRFQualMin`,
`##SMuRFCellCounts`, `##SMuRFCountUnit`). Timing per contig goes to stderr (`SMuRF timing:`). A worker killed for lack
of memory stops the run with exit status 137, so a scheduler can retry with more memory.

`scripts/qsub_example_script.sh` is an example SGE job; `scripts/split_mutation_type.sh` splits a VCF into SNVs and
indels. The v3-era wrapper (`SMuRF_pipeline.sh`), helper scripts and the old `SMuRF_OLD.py` are in `legacy/`: they need
PyVCF and v3 output and do **not** work with v5 (`legacy/README.md`).

**Tests:** `pip install pytest && python -m pytest -q tests` (details and the real-data checks: `tests/README.md`).

## Configuration files

| File | For |
|---|---|
| `config_30cov.ini` (was `config.ini`) | 30x WGS, e.g. clonal expansions; also the default for every setting |
| `config_15cov.ini` | 15x PTA; `[SMuRF]` has the values of PTATO's `assets/thresholds.ini` (keep them in step) |

PTATO passes its own `thresholds.ini` with `-c`. The number of worker processes is `-t`; `threads` in an ini is not read.

## Known issues

### UnicodeDecodeError
Check the encoding of the VCF with `file -bi <file>` and convert it if needed:
`iconv -f iso-8859-1 -t utf8 <file> > <output>`.

# Changes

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

## v4.0.0 (pysam port, formerly branch `pysam-port`)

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

## Building and releasing an image

```bash
git clone -b master https://github.com/ToolsVanBox/SMuRF.git && cd SMuRF && git checkout v5.0.0
docker build -t vanboxtelbioinformatics/smurf:5.0.0 .
docker run --rm vanboxtelbioinformatics/smurf:5.0.0 sh -c "pip install -q pytest && python -m pytest -q tests"   # all pass
docker push vanboxtelbioinformatics/smurf:5.0.0
docker tag vanboxtelbioinformatics/smurf:5.0.0 <artifact_registry_path>/smurf:5.0.0      # the shared GCP registry
docker push <artifact_registry_path>/smurf:5.0.0
```
Set `__version__` in SMuRF.py and tag the commit (`vX.Y.Z`) before building. PTATO 2.0.0 uses `smurf:5.0.0`
(`configs/containers.config`): Singularity pulls it from Docker Hub, GCP from the registry.
