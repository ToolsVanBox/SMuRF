#!/bin/bash
# Example SGE job for SMuRF v5 (adapt the paths). Outputs in the working directory: <name>.SMuRF.vcf.gz + .tbi (all
# records), <name>.SMuRF.filtered.vcf (PASS records), <name>_<sample>.SMuRF.filtered.vcf per sample (--split_samples),
# <name>.SMuRF.vafplot.pdf and SMuRF_config.ini. The input VCF must be bgzipped and tabix-indexed.
# The v3 driver / tree helper scripts are in legacy/ and do not work with v5 (see legacy/README.md).

#$ -N SMuRF
#$ -cwd
#$ -pe threaded 8
#$ -l h_rt=24:0:0

VCF=/path/to/file.vcf.gz                  # bgzip + tabix -p vcf first if needed
SMURF_DIR=/path/to/SMuRF                   # this repository (or run the image: python /smurf/SMuRF.py)

BAM_ARGS=""
for BAM in /path/to/*.bam; do             # every sample of the VCF, cells and controls
  BAM_ARGS="$BAM_ARGS -b $BAM"
done

python $SMURF_DIR/SMuRF.py \
  -i $VCF \
  $BAM_ARGS \
  -n CONTROL_NAME_1 \
  -n CONTROL_NAME_2 \
  -t 8 \
  -c $SMURF_DIR/config_30cov.ini \
  --blacklist /path/to/blacklist.bed \
  --split_samples
