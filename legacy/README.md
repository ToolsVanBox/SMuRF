# Legacy scripts (SMuRF v3 era): not supported with SMuRF v5

These files were written for SMuRF v3 and its PyVCF-based output. They have **not** been updated for v4 / v5 and do
not work with SMuRF v5 as they are. They are kept for reference and for porting; nothing in SMuRF.py or in its image
uses them.

| File | What it did | Why it does not work with v5 |
|---|---|---|
| `SMuRF_pipeline.sh` | wrote and submitted a job: SMuRF, split by type and sample, driver filter | expects v3 output names (`x_SMuRF.vcf`, `x_SMuRF_filtered.vcf`; v5 writes `x.SMuRF.vcf.gz`, `x.SMuRF.filtered.vcf`); several `-b` BAMs are joined into one path; paths resolved in the submit folder but used after `cd $OUTDIR`; `-b` cannot set bgzip; `THREADS` not passed to SMuRF.py; calls the scripts below from `scripts/` |
| `split_in_single_sample_vcfs.sh` | one PASS VCF per sample | replaced by `SMuRF.py --split_samples` |
| `driver_mutations_filter.py`, `create_VAF_plot.py`, `merge_smurf_vcfs.py`, `reannotate_on_vaf.py`, `filter_vcf_for_tree.py` | driver genes, VAF plots, merging runs, re-annotation, VCFs for trees | need PyVCF (`import vcf`), which is not installed and does not install on current Python; v5 leaves out empty `*_NAMES` INFO keys (v3 wrote `KEY=`), so reading `record.INFO['..._NAMES']` raises a KeyError |
| `SMuRF_OLD.py` | an early SMuRF script (2019, before v1.0; PyVCF) | PyVCF, as above; superseded by `SMuRF.py` |

To use one of them with v5: port it to pysam (as SMuRF.py was in v4.0.0) and read the `*_NAMES` keys with a default
(`record.info.get(key, ())`). Found by the code review of 2026-12-11.
