# Exome variant-calling pipeline (FASTQ to filtered VCF, hg38)

One Bash script that takes a folder of FASTQ files and produces filtered germline variant
calls per sample, following the GATK best-practice steps. It downloads its own reference
files, works out the read layout of each sample, logs every command, and can be re-run
after an interruption without repeating finished work.

## Steps

| Step | Tool | Output folder |
|---|---|---|
| Read quality report | FastQC | `01_qc_fastqc/` |
| Adapter and quality trimming | fastp | `02_trimmed/` |
| Alignment to hg38 and sorting | BWA-MEM, SAMtools | `03_align/` |
| Duplicate marking | GATK MarkDuplicates | `04_md_markdup/` |
| Base quality score recalibration | GATK BaseRecalibrator, ApplyBQSR | `05_bqsr/` |
| Variant calling (gVCF, then genotyping) | GATK HaplotypeCaller, GenotypeGVCFs | `06_variants/` |
| Hard filtering of SNPs and indels | GATK VariantFiltration, SelectVariants | `06_variants/` |

## Features

- **Reference setup included.** On first run it downloads the hg38 reference and the known-sites files (dbSNP, Mills indels, 1000 Genomes high-confidence SNPs) from the Broad public bucket, then builds the BWA and SAMtools indexes. Files already present are skipped.
- **Read layout is detected per sample:** paired files (`_R1/_R2` or `_1/_2`), a single-end file, or one interleaved paired file (split automatically with seqtk).
- **Resumable.** Each step is skipped if its output exists, and a finished sample is marked with `logs/<sample>/DONE.ok`.
- **Per-step logs.** Every command and its output go to `logs/<sample>/01_fastqc.log` ... `06_variants.log`; a master log records which samples succeeded or failed. A failed sample does not stop the others.

## Requirements

`fastqc`, `fastp`, `bwa`, `samtools`, `gatk` (4.x), `seqtk`, `wget`, `gzip`. For example:

```
conda create -n exome -c bioconda -c conda-forge fastqc fastp bwa samtools gatk4 seqtk wget
conda activate exome
```

Disk: about 20 GB for the reference, indexes and known-sites files, plus working space per sample.

## Usage

Put the FASTQ files in `00_raw_fastq/` and run:

```
bash run_pipeline.sh
```

| Variable | Default | Meaning |
|---|---|---|
| `THREADS` | 12 | Threads for FastQC, fastp, BWA and sorting |
| `LIMIT` | 0 | Process only the first N samples (0 = all) |
| `RAW_DIR` | `00_raw_fastq` | Input folder |
| `REF_FASTA` | `ref/Homo_sapiens_assembly38.fasta` | Reference genome |

All output folders can be overridden the same way, for example `THREADS=4 LIMIT=1 bash run_pipeline.sh` for a test on one sample.

## Output per sample

- `06_variants/<sample>.g.vcf.gz`: reference-confidence gVCF
- `06_variants/<sample>.vcf.gz`: genotyped variants
- `06_variants/<sample>.snps.PASS.vcf.gz`, `<sample>.indels.PASS.vcf.gz`: variants passing the hard filters

Hard filters (GATK recommendations for when VQSR is not possible):

- SNPs fail if `QD < 2.0`, `FS > 60.0`, `MQ < 40.0`, `SOR > 3.0`, `MQRankSum < -12.5` or `ReadPosRankSum < -8.0`
- Indels fail if `QD < 2.0`, `FS > 200.0`, `SOR > 10.0` or `ReadPosRankSum < -20.0`

## Notes and limits

- Samples are genotyped one at a time. To compare samples with each other (families, case-control), joint-genotype the per-sample gVCFs with GATK `CombineGVCFs` or `GenomicsDBImport` followed by `GenotypeGVCFs`. Do not merge the single-sample VCFs: a variant missing from one sample's VCF could be a reference genotype or simply no coverage.
- No capture-target interval list is applied, so off-target regions are called too. Add `-L targets.interval_list` to the GATK steps if you have the kit's target file.
- Samples run one after another; the script does not parallelize across samples.

## License

MIT
