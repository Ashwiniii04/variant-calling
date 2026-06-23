# Rare Disease Singleton Variant Calling Pipelines

Two related bash pipelines for calling and annotating variants from a
single sample's paired-end sequencing data, built for rare disease
singleton analysis. Both run multiple independent variant callers and
intersect their output into a consensus set, then cross-reference that
consensus against ClinVar to flag pathogenic and likely pathogenic
variants.

| Script | Callers used | Extras |
|---|---|---|
| `convex_pipeline.sh` | VarScan (SNP + indel), bcftools, FreeBayes, vt | FastQC + fastp QC/trimming, batch-friendly sample list |
| `variant_pipeline.sh` | VarScan (SNP + indel), bcftools, FreeBayes, vt | Picard duplicate marking, ANNOVAR gene annotation, takes FASTQs as CLI args |

They're independent — pick whichever fits your workflow, or run both and
compare.

---

## `convex_pipeline.sh`

### Pipeline overview

```
Raw paired-end FASTQ
        │
        ▼
   FastQC (raw QC)
        │
        ▼
   fastp (adapter/quality trimming)
        │
        ▼
   FastQC (trimmed QC)
        │
        ▼
   Bowtie2 alignment → SAM → BAM → sorted + indexed BAM
        │
        ▼
   samtools mpileup
        │
        ├──► VarScan (mpileup2snp)
        ├──► VarScan (mpileup2indel)
        ├──► bcftools (mpileup | call)
        ├──► FreeBayes
        └──► vt discover
        │
        ▼
   4-caller consensus
   (FreeBayes ∩ bcftools ∩ vt ∩ VarScan, matched on CHROM+POS+REF+ALT)
        │
        ▼
   ClinVar cross-reference
        │
        ▼
   Pathogenic / Likely pathogenic / Uncertain significance /
   Conflicting classification breakdown
```

### Requirements

- FastQC, fastp, Bowtie2 (+ prebuilt index), samtools, bcftools, VarScan
  (callable as `varscan` on `PATH`), FreeBayes, vt
- A reference genome FASTA (e.g. hg38), faidx-indexed
- A [ClinVar VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/) matching your reference build

### Setup

1. Edit the configuration block at the top of `convex_pipeline.sh`:
   `REFERENCE`, `BOWTIE2_INDEX`, `CLINVAR_VCF`, `FREEBAYES_BIN`, `VT_BIN`,
   `INPUT_DIR`, the `samples` array, and thread counts.
2. Place paired FASTQ files in `INPUT_DIR`, named `<sample>_1.fastq` and
   `<sample>_2.fastq`.
3. Run it:
   ```bash
   bash convex_pipeline.sh
   ```

### Output structure

| Directory | Contents |
|---|---|
| `fastqc_raw/` | QC reports on raw reads |
| `reads_trim/` | fastp-trimmed FASTQs and trimming reports |
| `fastqc_trim/` | QC reports on trimmed reads |
| `bam/`, `sort_bam/` | Aligned and sorted/indexed BAMs |
| `mpileup/` | samtools mpileup output |
| `varscan/` | VarScan SNP and indel VCFs |
| `bcftools_vcf/`, `bcf/` | bcftools VCF/BCF output |
| `freebayes_vcf/` | FreeBayes VCF output |
| `vt_vcf/` | vt discover VCF output |
| `consensus_vcf/` | Intersected variants at each consensus stage |
| `clinvar_results/` | ClinVar matches, split by clinical significance |

### Example output

A run against sample SRR5736820 produced the following pathogenic
variants after ClinVar cross-referencing:

| CHROM | POS | rsID | REF | ALT | Gene | MAF |
|---|---|---|---|---|---|---|
| 1 | 1437401 | rs750227698 | C | G | VWA1 | T=0.000013/2 (GnomAD genomes) |
| 2 | 227263813 | rs1131691738 | G | A | COL4A3 | A=0.0000193/27 (GnomAD genomes) |
| 3 | 75741671 | rs2918520 | A | G | ZNF717 | G=0.4856655/1423 (KOREAN) |
| 8 | 98130197 | rs749378397 | C | T | POP1 | T=0.000015/21 (GnomAD exomes) |

---

## `variant_pipeline.sh`

### Pipeline overview

```
Paired-end FASTQ (passed as CLI arguments)
        │
        ▼
   Bowtie2 alignment → SAM → BAM → sorted + indexed BAM
        │
        ▼
   Picard MarkDuplicates → deduplicated, indexed BAM
        │
        ▼
   samtools mpileup
        │
        ├──► VarScan (mpileup2snp)
        ├──► VarScan (mpileup2indel)
        ├──► bcftools (mpileup | call)
        ├──► vt discover
        └──► FreeBayes
        │
        ▼
   4-caller consensus
   (VarScan SNPs ∩ bcftools ∩ vt ∩ FreeBayes, matched on CHROM+POS+REF+ALT)
        │
        ▼
   ANNOVAR gene annotation
        │
        ▼
   ClinVar cross-reference
        │
        ▼
   Pathogenic / Likely pathogenic / Uncertain significance /
   Conflicting classification breakdown
```

### Requirements

- Bowtie2 (+ prebuilt index), samtools, bcftools, VarScan (`varscan` on
  `PATH`), Java + [Picard](https://broadinstitute.github.io/picard/),
  FreeBayes, vt, Perl + [ANNOVAR](https://annovar.openbioinformatics.org/)
- A reference genome FASTA (e.g. hg38), faidx-indexed
- A ClinVar VCF matching your reference build

### Setup

1. Edit the configuration block at the top of `variant_pipeline.sh`:
   `REFERENCE`, `BOWTIE2_INDEX`, `PICARD_JAR`, `VT_BIN`, `FREEBAYES_BIN`,
   `ANNOVAR_DIR`, `CLINVAR_VCF`, `THREADS`.
2. Run it, passing your FASTQs and a sample name directly:
   ```bash
   bash variant_pipeline.sh sample_R1.fastq sample_R2.fastq SampleName
   ```

### Output structure

| Directory | Contents |
|---|---|
| `bam/`, `sort_bam/`, `dedup_bam/` | Aligned, sorted, and deduplicated BAMs |
| `mpileup/` | samtools mpileup output |
| `varscan/` | VarScan SNP and indel VCFs |
| `bcftools_vcf/`, `bcf/` | bcftools VCF/BCF output |
| `vt_vcf/` | vt discover VCF output |
| `freebayes_vcf/` | FreeBayes VCF output |
| `consensus_vcf/` | Intersected variants at each consensus stage |
| `annovar/` | ANNOVAR gene annotation output |
| `clinvar_results/` | ClinVar matches, split by clinical significance |

### Note on ClinVar terminology

The "conflicting" classification grep uses
`CLNSIG=Conflicting_interpretations_of_pathogenicity`, matching ClinVar's
pre-2024 terminology (consistent with a `clinvar_20230520.vcf`-style
release). Newer ClinVar releases use
`CLNSIG=Conflicting_classifications_of_pathogenicity` instead. Check which
term your ClinVar VCF actually uses with:
```bash
grep -o "CLNSIG=[^;]*" clinvar_results/<sample>.clnid_available.vcf | sort -u
```

---

## Shared limitations (both scripts)

- These are **singleton** pipelines — no trio-based filtering or
  inheritance logic.
- ClinVar matching assumes the reference/Bowtie2 index uses
  non-`chr`-prefixed contig names while the ClinVar VCF uses `chr`-prefixed
  names. Remove the `("chr")` prefix in the matching step if your reference
  and ClinVar VCF share the same naming convention.
- Consensus and ClinVar matching use exact `CHROM+POS+REF+ALT` string
  matching via `awk`, not a coordinate-aware tool like `bcftools isec`, so
  multi-allelic or differently-normalized representations of the same
  variant across callers won't be merged.
- All paths in each script's configuration block are environment-specific
  and must be updated before running.

## License

Add a license of your choice (e.g. MIT) before publishing if you intend
for others to reuse these pipelines.
