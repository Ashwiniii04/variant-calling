#!/usr/bin/env bash
# =========================================================
# CONVEX — Rare Disease Singleton Variant Calling Pipeline
# =========================================================
# Paired-end FASTQ -> QC/trim -> alignment -> multi-caller
# variant calling -> 4-tool consensus -> ClinVar annotation
#
# Required tools (must be callable from PATH unless an
# absolute path is given below): fastqc, fastp, bowtie2,
# samtools, bcftools, varscan, freebayes, vt
# =========================================================

set -uo pipefail
shopt -s nullglob

# ---------------------------------------------------------
# CONFIGURATION — edit these to match your local system
# ---------------------------------------------------------
REFERENCE="/home/soham/hg38/hg38.fa"               # reference FASTA (faidx-indexed)
BOWTIE2_INDEX="/home/soham/hg38/hg38"              # bowtie2 index basename
CLINVAR_VCF="/home/Data/clinvar.vcf"               # ClinVar VCF, same genome build as REFERENCE
FREEBAYES_BIN="/home/software/freebayes-1.3.10-linux-amd64-static"
VT_BIN="/home/soham/vt/vt"
INPUT_DIR="/home/soham/ashwini_new/Pipeline"       # holds <sample>_1.fastq / <sample>_2.fastq

THREADS_FASTQC=12
THREADS_FASTP=8
THREADS_FASTQC_TRIM=10
THREADS_BOWTIE2=20

# SRA accessions / sample names to process (space-separated for batches)
samples=(SRR24654777)

# ---------------------------------------------------------
# DEPENDENCY / INPUT CHECKS
# ---------------------------------------------------------
REQUIRED_TOOLS=(fastqc fastp bowtie2 samtools bcftools varscan)
for tool in "${REQUIRED_TOOLS[@]}"; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: required tool '$tool' not found in PATH."; exit 1; }
done
[[ -x "$FREEBAYES_BIN" ]] || echo "WARNING: freebayes binary not found/executable at $FREEBAYES_BIN"
[[ -x "$VT_BIN" ]] || echo "WARNING: vt binary not found/executable at $VT_BIN"
[[ -f "$REFERENCE" ]] || echo "WARNING: reference FASTA not found at $REFERENCE"
[[ -f "$CLINVAR_VCF" ]] || echo "WARNING: ClinVar VCF not found at $CLINVAR_VCF"

# ---------------------------------------------------------
# CREATE DIRECTORIES
# ---------------------------------------------------------
mkdir -p fastqc_raw fastqc_trim reads_trim sam bam sort_bam mpileup varscan \
  bcf bcftools_vcf freebayes_vcf vt_vcf consensus_vcf clinvar_results

echo "========================================================="
echo "CONVEX PIPELINE STARTING...."
echo "========================================================="

start_all=$SECONDS

for sample in "${samples[@]}"; do
  echo "===================================="
  echo "==== Processing sample: $sample ===="
  echo "===================================="
  tstart=$SECONDS

  r1="${INPUT_DIR}/${sample}_1.fastq"
  r2="${INPUT_DIR}/${sample}_2.fastq"

  if [[ ! -f "$r1" || ! -f "$r2" ]]; then
    echo "WARNING: input FASTQ missing for ${sample}. Expected files:"
    echo "  $r1"
    echo "  $r2"
    echo "Skipping $sample"
    continue
  fi

  # ===============================
  # 1) FastQC on raw reads
  # ===============================
  echo "-----------------------------------------"
  echo "[${sample}] Running FastQC (raw reads)..."
  echo "-----------------------------------------"
  fastqc "$r1" "$r2" -t "$THREADS_FASTQC" -o fastqc_raw || echo "FastQC (raw) failed for ${sample} (continuing)"

  # =========================================================
  # 2) fastp (paired-end trimming) + FastQC on trimmed reads
  # =========================================================
  echo "--------------------------------------------------------"
  echo "[${sample}] Running fastp..."
  echo "--------------------------------------------------------"
  trimdir="reads_trim"
  trimmed_r1="${trimdir}/${sample}_R1_trimmed.fastq.gz"
  trimmed_r2="${trimdir}/${sample}_R2_trimmed.fastq.gz"

  fastp --in1 "$r1" --in2 "$r2" --out1 "$trimmed_r1" --out2 "$trimmed_r2" --detect_adapter_for_pe \
    --thread "$THREADS_FASTP" -j "${trimdir}/${sample}_fastp_report.json" -h "${trimdir}/${sample}_fastp_report.html" || {
    echo "fastp failed for ${sample} - skipping to next sample"
    continue
  }

  if [[ ! -f "$trimmed_r1" || ! -f "$trimmed_r2" ]]; then
    echo "ERROR: trimmed files not found for $sample. Skipping."
    continue
  fi
  echo "[${sample}] trimmed files: ${trimmed_r1} , ${trimmed_r2}"

  echo "----------------------------------------------"
  echo "[${sample}] Running FastQC on trimmed reads..."
  echo "----------------------------------------------"
  fastqc "$trimmed_r1" "$trimmed_r2" -t "$THREADS_FASTQC_TRIM" -o fastqc_trim || echo "FastQC (trimmed) failed for ${sample} (continuing)"

  # ====================================================================
  # 3) Align with bowtie2, sort/index, pileup with samtools
  # ====================================================================
  echo "------------------------------------"
  echo "[${sample}] Aligning with bowtie2..."
  echo "------------------------------------"
  bowtie2 -x "$BOWTIE2_INDEX" -1 "$trimmed_r1" -2 "$trimmed_r2" \
    --rg-id "00${sample}" --rg "SM:${sample}" --rg "PL:ILLUMINA" \
    --threads "$THREADS_BOWTIE2" -t -S "sam/${sample}.sam" || { echo "bowtie2 failed for ${sample} - skipping"; continue; }

  echo "[${sample}] Converting SAM to BAM..."
  samtools view -bS "sam/${sample}.sam" -o "bam/${sample}.bam" || { echo "samtools view failed"; continue; }

  echo "[${sample}] Sorting and indexing BAM..."
  samtools sort "bam/${sample}.bam" -o "sort_bam/${sample}.sorted.bam" || { echo "samtools sort failed"; continue; }
  samtools index "sort_bam/${sample}.sorted.bam" || { echo "samtools index failed"; continue; }

  echo "[${sample}] Creating mpileup..."
  samtools mpileup -B -q 1 -f "$REFERENCE" "sort_bam/${sample}.sorted.bam" > "mpileup/${sample}.pileup" || { echo "mpileup failed"; continue; }

  # =============================
  # 4) VarScan (SNP & INDEL)
  # =============================
  echo "[${sample}] VarScan SNP call..."
  varscan mpileup2snp "mpileup/${sample}.pileup" \
    --min-coverage 8 --min-reads2 2 --min-var-freq 0.01 --min-freq-for-hom 0.75 \
    --strand-filter 1 --min-avg-qual 15 --p-value 0.05 --output-vcf 1 \
    > "varscan/${sample}.varscan.snp.vcf" || echo "VarScan SNP failed for $sample"

  echo "[${sample}] VarScan INDEL call..."
  varscan mpileup2indel "mpileup/${sample}.pileup" \
    --min-coverage 8 --min-reads2 2 --min-var-freq 0.01 --min-freq-for-hom 0.75 \
    --strand-filter 1 --min-avg-qual 15 --p-value 0.05 --output-vcf 1 \
    > "varscan/${sample}.varscan.indel.vcf" || echo "VarScan INDEL failed for $sample"

  # =============================
  # 5) bcftools
  # =============================
  echo "[${sample}] bcftools calling..."
  bcftools mpileup -Ou -f "$REFERENCE" "sort_bam/${sample}.sorted.bam" | \
    bcftools call -mv -Ob -o "bcf/${sample}.bcftools.bcf" || echo "bcftools mpileup/call failed"
  bcftools view "bcf/${sample}.bcftools.bcf" > "bcftools_vcf/${sample}.bcftools.vcf" || echo "bcftools view failed"

  # =============================
  # 6) FreeBayes
  # =============================
  echo "[${sample}] freebayes..."
  "$FREEBAYES_BIN" -f "$REFERENCE" "sort_bam/${sample}.sorted.bam" > "freebayes_vcf/${sample}.freebayes.vcf" || echo "freebayes failed"

  # =============================
  # 7) vt
  # =============================
  echo "[${sample}] vt discover..."
  "$VT_BIN" discover -b "sort_bam/${sample}.sorted.bam" -s "$sample" -r "$REFERENCE" \
    -o "vt_vcf/${sample}.vt.vcf" || echo "vt discover failed"

  # =============================
  # 8) Consensus calling
  # =============================
  # A variant is retained at each stage only if it matches on CHROM+POS+REF+ALT
  # in both the running consensus set and the next caller's output.
  echo "----------------- Consensus Calling -----------------"
  echo "Count of varscan SNVs:"; awk '!/^#/' "varscan/${sample}.varscan.snp.vcf" | wc -l
  echo "Count of varscan indels:"; awk '!/^#/' "varscan/${sample}.varscan.indel.vcf" | wc -l
  echo "Count of bcftools variants:"; awk '!/^#/' "bcftools_vcf/${sample}.bcftools.vcf" | wc -l
  echo "Count of freebayes variants:"; awk '!/^#/' "freebayes_vcf/${sample}.freebayes.vcf" | wc -l
  echo "Count of vt variants:"; awk '!/^#/' "vt_vcf/${sample}.vt.vcf" | wc -l

  echo "Freebayes + bcftools consensus..."
  awk 'NR == FNR {a[$1 $2 $4 $5]; next} $1 $2 $4 $5 in a' \
    "freebayes_vcf/${sample}.freebayes.vcf" "bcftools_vcf/${sample}.bcftools.vcf" \
    > "consensus_vcf/${sample}.freebayes_bcftools.vcf"
  echo "Count:"; awk '!/^#/' "consensus_vcf/${sample}.freebayes_bcftools.vcf" | wc -l

  echo "+ vt consensus..."
  awk 'NR == FNR {a[$1 $2 $4 $5]; next} $1 $2 $4 $5 in a' \
    "consensus_vcf/${sample}.freebayes_bcftools.vcf" "vt_vcf/${sample}.vt.vcf" \
    > "consensus_vcf/${sample}.freebayes_bcftools_vt.vcf"
  echo "Count:"; awk '!/^#/' "consensus_vcf/${sample}.freebayes_bcftools_vt.vcf" | wc -l

  echo "+ varscan SNP consensus..."
  awk 'NR == FNR {a[$1 $2 $4 $5]; next} $1 $2 $4 $5 in a' \
    "consensus_vcf/${sample}.freebayes_bcftools_vt.vcf" "varscan/${sample}.varscan.snp.vcf" \
    > "consensus_vcf/${sample}.freebayes_bcftools_vt_varsnp.vcf"
  echo "Count:"; awk '!/^#/' "consensus_vcf/${sample}.freebayes_bcftools_vt_varsnp.vcf" | wc -l

  echo "+ varscan INDEL consensus..."
  awk 'NR == FNR {a[$1 $2 $4 $5]; next} $1 $2 $4 $5 in a' \
    "consensus_vcf/${sample}.freebayes_bcftools_vt.vcf" "varscan/${sample}.varscan.indel.vcf" \
    > "consensus_vcf/${sample}.freebayes_bcftools_vt_varind.vcf"
  echo "Count:"; awk '!/^#/' "consensus_vcf/${sample}.freebayes_bcftools_vt_varind.vcf" | wc -l

  # =============================
  # 9) ClinVar matching & pathogenicity breakdown
  # =============================
  # NOTE: this assumes $REFERENCE/$BOWTIE2_INDEX contigs are NOT "chr"-prefixed
  # while $CLINVAR_VCF contigs ARE "chr"-prefixed. If your reference and ClinVar
  # VCF use the same chromosome naming convention, drop the ("chr") prefix below.
  echo "-----------------------------------------------------------------"
  echo "Matching consensus SNP variants against ClinVar..."
  awk 'NR == FNR {a[$1 $2 $4 $5]; next} (("chr")$1 $2 $4 $5 in a)' \
    "consensus_vcf/${sample}.freebayes_bcftools_vt_varsnp.vcf" "$CLINVAR_VCF" \
    > "clinvar_results/${sample}.clinvar_validated_variants.vcf"
  echo "Total validated ClinVar entries:"; wc -l "clinvar_results/${sample}.clinvar_validated_variants.vcf"

  echo "--------------------------------"
  echo "Downstream Pathogenicity Analysis"
  echo "--------------------------------"
  grep -w "CLNSIG" "clinvar_results/${sample}.clinvar_validated_variants.vcf" \
    > "clinvar_results/${sample}.clnid_available.vcf"
  echo "Total entries with CLNSIG available:"; wc -l "clinvar_results/${sample}.clnid_available.vcf"

  grep -w "CLNSIG=Pathogenic" "clinvar_results/${sample}.clnid_available.vcf" \
    > "clinvar_results/${sample}.pathogenic.vcf"
  echo "Pathogenic variants:"; wc -l "clinvar_results/${sample}.pathogenic.vcf"

  grep -w "CLNSIG=Likely_pathogenic" "clinvar_results/${sample}.clnid_available.vcf" \
    > "clinvar_results/${sample}.likely_pathogenic_variants.vcf"
  echo "Likely pathogenic variants:"; wc -l "clinvar_results/${sample}.likely_pathogenic_variants.vcf"

  grep -w "CLNSIG=Pathogenic/Likely_pathogenic" "clinvar_results/${sample}.clnid_available.vcf" \
    > "clinvar_results/${sample}.pathogenic_and_likely_pathogenic.vcf"
  echo "Pathogenic/Likely_pathogenic variants:"; wc -l "clinvar_results/${sample}.pathogenic_and_likely_pathogenic.vcf"

  grep -w "CLNSIG=Uncertain_significance" "clinvar_results/${sample}.clnid_available.vcf" \
    > "clinvar_results/${sample}.uncertain_significance.vcf"
  echo "Uncertain significance variants:"; wc -l "clinvar_results/${sample}.uncertain_significance.vcf"

  grep -w "CLNSIG=Conflicting_classifications_of_pathogenicity" "clinvar_results/${sample}.clnid_available.vcf" \
    > "clinvar_results/${sample}.conflicting_variants.vcf"
  echo "Conflicting classification variants:"; wc -l "clinvar_results/${sample}.conflicting_variants.vcf"

  echo "------------------------"
  echo "Removing sam/${sample}.sam"
  rm -f "sam/${sample}.sam"
  echo "------------------------"

  tend=$SECONDS
  took=$((tend - tstart))
  echo "===================================================="
  echo "[${sample}] Completed in $((took/60))m $((took%60))s"
  echo "===================================================="
done

total_end=$SECONDS
elapsed=$(( total_end - start_all ))
echo "All samples done. Total elapsed time: $((elapsed/60))m $((elapsed%60))s"
