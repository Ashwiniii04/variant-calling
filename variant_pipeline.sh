#!/usr/bin/env bash
# =========================================================
# Singleton Variant Calling + Annotation Pipeline
# =========================================================
# Paired-end FASTQ -> alignment -> dedup -> multi-caller
# variant calling -> consensus -> ANNOVAR annotation ->
# ClinVar pathogenicity cross-reference
#
# Usage:
#   ./variant_pipeline.sh <read1.fastq> <read2.fastq> <sample_name>
#
# Required on PATH (or pointed to via the config block below):
#   bowtie2, samtools, bcftools, varscan, java, perl,
#   freebayes, vt
# =========================================================

set -uo pipefail

# ---------------------------------------------------------
# CONFIGURATION — edit these to match your local system
# ---------------------------------------------------------
REFERENCE="/home/ngs/Data/hg38/hg38.fa"          # reference FASTA (faidx-indexed)
BOWTIE2_INDEX="/home/ngs/Data/hg38/hg38"         # bowtie2 index basename
PICARD_JAR="/home/NGS/ujjwal/picard/picard.jar"
VT_BIN="/home/NGS/tools/vt/vt"
FREEBAYES_BIN="freebayes"                        # use an absolute path here if not on PATH
ANNOVAR_DIR="/home/NGS/tools/annovar"            # contains convert2annovar.pl, annotate_variation.pl, humandb/
CLINVAR_VCF="/home/NGS/tools/clinvar_20230520.vcf"
THREADS=8

# ---------------------------------------------------------
# ARGUMENTS
# ---------------------------------------------------------
if [[ $# -ne 3 ]]; then
  echo "Usage: $0 <read1.fastq> <read2.fastq> <sample_name>"
  exit 1
fi
read1="$1"
read2="$2"
SAMPLE="$3"

if [[ ! -f "$read1" || ! -f "$read2" ]]; then
  echo "ERROR: input FASTQ(s) not found:"
  echo "  $read1"
  echo "  $read2"
  exit 1
fi

# ---------------------------------------------------------
# DEPENDENCY / INPUT CHECKS
# ---------------------------------------------------------
REQUIRED_TOOLS=(bowtie2 samtools bcftools varscan java perl)
for tool in "${REQUIRED_TOOLS[@]}"; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: required tool '$tool' not found in PATH."; exit 1; }
done
command -v "$FREEBAYES_BIN" >/dev/null 2>&1 || [[ -x "$FREEBAYES_BIN" ]] || echo "WARNING: freebayes not found at '$FREEBAYES_BIN'"
[[ -x "$VT_BIN" ]] || echo "WARNING: vt binary not found/executable at $VT_BIN"
[[ -f "$REFERENCE" ]] || echo "WARNING: reference FASTA not found at $REFERENCE"
[[ -f "$PICARD_JAR" ]] || echo "WARNING: Picard jar not found at $PICARD_JAR"
[[ -f "$CLINVAR_VCF" ]] || echo "WARNING: ClinVar VCF not found at $CLINVAR_VCF"
[[ -d "$ANNOVAR_DIR" ]] || echo "WARNING: ANNOVAR directory not found at $ANNOVAR_DIR"

# ---------------------------------------------------------
# DIRECTORIES — all outputs go in named subdirectories
# instead of relying on `cd` and relative paths
# ---------------------------------------------------------
mkdir -p sam bam sort_bam dedup_bam mpileup varscan bcf bcftools_vcf \
  freebayes_vcf vt_vcf consensus_vcf annovar clinvar_results

start=$SECONDS
echo "===================================="
echo "Processing sample: $SAMPLE"
echo "===================================="

# =========================================================
# 1) Alignment
# =========================================================
echo "Aligning with bowtie2..."
bowtie2 -x "$BOWTIE2_INDEX" -1 "$read1" -2 "$read2" \
  --rg-id "$SAMPLE" --rg "SM:${SAMPLE}" --rg "PL:ILLUMINA" \
  --threads "$THREADS" -S "sam/${SAMPLE}.sam" || { echo "bowtie2 failed"; exit 1; }
echo "bowtie2 completed"

echo "Converting SAM to BAM..."
samtools view -bS "sam/${SAMPLE}.sam" -o "bam/${SAMPLE}.bam" || { echo "samtools view failed"; exit 1; }
echo "bam file created"

echo "Sorting and indexing BAM..."
samtools sort "bam/${SAMPLE}.bam" -o "sort_bam/${SAMPLE}.sorted.bam" || { echo "samtools sort failed"; exit 1; }
samtools index "sort_bam/${SAMPLE}.sorted.bam" || { echo "samtools index failed"; exit 1; }
echo "samtools sort/index done"

# =========================================================
# 2) Mark duplicates (Picard)
# =========================================================
# FIX: the original script ran Picard but then kept using the
# pre-dedup sorted BAM for every downstream step, so MarkDuplicates
# had no effect. The deduplicated BAM is now what gets used below.
echo "Marking duplicates with Picard..."
java -jar "$PICARD_JAR" MarkDuplicates \
  I="sort_bam/${SAMPLE}.sorted.bam" \
  O="dedup_bam/${SAMPLE}.dedup.bam" \
  M="dedup_bam/${SAMPLE}.dedup_metrics.txt" || { echo "Picard MarkDuplicates failed"; exit 1; }
samtools index "dedup_bam/${SAMPLE}.dedup.bam" || { echo "samtools index (dedup) failed"; exit 1; }
echo "Picard tools completed"

BAM="dedup_bam/${SAMPLE}.dedup.bam"

# =========================================================
# 3) samtools mpileup (text format, required by VarScan)
# =========================================================
# FIX: the original piped bcftools' mpileup output (BCF-ish) straight
# into VarScan, which expects the plain-text samtools mpileup format.
echo "Creating mpileup for VarScan..."
samtools mpileup -B -f "$REFERENCE" "$BAM" > "mpileup/${SAMPLE}.pileup" || { echo "mpileup failed"; exit 1; }

# =========================================================
# 4) VarScan (SNP & INDEL)
# =========================================================
echo "Calling variants using VarScan..."
varscan mpileup2snp "mpileup/${SAMPLE}.pileup" --output-vcf 1 > "varscan/${SAMPLE}.varscan.snp.vcf" || echo "VarScan SNP failed"
varscan mpileup2indel "mpileup/${SAMPLE}.pileup" --output-vcf 1 > "varscan/${SAMPLE}.varscan.indel.vcf" || echo "VarScan INDEL failed"
echo "VarScan completed"

# =========================================================
# 5) bcftools
# =========================================================
echo "Calling variants using bcftools..."
bcftools mpileup -Ou -f "$REFERENCE" "$BAM" | \
  bcftools call -mv -Ob -o "bcf/${SAMPLE}.bcftools.bcf" || echo "bcftools mpileup/call failed"
bcftools view "bcf/${SAMPLE}.bcftools.bcf" > "bcftools_vcf/${SAMPLE}.bcftools.vcf" || echo "bcftools view failed"
echo "bcftools completed"

# =========================================================
# 6) vt
# =========================================================
# FIX: the original disabled this step with the note "vt not reading
# mpileup data" — but vt discover reads the BAM directly, it was never
# supposed to take mpileup input. Re-enabled with its correct invocation.
echo "Calling variants using vt..."
"$VT_BIN" discover -b "$BAM" -s "$SAMPLE" -r "$REFERENCE" -o "vt_vcf/${SAMPLE}.vt.vcf" || echo "vt discover failed"
echo "vt completed"

# =========================================================
# 7) FreeBayes
# =========================================================
echo "Calling variants using FreeBayes..."
"$FREEBAYES_BIN" -f "$REFERENCE" "$BAM" > "freebayes_vcf/${SAMPLE}.freebayes.vcf" || echo "FreeBayes failed"
echo "FreeBayes completed"

# =========================================================
# 8) Consensus calling
# =========================================================
# FIX: the original matched only on CHROM+POS+ALT ($1,$2,$5), dropping
# REF ($4) from the key — two different substitutions at the same
# position with the same ALT could collide. REF is included below.
echo "Consensus calling..."
echo "Count of varscan SNVs:";   awk '!/^#/' "varscan/${SAMPLE}.varscan.snp.vcf"   | wc -l
echo "Count of varscan indels:"; awk '!/^#/' "varscan/${SAMPLE}.varscan.indel.vcf" | wc -l
echo "Count of bcftools variants:"; awk '!/^#/' "bcftools_vcf/${SAMPLE}.bcftools.vcf" | wc -l
echo "Count of vt variants:"; awk '!/^#/' "vt_vcf/${SAMPLE}.vt.vcf" | wc -l
echo "Count of freebayes variants:"; awk '!/^#/' "freebayes_vcf/${SAMPLE}.freebayes.vcf" | wc -l

echo "Comparing VarScan SNPs, bcftools, vt, and FreeBayes..."
awk 'NR == FNR {a[$1 $2 $4 $5]; next} $1 $2 $4 $5 in a' \
  "varscan/${SAMPLE}.varscan.snp.vcf" "bcftools_vcf/${SAMPLE}.bcftools.vcf" \
  > "consensus_vcf/${SAMPLE}.var_bcf.vcf"
awk 'NR == FNR {a[$1 $2 $4 $5]; next} $1 $2 $4 $5 in a' \
  "consensus_vcf/${SAMPLE}.var_bcf.vcf" "vt_vcf/${SAMPLE}.vt.vcf" \
  > "consensus_vcf/${SAMPLE}.var_bcf_vt.vcf"
awk 'NR == FNR {a[$1 $2 $4 $5]; next} $1 $2 $4 $5 in a' \
  "consensus_vcf/${SAMPLE}.var_bcf_vt.vcf" "freebayes_vcf/${SAMPLE}.freebayes.vcf" \
  > "consensus_vcf/${SAMPLE}.final_consensus_variants.vcf"

echo "Final number of consensus variants:"
awk '!/^#/' "consensus_vcf/${SAMPLE}.final_consensus_variants.vcf" | wc -l

# =========================================================
# 9) Variant annotation (ANNOVAR)
# =========================================================
echo "Running ANNOVAR annotation..."
perl "${ANNOVAR_DIR}/convert2annovar.pl" -format vcf4 \
  "consensus_vcf/${SAMPLE}.final_consensus_variants.vcf" > "annovar/${SAMPLE}.avinput" || echo "convert2annovar.pl failed"
perl "${ANNOVAR_DIR}/annotate_variation.pl" -geneanno -buildver hg38 \
  "annovar/${SAMPLE}.avinput" "${ANNOVAR_DIR}/humandb/" \
  --outfile "annovar/${SAMPLE}" || echo "annotate_variation.pl failed"
echo "Variant annotation completed"

# =========================================================
# 10) ClinVar matching & pathogenicity breakdown
# =========================================================
# NOTE: this assumes $REFERENCE/$BOWTIE2_INDEX contigs are NOT "chr"-prefixed
# while $CLINVAR_VCF contigs ARE "chr"-prefixed. Adjust if your naming differs.
echo "Finding ClinVar entries matching the consensus variants..."
awk 'NR == FNR {a[$1,$2,$4,$5]; next} (("chr"$1,$2,$4,$5) in a)' \
  "consensus_vcf/${SAMPLE}.final_consensus_variants.vcf" "$CLINVAR_VCF" \
  > "clinvar_results/${SAMPLE}.validated_clinvar_variants.vcf"
echo "Total validated ClinVar entries:"
awk '!/^#/' "clinvar_results/${SAMPLE}.validated_clinvar_variants.vcf" | wc -l

echo "Downstream pathogenicity analysis..."
grep -w "CLNSIG" "clinvar_results/${SAMPLE}.validated_clinvar_variants.vcf" \
  > "clinvar_results/${SAMPLE}.clnid_available.vcf"

# FIX: this line was commented out in the original, so the file it
# writes (read by the next block) never existed.
grep -w "CLNSIG=Pathogenic" "clinvar_results/${SAMPLE}.clnid_available.vcf" \
  > "clinvar_results/${SAMPLE}.pathogenic_variants.vcf"
echo "Number of pathogenic variants:"
awk '!/^#/' "clinvar_results/${SAMPLE}.pathogenic_variants.vcf" | wc -l

grep -w "CLNSIG=Likely_pathogenic" "clinvar_results/${SAMPLE}.clnid_available.vcf" \
  > "clinvar_results/${SAMPLE}.likely_pathogenic_variants.vcf"
echo "Number of likely pathogenic variants:"
awk '!/^#/' "clinvar_results/${SAMPLE}.likely_pathogenic_variants.vcf" | wc -l

grep -w "CLNSIG=Pathogenic/Likely_pathogenic" "clinvar_results/${SAMPLE}.clnid_available.vcf" \
  > "clinvar_results/${SAMPLE}.pathogenic_and_likely_pathogenic.vcf"
echo "Number of pathogenic/likely_pathogenic variants:"
awk '!/^#/' "clinvar_results/${SAMPLE}.pathogenic_and_likely_pathogenic.vcf" | wc -l

grep -w "CLNSIG=Uncertain_significance" "clinvar_results/${SAMPLE}.clnid_available.vcf" \
  > "clinvar_results/${SAMPLE}.uncertain_significance_variants.vcf"
echo "Number of variants of uncertain significance:"
awk '!/^#/' "clinvar_results/${SAMPLE}.uncertain_significance_variants.vcf" | wc -l

# NOTE: the tag below ("Conflicting_interpretations_of_pathogenicity") matches
# ClinVar's pre-2024 terminology, consistent with clinvar_20230520.vcf. Newer
# ClinVar releases use "Conflicting_classifications_of_pathogenicity" instead —
# check which term your ClinVar VCF actually uses with:
#   grep -o "CLNSIG=[^;]*" clinvar_results/${SAMPLE}.clnid_available.vcf | sort -u
grep -w "CLNSIG=Conflicting_interpretations_of_pathogenicity" "clinvar_results/${SAMPLE}.clnid_available.vcf" \
  > "clinvar_results/${SAMPLE}.conflicting_variants.vcf"
echo "Number of variants with conflicting pathogenicity classifications:"
awk '!/^#/' "clinvar_results/${SAMPLE}.conflicting_variants.vcf" | wc -l

echo "Congratulations! The pipeline ran successfully."
echo "Total number of validated ClinVar entries corresponding to your variant list:"
awk '!/^#/' "clinvar_results/${SAMPLE}.validated_clinvar_variants.vcf" | wc -l

end=$SECONDS
elapsed=$((end - start))
echo "Finished. Time taken: $((elapsed/60))m $((elapsed%60))s"
