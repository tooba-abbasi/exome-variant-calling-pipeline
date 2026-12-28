#!/usr/bin/env bash
set -Eeuo pipefail

# =========================
# CONFIG
# =========================
THREADS="${THREADS:-12}"

RAW_DIR="${RAW_DIR:-00_raw_fastq}"
FASTQC_DIR="${FASTQC_DIR:-01_qc_fastqc}"
TRIM_DIR="${TRIM_DIR:-02_trimmed}"
ALIGN_DIR="${ALIGN_DIR:-03_align}"
MD_DIR="${MD_DIR:-04_md_markdup}"
BQSR_DIR="${BQSR_DIR:-05_bqsr}"
VAR_DIR="${VAR_DIR:-06_variants}"
REF_DIR="${REF_DIR:-ref}"
RES_DIR="${RES_DIR:-resources}"
LOG_DIR="${LOG_DIR:-logs}"
TMP_DIR="${TMP_DIR:-tmp}"

REF_FASTA="${REF_FASTA:-${REF_DIR}/Homo_sapiens_assembly38.fasta}"
LIMIT="${LIMIT:-0}"   # 0 = no limit

# =========================
# Helpers
# =========================
ts() { date +"%Y-%m-%d %H:%M:%S"; }

log_master() {
  mkdir -p "$LOG_DIR"
  echo "[$(ts)] $*" | tee -a "${LOG_DIR}/pipeline.master.log" >&2
}

die() {
  log_master "FATAL: $*"
  exit 1
}

need_cmd() {
  command -v "$1" >/dev/null 2>&1 || die "Missing required tool: $1"
}

ensure_dirs() {
  mkdir -p \
    "$RAW_DIR" "$FASTQC_DIR" "$TRIM_DIR" "$ALIGN_DIR" "$MD_DIR" "$BQSR_DIR" "$VAR_DIR" \
    "$REF_DIR" "$RES_DIR" "$LOG_DIR" "$TMP_DIR" \
    "${RAW_DIR}/split/R1" "${RAW_DIR}/split/R2"
}

# append-only logging command runner
run_step() {
  # run_step <logfile> <command...>
  local logfile="$1"; shift
  {
    echo "[$(ts)] CMD: $*"
    "$@"
    echo "[$(ts)] OK"
  } >>"$logfile" 2>&1
}

run_step_pipe() {
  # run_step_pipe <logfile> "<pipeline string>"
  local logfile="$1"; shift
  {
    echo "[$(ts)] CMD: $*"
    bash -lc "$*"
    echo "[$(ts)] OK"
  } >>"$logfile" 2>&1
}

# =========================
# get_ref_seq.sh (idempotent)
# =========================
write_get_ref_script() {
  cat > get_ref_seq.sh <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

BASE="https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0"
FA="Homo_sapiens_assembly38.fasta"

mkdir -p ref resources

fetch() {
  local url="$1"
  local outdir="$2"
  local fname
  fname="$(basename "$url")"
  local outfile="${outdir}/${fname}"

  if [[ -f "$outfile" && -s "$outfile" ]]; then
    echo "  ✓ already present: $outfile"
    return 0
  fi

  if wget -q --spider "$url"; then
    echo "  ↓ downloading: $outfile"
    wget -P "$outdir" -c "$url"
    return 0
  else
    echo "  ✗ not found remotely: $url"
    return 1
  fi
}

echo "[ref] Download reference"
fetch "${BASE}/${FA}" "ref"
fetch "${BASE}/${FA}.fai" "ref"
fetch "${BASE}/Homo_sapiens_assembly38.dict" "ref"

echo "[resources] Known-sites for BQSR"
echo "• dbSNP (trying alternatives)..."
(
  fetch "${BASE}/dbsnp_146.hg38.vcf.gz" "resources" && fetch "${BASE}/dbsnp_146.hg38.vcf.gz.tbi" "resources"
) || (
  fetch "${BASE}/Homo_sapiens_assembly38.dbsnp138.vcf.gz" "resources" && fetch "${BASE}/Homo_sapiens_assembly38.dbsnp138.vcf.gz.tbi" "resources"
) || (
  fetch "${BASE}/Homo_sapiens_assembly38.dbsnp138.vcf" "resources" && fetch "${BASE}/Homo_sapiens_assembly38.dbsnp138.vcf.idx" "resources"
) || {
  echo "❌ ERROR: Could not find a dbSNP known-sites file in this bucket path." >&2
  exit 1
}

echo "• Indels + high-confidence SNPs..."
fetch "${BASE}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" "resources" && fetch "${BASE}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi" "resources" || true
fetch "${BASE}/1000G_phase1.snps.high_confidence.hg38.vcf.gz" "resources" && fetch "${BASE}/1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi" "resources" || true
fetch "${BASE}/Homo_sapiens_assembly38.known_indels.vcf.gz" "resources" && fetch "${BASE}/Homo_sapiens_assembly38.known_indels.vcf.gz.tbi" "resources" || true

echo "[resources] OPTIONAL: VQSR truth/training sets"
fetch "${BASE}/hapmap_3.3.hg38.vcf.gz" "resources" && fetch "${BASE}/hapmap_3.3.hg38.vcf.gz.tbi" "resources" || true
fetch "${BASE}/1000G_omni2.5.hg38.vcf.gz" "resources" && fetch "${BASE}/1000G_omni2.5.hg38.vcf.gz.tbi" "resources" || true

echo "Done ✅"
EOF
  chmod +x get_ref_seq.sh
}

# =========================
# Reference indexing (idempotent)
# =========================
index_reference_if_needed() {
  log_master "Index reference if needed..."

  [[ -s "$REF_FASTA" ]] || die "Reference FASTA not found: $REF_FASTA"

  [[ -s "${REF_FASTA}.fai" ]] || samtools faidx "$REF_FASTA"
  [[ -s "${REF_FASTA}.bwt" ]] || bwa index "$REF_FASTA"
}

# =========================
# Detect layout per sample
# =========================
# Returns: "SE <file>" OR "PE <r1> <r2>" OR "PE_INTERLEAVED <file>"
detect_layout() {
  local sample="$1"

  local r1a="${RAW_DIR}/${sample}_R1.fastq.gz"
  local r2a="${RAW_DIR}/${sample}_R2.fastq.gz"
  local r1b="${RAW_DIR}/${sample}_1.fastq.gz"
  local r2b="${RAW_DIR}/${sample}_2.fastq.gz"

  if [[ -f "$r1a" && -f "$r2a" ]]; then
    echo -e "PE\t${r1a}\t${r2a}"
    return 0
  fi
  if [[ -f "$r1b" && -f "$r2b" ]]; then
    echo -e "PE\t${r1b}\t${r2b}"
    return 0
  fi

  local se="${RAW_DIR}/${sample}.fastq.gz"
  [[ -f "$se" ]] || return 1

  # detect interleaving by counting /1 and /2 (or 1:N / 2:N) in many headers
  local hdr c1 c2
  hdr="$(zcat "$se" 2>/dev/null | head -n 4000 | awk 'NR%4==1{print}' || true)"
  c1="$(echo "$hdr" | grep -E '(/1(\s|$)| 1:N:)' -c || true)"
  c2="$(echo "$hdr" | grep -E '(/2(\s|$)| 2:N:)' -c || true)"

  if [[ "${c1:-0}" -ge 5 && "${c2:-0}" -ge 5 ]]; then
    echo -e "PE_INTERLEAVED\t${se}\t."
  else
    echo -e "SE\t${se}\t."
  fi
}

# =========================
# Deinterleave interleaved PE using seqtk
# =========================
deinterleave_if_needed() {
  local sample="$1"
  local infile="$2"

  local split_r1="${RAW_DIR}/split/R1/${sample}_R1.fastq.gz"
  local split_r2="${RAW_DIR}/split/R2/${sample}_R2.fastq.gz"

  if [[ -s "$split_r1" && -s "$split_r2" ]]; then
    echo -e "${split_r1}\t${split_r2}"
    return 0
  fi

  need_cmd seqtk
  log_master "Deinterleaving with seqtk for sample=$sample"

  seqtk seq -1 "$infile" | gzip -c > "$split_r1"
  seqtk seq -2 "$infile" | gzip -c > "$split_r2"

  [[ -s "$split_r1" && -s "$split_r2" ]] || return 1
  echo -e "${split_r1}\t${split_r2}"
}

# =========================
# Per-sample end-to-end pipeline
# =========================
process_sample() {
  local sample="$1"
  local sdir="${LOG_DIR}/${sample}"
  mkdir -p "$sdir"

  local L_MAIN="${sdir}/00_main.log"
  local L_FASTQC="${sdir}/01_fastqc.log"
  local L_FASTP="${sdir}/02_fastp.log"
  local L_ALIGN="${sdir}/03_align.log"
  local L_MD="${sdir}/04_markdup.log"
  local L_BQSR="${sdir}/05_bqsr.log"
  local L_VAR="${sdir}/06_variants.log"

  # resume: if DONE.ok exists, skip
  if [[ -f "${sdir}/DONE.ok" ]]; then
    echo "[$(ts)] SKIP sample=$sample (DONE.ok exists)" >>"$L_MAIN"
    return 0
  fi

  echo "[$(ts)] START sample=$sample" >>"$L_MAIN"

  local layout r1 r2
  IFS=$'\t' read -r layout r1 r2 < <(detect_layout "$sample") || {
    echo "[$(ts)] ERROR: Could not detect layout for $sample" >>"$L_MAIN"
    return 1
  }
  echo "[$(ts)] layout=$layout r1=$r1 r2=$r2" >>"$L_MAIN"

  if [[ "$layout" == "PE_INTERLEAVED" ]]; then
    local pair
    pair="$(deinterleave_if_needed "$sample" "$r1")" || {
      echo "[$(ts)] ERROR: Deinterleave failed for $sample" >>"$L_MAIN"
      return 1
    }
    r1="$(echo "$pair" | cut -f1)"
    r2="$(echo "$pair" | cut -f2)"
    layout="PE"
    echo "[$(ts)] deinterleaved -> r1=$r1 r2=$r2" >>"$L_MAIN"
  fi

  # ---------- FastQC (raw) ----------
  if [[ "$layout" == "SE" ]]; then
    run_step "$L_FASTQC" fastqc -t "$THREADS" "$r1" -o "$FASTQC_DIR" --extract
  else
    run_step "$L_FASTQC" fastqc -t "$THREADS" "$r1" "$r2" -o "$FASTQC_DIR" --extract
  fi

  # ---------- fastp ----------
  local trim_r1 trim_r2
  if [[ "$layout" == "SE" ]]; then
    trim_r1="${TRIM_DIR}/${sample}.trim.fastq.gz"
    if [[ ! -s "$trim_r1" ]]; then
      run_step "$L_FASTP" fastp \
        -i "$r1" -o "$trim_r1" \
        -h "${TRIM_DIR}/${sample}.fastp.html" \
        -j "${TRIM_DIR}/${sample}.fastp.json" \
        -w "$THREADS"
    fi
    [[ -s "$trim_r1" ]] || return 1
    trim_r2="."
  else
    trim_r1="${TRIM_DIR}/${sample}_R1.trim.fastq.gz"
    trim_r2="${TRIM_DIR}/${sample}_R2.trim.fastq.gz"
    if [[ ! -s "$trim_r1" || ! -s "$trim_r2" ]]; then
      run_step "$L_FASTP" fastp \
        -i "$r1" -I "$r2" \
        -o "$trim_r1" -O "$trim_r2" \
        -h "${TRIM_DIR}/${sample}.fastp.html" \
        -j "${TRIM_DIR}/${sample}.fastp.json" \
        -w "$THREADS"
    fi
    [[ -s "$trim_r1" && -s "$trim_r2" ]] || return 1
  fi

  # ---------- Align + sort ----------
  local sorted_bam="${ALIGN_DIR}/${sample}.sorted.bam"
  if [[ ! -s "$sorted_bam" ]]; then
    if [[ "$layout" == "SE" ]]; then
      run_step_pipe "$L_ALIGN" \
        "bwa mem -t ${THREADS} -R '@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA' '${REF_FASTA}' '${trim_r1}' | samtools sort -@ ${THREADS} -o '${sorted_bam}'"
    else
      run_step_pipe "$L_ALIGN" \
        "bwa mem -t ${THREADS} -R '@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA' '${REF_FASTA}' '${trim_r1}' '${trim_r2}' | samtools sort -@ ${THREADS} -o '${sorted_bam}'"
    fi
    run_step "$L_ALIGN" samtools index "$sorted_bam"
  fi
  [[ -s "$sorted_bam" ]] || return 1

  # ---------- MarkDuplicates ----------
  local md_bam="${MD_DIR}/${sample}.md.bam"
  if [[ ! -s "$md_bam" ]]; then
    run_step "$L_MD" gatk MarkDuplicates \
      -I "$sorted_bam" \
      -O "$md_bam" \
      -M "${MD_DIR}/${sample}.metrics.txt" \
      --CREATE_INDEX true
  fi
  [[ -s "$md_bam" ]] || return 1

  # ---------- Known-sites ----------
  local DBSNP=""
  if [[ -s "${RES_DIR}/Homo_sapiens_assembly38.dbsnp138.vcf" ]]; then
    DBSNP="${RES_DIR}/Homo_sapiens_assembly38.dbsnp138.vcf"
  elif [[ -s "${RES_DIR}/dbsnp_146.hg38.vcf.gz" ]]; then
    DBSNP="${RES_DIR}/dbsnp_146.hg38.vcf.gz"
  else
    echo "No dbSNP file found in ${RES_DIR}" >>"$L_BQSR"
    return 1
  fi

  local MILLS="${RES_DIR}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
  local HC="${RES_DIR}/1000G_phase1.snps.high_confidence.hg38.vcf.gz"
  [[ -s "$MILLS" && -s "$HC" ]] || return 1

  # ---------- BQSR ----------
  local recal_table="${BQSR_DIR}/${sample}.recal.table"
  local recal_bam="${BQSR_DIR}/${sample}.recal.bam"

  if [[ ! -s "$recal_bam" ]]; then
    run_step "$L_BQSR" gatk BaseRecalibrator \
      -R "$REF_FASTA" -I "$md_bam" \
      --known-sites "$DBSNP" \
      --known-sites "$MILLS" \
      --known-sites "$HC" \
      -O "$recal_table"

    run_step "$L_BQSR" gatk ApplyBQSR \
      -R "$REF_FASTA" -I "$md_bam" \
      --bqsr-recal-file "$recal_table" \
      -O "$recal_bam"

    run_step "$L_BQSR" samtools index "$recal_bam"
  fi
  [[ -s "$recal_bam" ]] || return 1

  # ---------- Variants ----------
  local gvcf="${VAR_DIR}/${sample}.g.vcf.gz"
  local vcf="${VAR_DIR}/${sample}.vcf.gz"

  if [[ ! -s "$gvcf" ]]; then
    run_step "$L_VAR" gatk HaplotypeCaller \
      -R "$REF_FASTA" -I "$recal_bam" \
      -O "$gvcf" -ERC GVCF
  fi
  [[ -s "$gvcf" ]] || return 1

  if [[ ! -s "$vcf" ]]; then
    run_step "$L_VAR" gatk GenotypeGVCFs \
      -R "$REF_FASTA" -V "$gvcf" -O "$vcf"
    run_step "$L_VAR" gatk IndexFeatureFile -I "$vcf"
  fi
  [[ -s "$vcf" ]] || return 1

  local snps="${VAR_DIR}/${sample}.snps.vcf.gz"
  local indels="${VAR_DIR}/${sample}.indels.vcf.gz"
  local snps_f="${VAR_DIR}/${sample}.snps.filtered.vcf.gz"
  local indels_f="${VAR_DIR}/${sample}.indels.filtered.vcf.gz"
  local snps_pass="${VAR_DIR}/${sample}.snps.PASS.vcf.gz"
  local indels_pass="${VAR_DIR}/${sample}.indels.PASS.vcf.gz"

  run_step "$L_VAR" gatk SelectVariants -R "$REF_FASTA" -V "$vcf" --select-type-to-include SNP   -O "$snps"
  run_step "$L_VAR" gatk SelectVariants -R "$REF_FASTA" -V "$vcf" --select-type-to-include INDEL -O "$indels"

  run_step "$L_VAR" gatk VariantFiltration \
    -R "$REF_FASTA" -V "$snps" \
    --filter-name "SNP_FAIL" \
    --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || SOR > 3.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0" \
    -O "$snps_f"

  run_step "$L_VAR" gatk VariantFiltration \
    -R "$REF_FASTA" -V "$indels" \
    --filter-name "INDEL_FAIL" \
    --filter-expression "QD < 2.0 || FS > 200.0 || SOR > 10.0 || ReadPosRankSum < -20.0" \
    -O "$indels_f"

  run_step "$L_VAR" gatk SelectVariants -R "$REF_FASTA" -V "$snps_f"   --exclude-filtered -O "$snps_pass"
  run_step "$L_VAR" gatk SelectVariants -R "$REF_FASTA" -V "$indels_f" --exclude-filtered -O "$indels_pass"

  [[ -s "$snps_pass" && -s "$indels_pass" ]] || return 1

  echo "[$(ts)] DONE sample=$sample" >>"$L_MAIN"
  touch "${sdir}/DONE.ok"
  return 0
}

# =========================
# Collect samples
# =========================
collect_samples() {
  local tmpfile
  tmpfile="$(mktemp)"
  shopt -s nullglob

  for f in "${RAW_DIR}"/*_R1.fastq.gz; do
    basename "$f" "_R1.fastq.gz" >> "$tmpfile"
  done
  for f in "${RAW_DIR}"/*_1.fastq.gz; do
    basename "$f" "_1.fastq.gz" >> "$tmpfile"
  done
  for f in "${RAW_DIR}"/*.fastq.gz; do
    local b
    b="$(basename "$f" ".fastq.gz")"
    [[ "$b" =~ _R[12]$ ]] && continue
    [[ "$b" =~ _[12]$ ]] && continue
    echo "$b" >> "$tmpfile"
  done

  sort -u "$tmpfile"
  rm -f "$tmpfile"
}

# =========================
# MAIN
# =========================
main() {
  ensure_dirs

  need_cmd fastqc
  need_cmd fastp
  need_cmd bwa
  need_cmd samtools
  need_cmd gatk
  need_cmd wget
  need_cmd zcat
  need_cmd seqtk
  need_cmd gzip

  log_master "Pipeline start"
  log_master "Project root: $(pwd)"

  write_get_ref_script
  log_master "Running get_ref_seq.sh..."
  ./get_ref_seq.sh | tee -a "${LOG_DIR}/get_ref_seq.log" >/dev/null

  index_reference_if_needed

  log_master "Collecting samples from $(pwd)/${RAW_DIR}..."
  mapfile -t samples < <(collect_samples)
  log_master "Found ${#samples[@]} sample(s)."

  local count=0
  for s in "${samples[@]}"; do
    count=$((count+1))
    if [[ "$LIMIT" -gt 0 && "$count" -gt "$LIMIT" ]]; then
      log_master "LIMIT reached ($LIMIT). Stopping."
      break
    fi

    log_master "==== [$count/${#samples[@]}] START sample=$s ===="
    if process_sample "$s"; then
      log_master "SUCCESS sample=$s"
    else
      log_master "FAILED sample=$s (see logs/${s}/)"
    fi
    log_master "==== [$count/${#samples[@]}] END sample=$s ===="
  done

  log_master "Pipeline finished"
}

main "$@"

