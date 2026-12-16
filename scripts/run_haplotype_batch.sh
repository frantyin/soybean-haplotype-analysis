#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage: run_haplotype_batch.sh --gene-list FILE --vcf FILE --assembly NAME --output DIR [options]

Required:
  --gene-list FILE          Gene manifest CSV (1-based inclusive coordinates)
  --vcf FILE                bgzip-compressed, indexed soybean VCF
  --assembly NAME           Assembly identifier, e.g. Wm82.a2.v1
  --output DIR              Batch output directory

Options:
  --beagle FILE             BEAGLE jar used when genotypes are unphased
  --gff3 FILE               Optional matching gene annotation
  --gff3-assembly NAME      Assembly identifier for --gff3
  --population-map FILE     Optional tab-separated sample_id/population map
  --maf FLOAT               Fixed MAF cutoff (default: 0.01)
  --max-site-missing FLOAT  Maximum site missing fraction (default: 0.10)
  --hap-flank-bp INT        Default gene haplotype flank (default: 2000)
  --threads INT             Threads per gene (default: 4)
  --jobs INT                Concurrent genes (default: 1)
  --resume                  Reuse verified stages with matching fingerprints
  --force                   Replace an existing gene result
  --dry-run                 Validate inputs and print planned gene intervals
  --help                    Show this help
EOF
}

if [[ ${1:-} == "--help" || ${1:-} == "-h" ]]; then
  usage
  exit 0
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
GENE_LIST=""
VCF=""
ASSEMBLY=""
OUTPUT=""
BEAGLE=""
GFF3=""
GFF3_ASSEMBLY=""
POPULATION_MAP=""
MAF="0.01"
MAX_SITE_MISSING="0.10"
HAP_FLANK_BP="2000"
THREADS="4"
JOBS="1"
RESUME=false
FORCE=false
DRY_RUN=false

require_value() {
  if [[ $# -lt 2 || -z ${2:-} ]]; then
    echo "Missing value for $1" >&2
    exit 2
  fi
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --gene-list) require_value "$@"; GENE_LIST=$2; shift 2 ;;
    --vcf) require_value "$@"; VCF=$2; shift 2 ;;
    --assembly) require_value "$@"; ASSEMBLY=$2; shift 2 ;;
    --output) require_value "$@"; OUTPUT=$2; shift 2 ;;
    --beagle) require_value "$@"; BEAGLE=$2; shift 2 ;;
    --gff3) require_value "$@"; GFF3=$2; shift 2 ;;
    --gff3-assembly) require_value "$@"; GFF3_ASSEMBLY=$2; shift 2 ;;
    --population-map) require_value "$@"; POPULATION_MAP=$2; shift 2 ;;
    --maf) require_value "$@"; MAF=$2; shift 2 ;;
    --max-site-missing) require_value "$@"; MAX_SITE_MISSING=$2; shift 2 ;;
    --hap-flank-bp) require_value "$@"; HAP_FLANK_BP=$2; shift 2 ;;
    --threads) require_value "$@"; THREADS=$2; shift 2 ;;
    --jobs) require_value "$@"; JOBS=$2; shift 2 ;;
    --resume) RESUME=true; shift ;;
    --force) FORCE=true; shift ;;
    --dry-run) DRY_RUN=true; shift ;;
    --help|-h) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done

for required in GENE_LIST VCF ASSEMBLY OUTPUT; do
  if [[ -z ${!required} ]]; then
    echo "Missing required option: $required" >&2
    usage >&2
    exit 2
  fi
done
if [[ $RESUME == true && $FORCE == true ]]; then
  echo "--resume and --force are mutually exclusive" >&2
  exit 2
fi
if [[ -n $GFF3 && -z $GFF3_ASSEMBLY ]]; then
  echo "--gff3-assembly is required with --gff3" >&2
  exit 2
fi
if [[ -n $GFF3 && ! -f $GFF3 ]]; then
  echo "GFF3 not found: $GFF3" >&2
  exit 2
fi
if [[ -n $POPULATION_MAP && ! -f $POPULATION_MAP ]]; then
  echo "Population map not found: $POPULATION_MAP" >&2
  exit 2
fi
if [[ -n $GFF3_ASSEMBLY && $GFF3_ASSEMBLY != "$ASSEMBLY" ]]; then
  echo "GFF3 assembly mismatch: $GFF3_ASSEMBLY != $ASSEMBLY" >&2
  exit 2
fi
for command in python3 bcftools; do
  command -v "$command" >/dev/null || { echo "Required command not found: $command" >&2; exit 2; }
done
[[ -f $GENE_LIST ]] || { echo "Gene list not found: $GENE_LIST" >&2; exit 2; }
[[ -f $VCF ]] || { echo "VCF not found: $VCF" >&2; exit 2; }
bcftools index -n "$VCF" >/dev/null 2>&1 || {
  echo "VCF is not indexed or index is unreadable: $VCF" >&2
  exit 2
}

TMP_DIR=$(mktemp -d "${TMPDIR:-/tmp}/soyhap.XXXXXX")
trap 'rm -rf "$TMP_DIR"' EXIT
bcftools index -s "$VCF" 2>/dev/null | cut -f1 > "$TMP_DIR/contigs.txt"
validation_args=(
  --manifest "$GENE_LIST"
  --assembly "$ASSEMBLY"
  --hap-flank-bp "$HAP_FLANK_BP"
  --contigs-file "$TMP_DIR/contigs.txt"
  --output-json "$TMP_DIR/validated_manifest.json"
  --output-tsv "$TMP_DIR/validated_manifest.tsv"
)
if [[ -n $GFF3 ]]; then validation_args+=(--gff3 "$GFF3"); fi
python3 "$SCRIPT_DIR/validate_inputs.py" "${validation_args[@]}"

if [[ $DRY_RUN == true ]]; then
  echo "DRY-RUN: validated $(($(wc -l < "$TMP_DIR/validated_manifest.tsv") - 1)) gene(s)"
  tail -n +2 "$TMP_DIR/validated_manifest.tsv" |
    while IFS=$'\t' read -r gene_id annotation_id assembly chromosome start end strand upstream downstream ld_start ld_end hap_start hap_end vcf_chromosome; do
      echo "$gene_id LD=$chromosome:$ld_start-$ld_end HAP=$chromosome:$hap_start-$hap_end VCF_CONTIG=$vcf_chromosome"
    done
  exit 0
fi

case "/$OUTPUT/" in
  */raw/*) echo "Refusing to write inside a raw directory: $OUTPUT" >&2; exit 2 ;;
esac
for command in plink java Rscript R flock; do
  command -v "$command" >/dev/null || { echo "Required command not found: $command" >&2; exit 2; }
done
if ! [[ $THREADS =~ ^[1-9][0-9]*$ && $JOBS =~ ^[1-9][0-9]*$ && $HAP_FLANK_BP =~ ^[0-9]+$ ]]; then
  echo "--threads and --jobs must be positive integers; --hap-flank-bp must be nonnegative" >&2
  exit 2
fi

mkdir -p "$OUTPUT"
PARAMETERS_JSON=$(python3 -c 'import json,sys; print(json.dumps({"assembly":sys.argv[1],"maf":float(sys.argv[2]),"max_site_missing":float(sys.argv[3]),"hap_flank_bp":int(sys.argv[4]),"threads":int(sys.argv[5]),"jobs":int(sys.argv[6]),"gff3":sys.argv[7] or None,"gff3_assembly":sys.argv[8] or None,"population_map":sys.argv[9] or None},sort_keys=True))' "$ASSEMBLY" "$MAF" "$MAX_SITE_MISSING" "$HAP_FLANK_BP" "$THREADS" "$JOBS" "$GFF3" "$GFF3_ASSEMBLY" "$POPULATION_MAP")
fingerprint_args=(--vcf "$VCF" --input "$GENE_LIST" --parameters-json "$PARAMETERS_JSON")
if [[ -n $GFF3 ]]; then fingerprint_args+=(--gff3 "$GFF3"); fi
if [[ -n $POPULATION_MAP ]]; then fingerprint_args+=(--population-map "$POPULATION_MAP"); fi
FINGERPRINT=$(python3 "$SCRIPT_DIR/run_state.py" fingerprint "${fingerprint_args[@]}")
# Check every existing gene before replacing batch metadata or starting workers.
if [[ $FORCE != true ]]; then
  while IFS=$'\t' read -r gene_id _; do
    gene_dir="$OUTPUT/$gene_id"
    [[ -d $gene_dir ]] || continue
    if [[ $RESUME == true ]] && python3 "$SCRIPT_DIR/run_state.py" can-resume \
      --state "$gene_dir/status.json" --fingerprint "$FINGERPRINT"; then
      continue
    fi
    echo "[$gene_id] existing output does not match a requested, verified resume; use --resume with matching inputs, a new --output directory, or --force" >&2
    exit 1
  done < <(tail -n +2 "$TMP_DIR/validated_manifest.tsv")
fi

python3 "$SCRIPT_DIR/run_state.py" write-batch-manifest \
  --validated-manifest "$TMP_DIR/validated_manifest.json" \
  --vcf "$VCF" --gene-list "$GENE_LIST" \
  --fingerprint "$FINGERPRINT" --parameters-json "$PARAMETERS_JSON" \
  --output "$OUTPUT/batch_manifest.json"
printf 'gene_id\toverall_status\tinput_variants\tqc_variants\thaplotype_variants\tpopulation_status\n' > "$OUTPUT/batch_summary.tsv"

append_summary() {
  local line=$1
  exec 9>>"$OUTPUT/.batch_summary.lock"
  flock 9
  printf '%s\n' "$line" >> "$OUTPUT/batch_summary.tsv"
  flock -u 9
  exec 9>&-
}

process_gene() {
  local gene_id=$1 annotation_id=$2 assembly=$3 chromosome=$4 start=$5 end=$6 strand=$7
  local upstream=$8 downstream=$9 ld_start=${10} ld_end=${11} hap_start=${12} hap_end=${13} vcf_chromosome=${14}
  local gene_dir="$OUTPUT/$gene_id"
  if [[ -d $gene_dir ]]; then
    if [[ $RESUME == true ]] && python3 "$SCRIPT_DIR/run_state.py" can-resume --state "$gene_dir/status.json" --fingerprint "$FINGERPRINT"; then
      echo "[$gene_id] resume: verified matching result"
      local old_status old_input old_qc old_hap old_pop
      read -r old_status old_input old_qc old_hap old_pop < <(python3 -c 'import json,sys; x=json.load(open(sys.argv[1])); print(x["overall_status"],x["metrics"]["input_variants"],x["metrics"]["qc_variants"],x["metrics"]["haplotype_variants"],x["components"]["population"])' "$gene_dir/status.json")
      append_summary "$(printf '%s\t%s\t%s\t%s\t%s\t%s' "$gene_id" "$old_status" "$old_input" "$old_qc" "$old_hap" "$old_pop")"
      return 0
    fi
    if [[ $FORCE != true ]]; then
      echo "[$gene_id] existing output does not match; use --resume or --force" >&2
      return 1
    fi
    rm -rf -- "$gene_dir"
  fi
  mkdir -p "$gene_dir"/{01_qc,02_ld,03_haplotypes,04_plot_data,05_figures}
  local log="$gene_dir/commands.log"
  : > "$log"
  echo "[$gene_id] LD $vcf_chromosome:$ld_start-$ld_end; HAP $vcf_chromosome:$hap_start-$hap_end" | tee -a "$log"
  python3 "$SCRIPT_DIR/run_state.py" write-manifest \
    --batch-manifest "$OUTPUT/batch_manifest.json" --gene-id "$gene_id" \
    --output "$gene_dir/run_manifest.json"
  {
    bcftools --version | head -1
    plink --version 2>&1 | head -1
    java -version 2>&1 | head -1
    python3 --version
    R --version | head -1
  } > "$gene_dir/software_versions.tsv"

  local ld_region="$vcf_chromosome:$ld_start-$ld_end"
  local hap_region="$vcf_chromosome:$hap_start-$hap_end"
  local input_count qc_count hap_count phasing population_status overall_status network_status
  input_count=$(bcftools view -r "$ld_region" -H "$VCF" 2>>"$log" | wc -l)
  bcftools view -r "$ld_region" -m2 -M2 -v snps -Ou "$VCF" 2>>"$log" |
    bcftools +fill-tags -Ou 2>>"$log" -- -t AN,AC,AF,MAF,F_MISSING |
    bcftools view -i "INFO/MAF>=$MAF && INFO/F_MISSING<=$MAX_SITE_MISSING" \
      -Oz -o "$gene_dir/01_qc/qc_filtered.vcf.gz" 2>>"$log"
  bcftools index -f "$gene_dir/01_qc/qc_filtered.vcf.gz" 2>>"$log"
  qc_count=$(bcftools index -n "$gene_dir/01_qc/qc_filtered.vcf.gz" 2>>"$log")
  if [[ $qc_count -eq 0 ]]; then
    python3 "$SCRIPT_DIR/run_state.py" write-status --output "$gene_dir/status.json" \
      --fingerprint "$FINGERPRINT" --qc-input "$input_count" --qc-passed 0 \
      --hap-variants 0 --population-status unavailable --phasing unavailable
    append_summary "$(printf '%s\tunavailable\t%s\t0\t0\tunavailable' "$gene_id" "$input_count")"
    return 0
  fi

  if bcftools query -f '[%GT\n]' "$gene_dir/01_qc/qc_filtered.vcf.gz" 2>>"$log" | awk '/\// { found=1 } END { exit !found }'; then
    if [[ -z $BEAGLE || ! -f $BEAGLE ]]; then
      echo "[$gene_id] unphased GT requires --beagle" | tee -a "$log" >&2
      python3 "$SCRIPT_DIR/run_state.py" write-status --output "$gene_dir/status.json" \
        --fingerprint "$FINGERPRINT" --qc-input "$input_count" --qc-passed "$qc_count" \
        --hap-variants 0 --population-status unavailable --phasing blocked
      append_summary "$(printf '%s\tblocked\t%s\t%s\t0\tunavailable' "$gene_id" "$input_count" "$qc_count")"
      return 1
    fi
    java -Xmx4g -jar "$BEAGLE" gt="$gene_dir/01_qc/qc_filtered.vcf.gz" \
      out="$gene_dir/01_qc/phased" nthreads="$THREADS" >>"$log" 2>&1
    phasing="beagle"
  else
    bcftools view -Oz -o "$gene_dir/01_qc/phased.vcf.gz" "$gene_dir/01_qc/qc_filtered.vcf.gz" 2>>"$log"
    phasing="input_phased"
  fi
  bcftools index -f "$gene_dir/01_qc/phased.vcf.gz" 2>>"$log"

  plink --vcf "$gene_dir/01_qc/phased.vcf.gz" --make-bed \
    --out "$gene_dir/01_qc/genotypes" --allow-extra-chr --double-id \
    --chr-set 20 --threads "$THREADS" >>"$log" 2>&1
  if [[ $qc_count -ge 2 ]]; then
    plink --bfile "$gene_dir/01_qc/genotypes" --r2 dprime \
      --ld-window-r2 0 --ld-window-kb 1000000 --ld-window 999999 \
      --out "$gene_dir/02_ld/ld_calculation" --allow-extra-chr \
      --chr-set 20 --threads "$THREADS" >>"$log" 2>&1
    plink --bfile "$gene_dir/01_qc/genotypes" --blocks no-pheno-req \
      --blocks-max-kb 200 --blocks-strong-lowci 0.70 --blocks-strong-highci 0.98 \
      --blocks-recomb-highci 0.90 --out "$gene_dir/02_ld/haplotype_blocks" \
      --allow-extra-chr --chr-set 20 >>"$log" 2>&1 || true
  fi

  bcftools query -l "$gene_dir/01_qc/phased.vcf.gz" > "$gene_dir/03_haplotypes/samples.txt"
  bcftools query -r "$hap_region" -f '%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n' \
    "$gene_dir/01_qc/phased.vcf.gz" > "$gene_dir/03_haplotypes/query.tsv" 2>>"$log"
  hap_count=$(wc -l < "$gene_dir/03_haplotypes/query.tsv")
  population_status="unavailable"
  network_status="unavailable"
  if [[ $hap_count -gt 0 ]]; then
    local extract_args=(--samples-file "$gene_dir/03_haplotypes/samples.txt" --query-file "$gene_dir/03_haplotypes/query.tsv" --output-dir "$gene_dir/03_haplotypes")
    if [[ -n $POPULATION_MAP ]]; then
      extract_args+=(--population-map "$POPULATION_MAP")
    fi
    python3 "$SCRIPT_DIR/extract_haplotypes.py" "${extract_args[@]}" >>"$log" 2>&1
    population_status=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["population_status"])' "$gene_dir/03_haplotypes/summary.json")
  fi
  if [[ $hap_count -ge 2 && -s "$gene_dir/02_ld/ld_calculation.ld" ]]; then
    local plot_args=(
      --gene-dir "$gene_dir"
      --gene-id "$gene_id"
      --annotation-id "$annotation_id"
      --gene-start "$start"
      --gene-end "$end"
      --strand "$strand"
      --ld-start "$ld_start"
      --ld-end "$ld_end"
      --dpi "${SOYHAP_PLOT_DPI:-600}"
    )
    if [[ -n $GFF3 ]]; then
      plot_args+=(--gff3 "$GFF3")
    fi
    if Rscript "$SCRIPT_DIR/plot_publication.R" "${plot_args[@]}" >>"$log" 2>&1; then
      local network_algorithm
      network_algorithm=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["network_algorithm"])' "$gene_dir/plot_status.json")
      if [[ $network_algorithm == "mjn" ]]; then network_status="verified"; else network_status="warning"; fi
    else
      network_status="warning"
      echo "[$gene_id] plotting failed; inspect commands.log" | tee -a "$log" >&2
    fi
  fi
  python3 "$SCRIPT_DIR/run_state.py" write-status --output "$gene_dir/status.json" \
    --fingerprint "$FINGERPRINT" --qc-input "$input_count" --qc-passed "$qc_count" \
    --hap-variants "$hap_count" --population-status "$population_status" \
    --phasing "$phasing" --network "$network_status"
  overall_status=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["overall_status"])' "$gene_dir/status.json")
  append_summary "$(printf '%s\t%s\t%s\t%s\t%s\t%s' "$gene_id" "$overall_status" "$input_count" "$qc_count" "$hap_count" "$population_status")"
}

failures=0
while IFS=$'\t' read -r gene_id annotation_id assembly chromosome start end strand upstream downstream ld_start ld_end hap_start hap_end vcf_chromosome; do
  while [[ $(jobs -rp | wc -l) -ge $JOBS ]]; do
    if ! wait -n; then failures=$((failures + 1)); fi
  done
  process_gene "$gene_id" "$annotation_id" "$assembly" "$chromosome" "$start" "$end" "$strand" "$upstream" "$downstream" "$ld_start" "$ld_end" "$hap_start" "$hap_end" "$vcf_chromosome" &
done < <(tail -n +2 "$TMP_DIR/validated_manifest.tsv")
while [[ $(jobs -rp | wc -l) -gt 0 ]]; do
  if ! wait -n; then failures=$((failures + 1)); fi
done
rm -f "$OUTPUT/.batch_summary.lock"

if [[ $failures -gt 0 ]]; then
  echo "Batch completed with $failures failed gene(s)" >&2
  exit 1
fi
echo "Batch complete: $OUTPUT"
