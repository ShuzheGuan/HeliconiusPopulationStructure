#!/usr/bin/env bash
set -euo pipefail

# Purpose: Construct depth, soft-clipping, and repeat accessibility masks.
# Edit the settings below; run with all or one of the stage names.

REFERENCE_FAI="<path/to/reference_genome.fasta.fai>"
GENOME="<path/to/reference_genome.fasta>"
GENOME_NAME="<reference_genome_label>"
BAM_DIR="<path/to/deduplicated_bam_dir>"
SAMPLE_LIST="<path/to/sample_id_list.txt>"
DEPTH_DIR="<path/to/depth_filtering_output_dir>"
SOFTCLIP_DIR="<path/to/softclip_filtering_output_dir>"
REPEAT_DIR="<path/to/repeat_filtering_output_dir>"
SOFTCLIP_WINDOWS="<path/to/genome_windows_1kb.bed>"
DEPTH_ACCESSIBLE="${DEPTH_DIR}/consensus_accessible_DP_windows.bed"
# Supply the combined depth/soft-clipping inaccessible mask used by the analysis.
INACCESSIBLE_BED="<path/to/DP_softclip_inaccessible_windows.bed>"
WINDOW_SIZE=200
DEPTH_CONSENSUS=0.50
SOFTCLIP_CONSENSUS=0.80
MIN_SOFTCLIP_BP=20
MAX_SOFTCLIP_PROPORTION=0.2
REPEAT_THREADS=32

depth() (
  WINDOWS_BED="${DEPTH_DIR}/genome_windows_${WINDOW_SIZE}bp.bed"
  AVERAGE_DEPTH_TSV="${DEPTH_DIR}/sample_average_depth.tsv"
  PER_SAMPLE_DEPTH_DIR="${DEPTH_DIR}/per_sample_depth"
  PER_SAMPLE_FLAG_DIR="${DEPTH_DIR}/per_sample_window_accessibility"
  CONSENSUS_BED="${DEPTH_DIR}/consensus_window_summary_DP.bed"
  ACCESSIBLE_BED="${DEPTH_DIR}/consensus_accessible_DP_windows.bed"
  INACCESSIBLE_BED="${DEPTH_DIR}/consensus_inaccessible_DP_windows.bed"

  mkdir -p "$DEPTH_DIR" "$PER_SAMPLE_DEPTH_DIR" "$PER_SAMPLE_FLAG_DIR"

  TOTAL_SAMPLES="$(awk 'NF {n++} END {print n + 0}' "$SAMPLE_LIST")"
  CONSENSUS_THRESHOLD="$(awk -v n="$TOTAL_SAMPLES" -v p="$DEPTH_CONSENSUS" 'BEGIN {print int(n * p + 0.999999)}')"

  bedtools makewindows \
    -g "$REFERENCE_FAI" \
    -w "$WINDOW_SIZE" \
    > "$WINDOWS_BED"

  printf 'sample_id\taverage_depth\n' > "$AVERAGE_DEPTH_TSV"

  while read -r SAMPLE; do
    [[ -n "$SAMPLE" ]] || continue

    BAM="${BAM_DIR}/${SAMPLE}_deduplicated.bam"
    AVG_DEPTH="$(samtools depth -a "$BAM" | awk '{sum += $3} END {if (NR > 0) print sum / NR; else print 0}')"

    printf '%s\t%s\n' "$SAMPLE" "$AVG_DEPTH" >> "$AVERAGE_DEPTH_TSV"

    mosdepth \
      --by "$WINDOWS_BED" \
      -t 4 \
      -n \
      -x "${PER_SAMPLE_DEPTH_DIR}/${SAMPLE}" \
      "$BAM"
  done < "$SAMPLE_LIST"

  while read -r SAMPLE; do
    [[ -n "$SAMPLE" ]] || continue

    REGIONS_FILE="${PER_SAMPLE_DEPTH_DIR}/${SAMPLE}.regions.bed.gz"
    OUTPUT_FILE="${PER_SAMPLE_FLAG_DIR}/${SAMPLE}_window_accessibility.tsv"

    AVG_DEPTH="$(awk -v s="$SAMPLE" '$1 == s {print $2}' "$AVERAGE_DEPTH_TSV")"
    MIN_DEPTH="$(awk -v d="$AVG_DEPTH" 'BEGIN {printf "%.5f", d * 0.5}')"
    MAX_DEPTH="$(awk -v d="$AVG_DEPTH" 'BEGIN {printf "%.5f", d * 2.0}')"

    zcat "$REGIONS_FILE" | \
    awk -v min="$MIN_DEPTH" -v max="$MAX_DEPTH" -v OFS="\t" '{
      flag = ($4 >= min && $4 <= max) ? 1 : 0;
      print $1, $2, $3, flag;
    }' > "$OUTPUT_FILE"
  done < "$SAMPLE_LIST"

  export WINDOWS_BED PER_SAMPLE_FLAG_DIR CONSENSUS_BED CONSENSUS_THRESHOLD
  python3 <<'PY'
import glob
import os
import pandas as pd

windows = pd.read_csv(
    os.environ["WINDOWS_BED"],
    sep="\t",
    header=None,
    names=["chr", "start", "end"],
)

flag_files = sorted(glob.glob(os.path.join(os.environ["PER_SAMPLE_FLAG_DIR"], "*_window_accessibility.tsv")))
flag_columns = [pd.read_csv(f, sep="\t", header=None, usecols=[3]) for f in flag_files]

flags = pd.concat(flag_columns, axis=1)
threshold = int(os.environ["CONSENSUS_THRESHOLD"])

windows["access_count"] = flags.sum(axis=1).astype(int)
windows["flag"] = windows["access_count"].apply(lambda x: "in" if x >= threshold else "out")
windows.to_csv(os.environ["CONSENSUS_BED"], sep="\t", header=False, index=False)
PY

  awk '$5 == "in"  {print $1, $2, $3}' OFS="\t" "$CONSENSUS_BED" > "$ACCESSIBLE_BED"
  awk '$5 == "out" {print $1, $2, $3}' OFS="\t" "$CONSENSUS_BED" > "$INACCESSIBLE_BED"
)

soft_clipping() (
  PER_SAMPLE_RAW_DIR="${SOFTCLIP_DIR}/per_sample_softclip_counts"
  PER_SAMPLE_SUMMARY_DIR="${SOFTCLIP_DIR}/per_sample_softclip_summary"
  CONSENSUS_BED="${SOFTCLIP_DIR}/consensus_window_summary_softclip.bed"
  ACCESSIBLE_BED="${SOFTCLIP_DIR}/consensus_accessible_softclip_windows.bed"
  INACCESSIBLE_BED="${SOFTCLIP_DIR}/consensus_inaccessible_softclip_windows.bed"
  INTERSECTION_BED="${SOFTCLIP_DIR}/consensus_accessible_DP_softclip_intersection.bed"

  mkdir -p "$PER_SAMPLE_RAW_DIR" "$PER_SAMPLE_SUMMARY_DIR"

  TOTAL_SAMPLES="$(awk 'NF {n++} END {print n + 0}' "$SAMPLE_LIST")"
  CONSENSUS_THRESHOLD="$(awk -v n="$TOTAL_SAMPLES" -v p="$SOFTCLIP_CONSENSUS" 'BEGIN {print int(n * p + 0.999999)}')"

  while read -r SAMPLE; do
    [[ -n "$SAMPLE" ]] || continue

    BAM="${BAM_DIR}/${SAMPLE}_deduplicated.bam"
    TOTAL_READS="${PER_SAMPLE_RAW_DIR}/${SAMPLE}_total_reads.bed"
    SOFTCLIP_BAM="${PER_SAMPLE_RAW_DIR}/${SAMPLE}_softclip${MIN_SOFTCLIP_BP}.bam"
    SOFTCLIP_READS="${PER_SAMPLE_RAW_DIR}/${SAMPLE}_softclip_reads.bed"
    SUMMARY="${PER_SAMPLE_SUMMARY_DIR}/${SAMPLE}_softclip_summary.csv"

    bedtools coverage \
      -a "$SOFTCLIP_WINDOWS" \
      -b "$BAM" \
      -counts \
      > "$TOTAL_READS"

    samtools view -h "$BAM" | \
    awk -v min_bp="$MIN_SOFTCLIP_BP" '{
      if ($0 ~ /^@/) { print; next }
      cigar = $6
      while (match(cigar, /([0-9]+)S/, m)) {
        if (m[1] >= min_bp) {
          print $0
          break
        }
        cigar = substr(cigar, RSTART + RLENGTH)
      }
    }' | samtools view -bS - > "$SOFTCLIP_BAM"

    bedtools coverage \
      -a "$SOFTCLIP_WINDOWS" \
      -b "$SOFTCLIP_BAM" \
      -counts \
      > "$SOFTCLIP_READS"

    paste "$TOTAL_READS" "$SOFTCLIP_READS" | \
    awk -v max_prop="$MAX_SOFTCLIP_PROPORTION" -v OFS="," '
      BEGIN {print "chr,start,end,total_reads,softclip_reads,prop,flag"}
      {
        total = $4
        soft = $8
        prop = (total > 0) ? soft / total : 0
        flag = (prop >= max_prop) ? 1 : 0
        print $1, $2, $3, total, soft, prop, flag
      }
    ' > "$SUMMARY"
  done < "$SAMPLE_LIST"

  export SOFTCLIP_WINDOWS PER_SAMPLE_SUMMARY_DIR CONSENSUS_BED CONSENSUS_THRESHOLD
  python3 <<'PY'
import glob
import os
import pandas as pd

windows = pd.read_csv(
    os.environ["SOFTCLIP_WINDOWS"],
    sep="\t",
    header=None,
    names=["chr", "start", "end"],
)

summary_files = sorted(glob.glob(os.path.join(os.environ["PER_SAMPLE_SUMMARY_DIR"], "*_softclip_summary.csv")))
flag_columns = []
for path in summary_files:
    col = pd.read_csv(path, usecols=[6])
    col = col.applymap(lambda x: 1 if x == 0 else 0)
    flag_columns.append(col)

flags = pd.concat(flag_columns, axis=1)
threshold = int(os.environ["CONSENSUS_THRESHOLD"])

windows["access_count"] = flags.sum(axis=1).astype(int)
windows["flag"] = windows["access_count"].apply(lambda x: "in" if x >= threshold else "out")
windows[["chr", "start", "end", "access_count", "flag"]].to_csv(
    os.environ["CONSENSUS_BED"],
    sep="\t",
    header=False,
    index=False,
)
PY

  awk '$5 == "in"  {print $1, $2, $3}' OFS="\t" "$CONSENSUS_BED" > "$ACCESSIBLE_BED"
  awk '$5 == "out" {print $1, $2, $3}' OFS="\t" "$CONSENSUS_BED" > "$INACCESSIBLE_BED"

  bedtools intersect \
    -a "$ACCESSIBLE_BED" \
    -b "$DEPTH_ACCESSIBLE" \
    > "$INTERSECTION_BED"
)

repeats() (
  REPEATMODELER_DIR="${REPEAT_DIR}/repeatmodeler_${GENOME_NAME}"
  REPEATMASKER_DIR="${REPEATMODELER_DIR}/repeatmasker_output"
  KNOWN_REPEAT_LIB="${REPEATMODELER_DIR}/consensi.fa.classified_known"
  UNKNOWN_REPEAT_LIB="${REPEATMODELER_DIR}/consensi.fa.classified_unknown"
  HIGH_CONFIDENCE_GFF="${REPEAT_DIR}/${GENOME_NAME}_repeatmasker_high_confidence.gff"
  HIGH_CONFIDENCE_BED="${REPEAT_DIR}/${GENOME_NAME}_repeatmasker_high_confidence.bed"
  FINAL_INACCESSIBLE_BED="${REPEAT_DIR}/${GENOME_NAME}_inaccessible_final.bed"

  mkdir -p "$REPEATMODELER_DIR" "$REPEATMASKER_DIR"

  ln -sf "$GENOME" "${REPEATMODELER_DIR}/${GENOME_NAME}.fa"

  BuildDatabase \
    -name "${REPEATMODELER_DIR}/${GENOME_NAME}_db" \
    "${REPEATMODELER_DIR}/${GENOME_NAME}.fa"

  RepeatModeler \
    -database "${REPEATMODELER_DIR}/${GENOME_NAME}_db" \
    -pa "$REPEAT_THREADS" \
    -LTRStruct

  CONSENSI="$(find "$REPEATMODELER_DIR" -name "consensi.fa.classified" | head -n 1)"

  awk -v known="$KNOWN_REPEAT_LIB" -v unknown="$UNKNOWN_REPEAT_LIB" '
    BEGIN { RS=">"; ORS="" }
    NR > 1 {
      if ($0 ~ /#Unknown/) {
        print ">" $0 >> unknown
      } else {
        print ">" $0 >> known
      }
    }
  ' "$CONSENSI"

  RepeatMasker \
    -pa "$REPEAT_THREADS" \
    -gff \
    -xsmall \
    -dir "$REPEATMASKER_DIR" \
    -lib "$KNOWN_REPEAT_LIB" \
    "$GENOME"

  GFF_FILE="$(find "$REPEATMASKER_DIR" -name "*.gff" | head -n 1)"

  awk '$3 == "similarity" && $6 <= 10 && ($5 - $4 + 1) >= 100 && $9 !~ /Unknown/' \
    "$GFF_FILE" \
    > "$HIGH_CONFIDENCE_GFF"

  awk '{
    match($9, /Motif:([^" ]+)/, arr)
    print $1"\t"($4 - 1)"\t"$5"\t"arr[1]"\t"$6"\t"$7
  }' "$HIGH_CONFIDENCE_GFF" > "$HIGH_CONFIDENCE_BED"

  cat "$INACCESSIBLE_BED" "$HIGH_CONFIDENCE_BED" | \
    bedtools sort -i - | \
    bedtools merge -i - \
    > "$FINAL_INACCESSIBLE_BED"
)

case "${1:-all}" in
  all) depth; soft_clipping; repeats ;;
  depth) depth ;;
  soft_clipping) soft_clipping ;;
  repeats) repeats ;;
  *) printf 'Usage: %s [all|depth|soft_clipping|repeats]\n' "$0" >&2; exit 2 ;;
esac
