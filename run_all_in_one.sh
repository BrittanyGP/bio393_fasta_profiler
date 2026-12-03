#!/usr/bin/env bash
set -euo pipefail

if [ $# -lt 1 ]; then
    echo "Usage: ./run_all_in_one.sh <input.fasta> [reference.fasta] [blast_db_prefix]"
    exit 1
fi

INPUT_FASTA="$1"
REF_FASTA="${2:-}"
BLAST_DB="${3:-}"

METRICS_TSV="summary_table.tsv"
REF_TMP="$(mktemp)"
BLAST_TMP="$(mktemp)"
R_TMP="$(mktemp "${TMPDIR:-/tmp}/bio393_plot.XXXXXX").R"

cleanup() {
    rm -f "$REF_TMP" "$BLAST_TMP" "$R_TMP"
}
trap cleanup EXIT

if [ ! -f "$INPUT_FASTA" ]; then
    echo "Error: File '$INPUT_FASTA' not found."
    exit 1
fi

SOURCE_FASTA="$INPUT_FASTA"
if [ -n "$REF_FASTA" ]; then
    if [ ! -f "$REF_FASTA" ]; then
        echo "Error: Reference file '$REF_FASTA' not found."
        exit 1
    fi
    SOURCE_FASTA="$REF_FASTA"
fi

awk '
    /^>/ { if (seq != "") { print seq; exit } next }
    { gsub(/\r/, ""); gsub(/[[:space:]]/, ""); seq = seq $0 }
    END { if (seq != "") print seq }
' "$SOURCE_FASTA" > "$REF_TMP"

: > "$BLAST_TMP"
HAS_BLAST="NO"
if [ -n "$BLAST_DB" ] && command -v blastn >/dev/null 2>&1; then
    if blastn -query "$INPUT_FASTA" -db "$BLAST_DB" -outfmt "6 qseqid pident length stitle" -max_target_seqs 1 > "$BLAST_TMP" 2>/dev/null; then
        if [ -s "$BLAST_TMP" ]; then
            HAS_BLAST="YES"
        fi
    fi
fi

awk -v ref_file="$REF_TMP" -v blast_file="$BLAST_TMP" -v has_blast="$HAS_BLAST" '
BEGIN {
    OFS = "\t"
    print "seq_id", "length", "gc_percent", "ref_identity_percent", "hit_summary"

    ref = ""
    if ((getline line < ref_file) > 0) {
        ref = toupper(line)
    }
    close(ref_file)
    ref_len = length(ref)

    if (has_blast == "YES") {
        while ((getline bline < blast_file) > 0) {
            split(bline, parts, "\t")
            qid = parts[1]
            if (!(qid in blast_hit)) {
                pident = parts[2]
                aln_len = parts[3]
                stitle = (parts[4] != "") ? parts[4] : "Top hit"
                gsub(/\t/, " ", stitle)
                blast_hit[qid] = sprintf("%.1f%% (%s bp) - %s", pident + 0, aln_len, stitle)
            }
        }
        close(blast_file)
    }
}
function process_record(id, seq,    len, gc, i, base, matches, min_l, id_pct, hit_info) {
    if (id == "") return
    seq = toupper(seq)
    len = length(seq)
    if (len == 0) return

    gc = 0
    for (i = 1; i <= len; i++) {
        base = substr(seq, i, 1)
        if (base == "G" || base == "C") gc++
    }
    gc_pct = (gc / len) * 100

    matches = 0
    min_l = (len < ref_len) ? len : ref_len
    for (i = 1; i <= min_l; i++) {
        if (substr(seq, i, 1) == substr(ref, i, 1)) matches++
    }
    id_pct = (ref_len > 0) ? (matches / ref_len) * 100 : 0

    if (has_blast == "YES" && (id in blast_hit)) {
        hit_info = blast_hit[id]
    } else {
        hit_info = sprintf("Ref match %.2f%%", id_pct)
    }

    printf "%s\t%d\t%.2f\t%.2f\t%s\n", id, len, gc_pct, id_pct, hit_info
}
/^>/ {
    process_record(header, sequence)
    gsub(/\r/, "")
    header = substr($0, 2)
    sub(/[[:space:]].*/, "", header)
    sequence = ""
    next
}
{
    gsub(/\r/, "")
    gsub(/[[:space:]]/, "")
    sequence = sequence $0
}
END {
    process_record(header, sequence)
}
' "$INPUT_FASTA" > "$METRICS_TSV"

cat << 'REOF' > "$R_TMP"
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
tsv_file <- args[1]
df <- read.delim(tsv_file, header = TRUE, stringsAsFactors = FALSE)

if (nrow(df) == 0) {
  stop("No sequences found in summary table.")
}

n_seqs     <- nrow(df)
mean_len   <- mean(df$length, na.rm = TRUE)
median_len <- median(df$length, na.rm = TRUE)
min_len    <- min(df$length, na.rm = TRUE)
max_len    <- max(df$length, na.rm = TRUE)
mean_gc    <- mean(df$gc_percent, na.rm = TRUE)
median_gc  <- median(df$gc_percent, na.rm = TRUE)
mean_id    <- mean(df$ref_identity_percent, na.rm = TRUE)

df$status <- ifelse(
  df$length < (0.7 * mean_len) | abs(df$gc_percent - mean_gc) > 10,
  "FLAGGED",
  "OK"
)

cat("\n====================================================\n")
cat("[STUDENT OUTPUT] — Quick Lab Report Summary\n")
cat("====================================================\n")
cat(sprintf("Total Sequences: %d\n", n_seqs))
cat(sprintf("Length:          Mean %.1f bp | Median %.1f bp | Range %d-%d bp\n", mean_len, median_len, min_len, max_len))
cat(sprintf("GC Content:      Mean %.2f%% | Median %.2f%%\n", mean_gc, median_gc))
cat(sprintf("Ref Identity:    Mean %.2f%%\n", mean_id))
cat("Outputs Saved:   summary_table.tsv, summary_plot.png\n")

cat("\n====================================================\n")
cat("[RESEARCHER OUTPUT] — Batch Screening & Hit Summary\n")
cat("====================================================\n")
for (i in seq_len(n_seqs)) {
  cat(sprintf(
    "%-22s | Len: %4d bp | GC: %6.2f%% | Hit/Match: %-28s | %s\n",
    df$seq_id[i], df$length[i], df$gc_percent[i], df$hit_summary[i], df$status[i]
  ))
}

cat("\n====================================================\n")
cat("[PREP / CLONING OUTPUT] — Target Readiness Check\n")
cat("====================================================\n")
for (i in seq_len(n_seqs)) {
  prep_check <- if (df$status[i] == "OK") "READY_TO_PROCEED" else "REVIEW_BEFORE_NEXT_STEP"
  cat(sprintf(
    "%-22s | Len: %4d bp | GC: %6.2f%% | Ref ID: %6.2f%% | %s\n",
    df$seq_id[i], df$length[i], df$gc_percent[i], df$ref_identity_percent[i], prep_check
  ))
}
cat("====================================================\n\n")

p <- ggplot(df, aes(x = length, fill = status)) +
  geom_histogram(bins = min(10, max(3, n_seqs)), color = "white", alpha = 0.9) +
  geom_vline(xintercept = mean_len, linetype = "dashed", color = "#0F172A", linewidth = 0.8) +
  scale_fill_manual(values = c("OK" = "#0D9488", "FLAGGED" = "#D97706")) +
  labs(
    title = "Sequence Length Histogram & Screening Status",
    subtitle = sprintf("Mean: %.1f bp (dashed) | Median: %.1f bp | Range: %d-%d bp", mean_len, median_len, min_len, max_len),
    x = "Sequence Length (bp)",
    y = "Sequence Count",
    fill = "Status"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", color = "#0F172A"),
    legend.position = "top"
  )

ggsave("summary_plot.png", plot = p, width = 8, height = 5, dpi = 300)
REOF

Rscript "$R_TMP" "$METRICS_TSV"
