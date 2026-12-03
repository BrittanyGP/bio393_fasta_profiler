#!/usr/bin/env bash

if [ $# -lt 1 ]; then
    echo "Usage: ./run_report.sh <input.fasta> [reference.fasta]"
    exit 1
fi

INPUT_FASTA="$1"
REF_FASTA="${2:-}"
METRICS_TSV="sequence_metrics.tsv"
REF_TMP="ref_seq.tmp"

if [ ! -f "$INPUT_FASTA" ]; then
    echo "Error: File '$INPUT_FASTA' not found."
    exit 1
fi

SOURCE_FASTA="$INPUT_FASTA"
if [ -n "$REF_FASTA" ] && [ -f "$REF_FASTA" ]; then
    SOURCE_FASTA="$REF_FASTA"
fi

awk '
    /^>/ { if (seq != "") { print seq; exit } next }
    { gsub(/\r/, ""); gsub(/[[:space:]]/, ""); seq = seq $0 }
    END { if (seq != "") print seq }
' "$SOURCE_FASTA" > "$REF_TMP"

awk -v ref_file="$REF_TMP" '
BEGIN {
    OFS = "\t"
    print "seq_id", "length", "gc_percent", "identity_percent"
    ref = ""
    if ((getline line < ref_file) > 0) {
        ref = line
    }
    close(ref_file)
    ref_len = length(ref)
}
function process_record(id, seq,    len, gc, i, base, matches, min_l, id_pct) {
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

    printf "%s\t%d\t%.2f\t%.2f\n", id, len, gc_pct, id_pct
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

rm -f "$REF_TMP"

Rscript analyze_sequences.R "$METRICS_TSV"
