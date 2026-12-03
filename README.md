# BIO 393 FASTA Profiler

A single-command bioinformatics screening pipeline combining **Bash**, **awk**, and **R (`ggplot2`)** to evaluate FASTA sequences for length, GC content, reference/BLAST similarity, and statistical outliers.

## Usage

    chmod +x run_all_in_one.sh
    ./run_all_in_one.sh test_run.fasta

## Outputs
- **Terminal Reports:** `[STUDENT OUTPUT]`, `[RESEARCHER OUTPUT]`, and `[PREP / CLONING OUTPUT]`
- **`summary_table.tsv`:** Per-sequence metrics, match identity, and screening status
- **`summary_plot.png`:** Sequence length histogram with mean reference line and status color-coding
