library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
input_file <- ifelse(length(args) >= 1, args[1], "sequence_metrics.tsv")

df <- read.delim(input_file, header = TRUE, stringsAsFactors = FALSE)

if (nrow(df) == 0) {
  stop("No sequences found in input metrics file.")
}

total_seqs <- nrow(df)
mean_len   <- round(mean(df$length, na.rm = TRUE), 1)
sd_len     <- if (total_seqs > 1) round(sd(df$length, na.rm = TRUE), 1) else 0.0
mean_gc    <- round(mean(df$gc_percent, na.rm = TRUE), 2)
mean_id    <- round(mean(df$identity_percent, na.rm = TRUE), 2)

df$status <- ifelse(
  df$length < (0.7 * mean_len) | abs(df$gc_percent - mean_gc) > 10,
  "FLAGGED",
  "OK"
)

cat("\n====================================================\n")
cat("[STUDENT OUTPUT] — Quick Lab Summary\n")
cat("====================================================\n")
cat(sprintf("Total Sequences:   %d\n", total_seqs))
cat(sprintf("Mean Length:       %.1f bp (SD: %.1f)\n", mean_len, sd_len))
cat(sprintf("Mean GC Content:   %.2f%%\n", mean_gc))
cat(sprintf("Mean Ref Identity: %.2f%%\n", mean_id))
cat("Summary Plot:      summary_plot.png\n")

cat("\n====================================================\n")
cat("[RESEARCHER OUTPUT] — Detailed Screening & Alignment\n")
cat("====================================================\n")
for (i in seq_len(nrow(df))) {
  cat(sprintf(
    "%-20s | Length: %4d bp | GC: %5.2f%% | Identity: %5.2f%% | Status: %s\n",
    df$seq_id[i], df$length[i], df$gc_percent[i], df$identity_percent[i], df$status[i]
  ))
}
cat("====================================================\n\n")

p <- ggplot(df, aes(x = reorder(seq_id, length), y = length, fill = status)) +
  geom_col(width = 0.65) +
  geom_hline(yintercept = mean_len, linetype = "dashed", color = "#0F172A", linewidth = 0.8) +
  coord_flip() +
  scale_fill_manual(values = c("OK" = "#0D9488", "FLAGGED" = "#D97706")) +
  labs(
    title = "Sequence Length Distribution & Outlier Screening",
    subtitle = sprintf("Dashed line = Mean length (%.1f bp) | Mean GC = %.2f%%", mean_len, mean_gc),
    x = "Sequence ID",
    y = "Length (bp)",
    fill = "Screening Status"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", color = "#0F172A"),
    legend.position = "top"
  )

ggsave("summary_plot.png", plot = p, width = 8, height = 5, dpi = 300)
