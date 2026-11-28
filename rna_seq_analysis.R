if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("DESeq2", "airway"), update = FALSE, ask = FALSE)

library(DESeq2)
library(airway)
library(tidyverse)

data("airway")
as.data.frame(colData(airway)) %>%
  select(SampleName, cell, dex)
airway$dex <- relevel(airway$dex, ref = "untrt")
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"))
res_df <- as_tibble(res, rownames = "gene_id") %>%
  arrange(padj)
print(head(res_df, 10))

volcano_data <- res_df %>%
  filter(!is.na(padj)) %>%
  mutate(
    regulation = case_when(
      padj < 0.05 & log2FoldChange > 1  ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE                              ~ "Not Significant"
    )
  )


print(table(volcano_data$regulation))
ggplot(volcano_data, aes(x = log2FoldChange, y = -log10(padj), color = regulation)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(
    "Downregulated"   = "#2b8cbe",
    "Not Significant" = "gray75",
    "Upregulated"     = "#e34a33"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Differential Gene Expression: Dexamethasone vs. Control",
    x = "Log2 Fold Change (Treated / Untreated)",
    y = "-Log10 Adjusted P-Value",
    color = "Gene Status"
  ) +
  theme_classic()

vsd <- vst(dds, blind = FALSE)
plotPCA(vsd, intgroup = c("dex", "cell")) +
  labs(title = "PCA of Airway RNA-Seq Samples") +
  theme_classic()
