# Bulk RNA-Seq Differential Gene Expression Analysis (`DESeq2`)

End-to-end differential expression pipeline and data visualization analyzing glucocorticoid response (`dexamethasone` vs. `control`) across human airway smooth muscle cell lines ($n = 8$ samples, 17,741 filtered genes).

## Key Findings
* **Sample Clustering (PCA):** Variance-stabilized PCA confirmed clear transcriptional separation between dexamethasone-treated and untreated samples across all four donor cell lines.
* **Differential Expression (`DESeq2`):** Identified hundreds of significantly upregulated and downregulated transcripts ($\text{padj} < 0.05$, $|\log_2\text{FC}| > 1$), led by *SPARCL1* (`ENSG00000152583`, $\log_2\text{FC} = 4.57$, $\text{padj} = 6.88 \times 10^{-132}$).

![Volcano Plot](volcano_plot.png)
![PCA Plot](pca_plot.png)

## Tools Used
* **Bioinformatics & Stats:** R, `DESeq2`, `airway` (Bioconductor)
* **Data Wrangling & Visualization:** `tidyverse` (`dplyr`, `ggplot2`)
