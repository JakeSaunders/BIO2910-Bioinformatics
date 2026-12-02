
# set up packages ----

## remove # and run once 
# install.packages("tidyverse","ggrepel","pheatmap")

library(tidyverse)
library(ggrepel)
library(pheatmap)

## Part 1: Look at the data ----
# vst: rows are genes (symbols), columns are samples, values are log-scale normalized expression
# meta: one row per sample, with columns describing the experiment
# de: one row per gene, log2FoldChange (treated vs untreated) and padj (FDR-adjusted p-value)
vst  <- read_csv("data/pasilla_vst.csv")
meta <- read_csv("data/pasilla_metadata.csv")
de   <- read_csv("data/pasilla_DE_results.csv") %>% drop_na(padj)

meta
dplyr::count(meta, condition, type)
dim(vst)

# QUESTION 1: read meta. Which column is the treatment, and which describes the sequencing?
# QUESTION 3 uses the count() table above.

## Part 2: PCA ----
pca <- vst %>% column_to_rownames("gene_id") %>% t() %>% prcomp()
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
var_exp

pca_df <- pca$x %>% as.data.frame() %>% rownames_to_column("sample") %>%
  left_join(meta, by = "sample")

ggplot(pca_df, aes(PC1, PC2, color = condition)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = sample), color = "black") +
  labs(x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)")) +
  theme_classic()

# QUESTION 2: recolor the plot with color = type. Then try color = condition and shape = type together.

## Part 3: Volcano plot ----
de <- de %>% mutate(status = case_when(
  padj < 0.05 & log2FoldChange >  1 ~ "Up",
  padj < 0.05 & log2FoldChange < -1 ~ "Down",
  TRUE ~ "Not significant"))

dplyr::count(de, status)

ggplot(de, aes(log2FoldChange, -log10(padj), color = status)) +
  geom_point(alpha = 0.5) +
  scale_color_manual(values = c(Down = "blue", Up = "red", "Not significant" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = de %>% filter(status != "Not significant") %>% slice_min(padj, n = 10),
                  aes(label = gene_id), color = "black") +
  theme_classic()

# QUESTION 5: look up the knocked-down gene
de %>% filter(gene_id == "ps")

# QUESTION 6: the ten labeled genes, ordered by fold change
de %>% filter(status != "Not significant") %>% slice_min(padj, n = 10) %>%
  dplyr::select(gene_id, log2FoldChange, padj) %>% arrange(log2FoldChange)

# QUESTION 8: how many genes were tested?
nrow(de)

## Part 4: Heatmap ----
top30 <- de %>% slice_min(padj, n = 30) %>% pull(gene_id)

mat   <- vst %>% filter(gene_id %in% top30) %>% column_to_rownames("gene_id") %>% as.matrix()
annot <- meta %>% column_to_rownames("sample") %>% dplyr::select(condition, type)

pheatmap(mat, scale = "row", annotation_col = annot)
