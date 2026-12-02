# if you need to review logarithms ----
## https://www.khanacademy.org/math/algebra2/x2ec2f6f830c9fb89:logs/x2ec2f6f830c9fb89:log-intro/a/intro-to-logarithms
## https://www.mathsisfun.com/algebra/logarithms.html

tens <- c( 0.00001, 0.0001, 0.001, 0.01, 0.1, 10, 100, 1000, 10000, 100000)
log10(tens)

twos <- c( 1/32, 1/16, 1/4, 1/2, 2, 4, 16, 32)
log(twos, base = 2)

# set up packages ----

## remove # and run once 
# install.packages("tidyverse","ggrepel","pheatmap")

library(tidyverse)
library(ggrepel)
library(pheatmap)

## Part 1: PCA of bulk RNA-seq (airway smooth muscle cells) ----
# Rows are genes, columns are samples. Values are log-scale normalized expression.
vst  <- read_csv("data/airway_vst.csv")
meta <- read_csv("data/airway_metadata.csv")

meta
dim(vst)

# prcomp wants samples as rows, so we transpose with t()
pca <- vst %>% column_to_rownames("gene_id") %>% t() %>% prcomp()

# percent of variance explained by each PC
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
var_exp

pca_df <- pca$x %>% as.data.frame() %>% rownames_to_column("sample") %>%
  left_join(meta, by = "sample")

ggplot(pca_df, aes(PC1, PC2, color = dex)) +
  geom_point(size = 4) +
  labs(x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)")) +
  theme_classic()

# QUESTION 1: change color = dex to color = cell. What changes?

## Part 2: Volcano plot ----
# One row per gene: log2FoldChange (treated vs untreated), padj (FDR-adjusted p-value)
de <- read_csv("data/airway_DE_results.csv") %>% drop_na(padj)

de <- de %>% mutate(status = case_when(
  padj < 0.05 & log2FoldChange >  1 ~ "Up",
  padj < 0.05 & log2FoldChange < -1 ~ "Down",
  TRUE ~ "Not significant"))

count(de, status)

ggplot(de, aes(log2FoldChange, -log10(padj), color = status)) +
  geom_point(alpha = 0.5) +
  scale_color_manual(values = c(Down = "blue", Up = "red", "Not significant" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = de %>% filter(status != "Not significant") %>% slice_min(padj, n = 10),
                  aes(label = gene_id), color = "black") +
  theme_classic()

# QUESTION 5: change the 1 in the status rule to 2 and rerun. How do the counts change?

## Part 3: Heatmap ----
top30 <- de %>% slice_min(padj, n = 30) %>% pull(gene_id)

mat <- vst %>% filter(gene_id %in% top30) %>% column_to_rownames("gene_id") %>% as.matrix()
annot <- meta %>% column_to_rownames("sample") %>% dplyr::select(dex, cell)

# scale = "row" converts each gene to a z-score so genes with different expression levels share one color scale
pheatmap(mat, scale = "row", annotation_col = annot)

# QUESTION 8: change n = 30 to n = 100. What happens to the readability?

## Part 4: PCA of single-cell RNA-seq (mouse brain) ----
sc  <- read_csv("data/zeisel_logcounts.csv")
scm <- read_csv("data/zeisel_metadata.csv")

dim(sc)   # 1,000 genes x 1,000 cells

pca_sc <- sc %>% column_to_rownames("gene") %>% t() %>% prcomp()
var_sc <- round(100 * pca_sc$sdev^2 / sum(pca_sc$sdev^2), 1)

pca_sc$x %>% as.data.frame() %>% rownames_to_column("cell") %>%
  left_join(scm, by = "cell") %>%
  ggplot(aes(PC1, PC2, color = level1class)) +
  geom_point(alpha = 0.6) +
  labs(x = paste0("PC1 (", var_sc[1], "%)"), y = paste0("PC2 (", var_sc[2], "%)")) +
  theme_classic()

# QUESTION 10: plot PC3 against PC4 instead.
pca_sc$x %>% as.data.frame() %>% rownames_to_column("cell") %>%
  left_join(scm, by = "cell") %>%
  ggplot(aes(PC3, PC4, color = level1class)) +
  geom_point(alpha = 0.6) +
  labs(x = paste0("PC3 (", var_sc[3], "%)"), y = paste0("PC4 (", var_sc[4], "%)")) +
  theme_classic()


## Bonus: the one thing 3D plots are actually good for ----

# install.packages("plotly")   # once
library(plotly)

### single cell ----
pca_sc$x %>% as.data.frame() %>% rownames_to_column("cell") %>%
  left_join(scm, by = "cell") %>%
  plot_ly(x = ~PC1, y = ~PC2, z = ~PC3, color = ~level1class,
          type = "scatter3d", mode = "markers",
          marker = list(size = 3, opacity = 0.7)) %>%
  layout(scene = list(
    xaxis = list(title = paste0("PC1 (", var_sc[1], "%)")),
    yaxis = list(title = paste0("PC2 (", var_sc[2], "%)")),
    zaxis = list(title = paste0("PC3 (", var_sc[3], "%)"))))

