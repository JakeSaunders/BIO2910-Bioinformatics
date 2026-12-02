# Instructor prep (do not post) ----
## set up enviroment ----
dir <- "."
setwd(dir)
dir.create("data", showWarnings = FALSE)

# BiocManager::install("airway")
# BiocManager::install("org.Hs.eg.db")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#BiocManager::install(c("scRNAseq", "scuttle", "scran"))
#BiocManager::install("pasilla")

library(tidyverse); library(airway); library(DESeq2); library(org.Hs.eg.db)

data(airway)
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds$dex <- relevel(dds$dex, "untrt")
dds <- DESeq(dds)
sym <- function(ids) coalesce(unname(mapIds(org.Hs.eg.db, ids, "SYMBOL", "ENSEMBL")), ids)
vst(dds, blind = TRUE) %>% assay() %>% as.data.frame() %>%
  mutate(gene_id = sym(rownames(.)), .before = 1) %>%
  distinct(gene_id, .keep_all = TRUE) %>% write_csv("data/airway_vst.csv")
colData(dds) %>% as.data.frame() %>% rownames_to_column("sample") %>%
  dplyr::select(sample, cell, dex) %>% write_csv("data/airway_metadata.csv")
results(dds, contrast = c("dex", "trt", "untrt")) %>% as.data.frame() %>%
  rownames_to_column("ensembl") %>% mutate(gene_id = sym(ensembl)) %>%
  distinct(gene_id, .keep_all = TRUE) %>% write_csv("data/airway_DE_results.csv")

library(scRNAseq); library(scuttle); library(scran)
set.seed(2910)
sce <- ZeiselBrainData() %>% logNormCounts()
top <- getTopHVGs(modelGeneVar(sce), n = 1000)
cells <- sample(ncol(sce), 1000)
logcounts(sce)[top, cells] %>% as.matrix() %>% as.data.frame() %>%
  rownames_to_column("gene") %>% write_csv("data/zeisel_logcounts.csv")
colData(sce)[cells, ] %>% as.data.frame() %>% rownames_to_column("cell") %>%
  dplyr::select(cell, level1class) %>% write_csv("data/zeisel_metadata.csv")


# homework ----
library(tidyverse); library(pasilla); library(DESeq2); library(org.Dm.eg.db)
dir.create("data", showWarnings = FALSE)

# Counts and sample annotation ship inside the pasilla package
cts <- system.file("extdata", "pasilla_gene_counts.tsv", package = "pasilla", mustWork = TRUE) %>%
  read.csv(sep = "\t", row.names = "gene_id") %>% as.matrix()
coldata <- system.file("extdata", "pasilla_sample_annotation.csv", package = "pasilla", mustWork = TRUE) %>%
  read.csv(row.names = 1)
coldata <- coldata[, c("condition", "type")]
rownames(coldata) <- sub("fb", "", rownames(coldata))
cts <- cts[, rownames(coldata)]
coldata$condition <- factor(coldata$condition, levels = c("untreated", "treated"))
coldata$type <- factor(coldata$type)

# Library type is in the design so the DE test accounts for it
dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = ~ type + condition)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

# FlyBase IDs to gene symbols; keep the ID when no symbol exists
sym <- function(ids) coalesce(unname(mapIds(org.Dm.eg.db, ids, "SYMBOL", "FLYBASE")), ids)

vst(dds, blind = TRUE) %>% assay() %>% as.data.frame() %>%
  mutate(gene_id = sym(rownames(.)), .before = 1) %>%
  distinct(gene_id, .keep_all = TRUE) %>% write_csv("data/pasilla_vst.csv")

colData(dds) %>% as.data.frame() %>% rownames_to_column("sample") %>%
  dplyr::select(sample, condition, type) %>% write_csv("data/pasilla_metadata.csv")

results(dds, contrast = c("condition", "treated", "untreated")) %>% as.data.frame() %>%
  rownames_to_column("flybase") %>% mutate(gene_id = sym(flybase)) %>%
  distinct(gene_id, .keep_all = TRUE) %>% write_csv("data/pasilla_DE_results.csv")

