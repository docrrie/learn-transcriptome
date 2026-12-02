suppressPackageStartupMessages({
  library(GEOquery) # get GEO data
  library(hugene10sttranscriptcluster.db) # annotate probes
  library(limma) # avereps(), normalizeBetweenArrays()
  library(sva) # ComBat
  library(FactoMineR) # PCA
  library(factoextra) # plot
  library(ggsci)
})

# get GEO data
read_GEO <- function(series) {
  eSet <- getGEO(series, destdir = 'data/raw', getGPL = FALSE)[[1]]

  expr <- exprs(eSet)
  pd <- pData(eSet)

  return(list(expr, pd))
}

GSE_32537 <- read_GEO("GSE32537")
expr_32537 <- GSE_32537[[1]]
pd_32537 <- GSE_32537[[2]]

GSE_110147 <- read_GEO("GSE110147")
expr_110147 <- GSE_110147[[1]]
pd_110147 <- GSE_110147[[2]]


# organize expression data
common <- intersect(
  rownames(expr_32537),
  rownames(expr_110147)
)

expr_32537_common <- expr_32537[common, , drop = FALSE]
expr_110147_common <- expr_110147[common, , drop = FALSE]

expr_combined <- cbind(
  expr_32537_common,
  expr_110147_common
)


# organize sample info
batch <- factor(c(
  rep("GSE32537", ncol(expr_32537_common)),
  rep("GSE110147", ncol(expr_110147_common))
))

lookup <- c(
  "IPF/UIP" = "case",
  "Idiopathic pulmonary fibrosis" = "case",
  "control" = "control",
  "Normal control" = "control"
)

group <- unname(c(
  lookup[pd_32537$`final diagnosis:ch1`],
  lookup[pd_110147$`disease state:ch1`]
))


sample_info <- data.frame(
  row.names = colnames(expr_combined), # 不稳健
  batch = factor(batch, levels = c("GSE32537", "GSE110147")),
  group = factor(group, levels = c("control", "case"))
)

sample_info <- na.omit(sample_info)


# probe to symbol
probe_symbol <- mapIds(
  hugene10sttranscriptcluster.db,
  keys = rownames(expr_combined),
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

symbol <- unname(probe_symbol[rownames(expr_combined)])
keep <- !is.na(symbol)
expr_anno <- expr_combined[keep, , drop = FALSE]
rownames(expr_anno) <- unname(probe_symbol[keep])

expr_combined_g <- avereps(
  expr_anno,
  ID = rownames(expr_anno)
)


# sample intersection
common_samples <- intersect(rownames(sample_info), colnames(expr_combined_g))
expr_before <- expr_combined_g[, common_samples, drop = FALSE]
sample_info <- sample_info[common_samples, , drop = FALSE]


# correction
mod <- model.matrix(~group, data = sample_info)

expr_after <- ComBat(
  dat = expr_before,
  batch = sample_info$batch,
  mod = mod
)


# box plot
plot_box <- function(expr, sample_info) {
  expr_long <- stack(as.data.frame(expr))
  colnames(expr_long) <- c("value", "sample")

  expr_long$batch <- factor(
    sample_info$batch[
      match(expr_long$sample, colnames(expr))
    ]
  )

  p <- ggplot(expr_long, aes(x = sample, y = value, colour = batch)) +
    geom_boxplot(
      outlier.shape = NA
    ) +
    scale_colour_npg() +
    labs(
      x = "",
      y = "Expression",
      colour = "Batch"
    ) +
    theme(
      text = element_text(family = "Arial"),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 0.5,
        margin = margin(t = -10),
        size = 6
      )
    )

  return(p)
}

plot_box(expr_before, sample_info)
plot_box(expr_after, sample_info)

# PCA plot
plot_pca <- function(expr, sample_info) {
  res_pca <- PCA(t(expr), scale.unit = FALSE, graph = FALSE)

  p <- fviz_pca_ind(
    res_pca,
    habillage = sample_info$`batch`,
    addEllipses = TRUE,
    ellipse.level = 0.95,
    label = "none",
    title = ""
  ) +
    scale_colour_npg() +
    scale_fill_npg() +
    theme(text = element_text(family = "Arial"))

  return(p)
}

plot_pca(expr_before, sample_info)
plot_pca(expr_after, sample_info)


# save objects
saveRDS(expr_after, file = "data/processed/expr.rds")
saveRDS(sample_info["group"], file = "data/processed/pd.rds")
write.csv(sample_info, file = "results/tables/sample_info.csv")
