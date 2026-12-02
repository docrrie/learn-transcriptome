suppressPackageStartupMessages({
  library(tinyarray)
  library(EnhancedVolcano)
})

expr <- readRDS("data/processed/expr.rds")
pd <- readRDS("data/processed/pd.rds")

# differential expression analysis
res_DEG <- get_deg(
  exp = expr,
  group_list = pd$group,
  ids = NULL,
  logFC_cutoff = log2(1.3),
  pvalue_cutoff = 0.05,
  adjust = TRUE,
  entriz = TRUE
)

# volcano plot
# top_idx <- order(abs(res_DEG$logFC), decreasing = TRUE)[1:10]
# top_genes <- res_DEG$symbol[top_idx]

EnhancedVolcano(
  res_DEG,

  # lab = res_DEG$symbol,
  # selectLab = top_genes,
  lab = rep("", nrow(res_DEG)),

  x = "logFC",
  y = "adj.P.Val",

  pCutoff = 0.05,
  FCcutoff = log2(1.3),

  title = "",
  subtitle = "",
  caption = "",

  xlab = "log2 Fold Change",
  ylab = "-log10 adjusted P-value",

  legendLabels = c("", "", ""),
  legendPosition = "right",
  legendIconSize = 4
)


# save objects
saveRDS(
  res_DEG,
  file = "data/processed/res_DEG.rds",
)

write.csv(
  res_DEG,
  file = "results/tables/res_DEG.csv",
)
