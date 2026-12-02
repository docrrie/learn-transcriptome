suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

res_DEG <- readRDS("data/processed/res_DEG.rds")

up <- subset(res_DEG, change == "up")$ENTREZID
down <- subset(res_DEG, change == "down")$ENTREZID
bg <- res_DEG$ENTREZID

run_ORA <- function(DEG_list, bg_list) {
  res_GO <- enrichGO(
    gene = DEG_list,
    universe = bg_list,
    OrgDb = org.Hs.eg.db,
    ont = "ALL",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    readable = TRUE
  )

  res_KEGG <- enrichKEGG(
    gene = DEG_list,
    universe = bg_list,
    pvalueCutoff = 1,
    qvalueCutoff = 1
  )

  return(list(res_GO, res_KEGG))
}

res_up <- run_ORA(up, bg)

res_down <- run_ORA(down, bg)

# dot plot
plot_dot <- function(res) {
  p1 <- dotplot(
    res_GO,
    showCategory = 10,
    orderBy = "GeneRatio",
    split = "ONTOLOGY",
  ) +
    facet_grid(ONTOLOGY ~ ., scales = 'free_y')

  # print(p1)

  p2 <- dotplot(
    res_KEGG,
    showCategory = 10,
    orderBy = "GeneRatio"
  )

  # print(p2)
  return(list(p1, p2))
}
