alpha <- 0.05
lfc <- log2(1.2)  # default


to_signif <- function(pvals) {
  as.character(symnum(pvals, corr = FALSE, na = FALSE, cutpoints = c(0,
    0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "n.s.")))
}

# rounding for heatmaps so display only 4 characters
custom_round <- function(x) {
  result <- x
  result[x < 1] <- round(x[x < 1], 2)
  result[x >= 1 & x < 10] <- round(x[x >= 1 & x < 10], 1)
  result[x >= 10] <- round(x[x >= 10], 0)
  result
}

colours_25_36_42 <- RColorBrewer::brewer.pal(3, "Dark2")[c(1, 3, 2)]
colours_23_28 <- RColorBrewer::brewer.pal(5, "Dark2")[c(5, 4)]
colours_clusters <- RColorBrewer::brewer.pal(8, "Dark2")
colours_heterozygosity <- RColorBrewer::brewer.pal(8, "Dark2")[c(6, 7, 8)]
