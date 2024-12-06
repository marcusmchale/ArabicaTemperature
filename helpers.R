to_signif <- function(pvals) {
  as.character(symnum(pvals, corr = FALSE, na = FALSE, cutpoints = c(0,
    0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "n.s.")))
}

