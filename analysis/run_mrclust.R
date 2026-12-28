d <- read.csv("data/revision_matched_pair.csv")
ids <- paste0("v", seq_len(nrow(d)))
fit <- function() {
  set.seed(20261212)
  mrclust::mr_clust_em(
    theta = d$y / d$x,
    theta_se = d$sy / abs(d$x),
    bx = d$x,
    by = d$y,
    bxse = d$sx,
    byse = d$sy,
    obs_names = ids,
    trait_search = FALSE
  )
}
valid <- fit()$results$best
pleiotropy <- fit()$results$best
stopifnot(identical(valid, pleiotropy))
write.csv(valid, "data/revision_mrclust.csv", row.names = FALSE)
