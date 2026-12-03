## Generates the synthetic example dataset shipped in example_data/.
##
## Run it from the repo root:  Rscript make_example_data.R
##
## Nothing here is real data. The numbers are drawn from rnorm() with a fixed
## seed, and the cohort is built to exhibit one specific behaviour: a group that
## is masked in round 1 and only becomes flaggable once the two worst offenders
## are gone. That is the case a single-pass filter misses, and the reason this
## tool is a loop.

set.seed(20261202)

out <- file.path("example_data")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

panel <- read.csv("score_panel.csv", stringsAsFactors = FALSE)
panel_features <- unique(panel$feature)

## Background features, so the panel is not the whole matrix - real data has
## thousands of genes the panel never mentions.
bg_features <- sprintf("GENE%04d", 1:160)
features <- c(panel_features, bg_features)

## 12 groups. The "lift" is how far that group's panel features sit above
## background, in arbitrary expression units.
groups <- sprintf("cluster_%02d", 1:12)
lift <- c(
  cluster_01 = 0.0,   # clean
  cluster_02 = 0.0,   # clean
  cluster_03 = 0.1,   # clean
  cluster_04 = 4.2,   # obvious contamination  -> high confidence, round 1
  cluster_05 = 0.0,   # clean
  cluster_06 = 3.9,   # obvious contamination  -> high confidence, round 1
  cluster_07 = 1.6,   # MASKED in round 1, flaggable in round 2
  cluster_08 = 0.0,   # clean
  cluster_09 = 2.1,   # scores high but is PROTECTED by never_remove.txt
  cluster_10 = 0.1,   # clean
  cluster_11 = 0.0,   # clean
  cluster_12 = 0.2    # clean
)
n_per_group <- c(
  cluster_01 = 52, cluster_02 = 44, cluster_03 = 61, cluster_04 = 23,
  cluster_05 = 48, cluster_06 = 19, cluster_07 = 35, cluster_08 = 57,
  cluster_09 = 28, cluster_10 = 40, cluster_11 = 46, cluster_12 = 33
)

members <- do.call(rbind, lapply(groups, function(g) {
  data.frame(
    member_id = sprintf("%s_m%03d", g, seq_len(n_per_group[[g]])),
    group_id  = g,
    stringsAsFactors = FALSE
  )
}))

mat <- matrix(
  rnorm(length(features) * nrow(members), mean = 5, sd = 1),
  nrow = length(features),
  dimnames = list(features, members$member_id)
)

## Apply each group's lift to the panel features only.
for (g in groups) {
  cols <- members$member_id[members$group_id == g]
  if (lift[[g]] != 0) {
    mat[panel_features, cols] <- mat[panel_features, cols] +
      rnorm(length(panel_features) * length(cols), mean = lift[[g]], sd = 0.45)
  }
}

## Two background features held constant, to show that features outside the
## panel never reach the score at all.
mat["GENE0001", ] <- 7
mat["GENE0002", ] <- 0

## One PANEL feature with no variance - a marker that was simply never
## detected. This is the realistic case, and it exercises the zero-variance
## branch in zscore_features(), which must contribute 0 rather than NaN. Without
## that branch a single undetected marker turns every group's score into NaN.
mat["HLA-DPA1", ] <- 0

values <- data.frame(feature = rownames(mat), round(mat, 4),
                     check.names = FALSE, stringsAsFactors = FALSE)

write.csv(values, file.path(out, "values.csv"), row.names = FALSE)
write.csv(members, file.path(out, "members.csv"), row.names = FALSE)

cat("wrote", file.path(out, "values.csv"), "-", nrow(values), "features x",
    nrow(members), "members\n")
cat("wrote", file.path(out, "members.csv"), "-", length(groups), "groups\n")
