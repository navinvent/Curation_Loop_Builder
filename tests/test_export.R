## Tests for export_for_curation.R.
##
## Run from the repo root:  Rscript tests/test_export.R
##
## These run WITHOUT Seurat installed. The class-aware
## extract_matrix_and_meta() branch for Seurat/SingleCellExperiment is
## therefore NOT exercised here - see the note at the top of
## export_for_curation.R. Everything else is, including a full round trip
## through the loop's own read_values()/read_members()/score_groups().

repo <- if (file.exists("export_for_curation.R")) "." else
        if (file.exists("../export_for_curation.R")) ".." else
        stop("run this from the repo root (or from tests/)", call. = FALSE)

source(file.path(repo, "export_for_curation.R"))

## Pull the loop's own loaders out of the Rmd, so the round trip is tested
## against the real reader rather than a copy of it.
L <- readLines(file.path(repo, "Build_Curation_Loop.rmd"), warn = FALSE)
op <- grep("^```\\{r", L); cl <- grep("^```[[:space:]]*$", L)
lab <- trimws(sub("^```\\{r[ ,]*([^,}]*).*$", "\\1", L[op]))
getchunk <- function(n) { i <- which(lab == n); s <- op[i[1]]
                          e <- cl[cl > s][1]
                          paste(L[(s + 1):(e - 1)], collapse = "\n") }
loop <- new.env(parent = globalenv())
suppressMessages(eval(parse(text = getchunk("config")), envir = loop))
s1 <- getchunk("section1-score-and-flag")
eval(parse(text = sub("(?s)# -+\\n# Run it\\n.*$", "", s1, perl = TRUE)),
     envir = loop)

suppressPackageStartupMessages(library(Matrix))

pass <- 0L; fail <- 0L
chk <- function(desc, ok) {
  cat(if (ok) "PASS  " else "FAIL  ", desc, "\n", sep = "")
  if (ok) pass <<- pass + 1L else fail <<- fail + 1L
}
err <- function(expr) tryCatch({ force(expr); "NO ERROR" },
                               error = function(e) conditionMessage(e))

## ---------------------------------------------------------------- fixtures
set.seed(7)
feats <- c("PTPRC", "CD3D", "CD3E", "CD2", "TRAC", "CD14", "AIF1", "LYZ",
           "FCER1G", "C1QA", "C1QB", "C1QC", "CD74", "HLA-DRA", "HLA-DPA1",
           paste0("BG", 1:40))
cellids <- sprintf("cell_%03d", 1:60)
m <- matrix(rnorm(length(feats) * length(cellids), 5, 1),
            nrow = length(feats), dimnames = list(feats, cellids))
md <- data.frame(
  seurat_clusters = rep(c("c1", "c2", "c3", "c4"), each = 15),
  donor           = rep(c("d1", "d2"), 30),
  stringsAsFactors = FALSE
)
rownames(md) <- cellids
mock <- list(mat = m, meta = md)

od <- function(n) file.path(tempdir(), paste0("exp_", n))

## ---------------------------------------------------------------- happy path
o <- od("basic")
r <- suppressWarnings(suppressMessages(export_for_curation(
  mock, group_col = "seurat_clusters",
  panel_path = file.path(repo, "score_panel.csv"), out_dir = o)))

chk("writes values.csv and members.csv",
    file.exists(file.path(o, "values.csv")) &&
    file.exists(file.path(o, "members.csv")))

v <- utils::read.csv(file.path(o, "values.csv"), check.names = FALSE)
chk("exports only the panel's features, not the whole matrix",
    nrow(v) == 15 && !any(grepl("^BG", v$feature)))
chk("exports every cell as a column",
    ncol(v) == 1 + length(cellids))

mem <- utils::read.csv(file.path(o, "members.csv"), stringsAsFactors = FALSE)
chk("members.csv has member_id and group_id with one row per cell",
    identical(names(mem), c("member_id", "group_id")) &&
    nrow(mem) == length(cellids))

## ------------------------------------------------- THE ROUND TRIP (the point)
vm <- loop$read_values(file.path(o, "values.csv"))
chk("the loop's read_values() accepts the exported values.csv",
    is.matrix(vm) && nrow(vm) == 15 && ncol(vm) == 60)

mm <- loop$read_members(file.path(o, "members.csv"), loop$cols)
chk("the loop's read_members() accepts the exported members.csv",
    nrow(mm) == 60)

pnl <- loop$read_panel(file.path(repo, "score_panel.csv"))
sc <- suppressWarnings(suppressMessages(
  loop$score_groups(vm, mm, pnl, loop$cols)))
chk("score_groups() scores the exported data: one finite row per group",
    nrow(sc) == 4 && all(is.finite(sc$composite_score)))
chk("n_members sums back to the exported cell count",
    sum(sc$n_members) == 60)

## ---------------------------------------------------------------- sparse
sp <- as(m, "CsparseMatrix")
o <- od("sparse")
suppressWarnings(suppressMessages(export_for_curation(
  list(mat = sp, meta = md), group_col = "seurat_clusters",
  panel_path = file.path(repo, "score_panel.csv"), out_dir = o)))
v2 <- utils::read.csv(file.path(o, "values.csv"), check.names = FALSE)
chk("a sparse matrix exports identically to a dense one",
    isTRUE(all.equal(v2, v, tolerance = 1e-8)))

## ---------------------------------------------------------------- carry cols
o <- od("carry")
suppressWarnings(suppressMessages(export_for_curation(
  mock, group_col = "seurat_clusters",
  panel_path = file.path(repo, "score_panel.csv"), out_dir = o,
  carry = c("donor", "not_a_column"))))
mem2 <- utils::read.csv(file.path(o, "members.csv"), stringsAsFactors = FALSE)
chk("carry= brings extra metadata columns through and ignores absent ones",
    identical(names(mem2), c("member_id", "group_id", "donor")))
chk("carried metadata survives the loop's read_members()",
    "donor" %in% names(loop$read_members(file.path(o, "members.csv"),
                                         loop$cols)))

## ---------------------------------------------------------------- renaming
o <- od("rename")
suppressWarnings(suppressMessages(export_for_curation(
  mock, group_col = "seurat_clusters",
  panel_path = file.path(repo, "score_panel.csv"), out_dir = o,
  member_col = "cell", group_out = "cluster")))
mem3 <- utils::read.csv(file.path(o, "members.csv"), stringsAsFactors = FALSE)
chk("member_col/group_out rename the output columns",
    identical(names(mem3), c("cell", "cluster")))
chk("the loop reads the renamed columns when cols is set to match",
    nrow(loop$read_members(file.path(o, "members.csv"),
                           list(member = "cell", group = "cluster"))) == 60)

## ---------------------------------------------------------------- all features
o <- od("all")
suppressMessages(export_for_curation(
  mock, group_col = "seurat_clusters", features = NA, out_dir = o))
chk("features = NA exports every feature",
    nrow(utils::read.csv(file.path(o, "values.csv"))) == length(feats))

## ---------------------------------------------------------------- refusals
chk("an unsupported class is refused, naming it",
    grepl("do not know how to read a 'lm'",
          err(export_for_curation(structure(list(), class = "lm"),
                                  group_col = "x", out_dir = od("x")))))

chk("a group_col that is not a metadata column is refused, listing what is",
    grepl("not a column of the object's metadata",
          err(export_for_curation(mock, group_col = "nope",
                                  panel_path = file.path(repo, "score_panel.csv"),
                                  out_dir = od("x")))))

md_nr <- md; rownames(md_nr) <- paste0("other_", seq_len(nrow(md_nr)))
chk("zero cell-id overlap is refused with the rownames hint",
    grepl("set them as rownames",
          err(export_for_curation(list(mat = m, meta = md_nr),
                                  group_col = "seurat_clusters",
                                  panel_path = file.path(repo, "score_panel.csv"),
                                  out_dir = od("x")))))

chk("max_cells refuses an export that is too large",
    grepl("past max_cells",
          err(export_for_curation(mock, group_col = "seurat_clusters",
                                  panel_path = file.path(repo, "score_panel.csv"),
                                  out_dir = od("x"), max_cells = 10L))))

pnl_bad <- file.path(tempdir(), "nofeat.csv")
utils::write.csv(data.frame(set_name = "a", weight = 1), pnl_bad,
                 row.names = FALSE)
chk("a panel file with no feature column is refused",
    grepl("no 'feature' column",
          err(export_for_curation(mock, group_col = "seurat_clusters",
                                  panel_path = pnl_bad, out_dir = od("x")))))

pnl_ghost <- file.path(tempdir(), "ghost.csv")
utils::write.csv(data.frame(set_name = "a", feature = c("ZZZ1", "ZZZ2"),
                            weight = 1), pnl_ghost, row.names = FALSE)
chk("a panel whose features are all absent is refused, showing real names",
    grepl("none of the 2 requested features",
          err(export_for_curation(mock, group_col = "seurat_clusters",
                                  panel_path = pnl_ghost, out_dir = od("x")))))

pnl_part <- file.path(tempdir(), "part.csv")
utils::write.csv(data.frame(set_name = "a", feature = c("PTPRC", "ZZZ1"),
                            weight = 1), pnl_part, row.names = FALSE)
w <- NULL
suppressMessages(withCallingHandlers(
  export_for_curation(mock, group_col = "seurat_clusters",
                      panel_path = pnl_part, out_dir = od("part")),
  warning = function(cond) { w <<- c(w, conditionMessage(cond))
                             invokeRestart("muffleWarning") }))
chk("a partially-absent panel warns early but still exports what exists",
    any(grepl("not in the matrix", w)) &&
    nrow(utils::read.csv(file.path(od("part"), "values.csv"))) == 1)

m_nn <- m; dimnames(m_nn) <- NULL
chk("a matrix without dimnames is refused",
    grepl("needs both rownames",
          err(export_for_curation(list(mat = m_nn, meta = md),
                                  group_col = "seurat_clusters",
                                  panel_path = file.path(repo, "score_panel.csv"),
                                  out_dir = od("x")))))

md_blank <- md; md_blank$seurat_clusters <- NA_character_
chk("an all-blank group column is refused",
    grepl("every cell has a blank",
          err(export_for_curation(list(mat = m, meta = md_blank),
                                  group_col = "seurat_clusters",
                                  panel_path = file.path(repo, "score_panel.csv"),
                                  out_dir = od("x")))))

md_some <- md; md_some$seurat_clusters[1:5] <- NA
o <- od("someblank")
suppressWarnings(suppressMessages(export_for_curation(
  list(mat = m, meta = md_some), group_col = "seurat_clusters",
  panel_path = file.path(repo, "score_panel.csv"), out_dir = o)))
chk("cells with a blank group are dropped, not exported with a blank",
    nrow(utils::read.csv(file.path(o, "members.csv"))) == 55)

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail) quit(status = 1L)
