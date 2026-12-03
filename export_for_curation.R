## export_for_curation.R
##
## Turns a single-cell object into the two CSVs Build_Curation_Loop.rmd reads.
## Optional: the loop itself has no Seurat or Bioconductor dependency, and this
## script is only sourced when you want to feed it from an object.
##
##   source("export_for_curation.R")
##   export_for_curation(
##     obj        = seurat_obj,
##     group_col  = "seurat_clusters",       # the cluster/batch column
##     panel_path = "score_panel.csv",        # features to export (see below)
##     out_dir    = "example_data"            # writes values.csv + members.csv
##   )
##
## WHY IT SUBSETS BY DEFAULT
## A full expression matrix is features x cells: 20,000 x 50,000 is a billion
## numbers and several GB as CSV. The loop only ever reads the features named in
## your panel, so by default this exports exactly those rows and nothing else.
## That turns a multi-GB export into a few hundred KB. Pass features = NULL to
## override, and expect it to refuse unless you also raise max_cells.
##
## WHAT IS AND IS NOT TESTED
## Everything below except `extract_matrix_and_meta()` is covered by
## tests/test_export.R, including a full round trip through the loop's own
## read_values()/read_members(). `extract_matrix_and_meta()` calls the object
## API itself and is NOT exercised by those tests, because they run without
## Seurat installed. It is deliberately small enough to check by eye, and it
## fails with a clear message rather than a wrong answer if the API differs.

# -----------------------------------------------------------------------------
# The only class-aware part. Returns list(mat, meta).
# -----------------------------------------------------------------------------

extract_matrix_and_meta <- function(obj, assay = NULL, layer = "data") {
  # A plain list is the test seam and also lets you bypass this entirely:
  #   export_for_curation(list(mat = m, meta = d), ...)
  if (is.list(obj) && all(c("mat", "meta") %in% names(obj))) {
    return(list(mat = obj$mat, meta = as.data.frame(obj$meta)))
  }

  cls <- class(obj)[1]

  if (inherits(obj, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE) &&
        !requireNamespace("Seurat", quietly = TRUE)) {
      stop("the object is a Seurat object but neither Seurat nor SeuratObject ",
           "is installed.", call. = FALSE)
    }
    getter <- if (requireNamespace("SeuratObject", quietly = TRUE)) {
      SeuratObject::GetAssayData
    } else {
      get("GetAssayData", envir = asNamespace("Seurat"))
    }
    args <- list(object = obj)
    if (!is.null(assay)) args$assay <- assay

    # Seurat v5 takes `layer`, v4 takes `slot`. Try layer, fall back to slot,
    # and say which worked rather than guessing silently.
    mat <- tryCatch(
      do.call(getter, c(args, list(layer = layer))),
      error = function(e) tryCatch(
        do.call(getter, c(args, list(slot = layer))),
        error = function(e2) stop(
          "could not read assay data as either layer= (Seurat v5) or slot= ",
          "(v4).\n  layer error: ", conditionMessage(e),
          "\n  slot error:  ", conditionMessage(e2), call. = FALSE)))
    return(list(mat = mat, meta = obj@meta.data))
  }

  if (inherits(obj, "SingleCellExperiment") ||
      inherits(obj, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("the object is a ", cls, " but SummarizedExperiment is not ",
           "installed.", call. = FALSE)
    }
    nm <- if (is.null(assay)) {
      an <- SummarizedExperiment::assayNames(obj)
      if ("logcounts" %in% an) "logcounts" else an[1]
    } else assay
    mat <- SummarizedExperiment::assay(obj, nm)
    return(list(mat = mat,
                meta = as.data.frame(SummarizedExperiment::colData(obj))))
  }

  stop("do not know how to read a '", cls, "'.\n",
       "  Supported: Seurat, SingleCellExperiment/SummarizedExperiment, or ",
       "list(mat = <matrix>, meta = <data.frame>).", call. = FALSE)
}

# -----------------------------------------------------------------------------
# Everything from here down is class-agnostic and tested.
# -----------------------------------------------------------------------------

#' Features named in a panel CSV, deduplicated and in file order.
panel_features <- function(panel_path) {
  if (!file.exists(panel_path)) {
    stop("panel file not found:\n  ", panel_path, call. = FALSE)
  }
  p <- utils::read.csv(panel_path, stringsAsFactors = FALSE)
  if (!"feature" %in% names(p)) {
    stop("the panel file has no 'feature' column:\n  ", panel_path,
         call. = FALSE)
  }
  f <- unique(trimws(as.character(p$feature)))
  f[nzchar(f) & !is.na(f)]
}

export_for_curation <- function(obj,
                                group_col,
                                panel_path = "score_panel.csv",
                                features   = NULL,
                                out_dir    = "example_data",
                                member_col = "member_id",
                                group_out  = "group_id",
                                carry      = character(0),
                                assay      = NULL,
                                layer      = "data",
                                max_cells  = 200000L,
                                digits     = 4L) {

  got  <- extract_matrix_and_meta(obj, assay = assay, layer = layer)
  mat  <- got$mat
  meta <- got$meta

  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("the expression matrix needs both rownames (features) and colnames ",
         "(cells).", call. = FALSE)
  }
  if (!group_col %in% names(meta)) {
    stop("'", group_col, "' is not a column of the object's metadata.\n",
         "  Available: ", paste(utils::head(names(meta), 25), collapse = ", "),
         if (length(names(meta)) > 25) ", ..." else "", call. = FALSE)
  }

  # --- which features -------------------------------------------------------
  if (is.null(features)) {
    features <- panel_features(panel_path)
    src <- paste0("panel (", basename(panel_path), ")")
  } else if (identical(features, NA)) {
    features <- rownames(mat)
    src <- "ALL features"
  } else {
    src <- "caller-supplied list"
  }

  present <- intersect(features, rownames(mat))
  missing <- setdiff(features, rownames(mat))
  if (!length(present)) {
    stop("none of the ", length(features), " requested features are in the ",
         "matrix.\n  Feature names are matched exactly - check case and any ",
         "prefix.\n  Matrix has e.g.: ",
         paste(utils::head(rownames(mat), 5), collapse = ", "), call. = FALSE)
  }
  if (length(missing)) {
    # Exported anyway for the features that exist. The loop warns again at
    # scoring time, so this is not the only place you hear about it - but it is
    # the earliest, and the cheapest place to fix a typo.
    warning(length(missing), " of ", length(features), " requested feature(s) ",
            "are not in the matrix and will be absent from the export: ",
            paste(utils::head(missing, 10), collapse = ", "),
            if (length(missing) > 10) ", ..." else "", call. = FALSE)
  }

  # --- which cells ----------------------------------------------------------
  cells <- intersect(colnames(mat), rownames(meta))
  if (!length(cells)) {
    # Some pipelines carry cell ids in a metadata column rather than rownames.
    stop("no cell is in both the matrix colnames and the metadata rownames.\n",
         "  If your cell ids live in a metadata column, set them as rownames ",
         "first:\n    rownames(meta) <- meta$your_cell_id_column",
         call. = FALSE)
  }
  dropped <- length(colnames(mat)) - length(cells)
  if (dropped > 0) {
    message("[export] ", dropped, " matrix column(s) have no metadata row and ",
            "were dropped.")
  }

  if (length(cells) > max_cells) {
    stop("this would export ", length(present), " features x ", length(cells),
         " cells.\n  That is past max_cells (", max_cells, "). Raise it ",
         "deliberately if you mean it - a CSV that size is slow to write and ",
         "slower to read.", call. = FALSE)
  }

  grp <- trimws(as.character(meta[cells, group_col]))
  keep <- nzchar(grp) & !is.na(grp) & grp != "NA"
  if (!all(keep)) {
    message("[export] ", sum(!keep), " cell(s) have a blank '", group_col,
            "' and were dropped.")
    cells <- cells[keep]
    grp   <- grp[keep]
  }
  if (!length(cells)) {
    stop("every cell has a blank '", group_col, "'.", call. = FALSE)
  }

  # --- write ----------------------------------------------------------------
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  sub <- mat[present, cells, drop = FALSE]
  # as.matrix only on the subset: densifying the whole sparse matrix first is
  # how this would run out of memory.
  sub <- as.matrix(sub)
  storage.mode(sub) <- "double"
  if (!is.null(digits)) sub <- round(sub, digits)

  values <- data.frame(feature = rownames(sub), sub,
                       check.names = FALSE, stringsAsFactors = FALSE)
  values_path <- file.path(out_dir, "values.csv")
  utils::write.csv(values, values_path, row.names = FALSE)

  members <- data.frame(member_id = cells, group_id = grp,
                        stringsAsFactors = FALSE)
  names(members) <- c(member_col, group_out)

  carry <- intersect(carry, names(meta))
  if (length(carry)) {
    extra <- meta[cells, carry, drop = FALSE]
    rownames(extra) <- NULL
    members <- cbind(members, extra)
  }
  members_path <- file.path(out_dir, "members.csv")
  utils::write.csv(members, members_path, row.names = FALSE)

  tally <- c(features_requested = length(features),
             features_exported  = length(present),
             features_missing   = length(missing),
             cells_exported     = length(cells),
             groups             = length(unique(grp)))
  print(tally)
  message("[export] features from ", src)
  message("[export] wrote ", values_path)
  message("[export] wrote ", members_path)
  message("[export] now set values_path / members_path in the CONFIG chunk, ",
          "and cols$group to \"", group_out, "\".")

  invisible(list(values = values_path, members = members_path, tally = tally))
}
