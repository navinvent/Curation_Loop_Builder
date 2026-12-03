## Every refusal path in Build_Curation_Loop.rmd, exercised against the REAL
## file. Definitions are extracted from the chunks; nothing is reimplemented.

## Run from the repo root:  Rscript tests/test_refusals.R
## Finds the Rmd relative to the working directory, so any clone works.
repo <- if (file.exists("Build_Curation_Loop.rmd")) "." else
        if (file.exists("../Build_Curation_Loop.rmd")) ".." else
        stop("run this from the repo root (or from tests/)", call. = FALSE)
rmd <- file.path(repo, "Build_Curation_Loop.rmd")
L <- readLines(rmd, warn = FALSE)
op <- grep("^```\\{r", L); cl <- grep("^```[[:space:]]*$", L)
lab <- trimws(sub("^```\\{r[ ,]*([^,}]*).*$", "\\1", L[op]))
chunk <- function(name) {
  i <- which(lab == name); s <- op[i[1]]; e <- cl[cl > s][1]
  paste(L[(s + 1):(e - 1)], collapse = "\n")
}

env <- new.env(parent = globalenv())
eval(parse(text = chunk("config")), envir = env)

## Section 1: take only the definitions, not the "Run it" part.
s1 <- chunk("section1-score-and-flag")
s1_defs <- sub("(?s)# -+\\n# Run it\\n.*$", "", s1, perl = TRUE)
stopifnot(nchar(s1_defs) < nchar(s1))
eval(parse(text = s1_defs), envir = env)

## Section 3: only the read_confirmed definition.
s3 <- chunk("section3-remove")
s3_defs <- sub("(?s)\\nconfirmed <- read_confirmed.*$", "", s3, perl = TRUE)
stopifnot(nchar(s3_defs) < nchar(s3))
eval(parse(text = s3_defs), envir = env)

pass <- 0L; fail <- 0L
chk <- function(desc, ok) {
  cat(if (ok) "PASS  " else "FAIL  ", desc, "\n", sep = "")
  if (ok) pass <<- pass + 1L else fail <<- fail + 1L
}
err <- function(expr) tryCatch({ force(expr); "NO ERROR" },
                               error = function(e) conditionMessage(e))

tmp <- tempfile("clb"); dir.create(tmp)
wcsv <- function(df, name) {
  p <- file.path(tmp, name); utils::write.csv(df, p, row.names = FALSE); p
}

cols <- env$cols

## ===================== the confirmation gate =====================
rc <- env$read_confirmed
assign("round_n", 1L, envir = environment(rc))

m_base <- data.frame(group_id = c("g1", "g2", "g3"), stringsAsFactors = FALSE)

p <- wcsv(cbind(m_base, composite_score = c(2, 1, 0)), "no_col.csv")
chk("manifest with no confirmed_remove column is refused by name",
    grepl("no 'confirmed_remove' column", err(rc(p, character(0)))))

p <- wcsv(cbind(m_base, confirmed_remove = c(NA, NA, NA)), "all_blank.csv")
chk("an entirely blank confirmed_remove reads as unreviewed, not as 'none'",
    grepl("unreviewed manifest", err(rc(p, character(0)))))

p <- wcsv(cbind(m_base, confirmed_remove = c("maybe", "", "")), "junk.csv")
chk("confirmed_remove = 'maybe' is refused rather than guessed",
    grepl("neither true nor false", err(rc(p, character(0)))))

p <- wcsv(cbind(m_base, confirmed_remove = c(TRUE, NA, FALSE)), "one_true.csv")
chk("one TRUE plus one blank yields exactly the one id, no NA",
    identical(rc(p, character(0)), "g1"))

p <- wcsv(cbind(m_base, confirmed_remove = c("YES", "no", "0")), "wordy.csv")
chk("YES/no/0 spellings are accepted",
    identical(rc(p, character(0)), "g1"))

p <- wcsv(cbind(m_base, confirmed_remove = c(TRUE, FALSE, FALSE)), "prot.csv")
chk("a protected group confirmed by hand is refused as a contradiction",
    grepl("listed in never_remove", err(rc(p, "g1"))))

p <- wcsv(cbind(m_base, confirmed_remove = c(FALSE, FALSE, FALSE)), "none.csv")
chk("all-FALSE is a valid 'remove nothing', not an error",
    identical(rc(p, character(0)), character(0)))

p <- wcsv(cbind(m_base, confirmed_remove = c(NA, NA, NA)), "fresh.csv")
chk("a manifest straight from Section 1 (all blank) is refused as unreviewed",
    grepl("unreviewed manifest", err(rc(p, character(0)))))

chk("a missing manifest is refused with the round named",
    grepl("manifest not found", err(rc(file.path(tmp, "nope.csv"), character(0)))))

## ===================== the panel =====================
rp <- env$read_panel
p <- wcsv(data.frame(set_name = "a", feature = "F1", weight = 0), "w0.csv")
chk("a zero panel weight is refused (it corrupts the denominator)",
    grepl("weight <= 0", err(rp(p))))

p <- wcsv(data.frame(set_name = "a", feature = "F1", weight = "heavy"), "wtxt.csv")
chk("a non-numeric panel weight is refused",
    grepl("non-numeric weight", err(rp(p))))

p <- wcsv(data.frame(set_name = "a", feature = "F1"), "wmiss.csv")
chk("a panel missing the weight column is refused",
    grepl("missing column", err(rp(p))))

p <- wcsv(data.frame(set_name = c("a", "a"), feature = c("F1", "F2"),
                     weight = c(2, 5)), "wdis.csv")
w <- NULL
withCallingHandlers(rp(p), warning = function(c) {
  w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
chk("disagreeing weights within one set warn rather than pick silently",
    any(grepl("more than one weight", w)))

## ===================== the members file =====================
rm_ <- env$read_members
p <- wcsv(data.frame(member_id = c("m1", "m1"), group_id = c("g1", "g2")),
          "dup.csv")
chk("a duplicated member id is refused (it would be counted twice)",
    grepl("more than once", err(rm_(p, cols))))

p <- wcsv(data.frame(wrong = "m1", other = "g1"), "badcols.csv")
chk("a members file with the wrong column names is refused, listing what it has",
    grepl("missing column", err(rm_(p, cols))))

## ===================== the values file =====================
rv <- env$read_values
p <- wcsv(data.frame(feature = c("F1", "F1"), m1 = c(1, 2)), "dupfeat.csv")
chk("a repeated feature is refused rather than arbitrarily deduplicated",
    grepl("repeats feature", err(rv(p))))

p <- wcsv(data.frame(feature = "F1", m1 = "n/a"), "txt.csv")
chk("a non-numeric member column is refused, naming the column",
    grepl("not numeric", err(rv(p))))

p <- wcsv(data.frame(feature = "F1"), "onecol.csv")
chk("a values file with no member columns is refused",
    grepl("at least one member column", err(rv(p))))

## ===================== scoring =====================
sg <- env$score_groups
mat <- matrix(rnorm(12), nrow = 3,
              dimnames = list(c("F1", "F2", "F3"), c("m1", "m2", "m3", "m4")))
mem_ok <- data.frame(member_id = c("m1", "m2", "m3", "m4"),
                     group_id = c("g1", "g1", "g2", "g2"),
                     stringsAsFactors = FALSE)
panel_ok <- list(long = data.frame(set_name = "s", feature = c("F1", "F2"),
                                   weight = 1, stringsAsFactors = FALSE),
                 weights = c(s = 1))

mem_bad <- data.frame(member_id = c("x1", "x2"), group_id = c("g1", "g1"),
                      stringsAsFactors = FALSE)
chk("zero overlap between the two input files is refused",
    grepl("no member appears in both", err(sg(mat, mem_bad, panel_ok, cols))))

panel_absent <- list(long = data.frame(set_name = "s", feature = c("Z1", "Z2"),
                                       weight = 1, stringsAsFactors = FALSE),
                     weights = c(s = 1))
chk("a panel whose features are all absent is refused",
    grepl("none of the", err(sg(mat, mem_ok, panel_absent, cols))))

sc <- sg(mat, mem_ok, panel_ok, cols)
chk("a single-set panel still returns a matrix-shaped result, not a vector",
    is.data.frame(sc) && nrow(sc) == 2 && "set_s" %in% names(sc))

## Constant feature must contribute 0, never NaN.
mat_flat <- mat; mat_flat["F1", ] <- 4
sc2 <- suppressMessages(sg(mat_flat, mem_ok, panel_ok, cols))
chk("a zero-variance feature yields a finite score, not NaN",
    all(is.finite(sc2$composite_score)))

## ===================== flagging =====================
fg <- env$flag_groups
sc3 <- data.frame(group_id = c("g1", "g2"), n_members = c(2L, 2L),
                  n_members_scored = c(2L, 2L),
                  composite_score = c(0.9, 0.1), stringsAsFactors = FALSE)
f <- suppressWarnings(fg(sc3, env$thresholds, "g1"))
chk("a protected group is never flagged even above the threshold",
    !f$flagged[f$group_id == "g1"] &&
    f$flag_reason[f$group_id == "g1"] == "PROTECTED_never_remove")
chk("confirmed_remove defaults to blank, not FALSE (three-state, fail closed)",
    all(is.na(f$confirmed_remove)))

w <- NULL
withCallingHandlers(fg(sc3, env$thresholds, "ghost"),
  warning = function(c) { w <<- c(w, conditionMessage(c))
                          invokeRestart("muffleWarning") })
chk("a never_remove entry matching no group warns about the typo",
    any(grepl("match no group", w)))

## ===================== never_remove parsing =====================
rn <- env$read_never_remove
p <- file.path(tmp, "nr.txt")
writeLines(c("# a comment", "", "g1   # trailing note", "  g2  ", "#g3"), p)
chk("never_remove.txt strips comments, blanks and whitespace",
    identical(rn(p), c("g1", "g2")))
chk("a missing never_remove.txt is empty, not an error",
    identical(rn(file.path(tmp, "absent.txt")), character(0)))

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail) quit(status = 1L)
