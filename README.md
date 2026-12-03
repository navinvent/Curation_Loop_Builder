# Curation Loop Builder

Score groups, flag the suspicious ones, confirm by hand, remove only what you
confirmed, then rescore. Repeat until nothing is flagged.

A tool for the step that sits *before* the packaged tools: deciding which
clusters, samples or batches are contamination and should not be in the
analysis at all. The decision lives in a CSV you edit, not in a threshold
buried in a script, and nothing is ever removed because a number crossed a
line.

---

## Table of contents

- [What this actually does](#what-this-actually-does)
- [Why it is a loop](#why-it-is-a-loop)
- [Requirements](#requirements)
- [Files in this repo](#files-in-this-repo)
- [Quick start](#quick-start)
- [Full walkthrough](#full-walkthrough)
- [Input format](#input-format)
- [`score_panel.csv` columns](#score_panelcsv-columns)
- [`never_remove.txt` format](#never_removetxt-format)
- [Manifest columns](#manifest-columns)
- [Configuration reference](#configuration-reference)
- [What this refuses to do](#what-this-refuses-to-do)
- [Output structure](#output-structure)
- [Troubleshooting](#troubleshooting)
- [Related packages](#related-packages)
- [Citing this repository](#citing-this-repository)
- [License](#license)

---

## What this actually does

You have **members** assigned to **groups**, and some groups should not be
there. Cells in clusters where one cluster is infiltrating immune cells. Samples
in batches where one batch is a failed run. Patients at sites where one site
mis-enrolled. The vocabulary is deliberately abstract because the loop does not
care which it is.

One pass works like this:

1. **Score.** Every group is scored against a panel of features you define in
   `score_panel.csv`. Features are z-scored across members first, each panel set
   is averaged, and the sets are combined as a weighted mean.
2. **Flag.** Groups at or above `composite_flag` are proposed for removal.
   Groups listed in `never_remove.txt` are scored and shown but never proposed.
3. **Write.** A manifest lands at
   `output/removal_manifest_round<N>.csv`, with `confirmed_remove` **blank** on
   every row.
4. **Stop.** You open the manifest and decide. This is the whole point.
5. **Remove.** Only rows where you set `confirmed_remove = TRUE` are removed.
   The survivors are written to a new file; your input is never modified.
6. **Rescore.** Raise `round_n` and go again, now scoring only the survivors.

The threshold proposes. The CSV decides. Those are different jobs and this tool
keeps them apart.

---

## Why it is a loop

Two reasons, and they are worth keeping apart.

The first applies to any curation loop: **a human has to sign off, and removal
is destructive.** That alone forces a stop-and-review step, which is why this
cannot be a single automated function call.

The second is specific to how this tool scores: **removing a group changes
every remaining group's score.** Features are z-scored across members, so a
score is relative to the cohort — and the cohort just got smaller. That is what
makes a second round able to discover something the first could not, rather than
simply re-confirming it.

The shipped example dataset demonstrates it. These are the real numbers from
`make_example_data.R`, with `composite_flag = 0.60`:

| group | round 1 | round 2 | round 3 | |
|---|---|---|---|---|
| cluster_04 | **2.130** | *removed* | — | flagged round 1 |
| cluster_06 | **2.052** | *removed* | — | flagged round 1 |
| cluster_09 | 0.915 | 1.484 | 1.624 | **never flagged** — in `never_remove.txt` |
| cluster_07 | 0.510 | **0.944** | *removed* | **missed in round 1, caught in round 2** |
| best of the other 8 | −0.248 | −0.066 | — | clean |

`cluster_07` is contaminated in exactly the same way in both rounds. Nothing
about it changed. It scored 0.510 in round 1 — below the 0.60 threshold —
because clusters 04 and 06 were so extreme that they inflated the standard
deviation every other group was measured against. Remove those two, and
cluster_07 stands out at 0.944.

**A single-pass filter misses it.** And it is not a tuning problem you can fix
by lowering the threshold: drop it to 0.5 and you catch cluster_07 in round 1,
but you also catch cluster_09 at 0.915 — which is the biology you are studying,
not contamination. No single threshold separates them in round 1. Two rounds
does, with room to spare. The masking is structural, and iterating is the fix.

Note also what happens to cluster_09: 0.915 → 1.484 → 1.624. Its score climbs
every round as the contamination around it is stripped away. Without
`never_remove.txt` it would become the most suspicious group in the cohort by
round 3, and a tired analyst would eventually delete the result.

To reproduce the table: `Rscript make_example_data.R`, then run the loop.

### Relative scoring is a choice, and it is the reason rounds work here

This tool takes your group labels as given and never changes them. It has no
embedding, no neighbour graph and no way to regroup members — so the *only*
route by which a later round can surface something new is the scoring coupling
above. With absolute scoring (each group's mean, independent of every other
group) a second round would return the identical number for every surviving
group, and iterating would be pointless.

That is the trade-off, stated plainly:

| | relative (this tool) | absolute |
|---|---|---|
| a group's score depends on | the whole cohort | only its own members |
| thresholds portable across datasets | yes — in SD units | no — tied to assay scale and normalisation |
| later rounds can discover new candidates | yes | no, unless something regroups the members |
| a mostly-contaminated cohort | no clean baseline, breaks down | still works |

A threshold from one mode is meaningless in the other. If you are porting
settings from a pipeline that scores absolute means, do not carry the numbers
over — re-read the distribution Section 2 prints and set them again.

### When this is the wrong tool

**If the contamination is spread within your groups rather than concentrated in
whole groups, this cannot help you.** It removes whole groups and never splits
one. A pipeline that re-clusters its survivors after each removal has a
genuinely different and often stronger mechanism: regrouping lets a cluster that
was a mix of clean and contaminated members separate into a clean one and an
obviously bad one. If that is your situation, the loop you want runs inside your
clustering pipeline, not here.

Use this when the unit of contamination *is* the group: a failed batch, a
mis-enrolled site, a cluster that is wholly the wrong cell type.

This is also why the loop is not a `for` loop and cannot be. You are the loop
condition.

---

## Requirements

R, and:

```r
install.packages(c("dplyr", "tidyr", "readr", "ggplot2", "tibble"))
```

No Bioconductor, no Seurat, no single-cell dependency. The input is two CSVs.
If your data lives in a `SingleCellExperiment` or a `Seurat` object, export the
assay matrix and the metadata and you are done — see
[Input format](#input-format).

---

## Files in this repo

| file | what it is |
|---|---|
| `Build_Curation_Loop.rmd` | the tool. CONFIG + four sections. Run the chunks in order. |
| `score_panel.csv` | **you edit this.** What counts as evidence of contamination. |
| `never_remove.txt` | **you edit this.** Groups that must never be proposed. |
| `make_example_data.R` | generates `example_data/` — a synthetic 175-feature × 486-member cohort that exhibits the masking above. Run it once. |
| `export_for_curation.R` | optional bridge: Seurat / SingleCellExperiment object → the two CSVs. Not needed if your data is already tabular. |
| `removal_manifest.example.csv` | what a manifest looks like as written, before anyone edits it. Not read by anything. |
| `tests/test_refusals.R` | 27 tests covering every refusal below. `Rscript tests/test_refusals.R`. |
| `tests/test_export.R` | 24 tests for the bridge, including a round trip back through the loop's own readers. `Rscript tests/test_export.R`. |

`example_data/` and `output/` are both gitignored — the example data is
generated rather than shipped, so it is always reproducible from the seed. So
is any `members.csv` or `values.csv` at the repo root, which means pointing
CONFIG at real data in place cannot commit it by accident.

---

## Quick start

```r
# 1. generate the example data
#    Rscript make_example_data.R

# 2. open Build_Curation_Loop.rmd, set base_dir in CONFIG, run CONFIG

# 3. run Section 1  -> writes output/removal_manifest_round1.csv
# 4. run Section 2  -> prints the decision table and the score plot
# 5. open the manifest, set confirmed_remove = TRUE on cluster_04 and cluster_06
# 6. run Section 3  -> removes them, writes the survivors

# 7. set round_n <- 2 in CONFIG, re-run CONFIG, then Section 1
#    cluster_07 is now flagged at 0.98. That is the point.

# 8. repeat until Section 1 flags nothing. Section 4 reports the whole run.
```

---

## Full walkthrough

### Step 0: get your data into two CSVs

See [Input format](#input-format). Two files: a feature × member matrix, and a
member → group table.

### Step 1: decide what counts as contamination

Edit `score_panel.csv`. This is the first real decision and it belongs in a
file, not in the script. Each `set_name` is one independent line of evidence,
with a `weight` for how much it counts.

The shipped panel screens for immune infiltration with five sets — `pan_immune`
(weight 3), `lymphoid`, `myeloid` (2 each), `complement`, `mhc_class_ii` (1
each). Replace it entirely for your own question. QC metrics work as well as
marker genes: a panel of `percent_mito`, `n_genes_detected` and `doublet_score`
screens for low-quality clusters rather than immune ones, and the tool does not
know the difference.

### Step 2: set the thresholds, after one look

Run Section 1 and Section 2 once with the defaults, look at the printed score
distribution, *then* set `composite_flag` and `high_confidence`. The scores are
in units of "mean standard deviations above the cohort mean, averaged over the
panel" — they are not fractions and not probabilities, and the useful range
depends entirely on your panel and cohort. Guessing first is wasted effort.

### Step 3: run Section 1

Scores everything, flags candidates, writes `scores_round1.csv` and
`removal_manifest_round1.csv`. Removes nothing. Prints a tally:

```
      groups_scored          members_in members_with_values          panel_sets
                 12                 486                 486                   5
          protected             flagged  of_which_high_conf   already_confirmed
                  1                   2                   2                   0
```

Every number the decision rests on, in one place. `members_in` and
`members_with_values` differing means some members have no column in the values
file; `protected` counts `never_remove.txt` hits.

### Step 4: run Section 2 and actually read it

Prints the full table sorted by score, the distribution, and a bar plot with
both thresholds drawn on it. Changes no files. This is the step the whole tool
exists to make possible — if you skip it you have an unreviewed automated
filter with extra steps.

### Step 5: edit the manifest

Open `output/removal_manifest_round1.csv`, set `confirmed_remove` to `TRUE` on
the groups you want gone, save.

Three things worth knowing:

- **`confirmed_remove` starts blank, not `FALSE`.** Section 3 refuses a
  manifest where every value is still blank — see
  [Manifest columns](#manifest-columns). To remove nothing this round on
  purpose, set at least one row to `FALSE`.

- **You can confirm a group that was not flagged.** The flag is a suggestion.
  If you look at the plot and a group at 0.55 is obviously contamination, set it
  to `TRUE`. The manifest is the decision, not the threshold.
- **A group you decided to keep belongs in `never_remove.txt`**, not just left
  `FALSE`. Otherwise it is proposed again next round, and you make the same
  decision every round until the round you make it wrong.

### Step 6: run Section 3

Reads the manifest, removes only confirmed groups, writes
`members_round1_surviving.csv` and appends to `round_log.csv`. Your input files
are never touched.

### Step 7: raise `round_n` and repeat

Set `round_n <- 2`, re-run CONFIG, then Section 1. It now scores only the
survivors. Keep going until Section 1 flags nothing.

### Step 8: run Section 4

The convergence report across every round, with the fraction of members
retained and an explicit verdict: converged, stopped by you, or not converged.
It also warns if you changed the thresholds mid-run, because that makes the
rounds non-comparable and belongs in your methods.

---

## Input format

**`values.csv`** — features in rows, members in columns. First column is the
feature name; every other column header is a member id.

```csv
feature,cell_001,cell_002,cell_003
PTPRC,5.21,8.94,5.03
CD3D,4.88,9.12,5.33
GENE0001,5.02,4.97,5.11
```

This is the orientation a counts matrix or a QC table already has. Features not
mentioned in the panel are ignored, so there is no need to subset first.

**`members.csv`** — one row per member.

```csv
member_id,group_id
cell_001,cluster_01
cell_002,cluster_04
cell_003,cluster_01
```

Any extra columns are carried through to the survivor file untouched, so sample
or donor annotation survives the loop. Rename the two required columns via
`cols` in CONFIG if yours differ.

### Exporting from a Seurat or SingleCellExperiment object

Use the bridge rather than rolling it by hand:

```r
source("export_for_curation.R")

export_for_curation(
  obj        = seurat_obj,
  group_col  = "seurat_clusters",     # the cluster / batch / site column
  panel_path = "score_panel.csv",     # exports only these features
  out_dir    = "example_data",
  carry      = c("donor", "orig.ident")   # optional, survives to the output
)
```

It writes `values.csv` and `members.csv` in the shape above and prints a tally
of features requested / exported / missing and cells exported.

**It subsets to your panel's features by default, and that is the point.** A
full matrix is features × cells — 20,000 × 50,000 is a billion numbers and
several GB as CSV. The loop only ever reads the features your panel names, so
exporting those rows turns a multi-GB write into a few hundred KB. `features =
NA` exports everything and will refuse unless you also raise `max_cells`.

Do **not** do this by hand with `as.matrix(GetAssayData(obj))` — that densifies
the entire sparse matrix before any subsetting and is the usual way this runs a
machine out of memory. The bridge subsets first, then densifies only the slice.

It handles Seurat v5 (`layer=`) and v4 (`slot=`), sparse and dense matrices,
`SingleCellExperiment`/`SummarizedExperiment`, or a plain
`list(mat = <matrix>, meta = <data.frame>)` if you would rather assemble the
pieces yourself.

**What is tested:** `tests/test_export.R` covers the shaping, the refusals and a
full round trip — export, then read it back with the loop's own
`read_values()`, `read_members()` and `score_groups()`. The one function that
touches the object API itself, `extract_matrix_and_meta()`, is **not** covered,
because those tests run without Seurat installed. It is kept small enough to
check by eye and fails with an explicit message rather than a wrong answer if
the API differs from what it expects.

---

## `score_panel.csv` columns

| column | meaning |
|---|---|
| `set_name` | the line of evidence this feature belongs to. Features within a set are averaged. |
| `feature` | the feature name, matched **exactly** against the values file's first column. |
| `weight` | how much this set counts in the weighted mean. Repeated on each of the set's rows. |

Weights are per *set*, not per feature, so the value is repeated on every row of
a set; the first is used and a disagreement warns. A weight of `0` is refused —
to silence a set, delete its rows, because a zero weight makes the composite's
denominator misreport how much evidence went into it.

Features in the panel but absent from the values file are dropped with a warning
naming them, and each set is averaged over only what is present. They are **not**
scored as zero, which would silently dilute the set.

---

## `never_remove.txt` format

One group id per line. Blank lines ignored, `#` starts a comment, trailing
comments are stripped:

```
cluster_09   # checked 2026-03-12, genuinely co-expresses the panel
cluster_14
```

A listed group is still scored and still shown in the review table — it is just
never flagged, and Section 3 refuses to remove it even if someone sets
`confirmed_remove = TRUE` on its row by hand. That refusal is deliberate: the
protected list is a standing decision and a single session's typo should not
override it.

An entry matching no group only warns. That is expected once a group has been
removed in an earlier round.

---

## Manifest columns

Written by Section 1, edited by you, read by Section 3.

| column | meaning |
|---|---|
| `group_id` | the group. |
| `n_members` | members in the group. |
| `n_members_scored` | members that also have a column in the values file. Differs from `n_members` when the two inputs disagree. |
| `composite_score` | the weighted mean across panel sets. |
| `set_<name>` | one column per panel set, so you can see *which* evidence drove the score. |
| `protected` | in `never_remove.txt`. |
| `high_confidence` | at or above `high_confidence`. |
| `flagged` | at or above `composite_flag` and not protected. |
| `flag_reason` | `PROTECTED_never_remove`, `HIGH_CONFIDENCE`, `over_composite_flag`, or `none`. |
| **`confirmed_remove`** | **the only column Section 3 acts on.** Starts blank. |

`confirmed_remove` has three states, not two:

| value | meaning | Section 3 |
|---|---|---|
| blank | nobody has looked at this row | **refuses the whole manifest** |
| `FALSE` | looked at it, keeping it | proceeds |
| `TRUE` | looked at it, remove it | removes it |

Blank rather than `FALSE` is deliberate. If a fresh manifest arrived pre-filled
with `FALSE`, it would be byte-identical to one a human reviewed and cleared —
so the "unreviewed" check could never fire, and the convergence report would
credit you with a decision you never made. Skipping a round is itself a
decision: set one row to `FALSE` and Section 3 will proceed, logging a
zero-removal round.

`TRUE`/`FALSE`/`YES`/`NO`/`T`/`F`/`1`/`0` are all understood, in any case, so a
spreadsheet round-trip will not break it.

Section 1 **will not overwrite an existing manifest**, because it may carry your
confirmations. Re-running Section 1 says so and reports how many confirmations
the existing file holds. To regenerate it, delete it by hand.

---

## Configuration reference

| variable | meaning |
|---|---|
| `base_dir` | absolute path to this repo. No default can work; set it first. |
| `out_dir` | where manifests and figures land. Point it at a project folder to keep outputs out of the repo. |
| `values_path`, `members_path` | the two inputs. |
| `cols$member`, `cols$group` | column names in the members file. |
| `panel_path` | `score_panel.csv`. |
| `thresholds$composite_flag` | at or above this, a group is flagged. |
| `thresholds$high_confidence` | at or above this, it is marked high confidence too. |
| `never_remove_path` | `never_remove.txt`. |
| `round_n` | which round this is. Raise by one per pass. |
| `max_rounds` | refuse to run past this. Default 6. |

---

## What this refuses to do

Each of these is a `stop()` or a refusal, and each exists because the
alternative fails quietly. `tests/test_refusals.R` has 26 tests covering them,
run against the real file rather than a copy of the logic.

- **Remove anything without `confirmed_remove`.** If the column is absent, it
  stops and tells you to add it. It does not index the missing column — that
  returns `NULL`, and coercing `NULL` gives `logical(0)`, which would turn
  "nobody has reviewed this" into "nothing to remove" and walk straight through
  the one gate that needs a human.
- **Act on a manifest nobody has opened.** `confirmed_remove` is written blank,
  and an all-blank column stops the run. An unreviewed manifest and a reviewed
  one with nothing confirmed are genuinely different states, and conflating
  them is how an automated filter ends up wearing a review step as a costume.
- **Guess at `confirmed_remove = "maybe"`.** `TRUE`/`FALSE`/`YES`/`NO`/`1`/`0`
  are understood; anything else stops rather than picking a direction.
- **Drop blank rows into the removal list.** `ids[confirmed]` with logical
  indexing returns `NA` for every blank row, feeding an `NA` group id into the
  removal. It uses `which()`.
- **Remove a protected group**, even if confirmed by hand.
- **Remove every remaining member.**
- **Overwrite a manifest that may hold your decisions.**
- **Score a feature that is not in the data as zero**, or let a zero-variance
  feature produce `NaN` and poison every score.
- **Accept a duplicated member id** (counted twice) or a repeated feature
  (which of the two?).
- **Run past `max_rounds`.** A loop that has not converged in six rounds is
  usually scoring something that is not contamination.

---

## Output structure

```
output/
  scores_round1.csv                  every group, every set score, flags
  removal_manifest_round1.csv        the decision file - you edit this
  scores_round1.png                  score plot with thresholds drawn
  members_round1_surviving.csv       input for round 2
  scores_round2.csv
  ...
  round_log.csv                      one row per round, for Section 4
  convergence.png
  session_info.txt
```

Every artifact is round-suffixed, so no round can overwrite another's evidence
and a wrong removal in round 3 can be traced without re-running round 1.

---

## Troubleshooting

**"no member appears in both input files"** — the values file's column headers
must match the members file's `member_id` values exactly. A common cause is R
mangling the headers on read; `check.names = FALSE` when you export.

**"N member(s) in the values file are not in this round's membership"** from
round 2 on — expected, not a problem. The values file still holds every original
member while the membership has shrunk to the survivors.

**Everything scores near zero and nothing is flagged** — scores are relative to
the cohort. If most of your groups are contaminated, there is no clean baseline
to stand out against, and this tool is the wrong shape for the problem.

**One group has an enormous score and everything else is flat** — that is the
masking case. Remove it and rescore before concluding the rest are clean.

**Section 4 says "stopped by you" rather than converged** — Section 1 flagged
groups and you confirmed none. If they are keepers, put them in
`never_remove.txt`; the next run will then report a clean convergence.

---

## Related packages

This tool deliberately does not do what these already do, and sits upstream of
them — they consume curated cluster labels, which is what this produces:

- [**SoupX**](https://github.com/constantAmateur/SoupX) — estimates and removes
  ambient mRNA contamination. Uses cluster information; does not curate it.
- [**DecontX**](https://bioconductor.org/packages/decontX/) — decontaminates
  ambient RNA; its accuracy depends on the cluster labels you give it.
- [**clusterExperiment**](https://bioconductor.org/packages/clusterExperiment/)
  — sequential clustering that iteratively removes clusters and re-clusters,
  automated, with no confirmation step.
- [**clustifyr**](https://github.com/rnabioco/clustifyr),
  [**CIPR**](https://github.com/atakanekiz/CIPR-Package) — assign cell-type
  identities to clusters. Useful for deciding *what* a flagged cluster is;
  neither curates nor removes.

If you want automated decontamination, use those. This is for the case where a
human has to sign off on what gets deleted.

---

## Citing this repository

If this tool is useful, cite it via `CITATION.cff`, or:

> Balagopal, N. K. *Curation Loop Builder*: human-gated iterative group
> curation. https://github.com/navinvent/Curation_Loop_Builder

---

## License

MIT. See `LICENSE`.

---

## Provenance

Generalised from a working immune-island detection stage in a single-cell
RNA-seq pipeline, where the score → review → remove → rescore structure, the
weighted-panel composite and the fail-closed manifest were developed. The
specific refusals in [What this refuses to do](#what-this-refuses-to-do) are not
hypothetical: most of them are failures that occurred in that stage and were
fixed there before this template was written.

Two things were deliberately changed rather than carried over. That stage scores
each cluster on the absolute mean of its own members and relies on re-clustering
the survivors to make later rounds informative. This tool z-scores across the
cohort instead, because it takes group labels as given and cannot regroup
anything — see [Relative scoring is a
choice](#relative-scoring-is-a-choice-and-it-is-the-reason-rounds-work-here).
Neither approach is uniformly better, and the thresholds are not interchangeable.

### First real run

It has since been run end to end on a real single-cell dataset, exported through
`export_for_curation.R`, and it converged: the second round flagged nothing and
removed nothing, so Section 4 reported `CONVERGED` rather than hitting
`max_rounds`.

Two things that run established, neither of which the synthetic data could show:

**The flags agree with an independent method.** The same dataset was also scored
by the absolute-mean method described above — no z-scoring, thresholds tied to
the assay scale instead of SD units. Both methods flagged the same groups, and
ranked them in the same order. Two scoring choices, same verdict.

**The masking effect is real and measurable, and it is not guaranteed to matter.**
The top unflagged group's score rose by a fraction of a standard deviation in
round 2, caused purely by the removal of the groups above it — the mechanism this
loop is built around, observed rather than argued. It did not rise far enough to
cross `composite_flag`, so round 2 produced no new candidate. Both halves of that
are worth knowing: a second round is what demonstrates convergence, but it does
not always find you something.

The numbers behind those two findings are not reproduced here, because the
dataset is not public. Nothing in this repo depends on them.

Not covered by that run: `extract_matrix_and_meta()`'s object-API branch (the
export went through the list seam), rounds beyond the second, and the protected
list, which was empty.
