# Stata 19 Survival Analysis Reference Manual — Discrete
# https://www.stata.com/manuals/stdiscrete.pdf
#
# Prose-only entry describing how to fit discrete-time survival models using
# existing commands (expand/stsplit, logistic/logit, cloglog, xtlogit,
# xtcloglog, predict). The only code fragment shown is a generic two-line
# template (`sort subject_id` / `by subject_id: generate t = _n`) with no
# dataset or printed output.
#
# Contains no worked examples or datasets.

test_that("ST manual 004 Discrete: prose-only entry has no worked examples", {
  skip("[ST] Discrete is a prose-only entry with no worked examples or datasets.")
})
