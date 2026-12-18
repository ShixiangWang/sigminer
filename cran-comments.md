## Resubmission

This is a resubmission of sigminer 2.4.1 following manual review of the
2026-12-16 submission.

The optional `BSgenome` package is provided by Bioconductor, not CRAN.
Its source and installation instructions are now declared in the
`Description` field of `DESCRIPTION`. The unneeded
`Additional_repositories` field was omitted following CRAN review, and
sigminer 2.4.1 was accepted by CRAN on 2026-12-17.

The previous 2.4.0 submission (2026-10-20) was auto-rejected with 2
NOTEs on Debian / 1 NOTE on Windows. Those fixes are retained in 2.4.1:

1. **NEWS.md parse NOTE** (`checking package subdirectories`):
   the leading `sigminer (unreleased)` section title carried no version
   number, so CRAN's NEWS parser could not extract version info from it.
   The empty section was removed; `NEWS.md` now opens with
   `sigminer 2.4.1`, following the versioned format used by accepted releases.

2. **Example runtime NOTE** (`bp_select_k` example took ~8s, above the
   5s threshold): the example now passes an explicit reduced survey
   budget (`replicates = 2L, k_folds = 4L, n_seeds = 1L`) alongside the
   unchanged planted catalogue and pinned seed. The example runs in
   ~1.5s locally (well under the 5s limit even on slower machines), and
   the in-example assertions still verify the seeded K = 2 verdict and
   the single selected evidence row. The production defaults of
   `bp_select_k()` are unchanged.

Version 2.4.1 also fixes CN48 homozygous-deletion counting (issue #486)
and adds regression tests for the affected copy-number tallying path.

## R CMD check results

The preceding local `R CMD check --as-cran` on sigminer_2.4.0.tar.gz
(R 4.5.2, macOS aarch64) covered the earlier pretest findings:

* `checking package subdirectories ... OK` (the NEWS.md version-parse
  NOTE is gone).
* No example exceeds 5s (`bp_select_k` now runs in ~1.5s); the
  "Examples with CPU ... > 5s" NOTE is gone.

The remaining findings in that local run were environment artifacts of
the check machine, not of the package:

* `examples` ERROR: locally installed **parallelly** 1.38.0 predates
  the `max` argument of `availableCores()` (added in 1.41.0). Current
  CRAN parallelly is unaffected; CRAN's pretest ran the same examples
  fine.
* `PDF version of manual` WARNING/ERROR: no `pdflatex` on the local
  machine. Rd-to-LaTeX conversion itself succeeds.
* Other NOTEs: standard incoming-feasibility maintainer note, installed
  size 5.6Mb (macOS binaries), unverifiable local clock, R 4.5 HTML
  help validation cosmetics, and the leftover `sigminer-manual.tex`
  from the failed local PDF step.

## Test environments

* Local: R 4.5.2, macOS (aarch64).
* GitHub Actions (r-lib/actions): R release on ubuntu-latest, macOS and
  Windows; R devel on ubuntu-latest.

## revdepcheck results

There are currently no reverse dependencies for this package on CRAN.
