## Test environments

* win-builder: Windows Server 2022, R-devel (2026-12-15 r91103)
* macOS builder: macOS 26.6 (arm64), R 4.6.1 Patched (checked 2026-12-11,
  before the preprint citation was added)
* local: Ubuntu 22.04, R 4.5.2

## R CMD check results

0 errors | 0 warnings | 1 note

The macOS check had no notes. The note below is from win-builder.

* This is a new submission.

* Possibly misspelled words in DESCRIPTION: "Tiatragul", "al", "et", "intra".
  These are spelled correctly (an author name, "et al." in references, and
  "intra-group").

The local check also warns that 'qpdf' is not installed on that machine.
