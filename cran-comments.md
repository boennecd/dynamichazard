## New version submission

CRAN archived `dynamichazard` on 2023-09-01 because the `ddhazard` vignette needed the unavailable `captioner` package. I replaced that dependency with a LaTeX figure reference.

## Test environments

R CMD check reported zero errors and zero warnings in all six environments. The local Debian check included CRAN incoming checks. The five hosted checks used `_R_CHECK_CRAN_INCOMING_=false`. R CMD check reported two distinct NOTEs.

- **Archival.** The incoming check identified a new submission for a previously archived package.
- **Test fixtures.** R-devel flagged the deprecated `.Dim` and `.Names` arguments to `structure()` in existing test fixtures. The tests passed.

**Test environment**

- Debian GNU/Linux 13, x86_64, R 4.6.2, GCC and GNU Fortran 14.2.0 with OpenMP. I built the vignettes with `--compact-vignettes=gs+qpdf` and ran `R CMD check --as-cran` with incoming checks enabled. One archival NOTE. The examples, tests, vignettes, and manuals passed.
- macOS Tahoe 26.7.2, arm64, R 4.6.2, Apple Clang 21.0.0. `--no-manual --as-cran`. Status OK.
- Windows Server 2022, x64, R 4.6.2 UCRT, GCC 14.3.0. `--no-manual --as-cran`. Status OK.
- Ubuntu 26.04.1 LTS, x86_64, GCC 15.2.0. `--no-manual --as-cran`. R 4.5.3 and R 4.6.2 each reported status OK. R-devel (r90980) reported one test-fixture NOTE.
