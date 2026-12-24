## New version submission

CRAN archived `dynamichazard` on 2023-09-01 because the `ddhazard` vignette needed the unavailable `captioner` package. I replaced that dependency with a LaTeX figure reference.

## Check results

The Debian check, three win-builder checks and five GitHub Actions checks below all reported zero errors and zero warnings.

The Debian check and each win-builder check reported one incoming NOTE. This is a new submission of a previously archived package. Win-builder also flagged Christoffersen, Fahrmeir and Kalman as possible misspellings. All three are surnames.

## Test environments

- Debian GNU/Linux 13, x86_64, R 4.6.2, GCC and GNU Fortran 14.2.0 with OpenMP. I built the package with `--compact-vignettes=both` and ran `R CMD check --as-cran` with incoming checks enabled. The PDF size check, examples, tests, vignette rebuilds and manuals passed.
- Win-builder, Windows Server 2022, x64, GCC 14.3.0 UCRT, with R 4.5.3, R 4.6.2 and R-devel r91115. All three passed the PDF size check and rebuilt the vignettes successfully.

The five GitHub Actions checks used `--no-manual --as-cran` with `_R_CHECK_CRAN_INCOMING_=false`. All reported status OK.

- macOS Tahoe 26.7.3, arm64, R 4.6.2, Apple Clang 21.0.0.
- Windows Server 2022, x64, R 4.6.2 UCRT, GCC 14.3.0.
- Ubuntu 26.04.1 LTS, x86_64, GCC 15.2.0, with R 4.5.3, R 4.6.2 and R-devel r91103.

I also tested earlier builds of 1.0.3 on R-hub. The sanitizers reported no diagnostics.

- Fedora 44, R-devel r91077, GCC 16.2.1, ASan.
  The check used `--no-manual --no-build-vignettes` and reported one NOTE
  about deprecated test attributes. I replaced `.Dim` and `.Names` with
  `dim` and `names` in the tests.
- Ubuntu 26.04.1, R-devel r91090, Clang 23.1.8.
  The ASan and UBSan checks used `--extra-arch --no-stop-on-test-error`.
  Both reported `OK`.
- Fedora 44, R-devel r91090, GCC 16.2.1, Valgrind.
  The check used `--use-valgrind --extra-arch` with
  `--track-origins=yes --leak-check=full` and reported `OK`.
  Valgrind reported zero errors and zero bytes lost in the examples and tests.
