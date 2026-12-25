## New version submission

CRAN archived `dynamichazard` on 2023-09-01 because the `ddhazard` vignette needed the unavailable `captioner` package. I replaced that dependency with a LaTeX figure reference.

## Check results

The Debian check, three win-builder checks and five GitHub Actions checks below all reported zero errors and zero warnings.

The Debian check and each win-builder check reported one incoming NOTE. This is a new submission of a previously archived package. Win-builder also flagged Christoffersen, Fahrmeir and Kalman as possible misspellings. All three are surnames.

## Test environments

- Debian GNU/Linux 13, x86_64, R 4.6.2, GCC and GNU Fortran 14.2.0 with OpenMP. I ran `R CMD check --as-cran` with incoming checks enabled.
- Win-builder, Windows Server 2022, x64, GCC 14.3.0 UCRT, with R 4.5.3, R 4.6.2 and R-devel r91115.

The five standard GitHub Actions checks used `--no-manual --as-cran` with `_R_CHECK_CRAN_INCOMING_=false`. Four reported status OK. Ubuntu R-devel reported the same native registration NOTE as the GCC sanitizer check below.

- macOS Tahoe 26.7.3, arm64, R 4.6.2, Apple Clang 21.0.0.
- Windows Server 2022, x64, R 4.6.2 UCRT, GCC 14.3.0.
- Ubuntu 26.04.1 LTS, x86_64, GCC 15.2.0, with R 4.5.3, R 4.6.2 and R-devel r91153.

## R-hub checks

The sanitizers reported no diagnostics. Valgrind reported zero errors and zero bytes lost in both the examples and the tests.

- Fedora 44, R-devel r91149, GCC 16.2.1 with `-fsanitize=address,undefined,bounds-strict`.
  The check used `--no-manual --no-build-vignettes --as-cran` and reported
  one NOTE requesting `forceSymbols = TRUE`. The registration code generated
  by Rcpp 1.1.2 registers the native routines and disables dynamic lookup
  with `R_useDynamicSymbols(dll, FALSE)`. It does not call `R_forceSymbols`.
- Ubuntu 26.04.1, R-devel r91153, Clang 23.1.9.
  The combined ASan and UBSan check and the separate UBSan check used
  `--no-manual --no-stop-on-test-error`. Both reported `OK`.
- Fedora 44, R-devel r91153, GCC 16.2.1, Valgrind 3.28.1.
  The check used `--no-manual --use-valgrind --no-stop-on-test-error`
  with `--track-origins=yes --leak-check=full` and reported `OK`.
