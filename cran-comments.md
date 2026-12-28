## New version submission

CRAN archived `dynamichazard` on 2023-09-01 because the `ddhazard` vignette
required the unavailable `captioner` package. I replaced that dependency
with a LaTeX figure reference in version 1.0.3.

## Test environments

All checks listed below reported zero errors and zero warnings.
Six checks each reported one NOTE.

- **Incoming checks.** The incoming checks identified this as a new submission of a
  previously archived package. The win-builder spell check also flagged
  Christoffersen, Fahrmeir and Kalman. All three are surnames.
- **Native routine registration.** R-devel requested `forceSymbols = TRUE`.
  The package registers its native routines and disables dynamic lookup.
  I tested `R_forceSymbols(dll, TRUE)` with Rcpp 1.1.2. The package failed
  to load because Rcpp looks up the initialization routine for the
  `dd_exponential` module by name.

**Local and win-builder checks**

- Debian GNU/Linux 13, x86_64, R 4.6.2, GCC and GNU Fortran 14.2.0 with
  OpenMP. I ran `R CMD check --as-cran` locally. Incoming checks NOTE.
- Windows Server 2022, x64, GCC 14.3.0, UCRT. I used win-builder with
  R 4.5.3, R 4.6.2 and R-devel r91115. Each reported the incoming checks NOTE.

**R CMD check on GitHub Actions**

I ran `R CMD check --no-manual --as-cran` on the following systems.
The workflow disabled CRAN incoming checks with `_R_CHECK_CRAN_INCOMING_=false`.

- macOS Tahoe 26.7.3, arm64, Apple Clang 21.0.0, R 4.6.2. Status OK.
- Windows Server 2022, x64, GCC 14.3.0, UCRT, R 4.6.2. Status OK.
- Ubuntu 26.04.1 LTS, x86_64, GCC 15.2.0. R 4.5.3 and R 4.6.2 reported
  status OK. R-devel r91153 reported the native routine registration NOTE.

**Sanitizer and Valgrind checks on R-hub**

The sanitizers reported no diagnostics. Valgrind reported zero errors
and zero bytes lost in both the examples and the tests.

- Fedora 44, x86_64, R-devel r91149, GCC 16.2.1 with
  `-fsanitize=address,undefined,bounds-strict`. I ran `R CMD check` with
  `--no-manual --no-build-vignettes --as-cran`. Native routine registration NOTE.
- Ubuntu 26.04.1 LTS, x86_64, R-devel r91153, Clang 23.1.9. I ran
  one check with AddressSanitizer and UndefinedBehaviorSanitizer and
  one with UndefinedBehaviorSanitizer alone. Both checks used
  `--no-manual --no-stop-on-test-error` and reported status OK.
- Fedora 44, x86_64, R-devel r91153, GCC 16.2.1, Valgrind 3.28.1.
  I ran `R CMD check --no-manual --use-valgrind --no-stop-on-test-error`
  with `--track-origins=yes --leak-check=full`. Status OK.
