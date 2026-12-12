## Resubmission

This is a resubmission of a new package. Both points of the review of
2026-12-12 are addressed in the Description field:

* Single quotes: removed around the acronyms BLAS and LAPACK. The only quoted
  names left in Title and Description are 'PRIMME' (the bundled library) and
  'linop' (the R package that uses this one).
* References: years are now in parentheses, as in Stathopoulos and McCombs
  (2010) <doi:10.1145/1731022.1731031> and Wu, Romero and Stathopoulos (2017)
  <doi:10.1137/16M1082214>.

Nothing else in the package changed, so the version stays 0.1.0.

## About the package

linop.primme vendors the 'PRIMME' eigensolver library (BSD 3-clause,
College of William & Mary) in `src/primme/`. Its copyright holders and authors
are in `Authors@R`, and `inst/COPYRIGHTS` lists them together with the
local changes to the 'PRIMME' sources. 'PRIMME' is linked against R's own
BLAS and LAPACK; `zhegv`, which R's LAPACK does not include, is
implemented in `src/lapack_ext.c` from routines R does ship.

The package is the compiled engine for the 'linop' package (to be submitted
after this one), which will list it in Suggests.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.
* Possibly misspelled words in DESCRIPTION: 'PReconditioned', 'MultiMethod'
  and 'Eigensolver' are the library's name as its authors spell it
  (PReconditioned Iterative MultiMethod Eigensolver); 'Stathopoulos' and
  'McCombs' are authors of the cited papers; 'primme' is the value of the
  'linop' argument `method = "primme"`.

## Test environments

This resubmission:

* win-builder, R-devel (2026-12-10 r91053 ucrt): 1 NOTE (above), check time 147 s
* local Windows 11, R-devel (2026-11-17 r90926): `R CMD check --as-cran`, 1 NOTE
  (new submission)

First submission (same code):

* win-builder, R-devel (2026-11-16 r90914 ucrt): 1 NOTE (above), check time 89 s
* win-builder, R 4.6.2 (2026-10-29 ucrt): 1 NOTE (above), check time 42 s
* local Windows 11, R 4.6.0: `R CMD check --as-cran`, 1 NOTE (new submission)
* GitHub Actions, R release on macos-latest (arm64), windows-latest and
  ubuntu-latest: OK
* R-hub, gcc-asan, clang-asan, clang-ubsan and valgrind: OK
