## Resubmission

This is a resubmission of svysem. The review said: "You write information messages to the console that cannot be easily suppressed ... -> R/class.R, etc."

* The flagged `cat()` calls were inside S4 `show()` methods in `R/class.R` and `R/mi.R`. They now live in `print.svysem()` and `print.svysem_mi()`, which `show()` calls, so autoprinting is unchanged.
* The only other `cat()` calls are in `print.svysem.summary()` and `print.svysem_mi.summary()`.
* No fitting function and no other exported function writes to the console. The same information is available from the objects: `fit@estimator`, `fit@variance_method`, `fit@df`, `summary(fit)$svysem`, and the `@status` slot of a `svysem_mi` object.
* The version is 0.3.2, not 0.0.2. Since 0.0.1 the package has added WLSMV, MLR, multigroup replicate-weight standard errors, `predict()`, replicate-weight designs, and three vignettes. NEWS.md lists them.
* I also expanded MLM and WLSMV in the Description, added examples to `parameterEstimates()` and `standardizedSolution()`, documented what the class methods return, and made `inst/CITATION` take its version from DESCRIPTION.

## Test environments

* Local Ubuntu 24.04, R 4.5.3, with lavaan 0.6-21 (the minimum) and with lavaan 0.7-4 (current CRAN). `R CMD check --as-cran` with `_R_CHECK_CRAN_INCOMING_USE_ASPELL_=TRUE`.
* Local Ubuntu 24.04, R 4.5.3, lavaan 0.7-4, with `_R_CHECK_DEPENDS_ONLY_=true`, so the packages in Suggests are hidden.
* GitHub Actions: macOS (R release), Windows (R release), and Ubuntu (R devel, release, and oldrel-1, and a job against lavaan-devel).
* Win-builder R 4.6.2 (release), checked 2026-12-07.
* Win-builder R-devel was uploaded on 2026-12-07, but no result mail arrived, so there is no win-builder R-devel result. The Ubuntu R-devel job on GitHub Actions passed.

## R CMD check results

There were no ERRORs. There was 1 NOTE:

* New submission.

The local check on this machine also reports a WARNING that `qpdf` is needed to check the size reduction of PDFs. `qpdf` is not installed here. The package contains no PDF files, and the GitHub Actions checks, which have `qpdf`, report no WARNING.

The description spell check was clean. `.aspell` is included so the checker accepts Bentler, Oberski, Satorra, Yuan, MLM, MLR, WLSMV, multigroup, and subpopulation.
