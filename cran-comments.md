## Resubmission

This is a resubmission of svysem. The review said: "You write information messages to the console that cannot be easily suppressed ... -> R/class.R, etc."

* The flagged `cat()` calls were inside S4 `show()` methods in `R/class.R` and `R/mi.R`. They now live in `print.svysem()` and `print.svysem_mi()`, which `show()` calls, so autoprinting is unchanged.
* The only other `cat()` calls are in `print.svysem.summary()` and `print.svysem_mi.summary()`.
* No fitting function and no other exported function writes to the console. The same information is available from the objects: `fit@estimator`, `fit@variance_method`, `fit@df`, `summary(fit)$svysem`, and the `@status` slot of a `svysem_mi` object.
* The version is 0.3.2, not 0.0.2. Since 0.0.1 the package has added WLSMV, MLR, multigroup replicate-weight standard errors, `predict()`, replicate-weight designs, and three vignettes. NEWS.md lists them.

## Test environments

* Local Ubuntu 24.04, R 4.5.3, lavaan 0.6-21. `R CMD check --as-cran` with `_R_CHECK_CRAN_INCOMING_USE_ASPELL_=TRUE`.

## R CMD check results

There were no ERRORs or WARNINGs.

There was 1 NOTE:

* New submission.

The description spell check was clean. `.aspell` is included so the checker accepts Bentler, Oberski, Satorra, Yuan, MLM, MLR, WLSMV, multigroup, and subpopulation.
