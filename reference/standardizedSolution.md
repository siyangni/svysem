# Standardized solution

Design-based standard errors for the standardized estimates of a
[svysem](https://siyangni.github.io/svysem/reference/svysem-class.md)
fit.

## Usage

``` r
standardizedSolution(object, ...)

# S3 method for class 'svysem'
standardizedSolution(object, se = TRUE, ...)

# Default S3 method
standardizedSolution(object, ...)
```

## Arguments

- object:

  A fitted model. A `svysem` fit uses the method below. Any other object
  is passed to
  [`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html).

- ...:

  Passed to
  [`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html).

- se:

  Include standard errors. The default is `TRUE`.

## Value

The data frame from
[`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html).

## Details

[`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html)
uses the same class check as
[`lavaan::parameterEstimates()`](https://rdrr.io/pkg/lavaan/man/parameterEstimates.html).
This method supplies `se = TRUE` for a svysem fit. `se = FALSE` returns
the standardized point estimates only. After
[`library(lavaan)`](https://lavaan.ugent.be) is called later than
[`library(svysem)`](https://github.com/siyangni/svysem), call
`svysem::standardizedSolution()`.

## See also

[parameterEstimates()](https://siyangni.github.io/svysem/reference/parameterEstimates.md),
[`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html)

## Examples

``` r
design <- simulate_design(n_psu = 6, n_per = 4, n_strata = 2, seed = 1)
fit <- svycfa("f =~ y1 + y2 + y3 + y4", design)
head(standardizedSolution(fit))
#>   lhs op rhs est.std    se      z pvalue ci.lower ci.upper
#> 1   f =~  y1   0.871 0.028 31.409  0.000    0.817    0.926
#> 2   f =~  y2   0.952 0.026 36.986  0.000    0.902    1.003
#> 3   f =~  y3   0.921 0.029 32.062  0.000    0.865    0.977
#> 4   f =~  y4   0.896 0.014 64.938  0.000    0.869    0.923
#> 5  y1 ~~  y1   0.241 0.048  4.985  0.000    0.146    0.336
#> 6  y2 ~~  y2   0.093 0.049  1.897  0.058   -0.003    0.189
```
