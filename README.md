
# icmkit

`icmkit` provides tools for Integrated Conditional Moment (ICM)
estimation and specification testing in linear and nonlinear regression
settings.

## Features

- Linear ICM estimators, including centered and intercept-including
  variants
- Nonlinear ICM estimation
- ICM specification tests based on three traditions:
  - the wild bootstrap,
  - the multiplier bootstrap, and
  - the pivotal `\chi^2` test
- Constructors for several valid ICM kernels

## Installation

``` r
# install.packages("remotes")
remotes::install_github("estsyawo/icmkit")
```

## Quick Example

### Synthetic Example

``` r
set.seed(123)
n <- 200
z <- rnorm(n)
x <- abs(z) + rnorm(n, sd = 0.2)
y <- 1 + 1.5 * x + rnorm(n, sd = 0.3)

# ICM instrument-relevance check: test mean dependence of x on z
mod_relevance <- lm(x ~ 1, x = TRUE, y = TRUE)
mod_relevance$Z <- matrix(z, ncol = 1)
icm_chi_test(mod_relevance, Kern = "Euclid")
#> 
#> ICM chi^2 Specification Test
#> Kernel: Euclid
#> Statistic: 7.3464
#> P-value: 0.0067198

# Next, run an ICM regression of y on x, using instrument z
fit <- icm_lmreg1(
  y ~ x,
  data = data.frame(y = y, x = x, z = z),
  instruments = ~ z,
  Kern = "Euclid"
)
summary(fit)
#> 
#> Linear ICM-IV Regression
#> Formula: y ~ x
#> Kernel: Euclid
#> Observations: 200
#> 
#> Coefficients:
#>             Estimate Std. Error t value  Pr(>|t|)    
#> (Intercept) 0.991228   0.035862  27.640 < 2.2e-16 ***
#> x           1.524226   0.044639  34.145 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

icm_chi_test(fit, Kern = "Euclid")
#> 
#> ICM chi^2 Specification Test
#> Kernel: Euclid
#> Statistic: 0.0050413
#> P-value: 0.9434
```

### Empirical Example

``` r
library(ivreg)
data("CigaretteDemand", package = "ivreg")

# Conventional IV benchmark
m_iv <- ivreg(
  log(packs) ~ log(rprice) + log(rincome) |
    salestax + log(rincome),
  data = CigaretteDemand,
  x = TRUE,
  y = TRUE
)

# ICM-IV estimator with intercept (negative Euclidean kernel)
m_icm_euclid <- icm_lmreg1(
  log(packs) ~ log(rprice) + log(rincome),
  data = CigaretteDemand,
  instruments = ~ salestax + log(rincome),
  Kern = "Euclid"
)

# ICM-IV estimator with intercept (Gaussian kernel)
m_icm_gauss <- icm_lmreg1(
  log(packs) ~ log(rprice) + log(rincome),
  data = CigaretteDemand,
  instruments = ~ salestax + log(rincome),
  Kern = "Gauss"
)

# Compare coefficient estimates across traditions
round(cbind(
  ivreg = stats::coef(m_iv),
  icm_euclid = stats::coef(m_icm_euclid),
  icm_gauss = stats::coef(m_icm_gauss)
), 3)
#>               ivreg icm_euclid icm_gauss
#> (Intercept)   9.431      8.504    10.966
#> log(rprice)  -1.143     -1.242    -1.940
#> log(rincome)  0.215      0.736     1.063

# Show one fitted ICM summary
summary(m_icm_euclid)
#> 
#> Linear ICM-IV Regression
#> Formula: log(packs) ~ log(rprice) + log(rincome)
#> Kernel: Euclid
#> Observations: 48
#> 
#> Coefficients:
#>              Estimate Std. Error t value  Pr(>|t|)    
#> (Intercept)   8.50353    1.60242  5.3067 3.292e-06 ***
#> log(rprice)  -1.24185    0.39277 -3.1618  0.002806 ** 
#> log(rincome)  0.73598    0.95474  0.7709  0.444811    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Apply the ICM chi^2 specification test to the Euclidean fit
icm_chi_test(m_icm_euclid, Kern = "Euclid")
#> 
#> ICM chi^2 Specification Test
#> Kernel: Euclid
#> Statistic: 0.00073599
#> P-value: 0.97836

# Apply the multiplier-bootstrap ICM specification test to the Gaussian fit
icm_multb_test(m_icm_gauss, B = 199, Kern = "Gauss")
#> 
#> Multiplier-Bootstrap ICM Specification Test
#> Kernel: Gauss
#> Bootstrap draws: 199
#> Statistic: -0.028023
#> P-value: 0.415
```

## Development

Useful package-development commands:

``` r
devtools::document()
devtools::test()
devtools::check()
```
