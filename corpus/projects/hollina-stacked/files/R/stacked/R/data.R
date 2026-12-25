#' ACA Medicaid Expansion State-Level Panel Data
#'
#' A panel dataset containing state-level uninsurance rates from the American
#' Community Survey (ACS), along with the year each state adopted the ACA
#' Medicaid expansion. This is the example data used in the stacked
#' difference-in-differences working paper.
#'
#' @format A data.table with 714 rows and 5 columns:
#' \describe{
#'   \item{state}{Two-letter state abbreviation}
#'   \item{statefip}{State FIPS code}
#'   \item{year}{Calendar year (2008-2021)}
#'   \item{adopt_year}{Year the state adopted Medicaid expansion (NA if not adopted)}
#'   \item{uninsured}{Fraction of adults ages 18-60 without health insurance}
#' }
#'
#' @details
#' The data covers 51 states (including DC) from 2008 to 2021. States adopted
#' the ACA Medicaid expansion in different years:
#' \itemize{
#'   \item 2014: 25 states (CA, CO, CT, etc.)
#'   \item 2015: 3 states (AK, IN, PA)
#'   \item 2016: 2 states (LA, MT)
#'   \item 2019: 4 states (ID, ME, NE, VA)
#'   \item 2020: 2 states (MO, OK)
#'   \item 2021: 0 states
#'   \item Not adopted: 12 states (AL, FL, GA, etc.)
#' }
#'
#' @source
#' American Community Survey via IPUMS USA (\url{https://usa.ipums.org/}).
#'
#' @references
#' Wing, C., Hollingsworth, A., & Freedman, S. (2024). Stacked
#' Difference-in-Differences. Working Paper.
#'
#' @examples
#' data(medicaid)
#' head(medicaid)
#'
#' # Build stacked dataset
#' stack <- build_stack(
#'   data = medicaid,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 3,
#'   kappa_post = 2
#' )
#'
"medicaid"

#' County-Level Smoke Plume and PM2.5 Data for 2016
#'
#' A panel dataset containing daily county-level PM2.5 concentrations and smoke
#' plume exposure dates from NASA's Hazard Mapping System (HMS) for the year 2016.
#' This dataset can be used to study the staggered introduction of smoke plumes
#' across U.S. counties.
#'
#' @format A data.table with 10,615 rows and 4 columns:
#' \describe{
#'   \item{fips}{County FIPS code}
#'   \item{date}{Date (YYYY-MM-DD format)}
#'   \item{first_smoke_day}{Date when the county's state first experienced a smoke plume in 2016}
#'   \item{dietal_pm25}{Average county-level PM2.5 concentration (micrograms per cubic meter)}
#' }
#'
#' @details
#' The data covers daily observations for multiple U.S. counties throughout 2016.
#' Smoke plume data comes from NASA's Hazard Mapping System Smoke Product, which
#' uses satellite imagery to identify smoke plumes from fires. PM2.5 measurements
#' are high-resolution (1-km grid) estimates of fine particulate matter concentrations.
#'
#' @source
#' Smoke plume data: NOAA Hazard Mapping System (HMS)
#' (\url{https://www.ospo.noaa.gov/products/land/hms.html#stats-smoke}).
#'
#' PM2.5 data: Di, Q., Wei, Y., Shtein, A., Xing, X., Castro, E., Amini, H.,
#' Hultquist, C., Shi, L., Kloog, I., Silvern, R., Kelly, J., Sabath, M. B.,
#' Choirat, C., Koutrakis, P., Lyapustin, A., Wang, Y., Mickley, L. J.,
#' Daouk, Y., & Schwartz, J. (2024). Daily and Annual PM2.5 Concentrations for
#' the Contiguous United States, 1-km Grids, Version 1.10 (2000-2016)
#' (Version 1.10). Palisades, NY: NASA Socioeconomic Data and
#' Applications Center (SEDAC). \doi{10.7927/G2N9-CA10}
#' Date Accessed: 2026-01-21
#'
#' @references
#' Di et al. (2024). See source for full citation.
#'
#' @examples
#' data(smoke)
#' head(smoke)
#'
#' # Build stacked dataset using date of first smoke plume
#' stack <- build_stack(
#'   data = smoke,
#'   time_var = "date",
#'   unit_var = "fips",
#'   adopt_var = "first_smoke_day",
#'   kappa_pre = 2,
#'   kappa_post = 4
#' )
#'
"smoke"

#' ACS Microdata Sample for Medicaid Expansion Analysis
#'
#' A stratified random sample of individual-level data from the American
#' Community Survey (ACS) for the years 2008-2021. This dataset contains
#' approximately 0.3% of the full ACS microdata, selected via stratified
#' sampling by state and year. It is suitable for demonstrating propensity
#' score methods and repeated cross-section analysis with the stacked
#' difference-in-differences approach.
#'
#' @format A data.table with 69,820 rows and 8 columns:
#' \describe{
#'   \item{state}{Two-letter state abbreviation}
#'   \item{year}{Calendar year (2008-2021)}
#'   \item{perwt}{ACS person weight (survey sampling weight)}
#'   \item{statefip}{State FIPS code}
#'   \item{adopt_year}{Year the state adopted Medicaid expansion (NA if not adopted)}
#'   \item{uninsured}{Health insurance status: 1 = uninsured, 0 = insured}
#'   \item{female}{Sex: 1 = female, 0 = male}
#'   \item{age}{Age in years (18-60)}
#' }
#'
#' @details
#' This is a 0.3% stratified random sample of the full ACS microdata, designed
#' for use in package examples and vignettes. The sample preserves the state
#' and year distribution of the original data while keeping the package size
#' manageable for CRAN.
#'
#' The dataset is particularly useful for:
#' \itemize{
#'   \item Demonstrating repeated cross-section analysis with \code{data_type = "repeated_cross_section"}
#'   \item Showing how to use survey weights via the \code{weight_var} parameter
#'   \item Illustrating propensity score estimation and weighting with real covariates
#' }
#'
#' @section Medicaid Expansion Timeline:
#' States adopted the ACA Medicaid expansion in different years:
#' \itemize{
#'   \item 2014: 25 states (CA, CO, CT, etc.)
#'   \item 2015: 3 states (AK, IN, PA)
#'   \item 2016: 2 states (LA, MT)
#'   \item 2019: 4 states (ID, ME, NE, VA)
#'   \item 2020: 2 states (MO, OK)
#'   \item Not adopted by 2021: 12 states
#' }
#'
#' @source
#' American Community Survey via IPUMS USA (\url{https://usa.ipums.org/}).
#' Sample created from the full ACS microdata for adults ages 18-60.
#'
#' @references
#' Wing, C., Hollingsworth, A., & Freedman, S. (2024). Stacked
#' Difference-in-Differences. Working Paper.
#'
#' Steven Ruggles, Sarah Flood, Matthew Sobek, Daniel Backman, Annie Chen,
#' Grace Cooper, Stephanie Richards, Renae Rodgers, and Megan Schouweiler.
#' IPUMS USA: Version 15.0. Minneapolis, MN: IPUMS, 2024.
#' \doi{10.18128/D010.V15.0}
#'
#' @seealso
#' \code{\link{medicaid}} for aggregated state-level panel data,
#' \code{\link{build_stack}} for building stacked datasets,
#' \code{\link{add_pscore_weights}} for propensity score weighting
#'
#' @examples
#' data(acs_micro)
#' head(acs_micro)
#'
#' # Check sample sizes by year
#' table(acs_micro$year)
#'
#' # Build stacked dataset for repeated cross-section
#' library(data.table)
#' stack <- build_stack(
#'   data = acs_micro,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 2,
#'   kappa_post = 2,
#'   weight_var = "perwt",
#'   data_type = "repeated_cross_section"
#' )
#'
"acs_micro"


#' Sign-Flip Teaching Example
#'
#' A tiny deterministic staggered-adoption panel where naive stacked TWFE
#' gets the \emph{sign} of the treatment effect wrong while the Q-weighted
#' estimator recovers it exactly. The scenario the package's interactive
#' shiny app (\code{\link{runInteractiveExample}}) is built around, in
#' miniature.
#'
#' @format A data.table with 72 rows (12 units x 6 years) and 5 variables:
#' \describe{
#'   \item{id}{Integer. Unit identifier (1-12)}
#'   \item{group}{Character. "early" (2 units, adopt year 4, effect -20),
#'     "late" (8 units, adopt year 5, effect +8), or "never" (2 units)}
#'   \item{adopt_year}{Integer. Treatment adoption year; NA for never-treated}
#'   \item{year}{Integer. Calendar year (1-6)}
#'   \item{outcome}{Numeric. Deterministic outcome (baseline + effect;
#'     no noise, so all worked-example numbers are exact)}
#' }
#'
#' @details
#' The treated-unit-weighted target is
#' \code{(2*(-20) + 8*8) / 10 = +2.4}. Unweighted pooled OLS on the stack
#' gives \code{-2.769} (wrong sign) because it overweights the small early
#' cohort. See the worked example in \code{\link{stacked-package}}.
#'
#' Generated by \code{data-raw/signflip.R}.
#'
#' @examples
#' data(signflip)
#' stack <- build_stack(signflip, "year", "id", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 1)
#' stack_levels(stack, "outcome")
"signflip"


#' Non-Parallel-Trends Teaching Example
#'
#' A tiny deterministic staggered-adoption panel in which the treated cohorts
#' sit on a differential linear trend relative to the never-treated controls,
#' so the parallel-trends assumption is violated \emph{before} anyone is
#' treated. The same mechanism can be dialed into the package's interactive
#' shiny app (\code{\link{runInteractiveExample}}) by giving the treated
#' cohorts a nonzero slope. A companion to \code{\link{signflip}}.
#'
#' @format A data.table with 120 rows (12 units x 10 years) and 5 variables:
#' \describe{
#'   \item{id}{Integer. Unit identifier (1-12)}
#'   \item{group}{Character. "early" (4 units, adopt year 5), "late"
#'     (4 units, adopt year 7), or "never" (4 units, never treated)}
#'   \item{adopt_year}{Integer. Treatment adoption year; NA for never-treated}
#'   \item{year}{Integer. Calendar year (1-10)}
#'   \item{outcome}{Numeric. Deterministic outcome
#'     \code{base + slope * (year - 1) + effect}; no noise, so all
#'     worked-example numbers are exact}
#' }
#'
#' @details
#' Every treated unit drifts upward by 2 units per year relative to the flat
#' never-treated controls in \emph{every} period, and receives a true
#' treatment effect of \code{+10} at adoption. Because the divergence is
#' present in the pre-period, an event study drawn around adoption has
#' non-flat pre-treatment coefficients. With \code{kappa_pre = kappa_post = 3}
#' the coefficients (normalised at \eqn{t = -1}) are exactly
#' \code{-4, -2, 0} for \eqn{t = -3, -2, -1} and \code{12, 14, 16, 18} for
#' \eqn{t = 0, 1, 2, 3}: the pre-trend falls by 2 for each year further before
#' treatment, and the post-period reads \code{+12} at impact rather than the
#' true \code{+10} because the differential drift keeps accumulating. A naive
#' difference-in-differences that ignores the trend over-attributes that drift
#' to treatment. The non-zero pre-trends are the teachable diagnostic: when
#' they are present, the post-period estimate cannot be read as the causal
#' effect.
#'
#' Generated by \code{data-raw/unparallel.R}.
#'
#' @seealso \code{\link{signflip}} for the companion sign-flip example.
#'
#' @examples
#' data(unparallel)
#' stack <- build_stack(unparallel, "year", "id", "adopt_year",
#'                      kappa_pre = 3, kappa_post = 3)
#' # Inspect the pre-treatment event-study coefficients: they are non-flat,
#' # signalling the parallel-trends violation.
#' stack_levels(stack, "outcome")
"unparallel"
