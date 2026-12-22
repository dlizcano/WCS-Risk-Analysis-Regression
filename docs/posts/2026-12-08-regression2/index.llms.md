**Where this fits.** This final post turns the predictors identified in [Finding the best predictors](../2026-12-07-regression1/) into the full model. It explains why a two-part (hurdle) model suits a response with many zeros, fits a Bayesian hurdle-Gamma model, adds spatial random effects so that neighbouring hexagons inform one another, checks that the hurdle is statistically justified against a simpler alternative, and maps predicted deforestation risk.

## Load packages 📦

First we load some R packages

Code

``` downlit

library(grateful) # Facilitate Citation of R Packages
library(readxl) # Read Excel Files
library(readr) # Read CSV Files
library(sf)
library(spdep)
library(mapview)

library(DT) # datatable
library(kableExtra) # Construct Complex Table with 'kable' and Pipe Syntax

# library(glue) # Functions for string interpolation
library(pscl) # Hurdle regression modeling
library(corrr) # correlations
library(corrplot) # correlations
library(brms) # Bayesian modeling through Stan
library(emmeans) # Calculate marginal effects in fancy ways
library(tidybayes) # Manipulate Stan objects in a tidy way
library(broom) # Convert model objects to data frames
library(broom.mixed) # Convert brms model objects to data frames
library(scales) # For formatting numbers with commas, percents, and dollars
library(bayesplot)
library(patchwork) # For combining plots
library(ggh4x) # For nested facets in ggplot
library(ggtext) # Use markdown and HTML in ggplot text
library(MetBrewer) # Use pretty artistic colors

library(MuMIn) # multimodel inference
library(metafor)
eval(metafor:::.MuMIn) # helper functions we need so that MuMIn and metafor can interact
library(visreg) # see trend
library(MASS) # stepAIC
library(sjPlot) # statistical models tools

library(dplyr) # dataframes plyr
library(tidyverse) # Easily Install and Load the 'Tidyverse'

# Custom ggplot theme to make pretty plots
# Get the font at https://fonts.google.com/specimen/Jost
theme_nice <- function() {
  theme_minimal(base_family = "Jost") +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(family = "Jost", face = "bold"),
      axis.title = element_text(family = "Jost Medium"),
      strip.text = element_text(
        family = "Jost", face = "bold",
        size = rel(1), hjust = 0
      ),
      strip.background = element_rect(fill = "grey80", color = NA)
    )
}

# Use the cmdstanr backend for Stan because it's faster and more modern than the
# default rstan You need to install the cmdstanr package first
# (https://mc-stan.org/cmdstanr/) and then run cmdstanr::install_cmdstan() to
# install cmdstan on your computer.
options(
  mc.cores = 6,
  brms.backend = "cmdstanr"
)

# Set some global Stan options
CHAINS <- 3
ITER <- 2000
WARMUP <- 1000
BAYES_SEED <- 1234


# for mapview
# Replace CartoDB with open providers (e.g., Esri and OpenStreetMap)
mapviewOptions(
  basemaps = c("Esri.WorldGrayCanvas", "OpenStreetMap", "Esri.WorldImagery", "OpenTopoMap")
)
```

## Load covariate data 🛢️

Code

``` downlit
# Use the Johnson color palette
clrs <- MetBrewer::met.brewer("Johnson")

### y
regre_table <- read.csv("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-07-regression1/data/regre_table.csv")


regre_table <- regre_table |> 
  dplyr::rename(
    deforestation_percent = percent_overlap,
    population_2026 = ecu_pop_2026_CN_100m_R2025A_v1
  )

#### replace NAs
regre_table$population_2026[is.na(regre_table$population_2026)] <- 0 # Replace NA values with 0


DT::datatable(regre_table)
```

Code

``` downlit

# Read GeoPackage of hexagons
hexagons_sf <- st_read("C:/github/WCS-Risk-Analysis-Regression/posts/2026-12-08-regression2/data/hexagons.gpkg")
#> Reading layer `hexagons' from data source 
#>   `C:\github\WCS-Risk-Analysis-Regression\posts\2026-12-08-regression2\data\hexagons.gpkg' 
#>   using driver `GPKG'
#> Simple feature collection with 745 features and 5 fields
#> Geometry type: POLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 168642.3 ymin: 9853037 xmax: 208048.9 ymax: 9892041
#> Projected CRS: WGS 84 / UTM zone 18S
# add table
hexagons_sf <- hexagons_sf |> left_join(regre_table, by="ID")
```

## Hurdle regression model

Deforestation data can have two possible outcomes: zero (no deforestation) or a positive value (the area deforested). Most hexagons have no deforestation at all, and those that do vary widely in how much forest was cleared. A **hurdle model** handles this in two steps: it first models whether deforestation occurs (yes/no), then models how much area is cleared given that it occurs. This lets different factors drive each step, and stops a single model being dominated by the many zeros. This distinction is particularly useful because the factors influencing whether deforestation occurs may differ from those influencing how much forest is cleared once deforestation takes place. Nevertheless, some explanatory variables or model terms can be shared between the two components.

- **Hurdle (zero vs. positive) component:** This is a binary model, typically logistic regression, that estimates the probability of crossing the hurdle (i.e., observing a positive outcome rather than zero). A positive coefficient indicates a higher probability of a positive outcome, meaning a greater likelihood of deforestation and a lower likelihood of observing no deforestation.
- **Positive-outcome component:** This component models the magnitude of the response, conditional on the outcome being greater than zero. Depending on the nature of the response variable, this can be a zero-truncated count model (e.g., truncated Poisson or negative binomial) or a continuous-response model (e.g., Gamma regression) to estimate the amount of deforested area among observations where deforestation occurred, fitted only to hexagons where deforestation occurred.

[![](img/Gemini_Generated_Image_Hurdle_Regression.jpg)](img/Gemini_Generated_Image_Hurdle_Regression.jpg)

> **TIP:**
>
> Here we develop a Bayesian hurdle-Gamma regression model using the R package `brms`: 3 chains × 4,000 iterations for the non-spatial fits, and 3 chains × 6,000 iterations (with `adapt_delta = 0.95`) for the spatial CAR model so that the bulk effective sample size stays above ~400.

### Intercept-only hurdle model

Let’s use the covariates we found to be the best predictors in the previous step.

We use the [`hurdle_gamma()`](https://paulbuerkner.com/brms/reference/brmsfamily.html) family, with a log link for the positive part and a logit link for the zero part.

The model algebra:

$$\begin{aligned}
y_i &\sim \text{Hurdle-Gamma}(\mu_i, \alpha, \pi_i) \\
\log(\mu_i) &= \beta_0 + \beta_1 \text{buildings}_i + \beta_2 \text{road}_i + \beta_3 \text{slope}_i + \beta_4 \text{flii\_2016}_i \\
\text{logit}(\pi_i) &= \gamma_0
\end{aligned}$$

Code

``` downlit

model_gdp_hurdle <- brm(
  bf(deforested_area  ~ buildings + road + slope + flii_2016,
     hu ~ 1),
  data = regre_table,
  family = hurdle_gamma(link = "log", link_hu = "logit"), #hurdle_lognormal(), #
  chains = CHAINS, iter = ITER*2, warmup = WARMUP*2, seed = BAYES_SEED,
  silent = 2
)

tidy(model_gdp_hurdle)
#> # A tibble: 6 × 8
#>   effect component group term            estimate std.error   conf.low conf.high
#>   <chr>  <chr>     <lgl> <chr>              <dbl>     <dbl>      <dbl>     <dbl>
#> 1 fixed  cond      NA    (Intercept)    13.2       0.807    11.7       14.9     
#> 2 fixed  cond      NA    hu_(Intercept)  1.20      0.215     1.02       1.38    
#> 3 fixed  cond      NA    buildings      -0.0146    0.00763  -0.0289     0.00143 
#> 4 fixed  cond      NA    road            0.000467  0.000258 -0.0000306  0.000979
#> 5 fixed  cond      NA    slope          -0.142     0.0591   -0.256     -0.0251  
#> 6 fixed  cond      NA    flii_2016      -0.191     0.122    -0.438      0.0464

hu_intercept <- tidy(model_gdp_hurdle) |> 
  filter(term == "hu_(Intercept)") |> 
  pull(estimate)

# Logit scale intercept
hu_intercept
#> b_hu_Intercept 
#>       1.195021


# Transformed to a probability/proportion
plogis(hu_intercept)
#> b_hu_Intercept 
#>      0.7676379


# Exponential
# pp_check(model_gdp_hurdle)

# Logged
pred <- posterior_predict(model_gdp_hurdle)

# sjPlot::tab_model((pred))

# bayesplot::ppc_dens_overlay(y = log1p(regre_table$deforested_area), 
#                             yrep = log1p(pred[1:10,]))


# Extract posterior draws as an array/matrix
draws <- as.matrix(model_gdp_hurdle)

# Plot sorted intervals for all random intercepts
mcmc_intervals(
    draws,
    regex_pars = c("buildings", "road", "slope", "flii_2016"),
    prob = 0.5,        # Inner thick interval (50%)
    prob_outer = 0.95, # Outer thin interval (95%)
    point_est = "median"
) +
    geom_vline(xintercept = 0, linetype = "dashed")
```

[![](index_files/figure-html/unnamed-chunk-1-1.png)](index_files/figure-html/unnamed-chunk-1-1.png)

Slope has a 95% credible interval that excludes zero, so it is the best-supported driver of deforested area. The number of public buildings is close to have an effect on deforested area but its interval narrowly includes zero (\[-0.029, 0.001\]), so it is not totally conclusive in the intercept-only specification. The FLII (2016) and road coefficients are inconclusive — their intervals include zero.

We can make a histogram of predicted draws from the model

Code

``` downlit
pred_gdp_hurdle <- model_gdp_hurdle |> 
  predicted_draws(newdata = tibble(road = 1000, slope= 10, flii_2016=8, buildings=10)) |>
  mutate(is_zero = .prediction == 0,
         .prediction = ifelse(is_zero, .prediction - 0.1, .prediction))

ggplot(pred_gdp_hurdle, aes(x = .prediction)) +
  geom_histogram(aes(fill = is_zero), binwidth = 3000, 
                 boundary = 0, color = "white") +
  geom_vline(xintercept = 0) + 
  scale_x_continuous(labels = (scale_cut = cut_short_scale())) +
  scale_fill_manual(values = c(clrs[4], clrs[1]), 
                    guide = guide_legend(reverse = TRUE)) +
  labs(x = "Deforestation", y = "Count", fill = "Is zero?",
       title = "Predicted deforestation") +
  coord_cartesian(xlim = c(-2500, 75000)) +
  theme_nice() +
  theme(legend.position = "bottom")
```

[![](index_files/figure-html/unnamed-chunk-2-1.png)](index_files/figure-html/unnamed-chunk-2-1.png)

### Hurdle model with additional terms

In this step we removed road distance because it was not important in the previous step, and kept FLII 2016.

The model algebra:

$$\begin{aligned}
\text{deforested\_area}_i &\sim \text{Hurdle-Gamma}(\mu_i, \alpha, \pi_i) \\[6pt]
\text{logit}(\pi_i) &= \gamma_0 + \gamma_1 \text{elevation}_i + \gamma_2 \text{urban}_i \\[6pt]
\log(\mu_i) &= \beta_0 + \beta_1 \text{buildings}_i + \beta_2 \text{slope}_i + \beta_3 \text{flii\_2016}_i
\end{aligned}$$

where $\text{logit}(\pi_i)$ models the probability of zero (no deforestation) and $\log(\mu_i)$ models the mean deforested area when deforestation occurs.

> **NOTE:**
>
> **How to read the results.** Coefficients are on the log scale. In the positive part, `exp(coefficient)` is a ratio: 1.0 means no effect and values below 1 mean less deforested area. In the zero part, the coefficient describes how the probability of *no deforestation* changes. We treat a factor as supported when its 95% credible interval excludes zero.

Code

``` downlit
model_def_hurdle_BuildSlope <- brm(
  bf(deforested_area  ~ buildings + slope + flii_2016,
     hu ~ elevation +  urban),
  data = regre_table,
  family = hurdle_gamma(link = "log", link_hu = "logit"), #hurdle_lognormal(),
  chains = CHAINS, iter = ITER*2, warmup = WARMUP*2, seed = BAYES_SEED,
  silent = 2
)

# print parameters
tidy(model_def_hurdle_BuildSlope)
#> # A tibble: 7 × 8
#>   effect component group term            estimate std.error  conf.low conf.high
#>   <chr>  <chr>     <lgl> <chr>              <dbl>     <dbl>     <dbl>     <dbl>
#> 1 fixed  cond      NA    (Intercept)    12.8       0.723    11.4      14.2     
#> 2 fixed  cond      NA    hu_(Intercept) -1.72      0.430    -2.57     -0.920   
#> 3 fixed  cond      NA    buildings      -0.0167    0.00736  -0.0301   -0.00102 
#> 4 fixed  cond      NA    slope          -0.114     0.0550   -0.222    -0.00215 
#> 5 fixed  cond      NA    flii_2016      -0.108     0.106    -0.317     0.101   
#> 6 fixed  cond      NA    hu_elevation    0.00388   0.000791  0.00236   0.00547 
#> 7 fixed  cond      NA    hu_urban        0.000371  0.000100  0.000177  0.000566
sjPlot::tab_model((model_def_hurdle_BuildSlope))
```

|              |                 |                       |
|:------------:|:---------------:|:---------------------:|
|              | deforested_area |                       |
|  Predictors  |    Estimates    |       CI (95%)        |
|  Intercept   |    353985.17    | 86864.37 – 1538980.09 |
| hu_Intercept |      0.18       |      0.08 – 0.40      |
|  buildings   |      0.98       |      0.97 – 1.00      |
|    slope     |      0.89       |      0.80 – 1.00      |
|  flii_2016   |      0.90       |      0.73 – 1.11      |
| hu_elevation |      1.00       |      1.00 – 1.01      |
|   hu_urban   |      1.00       |      1.00 – 1.00      |
| Observations |       745       |                       |
|   R² Bayes   |      0.054      |                       |

Code

``` downlit

hurdle_intercept <- tidy(model_def_hurdle_BuildSlope) |> 
  filter(term == "hu_(Intercept)") |> 
  pull(estimate)

hurdle_lifeexp <- tidy(model_def_hurdle_BuildSlope) |> 
  filter(term == "hu_elevation") |> 
  pull(estimate)

# elevation is in metres: report the change in P(zero) for a +100 m step,
# not a +1 m step (which is ~0.0007 and uninformative).
elev_step <- 100
plogis(hurdle_intercept + elev_step * hurdle_lifeexp) - plogis(hurdle_intercept)
#> b_hu_Intercept 
#>     0.05680928


# Extract posterior draws as an array/matrix
draws2 <- as.matrix(model_def_hurdle_BuildSlope)

# Plot sorted intervals for all random intercepts
mcmc_intervals(
    draws2,
    regex_pars = c("buildings",  "slope"),
    prob = 0.5,        # Inner thick interval (50%)
    prob_outer = 0.95, # Outer thin interval (95%)
    point_est = "median"
) +
    geom_vline(xintercept = 0, linetype = "dashed")
```

[![](index_files/figure-html/unnamed-chunk-3-1.png)](index_files/figure-html/unnamed-chunk-3-1.png)

Code

``` downlit


# Plot sorted intervals for all random intercepts
mcmc_intervals(
    draws2,
    regex_pars = c("elevation", "urban"),
    prob = 0.5,        # Inner thick interval (50%)
    prob_outer = 0.95, # Outer thin interval (95%)
    point_est = "median"
) +
    geom_vline(xintercept = 0, linetype = "dashed")
```

[![](index_files/figure-html/unnamed-chunk-3-2.png)](index_files/figure-html/unnamed-chunk-3-2.png)

Slope and the number of public buildings matter most for the intensity of deforestation, while elevation and distance to urban area matter for the probability of zero deforestation.

#### Display conditional effects

[`conditional_effects()`](https://paulbuerkner.com/brms/reference/conditional_effects.brmsfit.html) plots the predicted values for one coefficient while holding the others constant, and back-transforms them to the original scale.

Code

``` downlit
conditional_effects(model_def_hurdle_BuildSlope, c("buildings", "slope"))
```

[![](index_files/figure-html/unnamed-chunk-4-1.png)](index_files/figure-html/unnamed-chunk-4-1.png)

[![](index_files/figure-html/unnamed-chunk-4-2.png)](index_files/figure-html/unnamed-chunk-4-2.png)

Code

``` downlit
conditional_effects(model_def_hurdle_BuildSlope, dpar = "hu")
```

[![](index_files/figure-html/unnamed-chunk-4-3.png)](index_files/figure-html/unnamed-chunk-4-3.png)

[![](index_files/figure-html/unnamed-chunk-4-4.png)](index_files/figure-html/unnamed-chunk-4-4.png)

[![](index_files/figure-html/unnamed-chunk-4-5.png)](index_files/figure-html/unnamed-chunk-4-5.png)

[![](index_files/figure-html/unnamed-chunk-4-6.png)](index_files/figure-html/unnamed-chunk-4-6.png)

[![](index_files/figure-html/unnamed-chunk-4-7.png)](index_files/figure-html/unnamed-chunk-4-7.png)

> On the y-axis of the last three plots, `hu` is the probability of zero deforestation.

### Hurdle model with spatial autocorrelation

We add spatial random effects (a conditional autoregressive, CAR, term) to both the area and the zero parts.

Code

``` downlit
# 1. Create binary adjacency matrix from an sf polygon object (polygons_sf)
nb <- poly2nb(hexagons_sf, queen = TRUE)
W <- nb2mat(nb, style = "B", zero.policy = TRUE)
rownames(W) <- hexagons_sf$ID

# 2. Specify distributional formula: spatial CAR on both count and hurdle parts
formula_areal <- bf(
  deforested_area  ~ buildings + slope + flii_2016 + car(W, gr = ID, type = "bym2"),
  hu ~ elevation +  urban + car(W, gr = ID, type = "bym2")
)

# 3. Fit hurdle-Gamma model with BYM2 spatial effects
model_def_hurdle_BuildSlope_CAR <- brm(
  formula = formula_areal,
  data = hexagons_sf,
  data2 = list(W = W),
  family = hurdle_gamma(link = "log", link_hu = "logit"),
  # More iterations + higher adapt_delta to keep bulk-ESS above ~400 on the
  # spatial random effects (the previous run had a few parameters near 70-100).
  chains = 3,
  iter = 10000,
  warmup = 5000,
  thin = 5,
  cores = 6,
  silent = 2,
  backend = "cmdstanr", # optional, often faster
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)

# Convergence: report Rhat and ESS for the spatial model before interpreting
# its random effects or predictions.
# posterior::summarise_draws(
#   model_def_hurdle_BuildSlope_CAR,
#   "rhat", "ess_bulk", "ess_tail"
# ) |> dplyr::arrange(dplyr::desc(rhat))
# 

summary(model_def_hurdle_BuildSlope_CAR)
#>  Family: hurdle_gamma 
#>   Links: mu = log; hu = logit 
#> Formula: deforested_area ~ buildings + slope + flii_2016 + car(W, gr = ID, type = "bym2") 
#>          hu ~ elevation + urban + car(W, gr = ID, type = "bym2")
#>    Data: hexagons_sf (Number of observations: 745) 
#>   Draws: 3 chains, each with iter = 10000; warmup = 5000; thin = 5;
#>          total post-warmup draws = 3000
#> 
#> Correlation Structures:
#>           Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
#> rhocar        0.79      0.19     0.28     0.99 1.00     1659     2116
#> rhocar_hu     0.98      0.02     0.92     1.00 1.00     1826     2083
#> sdcar         0.70      0.23     0.26     1.18 1.00      989     1455
#> sdcar_hu      7.10      1.78     4.35    11.19 1.00     1455     2299
#> 
#> Regression Coefficients:
#>              Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
#> Intercept       11.39      1.22     8.84    13.58 1.00      894     1811
#> hu_Intercept   -15.30      5.70   -28.26    -6.10 1.00      577      979
#> buildings       -0.02      0.01    -0.03     0.00 1.00     1722     2650
#> slope           -0.16      0.07    -0.29    -0.03 1.00     1644     2500
#> flii_2016        0.04      0.16    -0.25     0.36 1.00      999     1800
#> hu_elevation     0.03      0.01     0.02     0.06 1.00      748     1165
#> hu_urban         0.00      0.00    -0.00     0.00 1.00     1296     2237
#> 
#> Further Distributional Parameters:
#>       Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
#> shape     0.77      0.10     0.60     0.99 1.00     1644     2106
#> 
#> Draws were sampled using sample(hmc). For each parameter, Bulk_ESS
#> and Tail_ESS are effective sample size measures, and Rhat is the potential
#> scale reduction factor on split chains (at convergence, Rhat = 1).
# Check the convergence table above before interpreting the random effects: max Rhat should be ≲ 1.01 and bulk-ESS ≳ 400 (the larger run and higher `adapt_delta` are set to achieve this). 

# print parameters
tidy(model_def_hurdle_BuildSlope_CAR)
#> # A tibble: 7 × 8
#>   effect component group term             estimate std.error  conf.low conf.high
#>   <chr>  <chr>     <lgl> <chr>               <dbl>     <dbl>     <dbl>     <dbl>
#> 1 fixed  cond      NA    (Intercept)     11.4       1.22       8.84e+0  13.6    
#> 2 fixed  cond      NA    hu_(Intercept) -15.3       5.70      -2.83e+1  -6.10   
#> 3 fixed  cond      NA    buildings       -0.0156    0.00942   -3.26e-2   0.00384
#> 4 fixed  cond      NA    slope           -0.159     0.0673    -2.89e-1  -0.0257 
#> 5 fixed  cond      NA    flii_2016        0.0416    0.160     -2.53e-1   0.362  
#> 6 fixed  cond      NA    hu_elevation     0.0349    0.0115     1.68e-2   0.0613 
#> 7 fixed  cond      NA    hu_urban         0.000582  0.000605  -5.32e-4   0.00187
sjPlot::tab_model((model_def_hurdle_BuildSlope_CAR))
```

|              |                 |                     |
|:------------:|:---------------:|:-------------------:|
|              | deforested_area |                     |
|  Predictors  |    Estimates    |      CI (95%)       |
|  Intercept   |    95319.77     | 6903.84 – 790054.26 |
| hu_Intercept |      0.00       |     0.00 – 0.00     |
|  buildings   |      0.98       |     0.97 – 1.00     |
|    slope     |      0.85       |     0.75 – 0.97     |
|  flii_2016   |      1.03       |     0.78 – 1.44     |
| hu_elevation |      1.03       |     1.02 – 1.06     |
|   hu_urban   |      1.00       |     1.00 – 1.00     |
| Observations |       745       |                     |
|   R² Bayes   |      0.444      |                     |

Code

``` downlit


# # Inspect exact parameter names first
# vars <- variables(model_def_hurdle_BuildSlope_CAR)
# car_vars <- grep("^(b_|sdcar|car|sigma|shape|phi)", vars, value = TRUE)
# 
# draws_arr <- as_draws_array(model_def_hurdle_BuildSlope_CAR, variable = car_vars)
# 
# #################
# # Trace plots & rank plots (rank histograms are great for spotting stickiness)
# # mcmc_trace(draws_arr, facet_args = list(ncol = 2))
# # mcmc_rank_overlay(draws_arr, facet_args = list(ncol = 2))
# 
# # Autocorrelation & effective sample size / R-hat summaries
# # mcmc_acf(draws_arr)
# rhat_vals <- rhat(model_def_hurdle_BuildSlope_CAR)
# mcmc_rhat(rhat_vals[car_vars])
# mcmc_neff(neff_ratio(model_def_hurdle_BuildSlope_CAR)[car_vars])

# Extract posterior draws as an array/matrix
draws3 <- as.matrix(model_def_hurdle_BuildSlope_CAR)


# # Plot sorted intervals for all random intercepts
mcmc_intervals(model_def_hurdle_BuildSlope_CAR,
  prob = 0.5,
  # apply same transformation to all selected parameters
  # mcmc_intervals(x, regex_pars = "beta", transformations = "exp")
  prob_outer = 0.95, # Outer thin interval (95%)
  point_est = "median", # mean,
  regex_pars = c("slope", "buildings", "flii_2016",
                  "elevation", "urban")) + 
geom_vline(xintercept = 0, linetype = "dashed")
```

[![](index_files/figure-html/unnamed-chunk-5-1.png)](index_files/figure-html/unnamed-chunk-5-1.png)

Slope is a strong, clearly supported driver of how much area is deforested, and elevation is a strong, clearly supported driver of whether a hexagon is deforested by mining at all. Building density shows a weak effect whose interval is close to no effect, so we treat it as weak evidence of how much area is deforested. Distance to urban areas shows a weak effect whose interval is close to no effect, so we treat it as weak evidence of whether a hexagon is deforested by mining.

Note on flii 2016: The sign of flii_2016 flips from the non-spatial to the the spatial model, changing from negative to positive. In both cases, the confidence interval crosses zero indicating this is not a good predictor. So this is not an inference issue—but it is worth noting: the sign is not stable.

### Is the hurdle justified? Compare with single-part alternatives

The hurdle is defensible on process grounds (zero-dominated response plus two distinct processes), but to check that it is also *statistically preferred* we test a single-part alternative. A plain Gamma GLM is **not** admissible here: the response contains structural zeros and the Gamma distribution requires y \> 0. The appropriate single-part competitor is a **Tweedie** (compound Poisson-Gamma), which handles exact zeros in a single distribution.

Unfortunately `brms` 2.24 does not implement a Tweedie (or zero-inflated Gamma) family, so this adequacy check is run using the package **`gamlss`**, on the same response and fixed effects: a zero-adjusted Gamma (two-part: point mass at zero + Gamma) versus a single-part Tweedie model.

This part is not a Bayesian fit: it uses a (penalised) likelihood algorithm to compare a hurdle model with a simpler Tweedie model and check whether the hurdle is better.

Code

``` downlit
library(gamlss)

# Two-part: zero-adjusted Gamma (point mass at zero + Gamma).
# nu is the probability of a zero, modelled with the same access covariates
# used in the hurdle part of the brms model (elevation + market).
m_hurdle <- gamlss(
  deforested_area ~ buildings + slope + flii_2016,
  sigma.formula = ~ 1,
  nu.formula    = ~ elevation + urban,
  family = ZAGA,
  data = regre_table,
  control = gamlss.control(n.cyc = 100, trace = FALSE)
)

# Single-part: Tweedie (compound Poisson-Gamma; one distribution with a point
# mass at zero). TF() is the gamlss Tweedie family. The power is fixed at 1.5
# (a standard compound Poisson-Gamma value) because estimating it (nu) is
# numerically unstable; set nu.fix = FALSE if you want to estimate it.
m_tweedie <- gamlss(
  deforested_area ~ buildings + slope + flii_2016,
  sigma.formula = ~ 1,
  family = TF(mu.link = "log"),
  data = regre_table,
  control = gamlss.control(n.cyc = 100, trace = FALSE),
  nu.start = 1.5, nu.fix = TRUE
)

knitr::kable(AIC(m_hurdle, m_tweedie))
```

|           |  df |       AIC |
|:----------|----:|----------:|
| m_hurdle  |   8 |  4924.264 |
| m_tweedie |   5 | 11027.009 |

Code

``` downlit

# Lower AIC is better. If the two-part (ZAGA) model wins, a separate zero
# component is warranted and the hurdle structure is justified; if the
# single-part Tweedie ties or wins, the simpler model should be preferred.
DT::datatable(AIC(m_hurdle, m_tweedie))
```

Code

``` downlit

# result2 <- compare_performance(m_hurdle, m_tweedie)
# 
# DT::datatable(result2)
# 
# plot(result2)
```

> The model with the lower AIC is the better-supported family. The zero-adjusted (two-part) model, `m_hurdle`, had the lower AIC, so the extra zero component is supported and the hurdle structure is statistically justified over a simpler single-part model.

### Compare spatial and non-spatial

Code

``` downlit
library(posterior)
library(loo)

###################################
# 2. Compute LOO-CV and compare
# PSIS-LOO is only trustworthy when the Pareto-k diagnostics are clean.
# With many zeros / heavy tails, raw loo() flagged hundreds of cells with
# k > 0.7, which makes the raw comparison uninterpretable. Moment-matching
# (or reloo()) may be required first.
loo_spatial <- add_criterion(model_def_hurdle_BuildSlope_CAR, c("loo", "waic"))
loo_nonspatial <- add_criterion(model_def_hurdle_BuildSlope, c("loo", "waic"))

#loo_spatial    <- loo(model_def_hurdle_BuildSlope_CAR, reloo = TRUE)# moment_match = TRUE)
#loo_nonspatial <- loo(model_def_hurdle_BuildSlope, reloo = TRUE)#    moment_match = TRUE)

# Inspect diagnostics: if any k > 0.7 remain, switch to reloo() or K-fold.
fit_list <- loo_compare(loo_spatial, loo_nonspatial, criterion = "waic")

knitr::kable(fit_list) # for LLm
```

| model | elpd_diff | se_diff | p_worse | diag_diff | diag_elpd | elpd_waic | se_elpd_waic | p_waic | se_p_waic | waic | se_waic |
|:---|---:|---:|---:|:---|:---|---:|---:|---:|---:|---:|---:|
| loo_spatial | 0.0000 | 0.00000 | NA |  |  | -2209.026 | 144.7629 | 96.903472 | 6.3653815 | 4418.052 | 289.5259 |
| loo_nonspatial | -252.5284 | 12.61223 | 1 |  |  | -2461.554 | 154.4096 | 6.718456 | 0.7408409 | 4923.109 | 308.8192 |

Code

``` downlit

DT::datatable(fit_list) # for html
```

The top row (elpd_diff = 0.0) is the higher-ranked model; the spatial model performs better.

### Plot the spatial effect

Code

``` downlit
library(brms)
library(posterior)
library(dplyr)
library(ggplot2)

# 1. Extract posterior draws for CAR parameters
draws3 <- as_draws_df(model_def_hurdle_BuildSlope_CAR)

# Positive count spatial effects (rcar[...])
spatial_y <- draws3 %>%
  select(starts_with("rcar[")) %>%
  summarise(across(everything(), mean)) %>%
  tidyr::pivot_longer(everything(), names_to = "param", values_to = "spatial_effect_y") %>%
  mutate(ID = rownames(W))

# Zero-hurdle spatial effects (rcar_hu[...])
spatial_hu <- draws3 %>%
  select(starts_with("rcar_hu[")) %>%
  summarise(across(everything(), mean)) %>%
  tidyr::pivot_longer(everything(), names_to = "param", values_to = "spatial_effect_hu") %>%
  mutate(ID = rownames(W))

# 2. Join back to sf object (ensure region_id types match, e.g., character)
polygons_plot <- hexagons_sf %>%
  mutate(ID = as.character(ID)) %>%
  left_join(spatial_y, by = "ID") %>%
  left_join(spatial_hu, by = "ID")

# 3. Map the spatial effect (example for the positive count component)
y_map <- ggplot(polygons_plot) +
  geom_sf(aes(fill = spatial_effect_y), color = "white", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    name = "Spatial Effect\n(Log Scale)"
  ) +
  labs(title = "Posterior Mean Spatial Random Effect (Area Component)") +
  theme_minimal()

# 4. Map the spatial effect (example for the hu component)
h_map <- ggplot(polygons_plot) +
  geom_sf(aes(fill = spatial_effect_hu), color = "white", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    name = "Spatial Effect\n(Log Scale)"
  ) +
  labs(title = "Posterior Mean Spatial Random Effect (Zero/Hurdle Component)") +
  theme_minimal()

# Plot both maps
# Side-by-side (2 rows)
y_map / h_map
```

[![](index_files/figure-html/unnamed-chunk-7-1.png)](index_files/figure-html/unnamed-chunk-7-1.png)

Code

``` downlit
# Or explicitly horizontal:
# y_map | h_map
```

### Spatial prediction

Code

``` downlit
# 1. Predict overall expected value E(Y) = (1 - P(Y = 0)) * E(Y | Y > 0)
pred_overall <- fitted(model_def_hurdle_BuildSlope_CAR) |> 
  as.data.frame() |> 
  rename(
    pred_mean = Estimate,
    pred_sd   = Est.Error,
    pred_low  = Q2.5,
    pred_high = Q97.5
  )

# 2. Bind predictions to the sf polygon layer
polygons_pred <- hexagons_sf %>%
  bind_cols(pred_overall)

# 3. Map the predicted mean across polygons
ggplot(polygons_pred) +
  geom_sf(aes(fill = pred_mean), color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(option = "magma", name = "Predicted\n Expected m^2") +
  labs(
    title = "Predicted Expected Deforestation Area (Hurdle-Gamma CAR)",
    subtitle = "Posterior mean combining the zero-hurdle and positive-area components"
  ) +
  theme_minimal()
```

[![](index_files/figure-html/unnamed-chunk-8-1.png)](index_files/figure-html/unnamed-chunk-8-1.png)

Code

``` downlit
# A. Probability of a zero (hu) -> convert to Probability of Occurrence: 1 - hu
prob_zero <- fitted(model_def_hurdle_BuildSlope_CAR, dpar = "hu")[, "Estimate"]

# B. Expected positive area given Y > 0 (mu)
cond_count <- fitted(model_def_hurdle_BuildSlope_CAR, dpar = "mu")[, "Estimate"]

polygons_pred <- polygons_pred %>%
  mutate(
    prob_nonzero = 1 - prob_zero,
    cond_count   = cond_count
  )

# Map 1: Probability of Occurrence (1 - hu)
map_hu <- ggplot(polygons_pred) +
  geom_sf(aes(fill = prob_nonzero), color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(option = "plasma", limits = c(0, 1), name = "P(Y > 0)") +
  labs(title = "Predicted Probability of Non-Zero Deforestation") +
  theme_minimal()

# Map 2: Conditional Positive Count (mu)
map_mu <- ggplot(polygons_pred) +
  geom_sf(aes(fill = cond_count), color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(option = "plasma", name = "E(Y | Y > 0)") +
  labs(title = "Predicted Conditional Positive Deforested Area") +
  theme_minimal()

map_hu / map_mu
```

[![](index_files/figure-html/unnamed-chunk-9-1.png)](index_files/figure-html/unnamed-chunk-9-1.png)

#### interactive map 🗺

Predicted Expected Deforestation Area (Hurdle-Gamma CAR). Combining the zero-hurdle and positive-area components.

Code

``` downlit
# interactive map 🗺 
library(viridisLite)

# Just remember 10,000 m^2 are 1 hectare 
# Convert to hectare to better understanding
polygons_pred$pred_mean_ha <- polygons_pred$pred_mean / 10000

################# Mapview
# Combine several layers with different extents
m <- # Continuous or discrete variable using base R hcl.colors
  mapview(polygons_pred,  zcol = "pred_mean_ha",
  col.regions = viridisLite::plasma, #hcl.colors(10, palette = "YlGnBu", rev = TRUE),
  alpha.regions = 0.5, alpha=0.2,
  layer.name = "Predicted Deforested<br> Area (ha)") 
  # mapview(area, alpha=0.5, alpha.regions = 0.1, color = "salmon", col.regions="salmon") +
  # mapview(road, color = "brown", alpha=0.25) + 
  # mapview(buildings, alpha=0.5, alpha.regions = 0.2, color = "gray", col.regions="gray")  
  # mapview(PA, alpha=0.5, alpha.regions = 0.2, color = "green", col.regions="green") + 
  # mapview(hexagons, alpha=0.5, alpha.regions = 0.2, color = "purple", col.regions="purple") + 
  # mapview(Deforest, alpha=0.5, color = "red", col.regions="red") 
 

# # Get the bounding box of the layer you want to zoom to (must be in WGS84 / EPSG:4326)
# bbox <- st_bbox(st_transform(polygons_pred, 4326))
# 
# # Update the underlying leaflet map view
# m@map <- m@map %>% 
#   fitBounds(
#     lng1 = as.numeric(bbox["xmin"]),
#     lat1 = as.numeric(bbox["ymin"]),
#     lng2 = as.numeric(bbox["xmax"]),
#     lat2 = as.numeric(bbox["ymax"])
#   )


m
```

#### What if…

Deforestation by mining occurs mainly near urban areas and at low elevation. The extent of the deforested area by mining can be predicted by slope and number of public buildings (the last one with weak effect). But what about if we increase the number of public buildings where the deforestation is more likely to occur? Can this make a reduction of deforested area?

Yes, but very little.

Code

``` downlit
#|output: asis


# ═══════════════════════════════════════════════════════════════════════
#  ¿Adding public buildings in high-risk hexagons
# Does it reduce deforestation? How many buildings are needed??
# ═══════════════════════════════════════════════════════════════════════
#
# ⚠️  Warnings 
#
# 1. The spatial model, β_buildings = mean(post$b_buildings) with 
#    95% CI = [sd(0.00936)   -3.32e-2  - 0.00373]. cross zero.
#
#
# 2. buildings only affect the positive part (deforested area > 0),
#    and do not modify the probability of deforestation to occur (hurdle part).

# ── 1. Extract β_buildings from posteriors ──────────────────
post <- as_draws_df(model_def_hurdle_BuildSlope_CAR) |> 
  dplyr::select(.draw, b_buildings)
beta_mean <- mean(post$b_buildings)       # point estimate
beta_q    <- quantile(post$b_buildings, c(0.05, 0.5, 0.95))
# Effect per building  (original scale)
cat(str_glue(
  "β_buildings = {round(beta_mean, 4)} ",
  "[{round(beta_q[1], 4)}, {round(beta_q[3], 4)}]",
  " Per additional building  → area × {round(exp(beta_mean), 4)} ",
  "({round((1 - exp(beta_mean)) * 100, 2)}% of change on positive part (deforestation reduction))\n" #,
))
#> β_buildings = -0.0156 [-0.03, 9e-04] Per additional building  → area × 0.9845 (1.55% of change on positive part (deforestation reduction))
```

The estimated effect of buildings on the positive part of deforestation is $\beta_{\text{buildings}} =$ -0.0156 (95% CI: \[-0.03 - 9^{-4}\]). For each additional building on the deforested hexagons, the expected deforested area changes by a factor of 0.9845, corresponding to a 1.55% reduction in deforestation on the total area.

Code

``` downlit
#|output: asis



# ── 2. Predictions of baseline model CAR ──────────────────────────
pred_baseline <- posterior_epred(model_def_hurdle_BuildSlope_CAR)
baseline_total <- rowSums(pred_baseline)  # total m² esperados por draw
bl_mean <- mean(baseline_total) / 10000   # hectáreas
bl_low  <- quantile(baseline_total, 0.05) / 10000
bl_high <- quantile(baseline_total, 0.95) / 10000
cat(str_glue(
  "Expected deforestation: {round(bl_mean)} ha ",
  "[{round(bl_low)}–{round(bl_high)} ha]\n"
))
#> Expected deforestation: 1645 ha [1364–1996 ha]


# ── 3. High Risk Hexagons (top 25%) ────────────────────────────
hex_mean_pred <- colMeans(pred_baseline)
high_risk <- which(hex_mean_pred >= quantile(hex_mean_pred, 0.75))
n_hr <- length(high_risk)
hr_frac <- mean(rowSums(pred_baseline[, high_risk]) / baseline_total)
cat(str_glue(
  "High Risk: {n_hr} of {ncol(pred_baseline)} hexagons ",
  "→ {round(hr_frac * 100)}% of total deforested area\n\n"
))
#> High Risk: 187 of 745 hexagons → 92% of total deforested area


# ── 4. counterfactual scenario ─────────────────────────────────────
delta_vec <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20) # deforestation reduction

cf <- purrr::map_dfr(delta_vec, function(delta) {
  mult <- exp(post$b_buildings * delta)
  hr_preds <- pred_baseline[, high_risk]
  
  total_new <- baseline_total - 
    rowSums(hr_preds) + 
    rowSums(sweep(hr_preds, 1, mult, `*`))
  
  reduction <- baseline_total - total_new  # > 0 = less deforestation
  
  tibble::tibble(
    delta_per_hex = delta,
    total_added   = delta * n_hr,
    reduction_ha  = mean(reduction) / 10000,
    red_low_ha    = quantile(reduction, 0.05) / 10000,
    red_high_ha   = quantile(reduction, 0.95) / 10000,
    pct_mean      = mean(reduction / baseline_total) * 100,
    pct_low       = quantile(reduction / baseline_total, 0.05) * 100,
    pct_high      = quantile(reduction / baseline_total, 0.95) * 100,
    prob_reduction = mean(reduction > 0)  # probability of reduction
  )
})

# ── 5. Table of results ───────────────────────────────────────────
cf |> 
  dplyr::select(
    delta_per_hex, total_added, pct_mean, pct_low, pct_high, prob_reduction
  ) |> 
  DT::datatable(
    rownames = FALSE,
    colnames = c(
      "# buildings<br>/hexagon",
      "Total<br>buildings",
      "Reduction<br>mean (%)",
      "95% CI<br>low (%)",
      "95% CI<br>high (%)",
      "P(reduction<br>&gt; 0)"
    ),
    caption = htmltools::tags$caption(
      style = "caption-side: top; text-align: left;",
      stringr::str_glue(
        "Counterfactual: To add Buildings on {n_hr} hexagons of high risk ",
        "(β = {round(beta_mean, 4)} [{round(beta_q[1], 4)}, {round(beta_q[3], 4)}]). "
      )
    ),
    escape = FALSE,
    options = list(
      dom = "t",
      ordering = FALSE,
      columnDefs = list(list(className = "dt-right", targets = "_all"))
    )
  ) |> 
  DT::formatRound(
    columns = c("delta_per_hex", "total_added", "pct_mean", "pct_low", "pct_high", "prob_reduction"),
    digits = 4
  )
```

Code

``` downlit

# ── 6. Plot ───────────────────────────────────────────────────────
ggplot(cf, aes(x = total_added)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
  geom_ribbon(aes(ymin = pct_low, ymax = pct_high),
              alpha = 0.2, fill = clrs[4]) +
  geom_line(aes(y = pct_mean), color = clrs[4], linewidth = 1) +
  geom_point(aes(y = pct_mean), color = clrs[4], size = 3) +
  # geom_text(aes(y = pct_mean + 0.5,
  #              label = scales::percent(prob_reduction, accuracy = 1)),
  #          size = 3, color = "grey40") +
  scale_x_continuous(labels = scales::comma) +
  labs(
    title = "Counterfactual: adding public buildings in high-risk hexagons",
    subtitle = str_glue(
      "{n_hr} high-risk hexagons contain {round(hr_frac * 100)}% ",
      "of expected deforested area"
    ),
    x = "Total additional public buildings",
    y = "% reduction in total expected deforested area",
    caption = str_glue(
      "Ribbon: 95% posterior CI. Labels: P(reduction > 0). ",
      "β_buildings 95% CI = [{round(beta_q[1], 4)}, {round(beta_q[3], 4)}] "
    )
  ) +
  theme_nice()
```

[![](index_files/figure-html/unnamed-chunk-12-2.png)](index_files/figure-html/unnamed-chunk-12-2.png)

##### Setting targets

If we want to reduce deforestation by 5%, 10% or 20% how many public buildings do we need?

Code

``` downlit
targets <- c(5, 10, 20)
delta_need <- log(1 - targets / 100 / hr_frac) / beta_mean
total_need <- delta_need * n_hr
```

Point-Estimate Breakeven (assuming $\beta = -0.0156$)

- **Goal 5%:** ~4 buildings/hexagon $\times$ 187 hexagons $\approx$ 671 total buildings.\
- **Goal 10%:** ~8 buildings/hexagon $\times$ 187 hexagons $\approx$ 1383 total buildings.\
- **Goal 20%:** ~16 buildings/hexagon $\times$ 187 hexagons $\approx$ 2945 total buildings.

**+50 buildings/hexagon** has $P(\text{reduction} > 0) = 94\%$.

## Package Citation

Code

``` downlit
pkgs <- cite_packages(output = "paragraph", out.dir = ".") #knitr::kable(pkgs)
pkgs
```

We used R v. 4.6.1 ([R Core Team 2026](#ref-base)) and the following R packages: bayesplot v. 1.17.0 ([Gabry et al. 2019](#ref-bayesplot2019b); [Säilynoja et al. 2022](#ref-bayesplot2022c), [2026](#ref-bayesplot2026d); [Gabry and Mahr 2026](#ref-bayesplot2026a); [Tesso and Vehtari 2026](#ref-bayesplot2026e)), brms v. 2.24.0 ([Bürkner 2017](#ref-brms2017), [2018](#ref-brms2018), [2021](#ref-brms2021)), broom.mixed v. 0.2.9.7 ([Bolker and Robinson 2026](#ref-broommixed)), corrplot v. 0.95 ([Wei and Simko 2024](#ref-corrplot)), corrr v. 0.4.5 ([Kuhn et al. 2025](#ref-corrr)), devtools v. 2.5.2 ([Wickham et al. 2026](#ref-devtools)), DT v. 0.34.0 ([Xie et al. 2025](#ref-DT)), emmeans v. 2.0.5 ([Lenth and Piaskowski 2026](#ref-emmeans)), gamlss v. 5.5.5 ([R. A. Rigby and D. M. Stasinopoulos 2005](#ref-gamlss)), ggh4x v. 0.3.1 ([van den Brand 2025](#ref-ggh4x)), ggtext v. 0.2.0 ([Wilke and Wiernik 2026](#ref-ggtext)), htmltools v. 0.5.9 ([Cheng et al. 2025](#ref-htmltools)), kableExtra v. 1.4.1 ([Zhu 2026](#ref-kableExtra)), knitr v. 1.51 ([Xie 2014](#ref-knitr2014), [2015](#ref-knitr2015), [2025](#ref-knitr2025)), loo v. 2.10.1 ([Vehtari et al. 2017](#ref-loo2017b), [2024a](#ref-loo2024e), [2026](#ref-loo2026a); [Yao et al. 2018](#ref-loo2018d); [Magnusson et al. 2019a](#ref-loo2019g), [2019b](#ref-loo2019h); [Paananen et al. 2021](#ref-loo2021f); [Sivula et al. 2025](#ref-loo2025c)), mapview v. 2.11.4 ([Appelhans et al. 2025](#ref-mapview)), MASS v. 7.3.66 ([Ripley and Venables 2002](#ref-MASS)), metafor v. 5.2.1 ([Viechtbauer 2010](#ref-metafor)), MetBrewer v. 0.2.0 ([Mills 2022](#ref-MetBrewer)), MuMIn v. 1.48.19 ([Bartoń 2026](#ref-MuMIn)), patchwork v. 1.3.2 ([Pedersen 2025](#ref-patchwork)), posterior v. 1.8.1 ([Vehtari et al. 2021](#ref-posterior2021b), [2024b](#ref-posterior2024e); [Lambert and Vehtari 2022](#ref-posterior2022d); [Margossian et al. 2024](#ref-posterior2024c); [Bürkner et al. 2026](#ref-posterior2026a)), pscl v. 1.5.9 ([Zeileis et al. 2008](#ref-pscl2008); [Jackman 2024](#ref-pscl2024)), quarto v. 1.5.1 ([Allaire and Dervieux 2025](#ref-quarto)), rmarkdown v. 2.31 ([Xie et al. 2018](#ref-rmarkdown2018), [2020](#ref-rmarkdown2020); [Allaire et al. 2026](#ref-rmarkdown2026)), scales v. 1.4.0 ([Wickham et al. 2025](#ref-scales)), sf v. 1.1.1 ([Pebesma 2018](#ref-sf2018); [Pebesma and R. Bivand 2023](#ref-sf2023)), sjPlot v. 2.9.0 ([Lüdecke 2025](#ref-sjPlot)), spdep v. 1.4.3 ([Bivand et al. 2013](#ref-spdep2013); [Bivand and Wong 2018](#ref-spdep2018); [Roger Bivand 2022](#ref-spdep2022); [Pebesma and R. S. Bivand 2023](#ref-spdep2023)), styler v. 1.11.0 ([Müller et al. 2025](#ref-styler)), tidybayes v. 3.0.7 ([Kay 2024](#ref-tidybayes)), tidyverse v. 2.0.0 ([Wickham et al. 2019](#ref-tidyverse)), viridisLite v. 0.4.3 ([Garnier et al. 2026](#ref-viridisLite)), visreg v. 3.0.0 ([Breheny and Burchett 2017](#ref-visreg)).

## Session info

Session info

    #> ─ Session info ───────────────────────────────────────────────────────────────────────────────────────────────────────
    #>  setting  value
    #>  version  R version 4.6.1 (2026-06-24 ucrt)
    #>  os       Windows 10 x64 (build 19045)
    #>  system   x86_64, mingw32
    #>  ui       RTerm
    #>  language (EN)
    #>  collate  Spanish_Colombia.utf8
    #>  ctype    Spanish_Colombia.utf8
    #>  tz       America/Bogota
    #>  date     2026-12-22
    #>  pandoc   3.8.3 @ C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools/ (via rmarkdown)
    #>  quarto   1.11.9 @ C:\\Users\\usuario\\AppData\\Local\\Programs\\Quarto\\bin\\quarto.exe
    #> 
    #> ─ Packages ───────────────────────────────────────────────────────────────────────────────────────────────────────────
    #>  ! package           * version    date (UTC) lib source
    #>    abind               1.4-8      2024-09-12 [1] CRAN (R 4.6.0)
    #>    arrayhelpers        1.1-2      2026-07-24 [1] CRAN (R 4.6.2)
    #>    backports           1.5.1      2026-04-03 [1] CRAN (R 4.6.0)
    #>    base64enc           0.1-6      2026-02-02 [2] CRAN (R 4.6.0)
    #>    bayesplot         * 1.17.0     2026-11-20 [1] CRAN (R 4.6.2)
    #>    bayestestR          0.20.0     2026-10-16 [1] CRAN (R 4.6.2)
    #>    boot                1.3-32     2025-08-29 [2] CRAN (R 4.6.1)
    #>    brew                1.0-10     2023-12-16 [1] CRAN (R 4.6.1)
    #>    bridgesampling      1.2-1      2025-11-19 [1] CRAN (R 4.6.2)
    #>    brms              * 2.24.0     2026-12-01 [1] CRAN (R 4.6.2)
    #>    Brobdingnag         1.3-1      2026-09-12 [1] CRAN (R 4.6.2)
    #>    broom             * 1.0.13     2026-05-14 [1] CRAN (R 4.6.1)
    #>    broom.mixed       * 0.2.9.7    2026-02-17 [1] CRAN (R 4.6.2)
    #>    bslib               0.11.0     2026-05-16 [2] CRAN (R 4.6.1)
    #>    cachem              1.1.0      2024-05-16 [2] CRAN (R 4.6.1)
    #>    cellranger          1.1.0      2016-07-27 [1] CRAN (R 4.6.1)
    #>    checkmate           2.3.4      2026-02-03 [1] CRAN (R 4.6.1)
    #>    class               7.3-23     2025-01-01 [2] CRAN (R 4.6.1)
    #>    classInt            0.4-11     2025-01-08 [1] CRAN (R 4.6.1)
    #>    cli                 3.6.6      2026-04-09 [2] CRAN (R 4.6.0)
    #>    cmdstanr            0.9.0      2025-03-30 [1] https://stan-dev.r-universe.dev (R 4.6.2)
    #>    coda                0.19-4.1   2024-01-31 [1] CRAN (R 4.6.1)
    #>    codetools           0.2-20     2024-03-31 [2] CRAN (R 4.6.1)
    #>    corrplot          * 0.95       2024-10-14 [1] CRAN (R 4.6.2)
    #>    corrr             * 0.4.5      2025-08-18 [1] CRAN (R 4.6.2)
    #>    crosstalk           1.2.2      2025-08-26 [1] CRAN (R 4.6.1)
    #>    curl                7.1.0      2026-04-22 [1] CRAN (R 4.6.1)
    #>    data.table          1.18.4     2026-05-06 [1] CRAN (R 4.6.1)
    #>    datawizard          1.5.0      2026-11-04 [1] CRAN (R 4.6.2)
    #>    DBI                 1.3.0      2026-02-25 [1] CRAN (R 4.6.1)
    #>    deldir              2.0-4      2024-02-28 [1] CRAN (R 4.6.1)
    #>    devtools            2.5.2      2026-04-30 [1] CRAN (R 4.6.2)
    #>    digest              0.6.39     2025-11-19 [2] CRAN (R 4.6.1)
    #>    distributional      0.8.1      2026-06-27 [1] CRAN (R 4.6.1)
    #>    dplyr             * 1.2.1      2026-04-03 [1] CRAN (R 4.6.1)
    #>    DT                * 0.34.0     2025-09-02 [1] CRAN (R 4.6.1)
    #>    e1071               1.7-17     2025-12-18 [1] CRAN (R 4.6.1)
    #>    ellipsis            0.3.3      2026-04-04 [1] CRAN (R 4.6.2)
    #>    emmeans           * 2.0.5      2026-11-23 [1] CRAN (R 4.6.2)
    #>    estimability        2.0.0      2026-06-26 [1] CRAN (R 4.6.2)
    #>    evaluate            1.0.5      2025-08-27 [2] CRAN (R 4.6.1)
    #>    farver              2.1.2      2024-05-13 [1] CRAN (R 4.6.1)
    #>    fastmap             1.2.0      2024-05-15 [2] CRAN (R 4.6.1)
    #>    forcats           * 1.0.1      2025-09-25 [1] CRAN (R 4.6.1)
    #>    fs                  2.1.0      2026-04-18 [2] CRAN (R 4.6.1)
    #>    furrr               0.4.0      2026-03-31 [1] CRAN (R 4.6.1)
    #>    future              1.83.0     2026-12-05 [1] CRAN (R 4.6.2)
    #>    gamlss            * 5.5-5      2026-10-06 [1] CRAN (R 4.6.2)
    #>    gamlss.data       * 6.0-7      2025-09-04 [1] CRAN (R 4.6.1)
    #>    gamlss.dist       * 6.1-11     2026-09-10 [1] CRAN (R 4.6.2)
    #>    generics            0.1.4      2025-05-09 [1] CRAN (R 4.6.1)
    #>    ggdist              3.3.3      2025-04-23 [1] CRAN (R 4.6.2)
    #>    ggh4x             * 0.3.1      2025-05-30 [1] CRAN (R 4.6.2)
    #>    ggplot2           * 4.0.3      2026-04-22 [1] CRAN (R 4.6.1)
    #>    ggtext            * 0.2.0      2026-08-28 [1] CRAN (R 4.6.2)
    #>    globals             0.20.0     2026-10-11 [1] CRAN (R 4.6.1)
    #>    glue                1.8.1      2026-04-17 [1] CRAN (R 4.6.1)
    #>    grateful          * 0.3.0      2025-09-04 [1] CRAN (R 4.6.1)
    #>    gridExtra           2.3.1      2026-06-25 [1] CRAN (R 4.6.2)
    #>    gridtext            0.1.6      2026-02-19 [1] CRAN (R 4.6.2)
    #>    gtable              0.3.6      2024-10-25 [1] CRAN (R 4.6.1)
    #>    hms                 1.1.4      2025-10-17 [1] CRAN (R 4.6.1)
    #>    htmltools           0.5.9      2025-12-04 [2] CRAN (R 4.6.1)
    #>    htmlwidgets         1.6.4      2023-12-06 [1] CRAN (R 4.6.1)
    #>    igraph              2.3.3      2026-06-26 [1] CRAN (R 4.6.1)
    #>    inline              0.3.21     2025-01-09 [1] CRAN (R 4.6.2)
    #>    insight             1.7.0      2026-10-30 [1] CRAN (R 4.6.2)
    #>    jquerylib           0.1.4      2021-04-26 [2] CRAN (R 4.6.1)
    #>    jsonlite            2.0.0      2025-03-27 [2] CRAN (R 4.6.1)
    #>    kableExtra        * 1.4.1      2026-07-08 [1] CRAN (R 4.6.1)
    #>    KernSmooth          2.23-26    2025-01-01 [2] CRAN (R 4.6.1)
    #>    knitr               1.51       2025-12-20 [2] CRAN (R 4.6.1)
    #>    labeling            0.4.3      2023-08-29 [1] CRAN (R 4.6.0)
    #>    later               1.4.8      2026-03-05 [1] CRAN (R 4.6.1)
    #>    lattice             0.22-9     2026-02-09 [2] CRAN (R 4.6.1)
    #>    leafem              0.2.5      2025-08-28 [1] CRAN (R 4.6.1)
    #>    leaflet             2.2.3      2025-09-04 [1] CRAN (R 4.6.1)
    #>    leaflet.providers   3.0.0      2026-03-18 [1] CRAN (R 4.6.1)
    #>    leafpop             0.1.0      2021-05-22 [1] CRAN (R 4.6.1)
    #>    lifecycle           1.0.5      2026-01-08 [2] CRAN (R 4.6.1)
    #>    listenv             1.1.0      2026-10-04 [1] CRAN (R 4.6.2)
    #>    loo               * 2.10.1     2026-07-24 [1] CRAN (R 4.6.2)
    #>    lubridate         * 1.9.5      2026-02-04 [1] CRAN (R 4.6.1)
    #>    magrittr            2.0.5      2026-04-04 [1] CRAN (R 4.6.1)
    #>    mapview           * 2.11.4     2025-09-08 [1] CRAN (R 4.6.1)
    #>    MASS              * 7.3-66     2026-07-15 [1] CRAN (R 4.6.2)
    #>    mathjaxr            2.0-0      2025-12-01 [1] CRAN (R 4.6.1)
    #>    Matrix            * 1.7-5      2026-03-21 [2] CRAN (R 4.6.1)
    #>    matrixStats         1.5.0      2025-01-07 [1] CRAN (R 4.6.1)
    #>    memoise             2.0.1      2021-11-26 [2] CRAN (R 4.6.1)
    #>    metadat           * 1.6-0      2026-04-29 [1] CRAN (R 4.6.2)
    #>    metafor           * 5.2-1      2026-09-15 [1] CRAN (R 4.6.2)
    #>    MetBrewer         * 0.2.0      2022-03-21 [1] CRAN (R 4.6.2)
    #>    MuMIn             * 1.48.19    2026-03-27 [1] CRAN (R 4.6.2)
    #>    mvtnorm             1.5-0      2026-11-24 [1] CRAN (R 4.6.2)
    #>    nlme              * 3.1-169    2026-03-27 [2] CRAN (R 4.6.1)
    #>    numDeriv          * 2016.8-1.1 2019-06-06 [1] CRAN (R 4.6.0)
    #>    otel                0.2.0      2025-08-29 [1] CRAN (R 4.6.1)
    #>    parallelly          1.48.0     2026-06-29 [1] CRAN (R 4.6.1)
    #>    patchwork         * 1.3.2      2025-08-25 [1] CRAN (R 4.6.1)
    #>    performance         0.20.0     2026-11-20 [1] CRAN (R 4.6.2)
    #>    pillar              1.11.1     2025-09-17 [1] CRAN (R 4.6.1)
    #>    pkgbuild            1.4.8      2025-05-26 [1] CRAN (R 4.6.2)
    #>    pkgconfig           2.0.3      2019-09-22 [1] CRAN (R 4.6.1)
    #>    pkgload             1.5.3      2026-06-15 [1] CRAN (R 4.6.2)
    #>    plyr                1.8.9      2023-10-02 [1] CRAN (R 4.6.1)
    #>    png                 0.1-9      2026-03-15 [1] CRAN (R 4.6.0)
    #>    posterior         * 1.8.1      2026-11-26 [1] CRAN (R 4.6.2)
    #>    processx            3.9.0      2026-04-22 [1] CRAN (R 4.6.1)
    #>    proxy               0.4-29     2025-12-29 [1] CRAN (R 4.6.1)
    #>    ps                  1.9.3      2026-04-20 [1] CRAN (R 4.6.1)
    #>    pscl              * 1.5.9      2024-01-31 [1] CRAN (R 4.6.2)
    #>    purrr             * 1.2.2      2026-04-10 [1] CRAN (R 4.6.1)
    #>    quarto            * 1.5.1      2025-09-04 [1] CRAN (R 4.6.2)
    #>    QuickJSR            1.11.0     2026-08-21 [1] CRAN (R 4.6.2)
    #>    R.cache             0.17.0     2025-05-02 [1] CRAN (R 4.6.2)
    #>    R.methodsS3         1.8.2      2022-06-13 [1] CRAN (R 4.6.1)
    #>    R.oo                1.27.1     2025-05-02 [1] CRAN (R 4.6.1)
    #>    R.utils             2.13.0     2025-02-24 [1] CRAN (R 4.6.2)
    #>    R6                  2.6.1      2025-02-15 [2] CRAN (R 4.6.1)
    #>    raster              3.6-32     2025-03-28 [1] CRAN (R 4.6.1)
    #>    rbibutils           2.4.1      2026-01-21 [1] CRAN (R 4.6.1)
    #>    RColorBrewer        1.1-3      2022-04-03 [1] CRAN (R 4.6.0)
    #>    Rcpp              * 1.1.1-1.1  2026-04-24 [1] CRAN (R 4.6.1)
    #>  D RcppParallel        6.2.1      2026-08-27 [1] CRAN (R 4.6.2)
    #>    Rdpack              2.6.6      2026-02-08 [1] CRAN (R 4.6.1)
    #>    readr             * 2.2.0      2026-02-19 [1] CRAN (R 4.6.1)
    #>    readxl            * 1.5.0      2026-05-16 [1] CRAN (R 4.6.1)
    #>    reformulas          0.4.4      2026-02-02 [1] CRAN (R 4.6.1)
    #>    renv                1.2.3      2026-05-16 [1] CRAN (R 4.6.1)
    #>    reshape2            1.4.5      2025-11-12 [1] CRAN (R 4.6.1)
    #>    rlang               1.3.0      2026-07-05 [1] CRAN (R 4.6.2)
    #>    rmarkdown           2.31       2026-03-26 [2] CRAN (R 4.6.1)
    #>    rstan               2.32.7     2025-03-10 [1] CRAN (R 4.6.2)
    #>    rstantools          2.7.1      2026-08-29 [1] CRAN (R 4.6.2)
    #>    rstudioapi          0.19.0     2026-06-11 [1] CRAN (R 4.6.1)
    #>    s2                  1.1.11     2026-06-01 [1] CRAN (R 4.6.1)
    #>    S7                  0.2.2      2026-04-22 [1] CRAN (R 4.6.1)
    #>    sass                0.4.10     2025-04-11 [2] CRAN (R 4.6.1)
    #>    satellite           1.0.6      2025-08-21 [1] CRAN (R 4.6.1)
    #>    scales            * 1.4.0      2025-04-24 [1] CRAN (R 4.6.1)
    #>    sessioninfo         1.2.4      2026-06-04 [1] CRAN (R 4.6.2)
    #>    sf                * 1.1-1      2026-05-06 [1] CRAN (R 4.6.1)
    #>    sjlabelled          1.2.0      2022-04-10 [1] CRAN (R 4.6.2)
    #>    sjmisc              2.8.11     2025-07-30 [1] CRAN (R 4.6.2)
    #>    sjPlot            * 2.9.0      2025-07-10 [1] CRAN (R 4.6.2)
    #>    sp                  2.2-1      2026-02-13 [1] CRAN (R 4.6.1)
    #>    spData            * 2.3.5      2026-05-04 [1] CRAN (R 4.6.2)
    #>    spdep             * 1.4-3      2026-11-22 [1] CRAN (R 4.6.2)
    #>    StanHeaders         2.39.1.1   2026-11-03 [1] CRAN (R 4.6.2)
    #>    stringi             1.8.7      2025-03-27 [1] CRAN (R 4.6.0)
    #>    stringr           * 1.6.0      2025-11-04 [1] CRAN (R 4.6.1)
    #>    styler            * 1.11.0     2025-10-13 [1] CRAN (R 4.6.2)
    #>    survival            3.8-6      2026-01-16 [2] CRAN (R 4.6.1)
    #>    svglite             2.2.2      2025-10-21 [1] CRAN (R 4.6.1)
    #>    svUnit              1.0.8      2025-08-26 [1] CRAN (R 4.6.2)
    #>    systemfonts         1.3.2      2026-03-05 [1] CRAN (R 4.6.1)
    #>    tensorA             0.36.2.1   2023-12-13 [1] CRAN (R 4.6.0)
    #>    terra               1.9-34     2026-06-19 [1] CRAN (R 4.6.1)
    #>    textshaping         1.0.5      2026-03-06 [1] CRAN (R 4.6.1)
    #>    tibble            * 3.3.1      2026-01-11 [1] CRAN (R 4.6.1)
    #>    tidybayes         * 3.0.7      2024-09-15 [1] CRAN (R 4.6.2)
    #>    tidyr             * 1.3.2      2025-12-19 [1] CRAN (R 4.6.1)
    #>    tidyselect          1.2.1      2024-03-11 [1] CRAN (R 4.6.1)
    #>    tidyverse         * 2.0.0      2023-02-22 [1] CRAN (R 4.6.1)
    #>    timechange          0.4.0      2026-01-29 [1] CRAN (R 4.6.1)
    #>    tzdb                0.5.0      2025-03-15 [1] CRAN (R 4.6.1)
    #>    units               1.0-1      2026-03-11 [1] CRAN (R 4.6.1)
    #>    usethis             3.2.2      2026-09-10 [1] CRAN (R 4.6.2)
    #>    utf8                1.2.6      2025-06-08 [1] CRAN (R 4.6.1)
    #>    uuid                1.2-2      2026-01-23 [1] CRAN (R 4.6.0)
    #>    V8                  8.2.0      2026-04-21 [1] CRAN (R 4.6.1)
    #>    vctrs               0.7.3      2026-04-11 [1] CRAN (R 4.6.1)
    #>    viridisLite       * 0.4.3      2026-02-04 [1] CRAN (R 4.6.1)
    #>    visreg            * 3.0.0      2026-07-28 [1] CRAN (R 4.6.2)
    #>    withr               3.0.3      2026-06-19 [1] CRAN (R 4.6.1)
    #>    wk                  0.9.5      2025-12-18 [1] CRAN (R 4.6.1)
    #>    xfun                0.60       2026-07-09 [1] CRAN (R 4.6.1)
    #>    xml2                1.6.0      2026-06-22 [1] CRAN (R 4.6.1)
    #>    xtable              1.8-8      2026-02-22 [1] CRAN (R 4.6.2)
    #>    yaml                2.3.12     2025-12-10 [2] CRAN (R 4.6.1)
    #> 
    #>  [1] C:/Users/usuario/AppData/Local/R/win-library/4.6
    #>  [2] C:/Program Files/R/R-4.6.1/library
    #> 
    #>  * ── Packages attached to the search path.
    #>  D ── DLL MD5 mismatch, broken installation.
    #> 
    #> ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

Back to top

## References

Allaire, JJ, and Christophe Dervieux. 2025. *quarto: R Interface to “Quarto” Markdown Publishing System*. <https://doi.org/10.32614/CRAN.package.quarto>.

Allaire, JJ, Yihui Xie, Christophe Dervieux, et al. 2026. *rmarkdown: Dynamic Documents for r*. <https://github.com/rstudio/rmarkdown>.

Appelhans, Tim, Florian Detsch, Christoph Reudenbach, and Stefan Woellauer. 2025. *mapview: Interactive Viewing of Spatial Data in r*. <https://doi.org/10.32614/CRAN.package.mapview>.

Bartoń, Kamil. 2026. *MuMIn: Multi-Model Inference*. <https://doi.org/10.32614/CRAN.package.MuMIn>.

Bivand, Roger S., Edzer Pebesma, and Virgilio Gómez-Rubio. 2013. *Applied Spatial Data Analysis with R, Second Edition*. Springer, NY. <https://asdar-book.org/>.

Bivand, Roger, and David W. S. Wong. 2018. “Comparing Implementations of Global and Local Indicators of Spatial Association.” *TEST* 27 (3): 716–48. <https://doi.org/10.1007/s11749-018-0599-x>.

Bolker, Ben, and David Robinson. 2026. *broom.mixed: Tidying Methods for Mixed Models*. <https://doi.org/10.32614/CRAN.package.broom.mixed>.

Breheny, Patrick, and Woodrow Burchett. 2017. “Visualization of Regression Models Using Visreg.” *The R Journal* 9 (2): 56–71. <https://doi.org/10.32614/RJ-2017-046>.

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1): 1–28. <https://doi.org/10.18637/jss.v080.i01>.

Bürkner, Paul-Christian. 2018. “Advanced Bayesian Multilevel Modeling with the R Package brms.” *The R Journal* 10 (1): 395–411. <https://doi.org/10.32614/RJ-2018-017>.

Bürkner, Paul-Christian. 2021. “Bayesian Item Response Modeling in R with brms and Stan.” *Journal of Statistical Software* 100 (5): 1–54. <https://doi.org/10.18637/jss.v100.i05>.

Bürkner, Paul-Christian, Jonah Gabry, Matthew Kay, and Aki Vehtari. 2026. *posterior: Tools for Working with Posterior Distributions*. <https://mc-stan.org/posterior/>.

Cheng, Joe, Carson Sievert, Barret Schloerke, Winston Chang, Yihui Xie, and Jeff Allen. 2025. *htmltools: Tools for HTML*. <https://doi.org/10.32614/CRAN.package.htmltools>.

Gabry, Jonah, and Tristan Mahr. 2026. *bayesplot: Plotting for Bayesian Models*. <https://mc-stan.org/bayesplot/>.

Gabry, Jonah, Daniel Simpson, Aki Vehtari, Michael Betancourt, and Andrew Gelman. 2019. “Visualization in Bayesian Workflow.” *J. R. Stat. Soc. A* 182 (2): 389–402. <https://doi.org/10.1111/rssa.12378>.

Garnier, Simon, Ross, et al. 2026. *viridis(Lite) - Colorblind-Friendly Color Maps for r*. <https://doi.org/10.5281/zenodo.4678326>.

Jackman, Simon. 2024. *pscl: Classes and Methods for R Developed in the Political Science Computational Laboratory*. University of Sydney. <https://github.com/atahk/pscl/>.

Kay, Matthew. 2024. *tidybayes: Tidy Data and Geoms for Bayesian Models*. <https://doi.org/10.5281/zenodo.1308151>.

Kuhn, Max, Simon Jackson, and Jorge Cimentada. 2025. *corrr: Correlations in r*. <https://doi.org/10.32614/CRAN.package.corrr>.

Lambert, Ben, and Aki Vehtari. 2022. “Rstar: A Robust MCMC Convergence Diagnostic with Uncertainty Using Decision Tree Classifiers.” *Bayesian Analysis* 17 (2): 353–79. <https://doi.org/10.1214/20-BA1252>.

Lenth, Russell V., and Julia Piaskowski. 2026. *emmeans: Estimated Marginal Means, Aka Least-Squares Means*. <https://doi.org/10.32614/CRAN.package.emmeans>.

Lüdecke, Daniel. 2025. *sjPlot: Data Visualization for Statistics in Social Science*. <https://CRAN.R-project.org/package=sjPlot>.

Magnusson, Måns, Michael Riis Andersen, Johan Jonasson, and Aki Vehtari. 2019a. “Leave-One-Out Cross-Validation for Large Data.” *Thirty-Sixth International Conference on Machine Learning* 97: 4244–53.

Magnusson, Måns, Michael Riis Andersen, Johan Jonasson, and Aki Vehtari. 2019b. “Leave-One-Out Cross-Validation for Model Comparison in Large Data.” *Proceedings of the 23rd International Conference on Artificial Intelligence and Statistics (AISTATS)* 108: 341–51.

Margossian, Charles C., Matthew D. Hoffman, Pavel Sountsov, Lionel Riou-Durand, Aki Vehtari, and Andrew Gelman. 2024. “Nested Rhat: Assessing the Convergence of Markov Chain Monte Carlo When Running Many Short Chains.” *Bayesian Analysis*, ahead of print. <https://doi.org/10.1214/24-BA1453>.

Mills, Blake Robert. 2022. *MetBrewer: Color Palettes Inspired by Works at the Metropolitan Museum of Art*. <https://doi.org/10.32614/CRAN.package.MetBrewer>.

Müller, Kirill, Lorenz Walthert, and Indrajeet Patil. 2025. *styler: Non-Invasive Pretty Printing of r Code*. <https://doi.org/10.32614/CRAN.package.styler>.

Paananen, Topi, Juho Piironen, Paul-Christian Buerkner, and Aki Vehtari. 2021. “Implicitly Adaptive Importance Sampling.” *Statistics and Computing* 31: 16.

Pebesma, Edzer. 2018. “Simple Features for R: Standardized Support for Spatial Vector Data.” *The R Journal* 10 (1): 439–46. <https://doi.org/10.32614/RJ-2018-009>.

Pebesma, Edzer, and Roger Bivand. 2023. *Spatial Data Science: With applications in R*. Chapman and Hall/CRC. <https://doi.org/10.1201/9780429459016>.

Pebesma, Edzer, and Roger S. Bivand. 2023. *Spatial Data Science with Applications in R*. Chapman & Hall. <https://r-spatial.org/book/>.

Pedersen, Thomas Lin. 2025. *patchwork: The Composer of Plots*. <https://doi.org/10.32614/CRAN.package.patchwork>.

R Core Team. 2026. *R: A Language and Environment for Statistical Computing*. R Foundation for Statistical Computing. <https://doi.org/10.32614/R.manuals>.

R. A. Rigby, and D. M. Stasinopoulos. 2005. “Generalized Additive Models for Location, Scale and Shape,(with Discussion).” *Applied Statistics* 54.3: 507–54.

Ripley, Brian D., and William N. Venables. 2002. *Modern Applied Statistics with s*. Fourth. Springer. <https://www.stats.ox.ac.uk/pub/MASS4/>.

Roger Bivand. 2022. “R Packages for Analyzing Spatial Data: A Comparative Case Study with Areal Data.” *Geographical Analysis* 54 (3): 488–518. <https://doi.org/10.1111/gean.12319>.

Säilynoja, Teemu, Paul-Christian Bürkner, and Aki Vehtari. 2022. “Graphical Test for Discrete Uniformity and Its Applications in Goodness-of-Fit Evaluation and Multiple Sample Comparison.” *Statistics and Computing* 32 (2): 32. <https://doi.org/10.1007/s11222-022-10090-6>.

Säilynoja, Teemu, Andrew Johnson, Osvaldo Martin, and Aki Vehtari. 2026. “Recommendations for Visual Predictive Checks in Bayesian Workflow.” *Journal of Visualization and Interaction* 1 (1). <https://doi.org/10.54337/jovi.v1i1.11478>.

Sivula, Tuomas, Måns Magnusson, Asael Alonzo Matamoros, and Aki Vehtari. 2025. “Uncertainty in Bayesian Leave-One-Out Cross-Validation Based Model Comparison.” *Bayesian Analysis*.

Tesso, Herman, and Aki Vehtari. 2026. “LOO-PIT Predictive Model Checking.” *arXiv Preprint arXiv:2603.02928*, ahead of print. <https://doi.org/10.48550/arXiv.2603.02928>.

van den Brand, Teun. 2025. *Ggh4x: Hacks for “ggplot2”*. <https://doi.org/10.32614/CRAN.package.ggh4x>.

Vehtari, Aki, Jonah Gabry, Måns Magnusson, et al. 2026. *loo: Efficient Leave-One-Out Cross-Validation and WAIC for Bayesian Models*. <https://mc-stan.org/loo/>.

Vehtari, Aki, Andrew Gelman, and Jonah Gabry. 2017. “Practical Bayesian Model Evaluation Using Leave-One-Out Cross-Validation and WAIC.” *Statistics and Computing* 27: 1413–32. <https://doi.org/10.1007/s11222-016-9696-4>.

Vehtari, Aki, Andrew Gelman, Daniel Simpson, Bob Carpenter, and Paul-Christian Bürkner. 2021. “Rank-Normalization, Folding, and Localization: An Improved Rhat for Assessing Convergence of MCMC (with Discussion).” *Bayesian Analysis* 16 (2): 667–718.

Vehtari, Aki, Daniel Simpson, Andrew Gelman, Yuling Yao, and Jonah Gabry. 2024a. “Pareto Smoothed Importance Sampling.” *Journal of Machine Learning Research* 25 (72): 1–58.

Vehtari, Aki, Daniel Simpson, Andrew Gelman, Yuling Yao, and Jonah Gabry. 2024b. “Pareto Smoothed Importance Sampling.” *Journal of Machine Learning Research* 25 (72): 1–58.

Viechtbauer, Wolfgang. 2010. “Conducting Meta-Analyses in R with the metafor Package.” *Journal of Statistical Software* 36 (3): 1–48. <https://doi.org/10.18637/jss.v036.i03>.

Wei, Taiyun, and Viliam Simko. 2024. *R Package “corrplot”: Visualization of a Correlation Matrix*. <https://github.com/taiyun/corrplot>.

Wickham, Hadley, Mara Averick, Jennifer Bryan, et al. 2019. “Welcome to the tidyverse.” *Journal of Open Source Software* 4 (43): 1686. <https://doi.org/10.21105/joss.01686>.

Wickham, Hadley, Jim Hester, Winston Chang, and Jennifer Bryan. 2026. *devtools: Tools to Make Developing r Packages Easier*. <https://doi.org/10.32614/CRAN.package.devtools>.

Wickham, Hadley, Thomas Lin Pedersen, and Dana Seidel. 2025. *scales: Scale Functions for Visualization*. <https://doi.org/10.32614/CRAN.package.scales>.

Wilke, Claus O., and Brenton M. Wiernik. 2026. *ggtext: Improved Text Rendering Support for “ggplot2”*. <https://doi.org/10.32614/CRAN.package.ggtext>.

Xie, Yihui. 2014. “knitr: A Comprehensive Tool for Reproducible Research in R.” In *Implementing Reproducible Computational Research*, edited by Victoria Stodden, Friedrich Leisch, and Roger D. Peng. Chapman; Hall/CRC.

Xie, Yihui. 2015. *Dynamic Documents with R and Knitr*. 2nd ed. Chapman; Hall/CRC. <https://yihui.org/knitr/>.

Xie, Yihui. 2025. *knitr: A General-Purpose Package for Dynamic Report Generation in R*. <https://yihui.org/knitr/>.

Xie, Yihui, J. J. Allaire, and Garrett Grolemund. 2018. *R Markdown: The Definitive Guide*. Chapman; Hall/CRC. <https://yihui.org/rmarkdown/>.

Xie, Yihui, Joe Cheng, Xianying Tan, and Garrick Aden-Buie. 2025. *DT: A Wrapper of the JavaScript Library “DataTables”*. <https://doi.org/10.32614/CRAN.package.DT>.

Xie, Yihui, Christophe Dervieux, and Emily Riederer. 2020. *R Markdown Cookbook*. Chapman; Hall/CRC. <https://yihui.org/rmarkdown-cookbook>.

Yao, Yuling, Aki Vehtari, Daniel Simpson, and Andrew Gelman. 2018. “Using Stacking to Average Bayesian Predictive Distributions.” *Bayesian Analysis* 13: 917–1007. <https://doi.org/10.1214/17-BA1091>.

Zeileis, Achim, Christian Kleiber, and Simon Jackman. 2008. “Regression Models for Count Data in R.” *Journal of Statistical Software* 27 (8). <https://www.jstatsoft.org/v27/i08/>.

Zhu, Hao. 2026. *kableExtra: Construct Complex Table with “kable” and Pipe Syntax*. <https://doi.org/10.32614/CRAN.package.kableExtra>.

## Citation

BibTeX citation:

``` quarto-appendix-bibtex
@online{lizcano2026,
  author = {Lizcano, Diego},
  title = {Bayesian {Hurdle} Regression},
  date = {2026-12-05},
  url = {https://dlizcano.github.io/WCS-Risk-Analysis-Regression/posts/2026-12-08-regression2/},
  langid = {en}
}
```

For attribution, please cite this work as:

Lizcano, Diego. 2026. “Bayesian Hurdle Regression.” December 5. <https://dlizcano.github.io/WCS-Risk-Analysis-Regression/posts/2026-12-08-regression2/>.
