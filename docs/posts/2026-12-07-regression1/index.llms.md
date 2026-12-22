**Where this fits.** This post starts from the covariate table built in [Data preparation](../2026-12-07-dataprep/) and narrows it down to the strongest predictors of mined deforested area. We screen correlated variables, compare candidate distributions (Gamma, log-normal, and zero-inflated Beta), run multimodel selection, and end with a first two-part view: how much area is deforested, and whether deforestation occurs at all. The next post ([Bayesian hurdle regression](../2026-12-08-regression2/)) turns these findings into a Bayesian hurdle model with spatial effects.

## Load packages 📦

First we load some R packages

Code

``` downlit
library(grateful) # Facilitate Citation of R Packages
library(readxl) # Read Excel Files
library(readr) # Read CSV Files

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
library(modelsummary) # extracts parameter estimates and confidence intervals
library(easystats)

library(glmmTMB) 
library(DHARMa)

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
```

## Load covariate data 🛢️

Code

``` downlit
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

## Find correlated covariates

Code

``` downlit
# 1. Select only numeric covariates
num_df <- regre_table[sapply(regre_table, is.numeric)]

# 2. Compute correlation matrix (handling missing values)
cor_mat <- cor(num_df, use = "pairwise.complete.obs")

# 3. Find highly correlated pairs (e.g., |r| > 0.7)
high_cor <- which(abs(cor_mat) > 0.7 & lower.tri(cor_mat), arr.ind = TRUE)
correlated_pairs <- data.frame(
  var1 = rownames(cor_mat)[high_cor[, 1]],
  var2 = colnames(cor_mat)[high_cor[, 2]],
  r = cor_mat[high_cor]
)


# 4. Plot the correlation matrix with hierarchical clustering
corrplot::corrplot(
  cor_mat,
  method = "pie",
  type = "upper",
  order = "hclust",
  # addCoef.col = "black", # Show correlation values
  number.cex = 0.7,
  tl.col = "black",
  tl.srt = 45,
  diag = FALSE
)
```

[![](index_files/figure-html/unnamed-chunk-1-1.png)](index_files/figure-html/unnamed-chunk-1-1.png)

`pub_building` is a distance; `buildings` is a count per hexagon.

#### Highly correlated variables:

Code

``` downlit
print(correlated_pairs[order(-abs(correlated_pairs$r)), ])
#>                    var1            var2         r
#> 1 deforestation_percent deforested_area 0.9999982
#> 2             roughness           slope 0.9958900
```

Let’s remove roughness and deforestation_percent, because each duplicates another variable (roughness closely mirrors slope, and the percentage is a rescaled version of the area).

## Distribution of deforestation area by mining on 100 ha hexagons

Let’s find the statistical distribution that best describes the data.

Code

``` downlit
# Use the Johnson color palette
clrs <- MetBrewer::met.brewer("Johnson")

regre_table <- regre_table |>
  # Make a logged version of deforestation
  dplyr::mutate(log_Deforest = log1p(deforested_area)) |>
  dplyr::mutate(is_zero = deforested_area == 0)


plot_dist_unlogged <- regre_table |>
  dplyr::mutate(deforested_area = ifelse(is_zero, -0.1, deforested_area)) |>
  ggplot(aes(x = deforested_area)) +
  geom_histogram(aes(fill = is_zero),
    binwidth = 5000,
    boundary = 0, color = "white"
  ) +
  geom_vline(xintercept = 0) +
  scale_x_continuous(labels = (scale_cut <- cut_short_scale())) +
  scale_fill_manual(
    values = c(clrs[4], clrs[1]),
    guide = guide_legend(reverse = TRUE)
  ) +
  labs(
    x = "Deforestation area", y = "Count", fill = "Is zero?",
    subtitle = "Exponentially shaped, with a bunch of zeros"
  ) +
  theme_nice() +
  theme(legend.position = "bottom")




plot_dist_logged <- regre_table |>
  mutate(log_Deforest = ifelse(is_zero, -0.1, log_Deforest)) |>
  ggplot(aes(x = log_Deforest)) +
  geom_histogram(aes(fill = is_zero),
    binwidth = 0.5,
    boundary = 0, color = "white"
  ) +
  geom_vline(xintercept = 0) +
  scale_x_continuous(labels = label_math(e^.x)) +
  scale_fill_manual(
    values = c(clrs[4], clrs[1]),
    guide = guide_legend(reverse = TRUE)
  ) +
  labs(
    x = "Deforestation area", y = "Count", fill = "Is zero?",
    subtitle = "Log transformed\n
       Normally shaped, with a bunch of zeros;\n
       it's hard to interpret intuitively though"
  ) +
  theme_nice() +
  theme(legend.position = "bottom")

# Stack in two rows by patchwork a/b
plot_dist_unlogged
```

[![](index_files/figure-html/unnamed-chunk-3-1.png)](index_files/figure-html/unnamed-chunk-3-1.png)

Code

``` downlit
plot_dist_logged
```

[![](index_files/figure-html/unnamed-chunk-3-2.png)](index_files/figure-html/unnamed-chunk-3-2.png)

The deforested area resembles a Gamma, log-normal, or zero-inflated Beta distribution. Let’s test each one, first on the continuous (\> 0) subset.

Code

``` downlit


dat <- regre_table %>%
  mutate(
    prop_defor = deforested_area / total_area,
    defor_pos  = ifelse(deforested_area > 0, deforested_area, NA_real_)
  )

# Optional: inspect missing values (ecu_pop_2026_CN_100m_R2025A_v1 has NAs)
# Use a consistent complete-case subset when comparing models with predictors:
dat_cc <- dat %>%
  filter(!is.na(buildings), !is.na(slope), !is.na(road), !is.na(flii_2016))

# --- 1. Positive-only (deforested_area > 0): Gamma vs. Log-normal ---
m_gamma <- glmmTMB(
  deforested_area ~ buildings + slope + road,
  data   = subset(dat_cc, deforested_area > 0),
  family = Gamma(link = "log")
)

# Log-normal via Gaussian GLM on log(deforested_area)
# Note: to compare on the original area scale, add the Jacobian term -2 * sum(log(y))
m_lognorm <- lm(
  log(deforested_area) ~ buildings + slope + road,
  data = subset(dat_cc, deforested_area > 0)
)


# --- 2. Zero-Inflated Beta on proportion in [0, 1) ---
# Beta only works on continuous data from 0 to 1 (proportion of deforestation)
# glmmTMB beta_family() handles exact 0s when ziformula is specified
m_zib <- glmmTMB(
  prop_defor ~ buildings + road + slope,
  ziformula = ~ 1, #elevation + market,
  data      = dat_cc, # subset(dat_cc, deforested_area > 0),
  family    = beta_family(link = "logit")
)

# summary(m_zib)
# summary(m_gamma)

AIC(m_lognorm, m_gamma, m_zib)
#>           df       AIC
#> m_lognorm  5  690.8678
#> m_gamma    5 4187.5463
#> m_zib      6  308.9967
```

### Gamma

Code

``` downlit
plot(simulateResiduals(m_gamma))
```

[![](index_files/figure-html/unnamed-chunk-5-1.png)](index_files/figure-html/unnamed-chunk-5-1.png)

### Log-normal

Code

``` downlit
plot(simulateResiduals(m_lognorm))
```

[![](index_files/figure-html/unnamed-chunk-6-1.png)](index_files/figure-html/unnamed-chunk-6-1.png)

### Zero-Inflated Beta

Code

``` downlit
plot(simulateResiduals(m_zib))
```

[![](index_files/figure-html/unnamed-chunk-7-1.png)](index_files/figure-html/unnamed-chunk-7-1.png)

Note that the zero-inflated Beta was fitted to the whole dataset with a constant zero-inflation term (~1). All three distributions used the same covariates: buildings + slope + road.

> **TIP:**
>
> The Gamma distribution is the best fit for the deforested area.

## Which covariate predicts Deforestation area the best?

Information-theoretic approaches provide methods for model selection and multi-model inference that differ quite a bit from more traditional methods based on null hypothesis testing (e.g., Anderson, 2008; Burnham & Anderson, 2002). These methods can also be used in the meta-analytic context when model fitting is based on likelihood methods.

We now compare candidate models using information-theoretic selection with AICc, the Akaike Information Criterion corrected for small samples.

We keep to main effects and, to keep the comparison interpretable, restrict the search to models with one or two predictors (`m.lim = c(1, 2)`). With 14 candidate covariates that gives 14 + 91 = 105 models, not the full 2^14 = 16,384-model main-effects set, which could be fitted later if a broader search is needed.

We rank the models by AICc and average the best-supported ones to judge how consistently each covariate is selected.

Code

``` downlit
dat_table <- regre_table |>
  dplyr::select(
    deforested_area, buildings, urban,
    pub_building, river1, river2,
    road, gas, market, elevation,
    tree_cov, slope, aspect, flii_2016,
    population_2026
  ) |>
  filter(deforested_area > 0) |>
  as.data.frame()

full <- glm(deforested_area ~ .,
  data = dat_table,
  family = Gamma(link = "log"),
  na.action = "na.fail"
)

# Fit the 105 candidate models and inspect those whose AICc is within 2 units of the best model:


res <- MuMIn::dredge(full,
  rank = "AICc",
  beta = "none", # are standardized?
  # extra = c("R^2"),
  m.lim = c(1, 2)
)

# subset(res, delta <= 2, recalc.weights=FALSE)
summary(MuMIn::model.avg(res))
#> 
#> Call:
#> model.avg(object = res)
#> 
#> Component model call: 
#> glm(formula = deforested_area ~ <105 unique rhs>, family = Gamma(link = 
#>      "log"), data = dat_table, na.action = na.fail)
#> 
#> Component models: 
#>       df   logLik    AICc delta weight
#> 2+12   4 -2091.88 4192.01  0.00   0.19
#> 11+12  4 -2092.67 4193.58  1.57   0.09
#> 12     3 -2094.14 4194.43  2.42   0.06
#> 7+12   4 -2093.35 4194.94  2.93   0.04
#> 2+4    4 -2093.37 4194.99  2.98   0.04
#> 5+12   4 -2093.39 4195.02  3.01   0.04
#> 8+12   4 -2093.55 4195.34  3.33   0.04
#> 4+12   4 -2093.87 4195.98  3.97   0.03
#> 3+12   4 -2094.01 4196.26  4.25   0.02
#> 4+11   4 -2094.02 4196.28  4.27   0.02
#> 9+12   4 -2094.03 4196.30  4.29   0.02
#> 12+13  4 -2094.06 4196.36  4.35   0.02
#> 1+12   4 -2094.07 4196.38  4.37   0.02
#> 10+12  4 -2094.14 4196.52  4.51   0.02
#> 6+12   4 -2094.14 4196.53  4.52   0.02
#> 12+14  4 -2094.14 4196.53  4.52   0.02
#> 4+7    4 -2094.29 4196.83  4.82   0.02
#> 4      3 -2095.39 4196.92  4.91   0.02
#> 4+8    4 -2094.85 4197.93  5.92   0.01
#> 8      3 -2095.94 4198.02  6.01   0.01
#> 2+3    4 -2094.91 4198.06  6.05   0.01
#> 4+5    4 -2095.07 4198.38  6.37   0.01
#> 8+13   4 -2095.08 4198.40  6.39   0.01
#> 3+8    4 -2095.13 4198.51  6.50   0.01
#> 3      3 -2096.20 4198.54  6.53   0.01
#> 5      3 -2096.20 4198.55  6.54   0.01
#> 1+4    4 -2095.16 4198.56  6.55   0.01
#> 3+4    4 -2095.17 4198.59  6.58   0.01
#> 4+9    4 -2095.20 4198.64  6.63   0.01
#> 4+13   4 -2095.22 4198.68  6.67   0.01
#> 4+14   4 -2095.33 4198.91  6.90   0.01
#> 4+6    4 -2095.37 4198.98  6.97   0.01
#> 5+8    4 -2095.37 4198.98  6.97   0.01
#> 4+10   4 -2095.38 4199.00  6.99   0.01
#> 5+7    4 -2095.46 4199.16  7.15   0.01
#> 3+9    4 -2095.49 4199.22  7.21   0.01
#> 3+5    4 -2095.56 4199.36  7.35   0.00
#> 8+10   4 -2095.63 4199.50  7.49   0.00
#> 8+9    4 -2095.67 4199.57  7.56   0.00
#> 5+9    4 -2095.69 4199.62  7.61   0.00
#> 5+13   4 -2095.71 4199.66  7.65   0.00
#> 2+5    4 -2095.73 4199.71  7.70   0.00
#> 2+8    4 -2095.75 4199.74  7.73   0.00
#> 1+8    4 -2095.75 4199.75  7.74   0.00
#> 3+10   4 -2095.77 4199.79  7.78   0.00
#> 8+14   4 -2095.82 4199.88  7.87   0.00
#> 2+13   4 -2095.82 4199.88  7.87   0.00
#> 3+11   4 -2095.82 4199.88  7.87   0.00
#> 7+8    4 -2095.84 4199.93  7.92   0.00
#> 3+13   4 -2095.87 4199.98  7.97   0.00
#> 3+7    4 -2095.89 4200.02  8.01   0.00
#> 8+11   4 -2095.91 4200.06  8.05   0.00
#> 6+8    4 -2095.94 4200.12  8.11   0.00
#> 13     3 -2097.05 4200.25  8.24   0.00
#> 3+14   4 -2096.10 4200.45  8.44   0.00
#> 5+14   4 -2096.15 4200.54  8.53   0.00
#> 1+5    4 -2096.17 4200.58  8.57   0.00
#> 5+11   4 -2096.17 4200.58  8.57   0.00
#> 5+10   4 -2096.19 4200.61  8.60   0.00
#> 1+3    4 -2096.19 4200.62  8.61   0.00
#> 3+6    4 -2096.19 4200.62  8.61   0.00
#> 5+6    4 -2096.20 4200.65  8.64   0.00
#> 7+13   4 -2096.45 4201.15  9.14   0.00
#> 9+13   4 -2096.51 4201.26  9.25   0.00
#> 2+14   4 -2096.70 4201.65  9.64   0.00
#> 11+13  4 -2096.88 4202.00  9.99   0.00
#> 2+10   4 -2096.91 4202.07 10.06   0.00
#> 2      3 -2098.02 4202.19 10.18   0.00
#> 14     3 -2098.03 4202.20 10.19   0.00
#> 1+13   4 -2096.99 4202.22 10.21   0.00
#> 10+13  4 -2097.03 4202.30 10.29   0.00
#> 13+14  4 -2097.04 4202.32 10.31   0.00
#> 6+13   4 -2097.05 4202.35 10.34   0.00
#> 9      3 -2098.13 4202.40 10.39   0.00
#> 9+14   4 -2097.20 4202.64 10.63   0.00
#> 10     3 -2098.25 4202.65 10.64   0.00
#> 2+9    4 -2097.22 4202.68 10.67   0.00
#> 9+10   4 -2097.34 4202.92 10.91   0.00
#> 1      3 -2098.68 4203.50 11.49   0.00
#> 2+11   4 -2097.65 4203.54 11.53   0.00
#> 11     3 -2098.77 4203.68 11.67   0.00
#> 7+14   4 -2097.73 4203.71 11.70   0.00
#> 6      3 -2098.86 4203.87 11.86   0.00
#> 7      3 -2098.87 4203.88 11.87   0.00
#> 2+7    4 -2097.87 4203.99 11.98   0.00
#> 1+9    4 -2097.90 4204.03 12.02   0.00
#> 1+2    4 -2097.92 4204.07 12.06   0.00
#> 1+14   4 -2097.96 4204.15 12.14   0.00
#> 11+14  4 -2098.00 4204.25 12.24   0.00
#> 2+6    4 -2098.01 4204.27 12.26   0.00
#> 10+14  4 -2098.02 4204.29 12.28   0.00
#> 6+14   4 -2098.02 4204.29 12.28   0.00
#> 9+11   4 -2098.10 4204.45 12.44   0.00
#> 6+9    4 -2098.12 4204.48 12.47   0.00
#> 7+9    4 -2098.12 4204.49 12.48   0.00
#> 7+10   4 -2098.19 4204.62 12.61   0.00
#> 1+10   4 -2098.20 4204.64 12.63   0.00
#> 6+10   4 -2098.25 4204.74 12.73   0.00
#> 10+11  4 -2098.25 4204.74 12.73   0.00
#> 1+11   4 -2098.57 4205.38 13.37   0.00
#> 1+6    4 -2098.67 4205.59 13.58   0.00
#> 1+7    4 -2098.68 4205.60 13.59   0.00
#> 7+11   4 -2098.76 4205.76 13.75   0.00
#> 6+11   4 -2098.77 4205.78 13.77   0.00
#> 6+7    4 -2098.86 4205.96 13.95   0.00
#> 
#> Term codes: 
#>          aspect       buildings       elevation       flii_2016             gas 
#>               1               2               3               4               5 
#>          market population_2026    pub_building          river1          river2 
#>               6               7               8               9              10 
#>            road           slope        tree_cov           urban 
#>              11              12              13              14 
#> 
#> Model-averaged coefficients:  
#> (full average) 
#>                   Estimate Std. Error Adjusted SE z value Pr(>|z|)    
#> (Intercept)      1.230e+01  6.822e-01   6.842e-01  17.985   <2e-16 ***
#> buildings       -4.254e-03  8.013e-03   8.025e-03   0.530    0.596    
#> slope           -8.868e-02  7.778e-02   7.791e-02   1.138    0.255    
#> road             4.393e-05  1.396e-04   1.398e-04   0.314    0.753    
#> population_2026 -1.046e-02  4.574e-02   4.586e-02   0.228    0.820    
#> flii_2016       -3.936e-02  9.381e-02   9.392e-02   0.419    0.675    
#> gas             -4.800e-06  1.775e-05   1.778e-05   0.270    0.787    
#> pub_building    -8.365e-06  2.881e-05   2.887e-05   0.290    0.772    
#> elevation       -2.092e-04  8.739e-04   8.755e-04   0.239    0.811    
#> river1          -1.533e-05  1.207e-04   1.213e-04   0.126    0.899    
#> tree_cov        -4.968e-04  3.072e-03   3.082e-03   0.161    0.872    
#> aspect           4.168e-05  4.755e-04   4.783e-04   0.087    0.931    
#> river2          -5.076e-07  2.454e-05   2.467e-05   0.021    0.984    
#> market           1.916e-11  1.334e-08   1.343e-08   0.001    0.999    
#> urban           -8.628e-07  3.021e-05   3.038e-05   0.028    0.977    
#>  
#> (conditional average) 
#>                   Estimate Std. Error Adjusted SE z value Pr(>|z|)    
#> (Intercept)      1.230e+01  6.822e-01   6.842e-01  17.985  < 2e-16 ***
#> buildings       -1.592e-02  7.390e-03   7.439e-03   2.139  0.03240 *  
#> slope           -1.376e-01  5.154e-02   5.184e-02   2.655  0.00794 ** 
#> road             3.488e-04  2.199e-04   2.212e-04   1.577  0.11479    
#> population_2026 -1.305e-01  1.021e-01   1.028e-01   1.270  0.20398    
#> flii_2016       -2.041e-01  1.096e-01   1.101e-01   1.853  0.06382 .  
#> gas             -4.747e-05  3.301e-05   3.320e-05   1.430  0.15278    
#> pub_building    -7.629e-05  4.888e-05   4.916e-05   1.552  0.12075    
#> elevation       -2.367e-03  1.880e-03   1.888e-03   1.254  0.20997    
#> river1          -2.988e-04  4.464e-04   4.495e-04   0.665  0.50618    
#> tree_cov        -8.062e-03  9.599e-03   9.652e-03   0.835  0.40357    
#> aspect           9.725e-04  2.091e-03   2.105e-03   0.462  0.64415    
#> river2          -1.165e-05  1.170e-04   1.177e-04   0.099  0.92111    
#> market           4.951e-10  6.780e-08   6.829e-08   0.007  0.99422    
#> urban           -2.005e-05  1.443e-04   1.451e-04   0.138  0.89013    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

plot(res)
```

[![](index_files/figure-html/unnamed-chunk-8-1.png)](index_files/figure-html/unnamed-chunk-8-1.png)

The graph shows how often each covariate was selected across the candidate models.

The most frequently selected covariates were slope, roads, and number of buildings. Contrary to expectation, distance to river 1 and distance to river 2 were not good predictors of deforested area.

### Refitting the best model

Code

``` downlit
# 8. Refit best  model
bestmodel <- MuMIn::get.models(res, 1)[[1]]
z1 <- glm(bestmodel,
  family = Gamma(link = "log"),
  data = dat_table
)
# Table
sjPlot::tab_model((z1))
```

|               |                 |                       |             |
|:-------------:|:---------------:|:---------------------:|:-----------:|
|               | deforested_area |                       |             |
|  Predictors   |    Estimates    |          CI           |      p      |
|  (Intercept)  |    176930.38    | 117126.60 – 274719.13 | **\<0.001** |
|   buildings   |      0.98       |      0.97 – 1.00      |  **0.017**  |
|     slope     |      0.86       |      0.79 – 0.94      |  **0.001**  |
| Observations  |       170       |                       |             |
| R² Nagelkerke |      0.136      |                       |             |

Code

``` downlit

# catepillar plot
modelplot(z1, coef_omit = "Intercept") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red")
```

[![](index_files/figure-html/unnamed-chunk-9-1.png)](index_files/figure-html/unnamed-chunk-9-1.png)

### A global GLM with the better-performing covariates

Code

``` downlit
global <- glm(
  deforested_area ~
    scale(buildings) +
    scale(slope) +
    scale(flii_2016) +
    scale(road) +
    scale(population_2026),
  family = Gamma(link = "log"),
  na.action = "na.fail",
  data = dat_table
)


# Plot sorted coefficients (omitting the intercept)
modelplot(global, coef_omit = "Intercept") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red")
```

[![](index_files/figure-html/unnamed-chunk-12-1.png)](index_files/figure-html/unnamed-chunk-12-1.png)

Code

``` downlit

sjPlot::tab_model((global))
```

|                 |                 |                      |             |
|:---------------:|:---------------:|:--------------------:|:-----------:|
|                 | deforested_area |                      |             |
|   Predictors    |    Estimates    |          CI          |      p      |
|   (Intercept)   |    83918.16     | 70133.68 – 101565.63 | **\<0.001** |
|    buildings    |      0.82       |     0.68 – 1.04      |    0.060    |
|      slope      |      0.72       |     0.56 – 0.94      |  **0.005**  |
|    flii 2016    |      0.75       |     0.55 – 1.02      |  **0.037**  |
|      road       |      1.30       |     0.97 – 1.76      |  **0.041**  |
| population 2026 |      0.87       |     0.68 – 1.17      |    0.227    |
|  Observations   |       170       |                      |             |
|  R² Nagelkerke  |      0.185      |                      |             |

### Stepwise model selection by AIC

Let’s analyse the data with [`stepAIC()`](https://rdrr.io/pkg/MASS/man/stepAIC.html) from MASS. Despite its name, it does not perform classical stepwise regression; it runs a stepwise search to find the model that minimizes AIC (with k = 2, the genuine AIC).

Code

``` downlit
z3 <- MASS::stepAIC(full, direction = "both", k = 2)
#> Start:  AIC=4208.49
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     river2 + road + gas + market + elevation + tree_cov + slope + 
#>     aspect + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - elevation        1   305.27 4206.5
#> - market           1   305.28 4206.5
#> - aspect           1   305.30 4206.5
#> - river2           1   305.30 4206.5
#> - river1           1   305.42 4206.6
#> - urban            1   305.44 4206.6
#> - gas              1   305.57 4206.7
#> - tree_cov         1   305.78 4206.8
#> - pub_building     1   306.21 4207.1
#> - population_2026  1   307.59 4207.9
#> - flii_2016        1   308.32 4208.3
#> - buildings        1   308.35 4208.4
#> <none>                 305.27 4208.5
#> - road             1   310.11 4209.4
#> - slope            1   311.58 4210.3
#> 
#> Step:  AIC=4206.49
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     river2 + road + gas + market + tree_cov + slope + aspect + 
#>     flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - market           1   305.28 4204.5
#> - aspect           1   305.30 4204.5
#> - river2           1   305.35 4204.5
#> - river1           1   305.43 4204.6
#> - urban            1   305.45 4204.6
#> - gas              1   305.58 4204.7
#> - tree_cov         1   305.89 4204.9
#> - pub_building     1   306.27 4205.1
#> - population_2026  1   307.60 4205.9
#> - flii_2016        1   308.34 4206.4
#> - buildings        1   308.36 4206.4
#> <none>                 305.27 4206.5
#> - road             1   310.25 4207.5
#> + elevation        1   305.27 4208.5
#> - slope            1   313.12 4209.3
#> 
#> Step:  AIC=4204.5
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     river2 + road + gas + tree_cov + slope + aspect + flii_2016 + 
#>     population_2026
#> 
#>                   Df Deviance    AIC
#> - aspect           1   305.31 4202.5
#> - river2           1   305.36 4202.5
#> - river1           1   305.43 4202.6
#> - urban            1   305.45 4202.6
#> - gas              1   305.58 4202.7
#> - tree_cov         1   305.91 4202.9
#> - pub_building     1   306.28 4203.1
#> - population_2026  1   307.60 4203.9
#> - buildings        1   308.37 4204.4
#> - flii_2016        1   308.41 4204.4
#> <none>                 305.28 4204.5
#> - road             1   310.25 4205.6
#> + market           1   305.27 4206.5
#> + elevation        1   305.28 4206.5
#> - slope            1   313.14 4207.3
#> 
#> Step:  AIC=4202.51
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     river2 + road + gas + tree_cov + slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - river2           1   305.37 4200.5
#> - river1           1   305.46 4200.6
#> - urban            1   305.48 4200.6
#> - gas              1   305.62 4200.7
#> - tree_cov         1   305.92 4200.9
#> - pub_building     1   306.32 4201.1
#> - population_2026  1   307.61 4201.9
#> - flii_2016        1   308.42 4202.4
#> - buildings        1   308.54 4202.5
#> <none>                 305.31 4202.5
#> - road             1   310.31 4203.6
#> + aspect           1   305.28 4204.5
#> + market           1   305.30 4204.5
#> + elevation        1   305.31 4204.5
#> - slope            1   313.45 4205.5
#> 
#> Step:  AIC=4200.55
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     road + gas + tree_cov + slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - urban            1   305.49 4198.6
#> - river1           1   305.56 4198.7
#> - gas              1   305.63 4198.7
#> - tree_cov         1   305.93 4198.9
#> - pub_building     1   306.34 4199.2
#> - population_2026  1   307.75 4200.0
#> - flii_2016        1   308.50 4200.5
#> <none>                 305.37 4200.6
#> - buildings        1   308.92 4200.8
#> - road             1   310.42 4201.7
#> + river2           1   305.31 4202.5
#> + elevation        1   305.33 4202.5
#> + aspect           1   305.36 4202.5
#> + market           1   305.36 4202.6
#> - slope            1   313.49 4203.6
#> 
#> Step:  AIC=4198.64
#> deforested_area ~ buildings + pub_building + river1 + road + 
#>     gas + tree_cov + slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - river1           1   305.62 4196.7
#> - gas              1   305.75 4196.8
#> - pub_building     1   306.39 4197.2
#> - tree_cov         1   306.48 4197.3
#> - population_2026  1   307.76 4198.1
#> <none>                 305.49 4198.6
#> - buildings        1   308.92 4198.8
#> - flii_2016        1   308.93 4198.8
#> - road             1   310.46 4199.8
#> + urban            1   305.37 4200.6
#> + aspect           1   305.45 4200.6
#> + river2           1   305.48 4200.6
#> + market           1   305.48 4200.6
#> + elevation        1   305.49 4200.6
#> - slope            1   313.50 4201.7
#> 
#> Step:  AIC=4196.73
#> deforested_area ~ buildings + pub_building + road + gas + tree_cov + 
#>     slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - gas              1   305.88 4194.9
#> - pub_building     1   306.47 4195.3
#> - tree_cov         1   306.59 4195.3
#> - population_2026  1   308.12 4196.3
#> <none>                 305.62 4196.7
#> - buildings        1   309.01 4196.9
#> - flii_2016        1   309.09 4196.9
#> - road             1   310.50 4197.8
#> + river1           1   305.49 4198.6
#> + urban            1   305.56 4198.7
#> + aspect           1   305.59 4198.7
#> + elevation        1   305.60 4198.7
#> + river2           1   305.61 4198.7
#> + market           1   305.61 4198.7
#> - slope            1   314.02 4200.0
#> 
#> Step:  AIC=4194.91
#> deforested_area ~ buildings + pub_building + road + tree_cov + 
#>     slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - pub_building     1   306.54 4193.3
#> - tree_cov         1   306.86 4193.5
#> - population_2026  1   308.12 4194.4
#> <none>                 305.88 4194.9
#> - buildings        1   310.14 4195.7
#> - flii_2016        1   311.02 4196.3
#> - road             1   311.41 4196.5
#> + gas              1   305.62 4196.7
#> + river1           1   305.75 4196.8
#> + urban            1   305.82 4196.9
#> + aspect           1   305.83 4196.9
#> + river2           1   305.88 4196.9
#> + elevation        1   305.88 4196.9
#> + market           1   305.88 4196.9
#> - slope            1   314.06 4198.2
#> 
#> Step:  AIC=4193.37
#> deforested_area ~ buildings + road + tree_cov + slope + flii_2016 + 
#>     population_2026
#> 
#>                   Df Deviance    AIC
#> - tree_cov         1   307.66 4192.1
#> - population_2026  1   308.72 4192.8
#> <none>                 306.54 4193.4
#> - buildings        1   310.27 4193.9
#> - flii_2016        1   311.37 4194.6
#> - road             1   311.61 4194.8
#> + pub_building     1   305.88 4194.9
#> + river1           1   306.45 4195.3
#> + aspect           1   306.46 4195.3
#> + gas              1   306.47 4195.3
#> + river2           1   306.51 4195.3
#> + urban            1   306.51 4195.4
#> + market           1   306.54 4195.4
#> + elevation        1   306.54 4195.4
#> - slope            1   314.09 4196.4
#> 
#> Step:  AIC=4192.14
#> deforested_area ~ buildings + road + slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - population_2026  1   309.06 4191.1
#> <none>                 307.66 4192.1
#> - buildings        1   311.94 4193.0
#> - road             1   312.31 4193.2
#> + tree_cov         1   306.54 4193.4
#> - flii_2016        1   312.87 4193.6
#> + pub_building     1   306.86 4193.6
#> + river2           1   307.11 4193.8
#> + urban            1   307.33 4193.9
#> + aspect           1   307.49 4194.0
#> + river1           1   307.59 4194.1
#> + gas              1   307.59 4194.1
#> + elevation        1   307.61 4194.1
#> + market           1   307.65 4194.1
#> - slope            1   316.52 4196.0
#> 
#> Step:  AIC=4191.11
#> deforested_area ~ buildings + road + slope + flii_2016
#> 
#>                   Df Deviance    AIC
#> <none>                 309.06 4191.1
#> - flii_2016        1   313.18 4191.8
#> + population_2026  1   307.66 4192.2
#> - road             1   314.41 4192.7
#> + pub_building     1   308.37 4192.7
#> - buildings        1   314.55 4192.7
#> + tree_cov         1   308.72 4192.9
#> + river2           1   308.79 4192.9
#> + river1           1   308.83 4193.0
#> + aspect           1   308.98 4193.1
#> + elevation        1   309.03 4193.1
#> + gas              1   309.03 4193.1
#> + urban            1   309.05 4193.1
#> + market           1   309.06 4193.1
#> - slope            1   317.69 4194.8

# Table
sjPlot::tab_model((z3))
```

|               |                 |                        |             |
|:-------------:|:---------------:|:----------------------:|:-----------:|
|               | deforested_area |                        |             |
|  Predictors   |    Estimates    |           CI           |      p      |
|  (Intercept)  |    545954.23    | 123832.02 – 2550293.04 | **\<0.001** |
|   buildings   |      0.98       |      0.97 – 1.00       |  **0.030**  |
|     road      |      1.00       |      1.00 – 1.00       |  **0.027**  |
|     slope     |      0.87       |      0.78 – 0.97       |  **0.006**  |
|   flii 2016   |      0.83       |      0.66 – 1.04       |    0.064    |
| Observations  |       170       |                        |             |
| R² Nagelkerke |      0.177      |                        |             |

Code

``` downlit

out4 <- check_model(z3)
# catepillar plot
plot_model(z3, vline.color = "green", type = "std")
```

[![](index_files/figure-html/unnamed-chunk-15-1.png)](index_files/figure-html/unnamed-chunk-15-1.png)

## Which model is the best?

### Comparing models by performance

Using several “indicators”

Code

``` downlit
# lm1 <- lm(deforested_area ~ tree_cov + population_2026, data = dat_table )
#
# lm2 <- lm(deforested_area ~ road + elevation + tree_cov +
#     population_2026, data = dat_table)
#
# lm3 <- lm(deforested_area ~ tree_cov + urban + road + river1 +
#     tree_cov:road + tree_cov:river1 + urban:road + urban:river1 +
#     road:river1, data = dat2)

result <- compare_performance(z1, z3, global)

DT::datatable(result)
```

Code

``` downlit

plot(result)
```

[![](index_files/figure-html/unnamed-chunk-16-2.png)](index_files/figure-html/unnamed-chunk-16-2.png)

> 

> **TIP:**
>
> The best model was `z3`: `deforested_area ~ buildings + road + slope + flii_2016`, with a Gamma distribution and a log link.

With the model algebra equation:

$$\begin{aligned}
\text{Deforested Area}_i &\sim \text{Gamma}(\mu_i, \phi) \\
\log(\mu_i) &= \beta_0 + \beta_1 \text{Buildings}_i + \beta_2 \text{Road}_i + \beta_3 \text{Slope}_i + \beta_4 \text{FLII}_{2016, i}
\end{aligned}$$

### Model trends for the best model

Code

``` downlit
visreg::visreg(z3,
  xvar = c("slope", "road", "buildings", "flii_2016"),
  trans = exp,
  scale = "response"
)
```

[![](index_files/figure-html/unnamed-chunk-17-1.png)](index_files/figure-html/unnamed-chunk-17-1.png)

[![](index_files/figure-html/unnamed-chunk-17-2.png)](index_files/figure-html/unnamed-chunk-17-2.png)

[![](index_files/figure-html/unnamed-chunk-17-3.png)](index_files/figure-html/unnamed-chunk-17-3.png)

[![](index_files/figure-html/unnamed-chunk-17-4.png)](index_files/figure-html/unnamed-chunk-17-4.png)

## Logistic part

We now apply a similar approach to the occurrence part of the model: finding the best predictors of whether deforestation is present or absent.

Code

``` downlit
logistic_table <- regre_table |> select(
  "deforestation_present", "buildings",
  "urban", "pub_building", "river2",
  "river1", "road", "gas",
  "market", "elevation", "tree_cov",
  "slope", "aspect", "roughness",
  "flii_2016", "population_2026"
)

logistic <- glm(deforestation_present ~ .,
  data = logistic_table,
  family = binomial(link = "logit"),
  na.action = "na.fail"
)


z4 <- MuMIn::dredge(logistic,
  rank = "AICc",
  beta = "none", # are standardized?
  # extra = c("R^2"),
  m.lim = c(1, 3)
)

# subset(res, delta <= 2, recalc.weights=FALSE)
summary(MuMIn::model.avg(z4))
#> 
#> Call:
#> model.avg(object = z4)
#> 
#> Component model call: 
#> glm(formula = deforestation_present ~ <575 unique rhs>, family = 
#>      binomial(link = "logit"), data = logistic_table, na.action = na.fail)
#> 
#> Component models: 
#>          df  logLik   AICc delta weight
#> 3+6+15    4 -342.95 693.95  0.00   0.68
#> 3+4+6     4 -344.61 697.28  3.33   0.13
#> 3+8+15    4 -345.59 699.23  5.28   0.05
#> 3+5+6     4 -345.64 699.34  5.39   0.05
#> 3+6+12    4 -345.71 699.47  5.52   0.04
#> 1+3+6     4 -346.41 700.88  6.93   0.02
#> 3+6+13    4 -346.46 700.97  7.02   0.02
#> 3+6+8     4 -347.99 704.03 10.08   0.00
#> 3+6+10    4 -349.00 706.05 12.10   0.00
#> 3+6       3 -350.74 707.51 13.56   0.00
#> 3+7+15    4 -349.89 707.84 13.89   0.00
#> 2+3+6     4 -350.35 708.75 14.80   0.00
#> 3+6+9     4 -350.44 708.94 14.99   0.00
#> 3+6+11    4 -350.58 709.22 15.27   0.00
#> 3+6+14    4 -350.60 709.25 15.30   0.00
#> 3+6+7     4 -350.64 709.33 15.38   0.00
#> 3+8+12    4 -351.38 710.81 16.86   0.00
#> 1+3+15    4 -351.89 711.84 17.89   0.00
#> 3+8+13    4 -352.10 712.25 18.30   0.00
#> 2+3+15    4 -352.66 713.38 19.43   0.00
#> 3+5+8     4 -353.18 714.42 20.47   0.00
#> 3+4+8     4 -353.23 714.51 20.56   0.00
#> 3+11+15   4 -353.80 715.65 21.70   0.00
#> 3+8+14    4 -353.85 715.75 21.80   0.00
#> 3+8+10    4 -353.94 715.94 21.99   0.00
#> 3+12+15   4 -354.05 716.16 22.21   0.00
#> 3+13+15   4 -354.19 716.43 22.48   0.00
#> 1+3+8     4 -354.71 717.47 23.52   0.00
#> 3+15      3 -355.88 717.79 23.84   0.00
#> 3+9+15    4 -355.02 718.09 24.14   0.00
#> 3+10+15   4 -355.53 719.12 25.17   0.00
#> 2+3+8     4 -355.63 719.31 25.36   0.00
#> 3+14+15   4 -355.63 719.32 25.37   0.00
#> 3+4+15    4 -355.65 719.35 25.40   0.00
#> 3+5+15    4 -355.68 719.40 25.46   0.00
#> 3+8       3 -357.40 720.84 26.89   0.00
#> 3+10+12   4 -356.78 721.60 27.65   0.00
#> 1+3+10    4 -356.87 721.79 27.85   0.00
#> 3+8+11    4 -356.97 722.00 28.05   0.00
#> 3+8+9     4 -356.99 722.04 28.09   0.00
#> 3+10+13   4 -356.99 722.04 28.09   0.00
#> 3+7+8     4 -357.04 722.13 28.19   0.00
#> 1+3+12    4 -357.12 722.30 28.35   0.00
#> 1+3+13    4 -357.43 722.92 28.97   0.00
#> 1+3+14    4 -357.55 723.14 29.19   0.00
#> 8+12+15   4 -357.56 723.18 29.23   0.00
#> 8+13+15   4 -358.09 724.23 30.28   0.00
#> 1+3+5     4 -358.15 724.36 30.41   0.00
#> 3+7+14    4 -358.17 724.40 30.45   0.00
#> 2+3+10    4 -358.32 724.70 30.75   0.00
#> 2+3+12    4 -358.42 724.89 30.94   0.00
#> 3+7+10    4 -358.54 725.14 31.19   0.00
#> 3+7+12    4 -358.58 725.22 31.27   0.00
#> 1+2+3     4 -358.73 725.50 31.55   0.00
#> 3+12+14   4 -358.83 725.71 31.77   0.00
#> 2+3+13    4 -358.87 725.80 31.85   0.00
#> 3+5+12    4 -359.01 726.07 32.12   0.00
#> 3+5+10    4 -359.05 726.15 32.20   0.00
#> 3+7+13    4 -359.06 726.18 32.23   0.00
#> 3+13+14   4 -359.13 726.31 32.36   0.00
#> 7+12+15   4 -359.20 726.46 32.51   0.00
#> 8+10+12   4 -359.25 726.56 32.61   0.00
#> 3+5+13    4 -359.30 726.64 32.69   0.00
#> 3+4+7     4 -359.31 726.68 32.73   0.00
#> 3+12      3 -360.37 726.78 32.83   0.00
#> 10+12+15  4 -359.44 726.94 32.99   0.00
#> 2+3+14    4 -359.52 727.10 33.15   0.00
#> 1+3       3 -360.54 727.11 33.16   0.00
#> 1+3+7     4 -359.53 727.12 33.17   0.00
#> 3+9+10    4 -359.56 727.18 33.23   0.00
#> 3+10      3 -360.60 727.24 33.29   0.00
#> 1+3+4     4 -359.62 727.29 33.34   0.00
#> 7+13+15   4 -359.62 727.30 33.35   0.00
#> 10+13+15  4 -359.62 727.30 33.35   0.00
#> 3+10+14   4 -359.65 727.35 33.40   0.00
#> 1+12+15   4 -359.67 727.39 33.44   0.00
#> 3+13      3 -360.73 727.49 33.55   0.00
#> 1+10+12   4 -359.73 727.51 33.56   0.00
#> 3+12+13   4 -359.77 727.59 33.65   0.00
#> 8+10+13   4 -359.85 727.75 33.80   0.00
#> 2+10+12   4 -359.89 727.84 33.89   0.00
#> 1+13+15   4 -359.89 727.84 33.89   0.00
#> 3+9+12    4 -359.90 727.85 33.90   0.00
#> 1+10+13   4 -360.00 728.04 34.09   0.00
#> 3+5+14    4 -360.02 728.10 34.15   0.00
#> 3+11+12   4 -360.02 728.10 34.15   0.00
#> 3+5+7     4 -360.07 728.19 34.24   0.00
#> 1+3+9     4 -360.07 728.19 34.24   0.00
#> 3+4+12    4 -360.12 728.28 34.33   0.00
#> 3+9+13    4 -360.30 728.66 34.71   0.00
#> 3+4+10    4 -360.33 728.71 34.76   0.00
#> 2+10+13   4 -360.33 728.71 34.76   0.00
#> 2+3+4     4 -360.36 728.78 34.83   0.00
#> 3+4+13    4 -360.40 728.85 34.90   0.00
#> 6+10+12   4 -360.43 728.92 34.97   0.00
#> 3+11+13   4 -360.47 728.99 35.04   0.00
#> 3+10+11   4 -360.51 729.07 35.12   0.00
#> 3+14      3 -361.53 729.09 35.14   0.00
#> 1+3+11    4 -360.54 729.13 35.18   0.00
#> 7+10+12   4 -360.56 729.17 35.22   0.00
#> 6+10+13   4 -360.92 729.90 35.95   0.00
#> 7+10+13   4 -361.04 730.13 36.18   0.00
#> 2+12+15   4 -361.04 730.13 36.18   0.00
#> 3+9+14    4 -361.07 730.20 36.25   0.00
#> 3+5       3 -362.13 730.28 36.34   0.00
#> 2+3+5     4 -361.19 730.42 36.48   0.00
#> 3+4+14    4 -361.24 730.53 36.58   0.00
#> 3+11+14   4 -361.25 730.55 36.60   0.00
#> 3+5+9     4 -361.34 730.74 36.79   0.00
#> 2+13+15   4 -361.39 730.84 36.89   0.00
#> 9+10+12   4 -361.72 731.49 37.54   0.00
#> 3+4+5     4 -361.79 731.63 37.68   0.00
#> 2+3       3 -362.83 731.69 37.74   0.00
#> 6+12+15   4 -361.89 731.84 37.89   0.00
#> 3+4       3 -363.00 732.02 38.07   0.00
#> 10+12     3 -363.04 732.10 38.16   0.00
#> 3+7       3 -363.04 732.11 38.16   0.00
#> 3+5+11    4 -362.04 732.13 38.18   0.00
#> 3         2 -364.07 732.16 38.21   0.00
#> 9+10+13   4 -362.17 732.40 38.45   0.00
#> 6+13+15   4 -362.24 732.53 38.59   0.00
#> 1+10+15   4 -362.31 732.67 38.72   0.00
#> 2+3+9     4 -362.31 732.67 38.72   0.00
#> 3+4+9     4 -362.33 732.72 38.77   0.00
#> 10+13     3 -363.36 732.76 38.81   0.00
#> 4+7+15    4 -362.46 732.98 39.03   0.00
#> 2+3+7     4 -362.54 733.12 39.18   0.00
#> 3+9       3 -363.55 733.13 39.18   0.00
#> 3+7+9     4 -362.55 733.16 39.21   0.00
#> 3+4+11    4 -362.57 733.19 39.24   0.00
#> 7+10+15   4 -362.60 733.26 39.31   0.00
#> 12+15     3 -363.70 733.44 39.49   0.00
#> 1+7+15    4 -362.72 733.50 39.55   0.00
#> 4+10+12   4 -362.75 733.55 39.60   0.00
#> 5+10+12   4 -362.76 733.58 39.63   0.00
#> 11+12+15  4 -362.77 733.59 39.64   0.00
#> 2+3+11    4 -362.81 733.67 39.72   0.00
#> 10+12+14  4 -362.85 733.76 39.81   0.00
#> 10+12+13  4 -362.92 733.90 39.95   0.00
#> 12+14+15  4 -362.95 733.96 40.01   0.00
#> 3+7+11    4 -362.96 733.98 40.03   0.00
#> 13+15     3 -363.99 734.01 40.06   0.00
#> 10+11+12  4 -362.99 734.04 40.09   0.00
#> 4+10+13   4 -363.00 734.04 40.09   0.00
#> 3+11      3 -364.07 734.17 40.22   0.00
#> 9+12+15   4 -363.06 734.17 40.22   0.00
#> 5+10+13   4 -363.07 734.19 40.24   0.00
#> 11+13+15  4 -363.16 734.37 40.42   0.00
#> 10+13+14  4 -363.17 734.40 40.45   0.00
#> 13+14+15  4 -363.21 734.48 40.53   0.00
#> 4+8+15    4 -363.31 734.67 40.72   0.00
#> 10+11+13  4 -363.35 734.75 40.81   0.00
#> 9+13+15   4 -363.41 734.87 40.92   0.00
#> 5+12+15   4 -363.43 734.91 40.96   0.00
#> 1+2+15    4 -363.49 735.03 41.08   0.00
#> 12+13+15  4 -363.49 735.04 41.09   0.00
#> 3+9+11    4 -363.55 735.15 41.20   0.00
#> 1+8+15    4 -363.56 735.17 41.22   0.00
#> 4+12+15   4 -363.64 735.33 41.38   0.00
#> 8+10+15   4 -363.65 735.35 41.40   0.00
#> 5+13+15   4 -363.72 735.49 41.54   0.00
#> 4+13+15   4 -363.89 735.84 41.89   0.00
#> 2+10+15   4 -364.06 736.17 42.22   0.00
#> 4+8+12    4 -364.44 736.93 42.98   0.00
#> 1+6+15    4 -364.65 737.36 43.41   0.00
#> 4+8+13    4 -364.94 737.93 43.98   0.00
#> 7+8+15    4 -364.94 737.93 43.98   0.00
#> 9+10+15   4 -365.00 738.06 44.11   0.00
#> 2+8+15    4 -365.02 738.09 44.14   0.00
#> 1+15      3 -366.13 738.28 44.33   0.00
#> 1+4+15    4 -365.15 738.36 44.41   0.00
#> 6+10+15   4 -365.15 738.36 44.41   0.00
#> 1+9+15    4 -365.17 738.40 44.45   0.00
#> 1+14+15   4 -365.65 739.35 45.40   0.00
#> 10+15     3 -366.66 739.35 45.40   0.00
#> 10+14+15  4 -365.92 739.89 45.94   0.00
#> 1+5+15    4 -365.97 740.00 46.05   0.00
#> 6+7+15    4 -366.01 740.08 46.13   0.00
#> 6+8+15    4 -366.02 740.09 46.14   0.00
#> 1+11+15   4 -366.12 740.30 46.35   0.00
#> 4+10+15   4 -366.16 740.38 46.43   0.00
#> 7+15      3 -367.27 740.57 46.62   0.00
#> 7+9+15    4 -366.26 740.57 46.62   0.00
#> 2+4+15    4 -366.30 740.65 46.70   0.00
#> 8+15      3 -367.34 740.71 46.76   0.00
#> 4+7+12    4 -366.34 740.74 46.79   0.00
#> 8+9+15    4 -366.45 740.95 47.00   0.00
#> 10+11+15  4 -366.57 741.19 47.24   0.00
#> 5+10+15   4 -366.57 741.20 47.25   0.00
#> 8+14+15   4 -366.59 741.23 47.28   0.00
#> 4+6+12    4 -366.63 741.31 47.36   0.00
#> 4+7+10    4 -366.64 741.34 47.39   0.00
#> 4+7+13    4 -366.75 741.54 47.60   0.00
#> 2+7+15    4 -366.88 741.82 47.87   0.00
#> 7+14+15   4 -367.08 742.22 48.27   0.00
#> 5+7+15    4 -367.09 742.24 48.29   0.00
#> 4+6+13    4 -367.11 742.27 48.32   0.00
#> 8+11+15   4 -367.13 742.32 48.37   0.00
#> 5+8+15    4 -367.25 742.55 48.60   0.00
#> 7+11+15   4 -367.25 742.55 48.60   0.00
#> 4+6+15    4 -367.36 742.77 48.83   0.00
#> 1+4+12    4 -367.44 742.93 48.98   0.00
#> 2+4+12    4 -367.47 743.00 49.05   0.00
#> 2+6+15    4 -367.49 743.03 49.08   0.00
#> 1+4+13    4 -367.75 743.56 49.61   0.00
#> 2+4+10    4 -367.78 743.61 49.66   0.00
#> 2+9+15    4 -367.81 743.68 49.73   0.00
#> 2+15      3 -368.86 743.76 49.81   0.00
#> 2+4+13    4 -367.86 743.78 49.83   0.00
#> 2+5+15    4 -368.00 744.06 50.11   0.00
#> 6+15      3 -369.20 744.44 50.49   0.00
#> 1+4+10    4 -368.21 744.47 50.52   0.00
#> 6+9+15    4 -368.23 744.52 50.57   0.00
#> 2+14+15   4 -368.31 744.68 50.73   0.00
#> 4+9+15    4 -368.34 744.74 50.79   0.00
#> 4+15      3 -369.42 744.86 50.91   0.00
#> 4+8+10    4 -368.45 744.96 51.01   0.00
#> 6+14+15   4 -368.56 745.17 51.22   0.00
#> 9+15      3 -369.62 745.27 51.32   0.00
#> 15        2 -370.63 745.27 51.33   0.00
#> 4+14+15   4 -368.78 745.62 51.67   0.00
#> 4+6+10    4 -368.79 745.62 51.67   0.00
#> 2+11+15   4 -368.86 745.78 51.83   0.00
#> 5+6+15    4 -368.86 745.78 51.83   0.00
#> 9+14+15   4 -368.87 745.80 51.85   0.00
#> 4+5+15    4 -368.89 745.83 51.88   0.00
#> 4+11+15   4 -368.90 745.85 51.90   0.00
#> 14+15     3 -370.01 746.05 52.10   0.00
#> 1+6+12    4 -369.12 746.30 52.35   0.00
#> 6+11+15   4 -369.18 746.42 52.47   0.00
#> 1+8+12    4 -369.24 746.54 52.59   0.00
#> 5+15      3 -370.26 746.55 52.60   0.00
#> 5+9+15    4 -369.32 746.70 52.75   0.00
#> 1+2+12    4 -369.40 746.86 52.91   0.00
#> 4+12      3 -370.48 746.98 53.03   0.00
#> 2+4+8     4 -369.48 747.01 53.06   0.00
#> 11+15     3 -370.59 747.22 53.27   0.00
#> 9+11+15   4 -369.59 747.24 53.29   0.00
#> 5+14+15   4 -369.70 747.45 53.50   0.00
#> 4+9+10    4 -369.72 747.49 53.54   0.00
#> 4+9+12    4 -369.75 747.55 53.60   0.00
#> 1+12      3 -370.79 747.61 53.66   0.00
#> 4+7+8     4 -369.83 747.71 53.76   0.00
#> 4+13      3 -370.84 747.72 53.77   0.00
#> 1+6+13    4 -369.84 747.73 53.78   0.00
#> 11+14+15  4 -369.96 747.97 54.02   0.00
#> 1+8+13    4 -370.13 748.31 54.36   0.00
#> 1+11+12   4 -370.14 748.33 54.38   0.00
#> 1+2+13    4 -370.18 748.42 54.47   0.00
#> 4+9+13    4 -370.19 748.43 54.48   0.00
#> 4+12+13   4 -370.21 748.48 54.53   0.00
#> 5+11+15   4 -370.22 748.49 54.54   0.00
#> 1+9+12    4 -370.26 748.58 54.63   0.00
#> 1+12+13   4 -370.28 748.60 54.66   0.00
#> 8+11+12   4 -370.30 748.66 54.71   0.00
#> 4+11+12   4 -370.30 748.66 54.71   0.00
#> 1+7+12    4 -370.38 748.82 54.87   0.00
#> 1+5+12    4 -370.41 748.87 54.92   0.00
#> 4+12+14   4 -370.41 748.88 54.93   0.00
#> 6+8+12    4 -370.42 748.88 54.94   0.00
#> 1+13      3 -371.45 748.94 54.99   0.00
#> 4+5+12    4 -370.47 749.00 55.05   0.00
#> 1+10+11   4 -370.52 749.10 55.15   0.00
#> 2+8+12    4 -370.58 749.21 55.26   0.00
#> 1+11+13   4 -370.62 749.30 55.35   0.00
#> 4+10      3 -371.66 749.36 55.41   0.00
#> 4+11+13   4 -370.71 749.47 55.52   0.00
#> 8+12      3 -371.77 749.58 55.63   0.00
#> 4+13+14   4 -370.78 749.61 55.66   0.00
#> 1+12+14   4 -370.78 749.61 55.66   0.00
#> 8+12+13   4 -370.78 749.62 55.67   0.00
#> 4+5+13    4 -370.84 749.74 55.79   0.00
#> 1+9+13    4 -371.02 750.09 56.14   0.00
#> 8+11+13   4 -371.04 750.13 56.18   0.00
#> 1+5+13    4 -371.04 750.13 56.18   0.00
#> 1+9+10    4 -371.10 750.25 56.30   0.00
#> 1+7+13    4 -371.13 750.32 56.37   0.00
#> 4+6+7     4 -371.22 750.49 56.54   0.00
#> 1+4+7     4 -371.24 750.54 56.59   0.00
#> 6+12      3 -372.26 750.55 56.60   0.00
#> 5+8+12    4 -371.26 750.58 56.63   0.00
#> 8+9+12    4 -371.30 750.65 56.70   0.00
#> 6+8+13    4 -371.38 750.82 56.87   0.00
#> 4+10+14   4 -371.42 750.90 56.95   0.00
#> 1+13+14   4 -371.44 750.93 56.98   0.00
#> 2+6+12    4 -371.48 751.00 57.05   0.00
#> 6+12+13   4 -371.48 751.02 57.07   0.00
#> 1+2+10    4 -371.54 751.14 57.19   0.00
#> 7+8+12    4 -371.61 751.27 57.32   0.00
#> 4+10+11   4 -371.61 751.28 57.33   0.00
#> 6+11+12   4 -371.62 751.29 57.34   0.00
#> 1+6+10    4 -371.63 751.31 57.36   0.00
#> 4+5+10    4 -371.64 751.34 57.39   0.00
#> 2+8+13    4 -371.74 751.53 57.59   0.00
#> 8+13      3 -372.78 751.59 57.64   0.00
#> 8+12+14   4 -371.77 751.60 57.65   0.00
#> 6+9+12    4 -371.81 751.68 57.73   0.00
#> 1+2+4     4 -371.88 751.81 57.86   0.00
#> 12        2 -373.91 751.83 57.88   0.00
#> 2+12      3 -372.97 751.98 58.03   0.00
#> 6+7+12    4 -371.97 751.99 58.04   0.00
#> 6+13      3 -373.06 752.16 58.21   0.00
#> 5+6+12    4 -372.05 752.16 58.21   0.00
#> 1+10      3 -373.17 752.37 58.42   0.00
#> 2+12+13   4 -372.17 752.39 58.44   0.00
#> 6+12+14   4 -372.23 752.51 58.56   0.00
#> 12+13     3 -373.24 752.52 58.57   0.00
#> 5+8+13    4 -372.26 752.57 58.62   0.00
#> 6+11+13   4 -372.27 752.59 58.64   0.00
#> 1+5+10    4 -372.29 752.64 58.69   0.00
#> 1+4+6     4 -372.32 752.69 58.74   0.00
#> 2+11+12   4 -372.33 752.71 58.76   0.00
#> 2+6+13    4 -372.34 752.73 58.78   0.00
#> 4+6+8     4 -372.34 752.73 58.78   0.00
#> 9+12      3 -373.37 752.78 58.83   0.00
#> 9+10+11   4 -372.39 752.83 58.88   0.00
#> 8+9+13    4 -372.39 752.84 58.89   0.00
#> 1+4+8     4 -372.41 752.88 58.93   0.00
#> 9+12+13   4 -372.41 752.88 58.93   0.00
#> 7+12      3 -373.44 752.91 58.96   0.00
#> 2+9+12    4 -372.46 752.97 59.02   0.00
#> 11+12     3 -373.53 753.09 59.14   0.00
#> 7+12+13   4 -372.61 753.28 59.33   0.00
#> 13        2 -374.65 753.31 59.36   0.00
#> 7+8+13    4 -372.66 753.38 59.43   0.00
#> 7+11+12   4 -372.67 753.39 59.44   0.00
#> 6+9+13    4 -372.68 753.42 59.47   0.00
#> 5+12      3 -373.73 753.49 59.54   0.00
#> 2+4+6     4 -372.74 753.53 59.58   0.00
#> 8+13+14   4 -372.78 753.61 59.66   0.00
#> 2+13      3 -373.81 753.66 59.71   0.00
#> 2+10+11   4 -372.81 753.67 59.72   0.00
#> 6+7+13    4 -372.82 753.69 59.74   0.00
#> 5+6+13    4 -372.83 753.72 59.77   0.00
#> 1+7+10    4 -372.84 753.73 59.78   0.00
#> 4+7+9     4 -372.87 753.79 59.84   0.00
#> 2+5+12    4 -372.89 753.84 59.89   0.00
#> 12+14     3 -373.91 753.85 59.90   0.00
#> 2+7+12    4 -372.90 753.86 59.91   0.00
#> 9+11+12   4 -372.92 753.90 59.95   0.00
#> 7+9+12    4 -372.93 753.91 59.96   0.00
#> 2+12+14   4 -372.96 753.98 60.03   0.00
#> 2+11+13   4 -372.98 754.02 60.07   0.00
#> 6+10+11   4 -372.99 754.03 60.08   0.00
#> 11+12+13  4 -373.01 754.07 60.12   0.00
#> 2+4+7     4 -373.03 754.12 60.17   0.00
#> 6+13+14   4 -373.05 754.15 60.20   0.00
#> 1+10+14   4 -373.10 754.25 60.30   0.00
#> 5+12+13   4 -373.10 754.25 60.30   0.00
#> 8+10+11   4 -373.10 754.26 60.31   0.00
#> 11+13     3 -374.12 754.27 60.32   0.00
#> 5+7+12    4 -373.12 754.29 60.34   0.00
#> 4+7       3 -374.13 754.30 60.35   0.00
#> 1+8+10    4 -373.14 754.33 60.38   0.00
#> 5+9+12    4 -373.15 754.35 60.40   0.00
#> 6+9+10    4 -373.15 754.35 60.40   0.00
#> 9+13      3 -374.20 754.44 60.49   0.00
#> 12+13+14  4 -373.24 754.54 60.59   0.00
#> 7+10+11   4 -373.25 754.56 60.61   0.00
#> 7+13      3 -374.28 754.58 60.63   0.00
#> 7+11+13   4 -373.33 754.71 60.76   0.00
#> 9+12+14   4 -373.37 754.80 60.85   0.00
#> 2+9+10    4 -373.38 754.82 60.87   0.00
#> 2+9+13    4 -373.39 754.83 60.88   0.00
#> 7+12+14   4 -373.39 754.84 60.89   0.00
#> 5+11+12   4 -373.40 754.85 60.90   0.00
#> 5+13      3 -374.45 754.93 60.98   0.00
#> 4+8+9     4 -373.46 754.97 61.02   0.00
#> 11+12+14  4 -373.53 755.11 61.16   0.00
#> 9+10      3 -374.59 755.21 61.26   0.00
#> 9+11+13   4 -373.60 755.24 61.29   0.00
#> 10+11     3 -374.61 755.25 61.30   0.00
#> 13+14     3 -374.65 755.33 61.38   0.00
#> 4+8       3 -374.70 755.43 61.48   0.00
#> 2+5+13    4 -373.71 755.48 61.53   0.00
#> 5+12+14   4 -373.73 755.51 61.56   0.00
#> 2+7+13    4 -373.77 755.60 61.65   0.00
#> 2+13+14   4 -373.80 755.65 61.71   0.00
#> 7+9+13    4 -373.85 755.76 61.81   0.00
#> 5+9+10    4 -373.90 755.85 61.90   0.00
#> 5+7+13    4 -373.94 755.94 61.99   0.00
#> 5+9+13    4 -373.96 755.97 62.02   0.00
#> 5+11+13   4 -373.98 756.02 62.07   0.00
#> 4+7+14    4 -374.02 756.09 62.14   0.00
#> 4+8+11    4 -374.03 756.11 62.16   0.00
#> 4+7+11    4 -374.04 756.13 62.18   0.00
#> 11+13+14  4 -374.12 756.29 62.34   0.00
#> 4+5+7     4 -374.13 756.32 62.37   0.00
#> 2+6+10    4 -374.16 756.36 62.42   0.00
#> 7+9+10    4 -374.17 756.39 62.44   0.00
#> 9+13+14   4 -374.20 756.46 62.51   0.00
#> 6+10      3 -375.22 756.46 62.51   0.00
#> 7+13+14   4 -374.24 756.53 62.58   0.00
#> 5+10+11   4 -374.33 756.72 62.77   0.00
#> 8+9+10    4 -374.43 756.91 62.96   0.00
#> 1+4+9     4 -374.43 756.91 62.96   0.00
#> 9+10+14   4 -374.44 756.93 62.98   0.00
#> 5+13+14   4 -374.45 756.95 63.00   0.00
#> 10+11+14  4 -374.45 756.96 63.01   0.00
#> 1+4       3 -375.58 757.20 63.25   0.00
#> 4+6+9     4 -374.59 757.22 63.27   0.00
#> 4+8+14    4 -374.60 757.26 63.31   0.00
#> 2+10      3 -375.62 757.27 63.32   0.00
#> 4+6       3 -375.62 757.28 63.33   0.00
#> 2+4+9     4 -374.62 757.30 63.35   0.00
#> 5+6+10    4 -374.63 757.31 63.37   0.00
#> 4+5+8     4 -374.67 757.39 63.44   0.00
#> 10        2 -376.71 757.44 63.49   0.00
#> 4+6+14    4 -374.79 757.64 63.69   0.00
#> 6+7+10    4 -374.88 757.82 63.87   0.00
#> 2+4       3 -375.90 757.83 63.88   0.00
#> 6+8+10    4 -375.09 758.23 64.28   0.00
#> 6+10+14   4 -375.13 758.31 64.36   0.00
#> 5+10      3 -376.17 758.37 64.43   0.00
#> 2+5+10    4 -375.26 758.57 64.62   0.00
#> 1+4+11    4 -375.30 758.66 64.71   0.00
#> 7+10      3 -376.33 758.70 64.75   0.00
#> 2+8+10    4 -375.47 758.99 65.04   0.00
#> 2+4+5     4 -375.49 759.04 65.09   0.00
#> 4+6+11    4 -375.50 759.05 65.10   0.00
#> 5+7+10    4 -375.54 759.12 65.18   0.00
#> 2+10+14   4 -375.54 759.14 65.19   0.00
#> 4+5+6     4 -375.56 759.17 65.22   0.00
#> 8+10      3 -376.57 759.17 65.22   0.00
#> 1+4+14    4 -375.58 759.21 65.26   0.00
#> 1+4+5     4 -375.58 759.22 65.27   0.00
#> 10+14     3 -376.60 759.24 65.29   0.00
#> 2+7+10    4 -375.60 759.24 65.29   0.00
#> 2+4+11    4 -375.84 759.73 65.78   0.00
#> 5+8+10    4 -375.86 759.76 65.82   0.00
#> 2+4+14    4 -375.89 759.84 65.89   0.00
#> 5+10+14   4 -375.99 760.04 66.09   0.00
#> 7+8+10    4 -376.28 760.62 66.67   0.00
#> 7+10+14   4 -376.30 760.64 66.70   0.00
#> 8+10+14   4 -376.45 760.95 67.00   0.00
#> 4+9       3 -377.58 761.20 67.25   0.00
#> 4         2 -378.79 761.59 67.64   0.00
#> 4+9+11    4 -377.47 763.00 69.05   0.00
#> 4+9+14    4 -377.52 763.10 69.15   0.00
#> 4+5+9     4 -377.58 763.21 69.26   0.00
#> 4+11      3 -378.70 763.43 69.48   0.00
#> 4+14      3 -378.76 763.55 69.60   0.00
#> 4+5       3 -378.76 763.56 69.61   0.00
#> 4+11+14   4 -378.67 765.40 71.45   0.00
#> 4+5+11    4 -378.68 765.41 71.46   0.00
#> 4+5+14    4 -378.74 765.53 71.58   0.00
#> 1+6+11    4 -380.35 768.76 74.81   0.00
#> 1+9+11    4 -380.88 769.82 75.87   0.00
#> 1+11      3 -382.07 770.18 76.23   0.00
#> 1+8+11    4 -381.16 770.37 76.42   0.00
#> 1+2+11    4 -381.17 770.40 76.45   0.00
#> 1+5+11    4 -381.71 771.48 77.53   0.00
#> 1+7+11    4 -381.83 771.71 77.76   0.00
#> 1+11+14   4 -382.02 772.09 78.14   0.00
#> 6+8+11    4 -383.36 774.77 80.82   0.00
#> 6+9+11    4 -383.44 774.93 80.99   0.00
#> 6+11      3 -384.64 775.32 81.37   0.00
#> 8+9+11    4 -383.70 775.45 81.50   0.00
#> 8+11      3 -385.00 776.02 82.07   0.00
#> 9+11      3 -385.05 776.13 82.18   0.00
#> 2+6+11    4 -384.20 776.46 82.51   0.00
#> 11        2 -386.30 776.61 82.66   0.00
#> 2+8+11    4 -384.34 776.74 82.79   0.00
#> 6+7+11    4 -384.42 776.90 82.95   0.00
#> 5+6+11    4 -384.48 777.02 83.07   0.00
#> 2+9+11    4 -384.59 777.23 83.28   0.00
#> 5+8+11    4 -384.60 777.26 83.31   0.00
#> 6+11+14   4 -384.61 777.27 83.32   0.00
#> 7+9+11    4 -384.80 777.66 83.71   0.00
#> 2+11      3 -385.85 777.73 83.78   0.00
#> 5+9+11    4 -384.85 777.75 83.80   0.00
#> 7+8+11    4 -384.88 777.81 83.86   0.00
#> 8+11+14   4 -384.98 778.02 84.07   0.00
#> 7+11      3 -386.05 778.14 84.19   0.00
#> 9+11+14   4 -385.04 778.14 84.19   0.00
#> 5+11      3 -386.16 778.35 84.40   0.00
#> 11+14     3 -386.28 778.59 84.64   0.00
#> 2+5+11    4 -385.78 779.61 85.66   0.00
#> 2+7+11    4 -385.80 779.65 85.70   0.00
#> 2+11+14   4 -385.81 779.67 85.72   0.00
#> 5+7+11    4 -385.84 779.72 85.78   0.00
#> 7+11+14   4 -385.98 780.00 86.05   0.00
#> 5+11+14   4 -386.15 780.35 86.40   0.00
#> 1+5+6     4 -387.08 782.22 88.27   0.00
#> 1+6       3 -388.11 782.26 88.31   0.00
#> 1+6+9     4 -387.18 782.41 88.46   0.00
#> 1+5+9     4 -387.55 783.16 89.21   0.00
#> 1         2 -389.61 783.24 89.29   0.00
#> 1+9       3 -388.64 783.31 89.36   0.00
#> 1+5       3 -388.64 783.32 89.37   0.00
#> 1+6+7     4 -387.74 783.54 89.59   0.00
#> 1+6+8     4 -387.88 783.82 89.87   0.00
#> 1+6+14    4 -387.91 783.88 89.93   0.00
#> 1+2+6     4 -388.07 784.19 90.24   0.00
#> 1+7       3 -389.29 784.62 90.67   0.00
#> 1+7+9     4 -388.31 784.67 90.72   0.00
#> 1+8       3 -389.41 784.84 90.89   0.00
#> 1+8+9     4 -388.41 784.88 90.93   0.00
#> 1+14      3 -389.45 784.93 90.98   0.00
#> 1+9+14    4 -388.49 785.04 91.09   0.00
#> 1+5+7     4 -388.51 785.07 91.12   0.00
#> 1+2       3 -389.56 785.16 91.21   0.00
#> 1+5+14    4 -388.55 785.16 91.21   0.00
#> 1+2+9     4 -388.59 785.23 91.28   0.00
#> 1+5+8     4 -388.60 785.25 91.30   0.00
#> 1+2+5     4 -388.63 785.32 91.37   0.00
#> 1+2+7     4 -388.93 785.91 91.96   0.00
#> 6         2 -391.21 786.43 92.48   0.00
#> 1+7+8     4 -389.20 786.45 92.50   0.00
#> 6+9       3 -390.22 786.48 92.53   0.00
#> 1+7+14    4 -389.22 786.49 92.54   0.00
#> 1+8+14    4 -389.23 786.51 92.57   0.00
#> 1+2+8     4 -389.34 786.74 92.79   0.00
#> 1+2+14    4 -389.37 786.80 92.85   0.00
#> 5+6+9     4 -389.51 787.08 93.13   0.00
#> 5+6       3 -390.59 787.22 93.27   0.00
#> 9         2 -391.65 787.31 93.36   0.00
#> 6+7       3 -390.95 787.93 93.98   0.00
#> 6+7+9     4 -389.95 787.95 94.00   0.00
#> 5+9       3 -390.98 787.99 94.04   0.00
#> 6+14      3 -391.07 788.18 94.23   0.00
#> 5         2 -392.10 788.22 94.27   0.00
#> 6+9+14    4 -390.11 788.28 94.33   0.00
#> 6+8       3 -391.15 788.32 94.37   0.00
#> 6+8+9     4 -390.15 788.36 94.41   0.00
#> 2+6       3 -391.21 788.45 94.50   0.00
#> 2+6+9     4 -390.22 788.50 94.55   0.00
#> 7+9       3 -391.41 788.85 94.90   0.00
#> 7         2 -392.45 788.92 94.97   0.00
#> 5+6+7     4 -390.47 789.00 95.05   0.00
#> 5+6+14    4 -390.52 789.09 95.14   0.00
#> 14        2 -392.56 789.14 95.19   0.00
#> 9+14      3 -391.56 789.15 95.20   0.00
#> 8+9       3 -391.59 789.21 95.26   0.00
#> 5+6+8     4 -390.59 789.24 95.29   0.00
#> 2+5+6     4 -390.59 789.24 95.29   0.00
#> 8         2 -392.62 789.26 95.31   0.00
#> 2+9       3 -391.64 789.32 95.37   0.00
#> 2         2 -392.67 789.35 95.40   0.00
#> 2+6+7     4 -390.82 789.70 95.75   0.00
#> 5+7+9     4 -390.88 789.81 95.86   0.00
#> 6+7+14    4 -390.89 789.83 95.88   0.00
#> 6+7+8     4 -390.94 789.93 95.98   0.00
#> 5+9+14    4 -390.94 789.94 95.99   0.00
#> 5+8+9     4 -390.98 790.01 96.06   0.00
#> 2+5+9     4 -390.98 790.01 96.06   0.00
#> 5+7       3 -392.00 790.03 96.08   0.00
#> 6+8+14    4 -391.01 790.07 96.12   0.00
#> 5+14      3 -392.04 790.12 96.17   0.00
#> 2+6+14    4 -391.07 790.18 96.23   0.00
#> 5+8       3 -392.10 790.23 96.28   0.00
#> 2+5       3 -392.10 790.23 96.28   0.00
#> 2+6+8     4 -391.14 790.34 96.39   0.00
#> 2+7+9     4 -391.29 790.62 96.68   0.00
#> 2+7       3 -392.33 790.69 96.74   0.00
#> 7+9+14    4 -391.38 790.81 96.86   0.00
#> 7+14      3 -392.40 790.84 96.89   0.00
#> 7+8+9     4 -391.40 790.85 96.90   0.00
#> 7+8       3 -392.44 790.92 96.97   0.00
#> 8+9+14    4 -391.50 791.05 97.10   0.00
#> 8+14      3 -392.51 791.05 97.10   0.00
#> 2+14      3 -392.55 791.14 97.19   0.00
#> 2+9+14    4 -391.55 791.15 97.20   0.00
#> 2+8+9     4 -391.58 791.22 97.27   0.00
#> 2+8       3 -392.61 791.26 97.31   0.00
#> 5+7+14    4 -391.97 791.99 98.04   0.00
#> 2+5+7     4 -391.97 791.99 98.04   0.00
#> 5+7+8     4 -392.00 792.05 98.10   0.00
#> 5+8+14    4 -392.04 792.13 98.18   0.00
#> 2+5+14    4 -392.04 792.14 98.19   0.00
#> 2+5+8     4 -392.10 792.25 98.30   0.00
#> 2+7+14    4 -392.28 792.62 98.67   0.00
#> 2+7+8     4 -392.33 792.71 98.76   0.00
#> 7+8+14    4 -392.39 792.83 98.88   0.00
#> 2+8+14    4 -392.50 793.05 99.10   0.00
#> 
#> Term codes: 
#>          aspect       buildings       elevation       flii_2016             gas 
#>               1               2               3               4               5 
#>          market population_2026    pub_building          river1          river2 
#>               6               7               8               9              10 
#>            road       roughness           slope        tree_cov           urban 
#>              11              12              13              14              15 
#> 
#> Model-averaged coefficients:  
#> (full average) 
#>                   Estimate Std. Error Adjusted SE z value Pr(>|z|)    
#> (Intercept)      2.660e+00  8.446e-01   8.451e-01   3.147  0.00165 ** 
#> elevation       -7.351e-03  1.330e-03   1.332e-03   5.518  < 2e-16 ***
#> market           9.212e-05  3.089e-05   3.091e-05   2.980  0.00288 ** 
#> urban           -2.955e-04  2.012e-04   2.013e-04   1.468  0.14211    
#> flii_2016       -4.053e-02  1.102e-01   1.102e-01   0.368  0.71313    
#> pub_building     1.025e-05  4.484e-05   4.484e-05   0.229  0.81916    
#> gas             -4.097e-06  1.962e-05   1.962e-05   0.209  0.83461    
#> roughness       -7.871e-04  3.890e-03   3.891e-03   0.202  0.83967    
#> aspect          -1.145e-04  8.190e-04   8.191e-04   0.140  0.88888    
#> slope           -2.459e-03  1.799e-02   1.799e-02   0.137  0.89129    
#> river2          -2.778e-07  7.851e-06   7.853e-06   0.035  0.97178    
#> population_2026 -1.884e-04  7.461e-03   7.463e-03   0.025  0.97986    
#> buildings       -2.493e-06  1.754e-04   1.756e-04   0.014  0.98867    
#> river1          -1.066e-07  8.934e-06   8.943e-06   0.012  0.99049    
#> road            -2.358e-08  3.491e-06   3.495e-06   0.007  0.99462    
#> tree_cov        -1.707e-06  1.866e-04   1.868e-04   0.009  0.99271    
#>  
#> (conditional average) 
#>                   Estimate Std. Error Adjusted SE z value Pr(>|z|)    
#> (Intercept)      2.660e+00  8.446e-01   8.451e-01   3.147 0.001647 ** 
#> elevation       -7.351e-03  1.330e-03   1.332e-03   5.519  < 2e-16 ***
#> market           9.695e-05  2.316e-05   2.319e-05   4.180 2.91e-05 ***
#> urban           -4.040e-04  1.074e-04   1.076e-04   3.756 0.000173 ***
#> flii_2016       -3.146e-01  8.991e-02   9.006e-02   3.493 0.000477 ***
#> pub_building     1.923e-04  5.201e-05   5.208e-05   3.692 0.000222 ***
#> gas             -8.907e-05  2.827e-05   2.832e-05   3.145 0.001661 ** 
#> roughness       -1.818e-02  5.771e-03   5.780e-03   3.145 0.001659 ** 
#> aspect          -5.339e-03  1.843e-03   1.846e-03   2.892 0.003832 ** 
#> slope           -1.199e-01  4.117e-02   4.124e-02   2.907 0.003645 ** 
#> river2          -1.710e-04  9.349e-05   9.364e-05   1.826 0.067791 .  
#> population_2026 -1.941e-01  1.404e-01   1.405e-01   1.381 0.167155    
#> buildings       -5.422e-03  6.127e-03   6.135e-03   0.884 0.376776    
#> river1          -2.779e-04  3.618e-04   3.624e-04   0.767 0.443254    
#> road            -6.861e-05  1.754e-04   1.756e-04   0.391 0.695966    
#> tree_cov        -5.029e-03  8.788e-03   8.801e-03   0.571 0.567727    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

plot(z4)
```

[![](index_files/figure-html/unnamed-chunk-18-1.png)](index_files/figure-html/unnamed-chunk-18-1.png)

Code

``` downlit


# 8. Refit best  model
bestlogistic <- MuMIn::get.models(z4, 1)[[1]]
z5 <- glm(bestlogistic,
  family = binomial(link = "logit"),
  data = logistic_table
)
# Table
sjPlot::tab_model((z5))
```

|              |                       |              |             |
|:------------:|:---------------------:|:------------:|:-----------:|
|              | deforestation_present |              |             |
|  Predictors  |      Odds Ratios      |      CI      |      p      |
| (Intercept)  |         11.18         | 4.50 – 29.62 | **\<0.001** |
|  elevation   |         0.99          | 0.99 – 0.99  | **\<0.001** |
|    market    |         1.00          | 1.00 – 1.00  | **\<0.001** |
|    urban     |         1.00          | 1.00 – 1.00  | **\<0.001** |
| Observations |          745          |              |             |
|   R² Tjur    |         0.124         |              |             |

Code

``` downlit

# catepillar plot
modelplot(z5, coef_omit = "Intercept") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red")
```

[![](index_files/figure-html/unnamed-chunk-18-2.png)](index_files/figure-html/unnamed-chunk-18-2.png)

Elevation and distance to markets were the best predictors of the occurrence (presence/absence) part.

## Package Citation

Code

``` downlit
pkgs <- cite_packages(output = "paragraph", out.dir = ".") # knitr::kable(pkgs)
pkgs
#>   - Allaire J, Dervieux C (2025). _quarto: R Interface to 'Quarto' Markdown Publishing System_. doi:10.32614/CRAN.package.quarto <https://doi.org/10.32614/CRAN.package.quarto>. R package version 1.5.1, <https://CRAN.R-project.org/package=quarto>.
#>   - Arel-Bundock V (2022). "modelsummary: Data and Model Summaries in R." _Journal of Statistical Software_, *103*(1), 1-23. doi:10.18637/jss.v103.i01 <https://doi.org/10.18637/jss.v103.i01>.
#>   - Bartoń K (2026). _MuMIn: Multi-Model Inference_. doi:10.32614/CRAN.package.MuMIn <https://doi.org/10.32614/CRAN.package.MuMIn>. R package version 1.48.19, <https://CRAN.R-project.org/package=MuMIn>.
#>   - Bates D, Maechler M, Jagan M (2026). _Matrix: Sparse and Dense Matrix Classes and Methods_. doi:10.32614/CRAN.package.Matrix <https://doi.org/10.32614/CRAN.package.Matrix>. R package version 1.7-5, <https://CRAN.R-project.org/package=Matrix>.
#>   - Ben-Shachar MS, Lüdecke D, Makowski D (2020). "effectsize: Estimation of Effect Size Indices and Standardized Parameters." _Journal of Open Source Software_, *5*(56), 2815. doi:10.21105/joss.02815 <https://doi.org/10.21105/joss.02815>. <https://doi.org/10.21105/joss.02815>.
#>   - Bolker B, Robinson D (2026). _broom.mixed: Tidying Methods for Mixed Models_. doi:10.32614/CRAN.package.broom.mixed <https://doi.org/10.32614/CRAN.package.broom.mixed>. R package version 0.2.9.7, <https://CRAN.R-project.org/package=broom.mixed>.
#>   - Breheny P, Burchett W (2017). "Visualization of Regression Models Using visreg." _The R Journal_, *9*(2), 56-71. doi:10.32614/RJ-2017-046 <https://doi.org/10.32614/RJ-2017-046>. <https://doi.org/10.32614/RJ-2017-046>.
#>   - Brooks ME, Kristensen K, van Benthem KJ, Magnusson A, Berg CW, Nielsen A, Skaug HJ, Maechler M, Bolker BM (2017). "glmmTMB Balances Speed and Flexibility Among Packages for Zero-inflated Generalized Linear Mixed Modeling." _The R Journal_, *9*(2), 378-400. doi:10.32614/RJ-2017-066 <https://doi.org/10.32614/RJ-2017-066>. McGillycuddy M, Warton DI, Popovic G, Bolker BM (2025). "Parsimoniously Fitting Large Multivariate Random Effects in glmmTMB." _Journal of Statistical Software_, *112*(1), 1-19. doi:10.18637/jss.v112.i01 <https://doi.org/10.18637/jss.v112.i01>.
#>   - Bürkner P (2017). "brms: An R Package for Bayesian Multilevel Models Using Stan." _Journal of Statistical Software_, *80*(1), 1-28. doi:10.18637/jss.v080.i01 <https://doi.org/10.18637/jss.v080.i01>. Bürkner P (2018). "Advanced Bayesian Multilevel Modeling with the R Package brms." _The R Journal_, *10*(1), 395-411. doi:10.32614/RJ-2018-017 <https://doi.org/10.32614/RJ-2018-017>. Bürkner P (2021). "Bayesian Item Response Modeling in R with brms and Stan." _Journal of Statistical Software_, *100*(5), 1-54. doi:10.18637/jss.v100.i05 <https://doi.org/10.18637/jss.v100.i05>.
#>   - Eddelbuettel D, Francois R, Allaire J, Ushey K, Kou Q, Russell N, Ucar I, Bates D, Chambers J (2026). _Rcpp: Seamless R and C++ Integration_. doi:10.32614/CRAN.package.Rcpp <https://doi.org/10.32614/CRAN.package.Rcpp>. R package version 1.1.1-1.1, <https://CRAN.R-project.org/package=Rcpp>. Eddelbuettel D, François R (2011). "Rcpp: Seamless R and C++ Integration." _Journal of Statistical Software_, *40*(8), 1-18. doi:10.18637/jss.v040.i08 <https://doi.org/10.18637/jss.v040.i08>. Eddelbuettel D (2013). _Seamless R and C++ Integration with Rcpp_. Springer, New York. doi:10.1007/978-1-4614-6868-4 <https://doi.org/10.1007/978-1-4614-6868-4>. ISBN 978-1-4614-6867-7. Eddelbuettel D, Balamuta J (2018). "Extending R with C++: A Brief Introduction to Rcpp." _The American Statistician_, *72*(1), 28-36. doi:10.1080/00031305.2017.1375990 <https://doi.org/10.1080/00031305.2017.1375990>.
#>   - Gilbert P, Varadhan R (2019). _numDeriv: Accurate Numerical Derivatives_. doi:10.32614/CRAN.package.numDeriv <https://doi.org/10.32614/CRAN.package.numDeriv>. R package version 2016.8-1.1, <https://CRAN.R-project.org/package=numDeriv>.
#>   - Grolemund G, Wickham H (2011). "Dates and Times Made Easy with lubridate." _Journal of Statistical Software_, *40*(3), 1-25. <https://www.jstatsoft.org/v40/i03/>.
#>   - Hartig F (2026). _DHARMa: Residual Diagnostics for Hierarchical (Multi-Level / Mixed) Regression Models_. doi:10.32614/CRAN.package.DHARMa <https://doi.org/10.32614/CRAN.package.DHARMa>. R package version 0.5.1, <https://CRAN.R-project.org/package=DHARMa>.
#>   - Jackman S (2024). _pscl: Classes and Methods for R Developed in the Political Science Computational Laboratory_. University of Sydney, Sydney, Australia. R package version 1.5.9, <https://github.com/atahk/pscl/>. Zeileis A, Kleiber C, Jackman S (2008). "Regression Models for Count Data in R." _Journal of Statistical Software_, *27*(8). <https://www.jstatsoft.org/v27/i08/>.
#>   - Kay M (2024). _tidybayes: Tidy Data and Geoms for Bayesian Models_. doi:10.5281/zenodo.1308151 <https://doi.org/10.5281/zenodo.1308151>. R package version 3.0.7, <http://mjskay.github.io/tidybayes/>.
#>   - Kuhn M, Jackson S, Cimentada J (2025). _corrr: Correlations in R_. doi:10.32614/CRAN.package.corrr <https://doi.org/10.32614/CRAN.package.corrr>. R package version 0.4.5, <https://CRAN.R-project.org/package=corrr>.
#>   - Lenth R, Piaskowski J (2026). _emmeans: Estimated Marginal Means, aka Least-Squares Means_. doi:10.32614/CRAN.package.emmeans <https://doi.org/10.32614/CRAN.package.emmeans>. R package version 2.0.5, <https://CRAN.R-project.org/package=emmeans>.
#>   - Lüdecke D (2025). _sjPlot: Data Visualization for Statistics in Social Science_. R package version 2.9.0, <https://CRAN.R-project.org/package=sjPlot>.
#>   - Lüdecke D, Ben-Shachar M, Patil I, Makowski D (2020). "Extracting, Computing and Exploring the Parameters of Statistical Models using R." _Journal of Open Source Software_, *5*(53), 2445. doi:10.21105/joss.02445 <https://doi.org/10.21105/joss.02445>.
#>   - Lüdecke D, Ben-Shachar M, Patil I, Waggoner P, Makowski D (2021). "performance: An R Package for Assessment, Comparison and Testing of Statistical Models." _Journal of Open Source Software_, *6*(60), 3139. doi:10.21105/joss.03139 <https://doi.org/10.21105/joss.03139>.
#>   - Lüdecke D, Ben-Shachar M, Patil I, Wiernik B, Bacher E, Thériault R, Makowski D (2022). "easystats: Framework for Easy Statistical Modeling, Visualization, and Reporting." _CRAN_. doi:10.32614/CRAN.package.easystats <https://doi.org/10.32614/CRAN.package.easystats>. R package, <https://easystats.github.io/easystats/>.
#>   - Lüdecke D, Patil I, Ben-Shachar M, Wiernik B, Waggoner P, Makowski D (2021). "see: An R Package for Visualizing Statistical Models." _Journal of Open Source Software_, *6*(64), 3393. doi:10.21105/joss.03393 <https://doi.org/10.21105/joss.03393>.
#>   - Lüdecke D, Waggoner P, Makowski D (2019). "insight: A Unified Interface to Access Information from Model Objects in R." _Journal of Open Source Software_, *4*(38), 1412. doi:10.21105/joss.01412 <https://doi.org/10.21105/joss.01412>.
#>   - Makowski D, Ben-Shachar M, Lüdecke D (2019). "bayestestR: Describing Effects and their Uncertainty, Existence and Significance within the Bayesian Framework." _Journal of Open Source Software_, *4*(40), 1541. doi:10.21105/joss.01541 <https://doi.org/10.21105/joss.01541>. <https://joss.theoj.org/papers/10.21105/joss.01541>.
#>   - Makowski D, Ben-Shachar M, Wiernik B, Patil I, Thériault R, Lüdecke D (2025). "modelbased: An R package to make the most out of your statistical models through marginal means, marginal effects, and model predictions." _Journal of Open Source Software_, *10*(109), 7969. doi:10.21105/joss.07969 <https://doi.org/10.21105/joss.07969>. <https://joss.theoj.org/papers/10.21105/joss.07969>.
#>   - Makowski D, Lüdecke D, Patil I, Thériault R, Ben-Shachar M, Wiernik B (2023). "Automated Results Reporting as a Practical Tool to Improve Reproducibility and Methodological Best Practices Adoption." _CRAN_. doi:10.32614/CRAN.package.report <https://doi.org/10.32614/CRAN.package.report>. <https://easystats.github.io/report/>.
#>   - Makowski D, Wiernik B, Patil I, Lüdecke D, Ben-Shachar M (2022). "correlation: Methods for Correlation Analysis." Version 0.8.3, <https://CRAN.R-project.org/package=correlation>. Makowski D, Ben-Shachar M, Patil I, Lüdecke D (2020). "Methods and Algorithms for Correlation Analysis in R." _Journal of Open Source Software_, *5*(51), 2306. doi:10.21105/joss.02306 <https://doi.org/10.21105/joss.02306>. <https://joss.theoj.org/papers/10.21105/joss.02306>.
#>   - Mills BR (2022). _MetBrewer: Color Palettes Inspired by Works at the Metropolitan Museum of Art_. doi:10.32614/CRAN.package.MetBrewer <https://doi.org/10.32614/CRAN.package.MetBrewer>. R package version 0.2.0, <https://CRAN.R-project.org/package=MetBrewer>.
#>   - Müller K, Walthert L, Patil I (2025). _styler: Non-Invasive Pretty Printing of R Code_. doi:10.32614/CRAN.package.styler <https://doi.org/10.32614/CRAN.package.styler>. R package version 1.11.0, <https://CRAN.R-project.org/package=styler>.
#>   - Müller K, Wickham H (2026). _tibble: Simple Data Frames_. doi:10.32614/CRAN.package.tibble <https://doi.org/10.32614/CRAN.package.tibble>. R package version 3.3.1, <https://CRAN.R-project.org/package=tibble>.
#>   - Patil I, Makowski D, Ben-Shachar M, Wiernik B, Bacher E, Lüdecke D (2022). "datawizard: An R Package for Easy Data Preparation and Statistical Transformations." _Journal of Open Source Software_, *7*(78), 4684. doi:10.21105/joss.04684 <https://doi.org/10.21105/joss.04684>.
#>   - Pedersen T (2025). _patchwork: The Composer of Plots_. doi:10.32614/CRAN.package.patchwork <https://doi.org/10.32614/CRAN.package.patchwork>. R package version 1.3.2, <https://CRAN.R-project.org/package=patchwork>.
#>   - R Core Team (2026). _R: A Language and Environment for Statistical Computing_. R Foundation for Statistical Computing, Vienna, Austria. doi:10.32614/R.manuals <https://doi.org/10.32614/R.manuals>. <https://www.R-project.org/>.
#>   - Ripley BD, Venables WN (2002). _Modern Applied Statistics with S_, Fourth edition. Springer, New York. ISBN 0-387-95457-0, <https://www.stats.ox.ac.uk/pub/MASS4/>.
#>   - Robinson D, Hayes A, Couch S, Hvitfeldt E (2026). _broom: Convert Statistical Objects into Tidy Tibbles_. doi:10.32614/CRAN.package.broom <https://doi.org/10.32614/CRAN.package.broom>. R package version 1.0.13, <https://CRAN.R-project.org/package=broom>.
#>   - Rodriguez-Sanchez F, Jackson C (2025). _grateful: Facilitate citation of R packages_. <https://pakillo.github.io/grateful/>.
#>   - van den Brand T (2025). _ggh4x: Hacks for 'ggplot2'_. doi:10.32614/CRAN.package.ggh4x <https://doi.org/10.32614/CRAN.package.ggh4x>. R package version 0.3.1, <https://CRAN.R-project.org/package=ggh4x>.
#>   - Viechtbauer W (2010). "Conducting meta-analyses in R with the metafor package." _Journal of Statistical Software_, *36*(3), 1-48. doi:10.18637/jss.v036.i03 <https://doi.org/10.18637/jss.v036.i03>.
#>   - Viechtbauer W, White T, Noble D, Senior A, Hamilton W (2026). _metadat: Meta-Analysis Datasets_. doi:10.32614/CRAN.package.metadat <https://doi.org/10.32614/CRAN.package.metadat>. R package version 1.6-0, <https://CRAN.R-project.org/package=metadat>.
#>   - Wei T, Simko V (2024). _R package 'corrplot': Visualization of a Correlation Matrix_. (Version 0.95), <https://github.com/taiyun/corrplot>.
#>   - Wickham H (2016). _ggplot2: Elegant Graphics for Data Analysis_. Springer-Verlag New York. ISBN 978-3-319-24277-4. <https://ggplot2.tidyverse.org>.
#>   - Wickham H (2025). _forcats: Tools for Working with Categorical Variables (Factors)_. doi:10.32614/CRAN.package.forcats <https://doi.org/10.32614/CRAN.package.forcats>. R package version 1.0.1, <https://CRAN.R-project.org/package=forcats>.
#>   - Wickham H (2025). _stringr: Simple, Consistent Wrappers for Common String Operations_. doi:10.32614/CRAN.package.stringr <https://doi.org/10.32614/CRAN.package.stringr>. R package version 1.6.0, <https://CRAN.R-project.org/package=stringr>.
#>   - Wickham H, Averick M, Bryan J, Chang W, McGowan LD, François R, Grolemund G, Hayes A, Henry L, Hester J, Kuhn M, Pedersen TL, Miller E, Bache SM, Müller K, Ooms J, Robinson D, Seidel DP, Spinu V, Takahashi K, Vaughan D, Wilke C, Woo K, Yutani H (2019). "Welcome to the tidyverse." _Journal of Open Source Software_, *4*(43), 1686. doi:10.21105/joss.01686 <https://doi.org/10.21105/joss.01686>.
#>   - Wickham H, Bryan J (2026). _readxl: Read Excel Files_. doi:10.32614/CRAN.package.readxl <https://doi.org/10.32614/CRAN.package.readxl>. R package version 1.5.0, <https://CRAN.R-project.org/package=readxl>.
#>   - Wickham H, François R, Henry L, Müller K, Vaughan D (2026). _dplyr: A Grammar of Data Manipulation_. doi:10.32614/CRAN.package.dplyr <https://doi.org/10.32614/CRAN.package.dplyr>. R package version 1.2.1, <https://CRAN.R-project.org/package=dplyr>.
#>   - Wickham H, Henry L (2026). _purrr: Functional Programming Tools_. doi:10.32614/CRAN.package.purrr <https://doi.org/10.32614/CRAN.package.purrr>. R package version 1.2.2, <https://CRAN.R-project.org/package=purrr>.
#>   - Wickham H, Hester J, Bryan J (2026). _readr: Read Rectangular Text Data_. doi:10.32614/CRAN.package.readr <https://doi.org/10.32614/CRAN.package.readr>. R package version 2.2.0, <https://CRAN.R-project.org/package=readr>.
#>   - Wickham H, Pedersen T, Seidel D (2025). _scales: Scale Functions for Visualization_. doi:10.32614/CRAN.package.scales <https://doi.org/10.32614/CRAN.package.scales>. R package version 1.4.0, <https://CRAN.R-project.org/package=scales>.
#>   - Wickham H, Vaughan D, Girlich M (2025). _tidyr: Tidy Messy Data_. doi:10.32614/CRAN.package.tidyr <https://doi.org/10.32614/CRAN.package.tidyr>. R package version 1.3.2, <https://CRAN.R-project.org/package=tidyr>.
#>   - Wilke C, Wiernik B (2026). _ggtext: Improved Text Rendering Support for 'ggplot2'_. doi:10.32614/CRAN.package.ggtext <https://doi.org/10.32614/CRAN.package.ggtext>. R package version 0.2.0, <https://CRAN.R-project.org/package=ggtext>.
#>   - Xie Y, Cheng J, Tan X, Aden-Buie G (2025). _DT: A Wrapper of the JavaScript Library 'DataTables'_. doi:10.32614/CRAN.package.DT <https://doi.org/10.32614/CRAN.package.DT>. R package version 0.34.0, <https://CRAN.R-project.org/package=DT>.
#>   - Zhu H (2026). _kableExtra: Construct Complex Table with 'kable' and Pipe Syntax_. doi:10.32614/CRAN.package.kableExtra <https://doi.org/10.32614/CRAN.package.kableExtra>. R package version 1.4.1, <https://CRAN.R-project.org/package=kableExtra>.
```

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
    #>  ! package        * version    date (UTC) lib source
    #>    abind            1.4-8      2024-09-12 [1] CRAN (R 4.6.0)
    #>    arrayhelpers     1.1-2      2026-07-24 [1] CRAN (R 4.6.2)
    #>    backports        1.5.1      2026-04-03 [1] CRAN (R 4.6.0)
    #>    bayesplot        1.17.0     2026-11-20 [1] CRAN (R 4.6.2)
    #>    bayestestR     * 0.20.0     2026-10-16 [1] CRAN (R 4.6.2)
    #>    boot             1.3-32     2025-08-29 [2] CRAN (R 4.6.1)
    #>    bridgesampling   1.2-1      2025-11-19 [1] CRAN (R 4.6.2)
    #>    brms           * 2.24.0     2026-12-01 [1] CRAN (R 4.6.2)
    #>    Brobdingnag      1.3-1      2026-09-12 [1] CRAN (R 4.6.2)
    #>    broom          * 1.0.13     2026-05-14 [1] CRAN (R 4.6.1)
    #>    broom.mixed    * 0.2.9.7    2026-02-17 [1] CRAN (R 4.6.2)
    #>    bslib            0.11.0     2026-05-16 [2] CRAN (R 4.6.1)
    #>    cachem           1.1.0      2024-05-16 [2] CRAN (R 4.6.1)
    #>    cellranger       1.1.0      2016-07-27 [1] CRAN (R 4.6.1)
    #>    checkmate        2.3.4      2026-02-03 [1] CRAN (R 4.6.1)
    #>    cli              3.6.6      2026-04-09 [2] CRAN (R 4.6.0)
    #>    coda             0.19-4.1   2024-01-31 [1] CRAN (R 4.6.1)
    #>    codetools        0.2-20     2024-03-31 [2] CRAN (R 4.6.1)
    #>    correlation    * 0.8.8      2025-07-08 [1] CRAN (R 4.6.2)
    #>    corrplot       * 0.95       2024-10-14 [1] CRAN (R 4.6.2)
    #>    corrr          * 0.4.5      2025-08-18 [1] CRAN (R 4.6.2)
    #>    crosstalk        1.2.2      2025-08-26 [1] CRAN (R 4.6.1)
    #>    data.table       1.18.4     2026-05-06 [1] CRAN (R 4.6.1)
    #>    datawizard     * 1.5.0      2026-11-04 [1] CRAN (R 4.6.2)
    #>    devtools         2.5.2      2026-04-30 [1] CRAN (R 4.6.2)
    #>    DHARMa         * 0.5.1      2026-11-07 [1] CRAN (R 4.6.2)
    #>    digest           0.6.39     2025-11-19 [2] CRAN (R 4.6.1)
    #>    distributional   0.8.1      2026-06-27 [1] CRAN (R 4.6.1)
    #>    doParallel       1.0.17     2022-02-07 [1] CRAN (R 4.6.1)
    #>    dplyr          * 1.2.1      2026-04-03 [1] CRAN (R 4.6.1)
    #>    DT             * 0.34.0     2025-09-02 [1] CRAN (R 4.6.1)
    #>    easystats      * 0.7.7      2026-12-03 [1] CRAN (R 4.6.2)
    #>    effectsize     * 1.0.3      2026-07-07 [1] CRAN (R 4.6.2)
    #>    ellipsis         0.3.3      2026-04-04 [1] CRAN (R 4.6.2)
    #>    emmeans        * 2.0.5      2026-11-23 [1] CRAN (R 4.6.2)
    #>    estimability     2.0.0      2026-06-26 [1] CRAN (R 4.6.2)
    #>    evaluate         1.0.5      2025-08-27 [2] CRAN (R 4.6.1)
    #>    farver           2.1.2      2024-05-13 [1] CRAN (R 4.6.1)
    #>    fastmap          1.2.0      2024-05-15 [2] CRAN (R 4.6.1)
    #>    forcats        * 1.0.1      2025-09-25 [1] CRAN (R 4.6.1)
    #>    foreach          1.5.2      2022-02-02 [1] CRAN (R 4.6.1)
    #>    fs               2.1.0      2026-04-18 [2] CRAN (R 4.6.1)
    #>    furrr            0.4.0      2026-03-31 [1] CRAN (R 4.6.1)
    #>    future           1.83.0     2026-12-05 [1] CRAN (R 4.6.2)
    #>    future.apply     1.20.2     2026-02-20 [1] CRAN (R 4.6.1)
    #>    gap              1.15.3     2026-10-26 [1] CRAN (R 4.6.2)
    #>    gap.datasets     0.0.6      2023-08-25 [1] CRAN (R 4.6.1)
    #>    generics         0.1.4      2025-05-09 [1] CRAN (R 4.6.1)
    #>    ggdist           3.3.3      2025-04-23 [1] CRAN (R 4.6.2)
    #>    ggh4x          * 0.3.1      2025-05-30 [1] CRAN (R 4.6.2)
    #>    ggplot2        * 4.0.3      2026-04-22 [1] CRAN (R 4.6.1)
    #>    ggtext         * 0.2.0      2026-08-28 [1] CRAN (R 4.6.2)
    #>    glmmTMB        * 1.1.15.2   2026-09-29 [1] CRAN (R 4.6.2)
    #>    globals          0.20.0     2026-10-11 [1] CRAN (R 4.6.1)
    #>    glue             1.8.1      2026-04-17 [1] CRAN (R 4.6.1)
    #>    grateful       * 0.3.0      2025-09-04 [1] CRAN (R 4.6.1)
    #>    gridtext         0.1.6      2026-02-19 [1] CRAN (R 4.6.2)
    #>    gtable           0.3.6      2024-10-25 [1] CRAN (R 4.6.1)
    #>    hms              1.1.4      2025-10-17 [1] CRAN (R 4.6.1)
    #>    htmltools        0.5.9      2025-12-04 [2] CRAN (R 4.6.1)
    #>    htmlwidgets      1.6.4      2023-12-06 [1] CRAN (R 4.6.1)
    #>    httpuv           1.6.17     2026-03-18 [1] CRAN (R 4.6.1)
    #>    insight        * 1.7.0      2026-10-30 [1] CRAN (R 4.6.2)
    #>    iterators        1.0.14     2022-02-05 [1] CRAN (R 4.6.1)
    #>    jquerylib        0.1.4      2021-04-26 [2] CRAN (R 4.6.1)
    #>    jsonlite         2.0.0      2025-03-27 [2] CRAN (R 4.6.1)
    #>    kableExtra     * 1.4.1      2026-07-08 [1] CRAN (R 4.6.1)
    #>    knitr            1.51       2025-12-20 [2] CRAN (R 4.6.1)
    #>    labeling         0.4.3      2023-08-29 [1] CRAN (R 4.6.0)
    #>    later            1.4.8      2026-03-05 [1] CRAN (R 4.6.1)
    #>    lattice          0.22-9     2026-02-09 [2] CRAN (R 4.6.1)
    #>    lifecycle        1.0.5      2026-01-08 [2] CRAN (R 4.6.1)
    #>    listenv          1.1.0      2026-10-04 [1] CRAN (R 4.6.2)
    #>    lme4             2.0-1      2026-03-05 [1] CRAN (R 4.6.1)
    #>    lmtest           0.9-40     2022-03-21 [1] CRAN (R 4.6.2)
    #>    loo              2.10.1     2026-07-24 [1] CRAN (R 4.6.2)
    #>    lubridate      * 1.9.5      2026-02-04 [1] CRAN (R 4.6.1)
    #>    magrittr         2.0.5      2026-04-04 [1] CRAN (R 4.6.1)
    #>    MASS           * 7.3-66     2026-07-15 [1] CRAN (R 4.6.2)
    #>    mathjaxr         2.0-0      2025-12-01 [1] CRAN (R 4.6.1)
    #>    Matrix         * 1.7-5      2026-03-21 [2] CRAN (R 4.6.1)
    #>    matrixStats      1.5.0      2025-01-07 [1] CRAN (R 4.6.1)
    #>    memoise          2.0.1      2021-11-26 [2] CRAN (R 4.6.1)
    #>    metadat        * 1.6-0      2026-04-29 [1] CRAN (R 4.6.2)
    #>    metafor        * 5.2-1      2026-09-15 [1] CRAN (R 4.6.2)
    #>    MetBrewer      * 0.2.0      2022-03-21 [1] CRAN (R 4.6.2)
    #>    mgcv             1.9-4      2025-11-07 [2] CRAN (R 4.6.1)
    #>    mime             0.13       2025-03-17 [2] CRAN (R 4.6.0)
    #>    minqa            1.2.8      2024-08-17 [1] CRAN (R 4.6.1)
    #>    modelbased     * 0.19.0     2026-11-22 [1] CRAN (R 4.6.2)
    #>    modelsummary   * 2.6.0      2026-02-13 [1] CRAN (R 4.6.2)
    #>    MuMIn          * 1.48.19    2026-03-27 [1] CRAN (R 4.6.2)
    #>    mvtnorm          1.5-0      2026-11-24 [1] CRAN (R 4.6.2)
    #>    nlme             3.1-169    2026-03-27 [2] CRAN (R 4.6.1)
    #>    nloptr           2.2.1      2025-03-17 [1] CRAN (R 4.6.1)
    #>    numDeriv       * 2016.8-1.1 2019-06-06 [1] CRAN (R 4.6.0)
    #>    otel             0.2.0      2025-08-29 [1] CRAN (R 4.6.1)
    #>    parallelly       1.48.0     2026-06-29 [1] CRAN (R 4.6.1)
    #>    parameters     * 0.31.0     2026-12-01 [1] CRAN (R 4.6.2)
    #>    patchwork      * 1.3.2      2025-08-25 [1] CRAN (R 4.6.1)
    #>    performance    * 0.20.0     2026-11-20 [1] CRAN (R 4.6.2)
    #>    pillar           1.11.1     2025-09-17 [1] CRAN (R 4.6.1)
    #>    pkgbuild         1.4.8      2025-05-26 [1] CRAN (R 4.6.2)
    #>    pkgconfig        2.0.3      2019-09-22 [1] CRAN (R 4.6.1)
    #>    pkgload          1.5.3      2026-06-15 [1] CRAN (R 4.6.2)
    #>    plyr             1.8.9      2023-10-02 [1] CRAN (R 4.6.1)
    #>    posterior        1.8.1      2026-11-26 [1] CRAN (R 4.6.2)
    #>    processx         3.9.0      2026-04-22 [1] CRAN (R 4.6.1)
    #>    promises         1.5.0      2025-11-01 [1] CRAN (R 4.6.1)
    #>    pscl           * 1.5.9      2024-01-31 [1] CRAN (R 4.6.2)
    #>    purrr          * 1.2.2      2026-04-10 [1] CRAN (R 4.6.1)
    #>    qgam             2.0.0      2025-04-10 [1] CRAN (R 4.6.2)
    #>    quarto         * 1.5.1      2025-09-04 [1] CRAN (R 4.6.2)
    #>    R.cache          0.17.0     2025-05-02 [1] CRAN (R 4.6.2)
    #>    R.methodsS3      1.8.2      2022-06-13 [1] CRAN (R 4.6.1)
    #>    R.oo             1.27.1     2025-05-02 [1] CRAN (R 4.6.1)
    #>    R.utils          2.13.0     2025-02-24 [1] CRAN (R 4.6.2)
    #>    R6               2.6.1      2025-02-15 [2] CRAN (R 4.6.1)
    #>    rbibutils        2.4.1      2026-01-21 [1] CRAN (R 4.6.1)
    #>    RColorBrewer     1.1-3      2022-04-03 [1] CRAN (R 4.6.0)
    #>    Rcpp           * 1.1.1-1.1  2026-04-24 [1] CRAN (R 4.6.1)
    #>  D RcppParallel     6.2.1      2026-08-27 [1] CRAN (R 4.6.2)
    #>    Rdpack           2.6.6      2026-02-08 [1] CRAN (R 4.6.1)
    #>    readr          * 2.2.0      2026-02-19 [1] CRAN (R 4.6.1)
    #>    readxl         * 1.5.0      2026-05-16 [1] CRAN (R 4.6.1)
    #>    reformulas       0.4.4      2026-02-02 [1] CRAN (R 4.6.1)
    #>    report         * 0.6.4      2026-05-04 [1] CRAN (R 4.6.2)
    #>    rlang            1.3.0      2026-07-05 [1] CRAN (R 4.6.2)
    #>    rmarkdown        2.31       2026-03-26 [2] CRAN (R 4.6.1)
    #>    rstantools       2.7.1      2026-08-29 [1] CRAN (R 4.6.2)
    #>    rstudioapi       0.19.0     2026-06-11 [1] CRAN (R 4.6.1)
    #>    RTMB             2.0        2026-09-17 [1] CRAN (R 4.6.2)
    #>    S7               0.2.2      2026-04-22 [1] CRAN (R 4.6.1)
    #>    sandwich         3.1-3      2026-08-03 [1] CRAN (R 4.6.2)
    #>    sass             0.4.10     2025-04-11 [2] CRAN (R 4.6.1)
    #>    scales         * 1.4.0      2025-04-24 [1] CRAN (R 4.6.1)
    #>    see            * 0.15.0     2026-10-16 [1] CRAN (R 4.6.2)
    #>    sessioninfo      1.2.4      2026-06-04 [1] CRAN (R 4.6.2)
    #>    shiny            1.15.0     2026-11-20 [1] CRAN (R 4.6.2)
    #>    sjlabelled       1.2.0      2022-04-10 [1] CRAN (R 4.6.2)
    #>    sjmisc           2.8.11     2025-07-30 [1] CRAN (R 4.6.2)
    #>    sjPlot         * 2.9.0      2025-07-10 [1] CRAN (R 4.6.2)
    #>    stringi          1.8.7      2025-03-27 [1] CRAN (R 4.6.0)
    #>    stringr        * 1.6.0      2025-11-04 [1] CRAN (R 4.6.1)
    #>    styler         * 1.11.0     2025-10-13 [1] CRAN (R 4.6.2)
    #>    svglite          2.2.2      2025-10-21 [1] CRAN (R 4.6.1)
    #>    svUnit           1.0.8      2025-08-26 [1] CRAN (R 4.6.2)
    #>    systemfonts      1.3.2      2026-03-05 [1] CRAN (R 4.6.1)
    #>    tables           0.9.35     2026-06-04 [1] CRAN (R 4.6.2)
    #>    tensorA          0.36.2.1   2023-12-13 [1] CRAN (R 4.6.0)
    #>    textshaping      1.0.5      2026-03-06 [1] CRAN (R 4.6.1)
    #>    tibble         * 3.3.1      2026-01-11 [1] CRAN (R 4.6.1)
    #>    tidybayes      * 3.0.7      2024-09-15 [1] CRAN (R 4.6.2)
    #>    tidyr          * 1.3.2      2025-12-19 [1] CRAN (R 4.6.1)
    #>    tidyselect       1.2.1      2024-03-11 [1] CRAN (R 4.6.1)
    #>    tidyverse      * 2.0.0      2023-02-22 [1] CRAN (R 4.6.1)
    #>    timechange       0.4.0      2026-01-29 [1] CRAN (R 4.6.1)
    #>    TMB              1.9.27     2026-12-09 [1] CRAN (R 4.6.2)
    #>    tzdb             0.5.0      2025-03-15 [1] CRAN (R 4.6.1)
    #>    usethis          3.2.2      2026-09-10 [1] CRAN (R 4.6.2)
    #>    vctrs            0.7.3      2026-04-11 [1] CRAN (R 4.6.1)
    #>    viridisLite      0.4.3      2026-02-04 [1] CRAN (R 4.6.1)
    #>    visreg         * 3.0.0      2026-07-28 [1] CRAN (R 4.6.2)
    #>    withr            3.0.3      2026-06-19 [1] CRAN (R 4.6.1)
    #>    xfun             0.60       2026-07-09 [1] CRAN (R 4.6.1)
    #>    xml2             1.6.0      2026-06-22 [1] CRAN (R 4.6.1)
    #>    xtable           1.8-8      2026-02-22 [1] CRAN (R 4.6.2)
    #>    yaml             2.3.12     2025-12-10 [2] CRAN (R 4.6.1)
    #>    zoo              1.9-1      2026-09-25 [1] CRAN (R 4.6.2)
    #> 
    #>  [1] C:/Users/usuario/AppData/Local/R/win-library/4.6
    #>  [2] C:/Program Files/R/R-4.6.1/library
    #> 
    #>  * ── Packages attached to the search path.
    #>  D ── DLL MD5 mismatch, broken installation.
    #> 
    #> ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

Back to top

## Citation

BibTeX citation:

``` quarto-appendix-bibtex
@online{lizcano2026,
  author = {Lizcano, Diego},
  title = {Finding the Best Predictors},
  date = {2026-12-06},
  url = {https://dlizcano.github.io/WCS-Risk-Analysis-Regression/posts/2026-12-07-regression1/},
  langid = {en}
}
```

For attribution, please cite this work as:

Lizcano, Diego. 2026. “Finding the Best Predictors.” December 6. <https://dlizcano.github.io/WCS-Risk-Analysis-Regression/posts/2026-12-07-regression1/>.
