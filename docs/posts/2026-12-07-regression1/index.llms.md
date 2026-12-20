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
#>                    var1            var2          r
#> 2 deforestation_percent deforested_area  0.9999982
#> 3             roughness           slope  0.9958900
#> 1                market              ID -0.9305895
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
#> 6+12   4 -2093.76 4195.75  3.74   0.03
#> 4+12   4 -2093.87 4195.98  3.97   0.03
#> 3+12   4 -2094.01 4196.26  4.25   0.02
#> 4+11   4 -2094.02 4196.28  4.27   0.02
#> 9+12   4 -2094.03 4196.30  4.29   0.02
#> 12+13  4 -2094.06 4196.36  4.35   0.02
#> 1+12   4 -2094.07 4196.38  4.37   0.02
#> 10+12  4 -2094.14 4196.52  4.51   0.02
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
#> 6+8    4 -2095.57 4199.39  7.38   0.00
#> 8+10   4 -2095.63 4199.50  7.49   0.00
#> 6+13   4 -2095.66 4199.56  7.55   0.00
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
#> 6      3 -2096.89 4199.92  7.91   0.00
#> 7+8    4 -2095.84 4199.93  7.92   0.00
#> 3+6    4 -2095.85 4199.94  7.93   0.00
#> 3+13   4 -2095.87 4199.98  7.97   0.00
#> 3+7    4 -2095.89 4200.02  8.01   0.00
#> 2+6    4 -2095.89 4200.03  8.02   0.00
#> 8+11   4 -2095.91 4200.06  8.05   0.00
#> 13     3 -2097.05 4200.25  8.24   0.00
#> 3+14   4 -2096.10 4200.45  8.44   0.00
#> 5+14   4 -2096.15 4200.54  8.53   0.00
#> 1+5    4 -2096.17 4200.58  8.57   0.00
#> 5+11   4 -2096.17 4200.58  8.57   0.00
#> 5+10   4 -2096.19 4200.61  8.60   0.00
#> 1+3    4 -2096.19 4200.62  8.61   0.00
#> 5+6    4 -2096.19 4200.63  8.62   0.00
#> 6+9    4 -2096.31 4200.86  8.85   0.00
#> 7+13   4 -2096.45 4201.15  9.14   0.00
#> 6+7    4 -2096.48 4201.21  9.20   0.00
#> 9+13   4 -2096.51 4201.26  9.25   0.00
#> 6+14   4 -2096.61 4201.46  9.45   0.00
#> 6+10   4 -2096.64 4201.53  9.52   0.00
#> 2+14   4 -2096.70 4201.65  9.64   0.00
#> 1+6    4 -2096.75 4201.75  9.74   0.00
#> 6+11   4 -2096.82 4201.89  9.88   0.00
#> 11+13  4 -2096.88 4202.00  9.99   0.00
#> 2+10   4 -2096.91 4202.07 10.06   0.00
#> 2      3 -2098.02 4202.19 10.18   0.00
#> 14     3 -2098.03 4202.20 10.19   0.00
#> 1+13   4 -2096.99 4202.22 10.21   0.00
#> 10+13  4 -2097.03 4202.30 10.29   0.00
#> 13+14  4 -2097.04 4202.32 10.31   0.00
#> 9      3 -2098.13 4202.40 10.39   0.00
#> 9+14   4 -2097.20 4202.64 10.63   0.00
#> 10     3 -2098.25 4202.65 10.64   0.00
#> 2+9    4 -2097.22 4202.68 10.67   0.00
#> 9+10   4 -2097.34 4202.92 10.91   0.00
#> 1      3 -2098.68 4203.50 11.49   0.00
#> 2+11   4 -2097.65 4203.54 11.53   0.00
#> 11     3 -2098.77 4203.68 11.67   0.00
#> 7+14   4 -2097.73 4203.71 11.70   0.00
#> 7      3 -2098.87 4203.88 11.87   0.00
#> 2+7    4 -2097.87 4203.99 11.98   0.00
#> 1+9    4 -2097.90 4204.03 12.02   0.00
#> 1+2    4 -2097.92 4204.07 12.06   0.00
#> 1+14   4 -2097.96 4204.15 12.14   0.00
#> 11+14  4 -2098.00 4204.25 12.24   0.00
#> 10+14  4 -2098.02 4204.29 12.28   0.00
#> 9+11   4 -2098.10 4204.45 12.44   0.00
#> 7+9    4 -2098.12 4204.49 12.48   0.00
#> 7+10   4 -2098.19 4204.62 12.61   0.00
#> 1+10   4 -2098.20 4204.64 12.63   0.00
#> 10+11  4 -2098.25 4204.74 12.73   0.00
#> 1+11   4 -2098.57 4205.38 13.37   0.00
#> 1+7    4 -2098.68 4205.60 13.59   0.00
#> 7+11   4 -2098.76 4205.76 13.75   0.00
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
#> (Intercept)      1.231e+01  6.749e-01   6.769e-01  18.179   <2e-16 ***
#> buildings       -4.160e-03  7.940e-03   7.952e-03   0.523    0.601    
#> slope           -8.681e-02  7.769e-02   7.782e-02   1.116    0.265    
#> road             4.273e-05  1.378e-04   1.381e-04   0.309    0.757    
#> population_2026 -1.035e-02  4.546e-02   4.557e-02   0.227    0.820    
#> flii_2016       -3.810e-02  9.261e-02   9.272e-02   0.411    0.681    
#> gas             -4.643e-06  1.750e-05   1.754e-05   0.265    0.791    
#> pub_building    -8.157e-06  2.842e-05   2.847e-05   0.287    0.774    
#> market          -1.664e-06  8.934e-06   8.960e-06   0.186    0.853    
#> elevation       -2.034e-04  8.604e-04   8.620e-04   0.236    0.813    
#> river1          -1.566e-05  1.217e-04   1.222e-04   0.128    0.898    
#> tree_cov        -5.179e-04  3.121e-03   3.131e-03   0.165    0.869    
#> aspect           4.180e-05  4.758e-04   4.786e-04   0.087    0.930    
#> river2          -5.634e-07  2.449e-05   2.463e-05   0.023    0.982    
#> urban           -9.230e-07  3.013e-05   3.030e-05   0.030    0.976    
#>  
#> (conditional average) 
#>                   Estimate Std. Error Adjusted SE z value Pr(>|z|)    
#> (Intercept)      1.231e+01  6.749e-01   6.769e-01  18.179  < 2e-16 ***
#> buildings       -1.586e-02  7.408e-03   7.457e-03   2.126  0.03348 *  
#> slope           -1.368e-01  5.170e-02   5.200e-02   2.631  0.00852 ** 
#> road             3.464e-04  2.209e-04   2.221e-04   1.560  0.11884    
#> population_2026 -1.302e-01  1.019e-01   1.025e-01   1.270  0.20398    
#> flii_2016       -2.036e-01  1.102e-01   1.107e-01   1.840  0.06584 .  
#> gas             -4.732e-05  3.320e-05   3.339e-05   1.417  0.15649    
#> pub_building    -7.564e-05  4.881e-05   4.910e-05   1.541  0.12340    
#> market          -2.470e-05  2.481e-05   2.495e-05   0.990  0.32222    
#> elevation       -2.345e-03  1.874e-03   1.883e-03   1.246  0.21292    
#> river1          -3.030e-04  4.465e-04   4.496e-04   0.674  0.50028    
#> tree_cov        -8.215e-03  9.554e-03   9.607e-03   0.855  0.39248    
#> aspect           9.763e-04  2.092e-03   2.106e-03   0.463  0.64304    
#> river2          -1.293e-05  1.167e-04   1.173e-04   0.110  0.91222    
#> urban           -2.145e-05  1.437e-04   1.446e-04   0.148  0.88206    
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
#> Start:  AIC=4207.77
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     river2 + road + gas + market + elevation + tree_cov + slope + 
#>     aspect + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - aspect           1   304.24 4205.8
#> - river2           1   304.24 4205.8
#> - elevation        1   304.36 4205.8
#> - gas              1   304.38 4205.9
#> - urban            1   304.51 4205.9
#> - river1           1   304.56 4206.0
#> - pub_building     1   304.77 4206.1
#> - flii_2016        1   305.19 4206.3
#> - market           1   305.28 4206.4
#> - tree_cov         1   305.38 4206.4
#> - population_2026  1   306.87 4207.3
#> <none>                 304.24 4207.8
#> - buildings        1   307.85 4207.9
#> - road             1   309.60 4209.0
#> - slope            1   311.46 4210.1
#> 
#> Step:  AIC=4205.77
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     river2 + road + gas + market + elevation + tree_cov + slope + 
#>     flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - river2           1   304.25 4203.8
#> - elevation        1   304.37 4203.8
#> - gas              1   304.39 4203.9
#> - urban            1   304.52 4203.9
#> - river1           1   304.57 4204.0
#> - pub_building     1   304.78 4204.1
#> - flii_2016        1   305.20 4204.3
#> - market           1   305.31 4204.4
#> - tree_cov         1   305.38 4204.5
#> - population_2026  1   306.87 4205.3
#> <none>                 304.24 4205.8
#> - buildings        1   307.98 4206.0
#> - road             1   309.63 4207.0
#> + aspect           1   304.24 4207.8
#> - slope            1   311.58 4208.2
#> 
#> Step:  AIC=4203.78
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     road + gas + market + elevation + tree_cov + slope + flii_2016 + 
#>     population_2026
#> 
#>                   Df Deviance    AIC
#> - gas              1   304.39 4201.9
#> - elevation        1   304.39 4201.9
#> - river1           1   304.57 4202.0
#> - urban            1   304.74 4202.1
#> - pub_building     1   304.99 4202.2
#> - flii_2016        1   305.23 4202.4
#> - market           1   305.33 4202.4
#> - tree_cov         1   305.67 4202.6
#> - population_2026  1   307.07 4203.5
#> <none>                 304.25 4203.8
#> - buildings        1   308.13 4204.1
#> - road             1   309.65 4205.0
#> + river2           1   304.24 4205.8
#> + aspect           1   304.24 4205.8
#> - slope            1   312.26 4206.6
#> 
#> Step:  AIC=4201.88
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     road + market + elevation + tree_cov + slope + flii_2016 + 
#>     population_2026
#> 
#>                   Df Deviance    AIC
#> - elevation        1   304.58 4200.0
#> - river1           1   304.65 4200.0
#> - urban            1   304.82 4200.1
#> - pub_building     1   305.42 4200.5
#> - flii_2016        1   305.55 4200.6
#> - market           1   305.62 4200.6
#> - tree_cov         1   305.69 4200.7
#> - population_2026  1   307.52 4201.8
#> <none>                 304.39 4201.9
#> - buildings        1   308.14 4202.1
#> - road             1   309.72 4203.1
#> + gas              1   304.25 4203.8
#> + aspect           1   304.38 4203.9
#> + river2           1   304.39 4203.9
#> - slope            1   312.57 4204.8
#> 
#> Step:  AIC=4200
#> deforested_area ~ buildings + urban + pub_building + river1 + 
#>     road + market + tree_cov + slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - urban            1   304.84 4198.2
#> - river1           1   304.91 4198.2
#> - pub_building     1   305.59 4198.6
#> - market           1   305.63 4198.6
#> - tree_cov         1   305.75 4198.7
#> - flii_2016        1   305.77 4198.7
#> - population_2026  1   307.55 4199.8
#> <none>                 304.58 4200.0
#> - buildings        1   308.32 4200.3
#> - road             1   310.08 4201.4
#> + elevation        1   304.39 4201.9
#> + gas              1   304.39 4201.9
#> + river2           1   304.49 4202.0
#> + aspect           1   304.58 4202.0
#> - slope            1   313.09 4203.2
#> 
#> Step:  AIC=4198.19
#> deforested_area ~ buildings + pub_building + river1 + road + 
#>     market + tree_cov + slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - river1           1   305.04 4196.3
#> - pub_building     1   305.73 4196.7
#> - market           1   305.75 4196.8
#> - flii_2016        1   306.43 4197.2
#> - tree_cov         1   306.61 4197.3
#> - population_2026  1   307.57 4197.9
#> <none>                 304.84 4198.2
#> - buildings        1   308.42 4198.4
#> - road             1   310.23 4199.5
#> + urban            1   304.58 4200.0
#> + gas              1   304.74 4200.1
#> + river2           1   304.81 4200.2
#> + aspect           1   304.82 4200.2
#> + elevation        1   304.82 4200.2
#> - slope            1   313.12 4201.3
#> 
#> Step:  AIC=4196.33
#> deforested_area ~ buildings + pub_building + road + market + 
#>     tree_cov + slope + flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - pub_building     1   305.87 4194.8
#> - market           1   305.88 4194.9
#> - tree_cov         1   306.74 4195.4
#> - flii_2016        1   306.75 4195.4
#> - population_2026  1   307.99 4196.2
#> <none>                 305.04 4196.3
#> - buildings        1   308.60 4196.5
#> - road             1   310.34 4197.6
#> + river1           1   304.84 4198.2
#> + urban            1   304.91 4198.2
#> + gas              1   304.97 4198.3
#> + elevation        1   304.99 4198.3
#> + aspect           1   305.03 4198.3
#> + river2           1   305.04 4198.3
#> - slope            1   313.75 4199.7
#> 
#> Step:  AIC=4194.9
#> deforested_area ~ buildings + road + market + tree_cov + slope + 
#>     flii_2016 + population_2026
#> 
#>                   Df Deviance    AIC
#> - market           1   306.54 4193.3
#> - flii_2016        1   306.94 4193.6
#> - tree_cov         1   307.60 4194.0
#> - buildings        1   308.61 4194.7
#> - population_2026  1   308.63 4194.7
#> <none>                 305.87 4194.9
#> - road             1   310.70 4196.0
#> + pub_building     1   305.04 4196.4
#> + gas              1   305.58 4196.7
#> + river1           1   305.73 4196.8
#> + urban            1   305.80 4196.9
#> + elevation        1   305.80 4196.9
#> + aspect           1   305.83 4196.9
#> + river2           1   305.85 4196.9
#> - slope            1   313.80 4198.0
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
#> + market           1   305.87 4194.9
#> + pub_building     1   305.88 4194.9
#> + river1           1   306.45 4195.3
#> + aspect           1   306.46 4195.3
#> + gas              1   306.47 4195.3
#> + river2           1   306.51 4195.3
#> + urban            1   306.51 4195.4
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
#> + market           1   307.60 4194.1
#> + elevation        1   307.61 4194.1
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
  m.lim = c(1, 2)
)

# subset(res, delta <= 2, recalc.weights=FALSE)
summary(MuMIn::model.avg(z4))
#> 
#> Call:
#> model.avg(object = z4)
#> 
#> Component model call: 
#> glm(formula = deforestation_present ~ <120 unique rhs>, family = 
#>      binomial(link = "logit"), data = logistic_table, na.action = na.fail)
#> 
#> Component models: 
#>       df  logLik   AICc delta weight
#> 3+6    3 -352.10 710.23  0.00   0.97
#> 3+15   3 -355.88 717.79  7.56   0.02
#> 3+8    3 -357.40 720.84 10.62   0.00
#> 3+12   3 -360.37 726.78 16.55   0.00
#> 1+3    3 -360.54 727.11 16.89   0.00
#> 3+10   3 -360.60 727.24 17.01   0.00
#> 3+13   3 -360.73 727.49 17.27   0.00
#> 3+14   3 -361.53 729.09 18.87   0.00
#> 3+5    3 -362.13 730.28 20.06   0.00
#> 2+3    3 -362.77 731.57 21.35   0.00
#> 3+4    3 -363.00 732.02 21.80   0.00
#> 10+12  3 -363.04 732.10 21.88   0.00
#> 3+7    3 -363.04 732.11 21.88   0.00
#> 3      2 -364.07 732.16 21.94   0.00
#> 10+13  3 -363.36 732.76 22.53   0.00
#> 3+9    3 -363.55 733.13 22.91   0.00
#> 12+15  3 -363.70 733.44 23.22   0.00
#> 13+15  3 -363.99 734.01 23.79   0.00
#> 3+11   3 -364.07 734.17 23.94   0.00
#> 1+15   3 -366.13 738.28 28.06   0.00
#> 10+15  3 -366.66 739.35 29.12   0.00
#> 7+15   3 -367.27 740.57 30.34   0.00
#> 8+15   3 -367.34 740.71 30.48   0.00
#> 2+15   3 -368.81 743.66 33.43   0.00
#> 4+15   3 -369.42 744.86 34.64   0.00
#> 9+15   3 -369.62 745.27 35.04   0.00
#> 15     2 -370.63 745.27 35.05   0.00
#> 14+15  3 -370.01 746.05 35.83   0.00
#> 5+15   3 -370.26 746.55 36.32   0.00
#> 4+12   3 -370.48 746.98 36.76   0.00
#> 11+15  3 -370.59 747.22 36.99   0.00
#> 6+15   3 -370.63 747.29 37.07   0.00
#> 1+12   3 -370.79 747.61 37.39   0.00
#> 4+13   3 -370.84 747.72 37.49   0.00
#> 1+13   3 -371.45 748.94 38.72   0.00
#> 4+10   3 -371.66 749.36 39.13   0.00
#> 8+12   3 -371.77 749.58 39.35   0.00
#> 8+13   3 -372.78 751.59 41.36   0.00
#> 12     2 -373.91 751.83 41.61   0.00
#> 2+12   3 -372.93 751.88 41.66   0.00
#> 1+10   3 -373.17 752.37 42.14   0.00
#> 12+13  3 -373.24 752.52 42.30   0.00
#> 9+12   3 -373.37 752.78 42.56   0.00
#> 7+12   3 -373.44 752.91 42.68   0.00
#> 11+12  3 -373.53 753.09 42.86   0.00
#> 6+12   3 -373.64 753.30 43.08   0.00
#> 13     2 -374.65 753.31 43.09   0.00
#> 5+12   3 -373.73 753.49 43.27   0.00
#> 2+13   3 -373.76 753.56 43.33   0.00
#> 12+14  3 -373.91 753.85 43.62   0.00
#> 11+13  3 -374.12 754.27 44.05   0.00
#> 4+7    3 -374.13 754.30 44.07   0.00
#> 9+13   3 -374.20 754.44 44.22   0.00
#> 7+13   3 -374.28 754.58 44.36   0.00
#> 5+13   3 -374.45 754.93 44.71   0.00
#> 6+13   3 -374.48 755.00 44.77   0.00
#> 9+10   3 -374.59 755.21 44.99   0.00
#> 10+11  3 -374.61 755.25 45.02   0.00
#> 13+14  3 -374.65 755.33 45.10   0.00
#> 4+8    3 -374.70 755.43 45.20   0.00
#> 2+10   3 -375.57 757.16 46.94   0.00
#> 1+4    3 -375.58 757.20 46.98   0.00
#> 10     2 -376.71 757.44 47.22   0.00
#> 2+4    3 -375.83 757.70 47.47   0.00
#> 5+10   3 -376.17 758.37 48.15   0.00
#> 7+10   3 -376.33 758.70 48.47   0.00
#> 6+10   3 -376.56 759.15 48.92   0.00
#> 8+10   3 -376.57 759.17 48.94   0.00
#> 10+14  3 -376.60 759.24 49.01   0.00
#> 4+6    3 -377.45 760.94 50.71   0.00
#> 4+9    3 -377.58 761.20 50.98   0.00
#> 4      2 -378.79 761.59 51.37   0.00
#> 4+11   3 -378.70 763.43 53.21   0.00
#> 4+14   3 -378.76 763.55 53.32   0.00
#> 4+5    3 -378.76 763.56 53.34   0.00
#> 1+11   3 -382.07 770.18 59.95   0.00
#> 8+11   3 -385.00 776.02 65.80   0.00
#> 9+11   3 -385.05 776.13 65.91   0.00
#> 11     2 -386.30 776.61 66.39   0.00
#> 2+11   3 -385.80 777.63 67.40   0.00
#> 7+11   3 -386.05 778.14 67.91   0.00
#> 5+11   3 -386.16 778.35 68.12   0.00
#> 6+11   3 -386.24 778.52 68.29   0.00
#> 11+14  3 -386.28 778.59 68.36   0.00
#> 1+6    3 -388.27 782.57 72.34   0.00
#> 1      2 -389.61 783.24 73.02   0.00
#> 1+9    3 -388.64 783.31 73.08   0.00
#> 1+5    3 -388.64 783.32 73.10   0.00
#> 1+7    3 -389.29 784.62 74.39   0.00
#> 1+8    3 -389.41 784.84 74.62   0.00
#> 1+14   3 -389.45 784.93 74.70   0.00
#> 1+2    3 -389.53 785.09 74.86   0.00
#> 6+9    3 -390.22 786.46 76.24   0.00
#> 6      2 -391.35 786.72 76.49   0.00
#> 9      2 -391.65 787.31 77.08   0.00
#> 6+14   3 -390.65 787.33 77.10   0.00
#> 5+6    3 -390.85 787.73 77.51   0.00
#> 5+9    3 -390.98 787.99 77.77   0.00
#> 5      2 -392.10 788.22 77.99   0.00
#> 2+6    3 -391.20 788.43 78.20   0.00
#> 6+8    3 -391.22 788.47 78.24   0.00
#> 6+7    3 -391.34 788.72 78.49   0.00
#> 7+9    3 -391.41 788.85 78.63   0.00
#> 7      2 -392.45 788.92 78.69   0.00
#> 14     2 -392.56 789.14 78.92   0.00
#> 9+14   3 -391.56 789.15 78.92   0.00
#> 8+9    3 -391.59 789.21 78.98   0.00
#> 8      2 -392.62 789.26 79.03   0.00
#> 2+9    3 -391.63 789.29 79.06   0.00
#> 2      2 -392.65 789.32 79.10   0.00
#> 5+7    3 -392.00 790.03 79.81   0.00
#> 5+14   3 -392.04 790.12 79.89   0.00
#> 2+5    3 -392.10 790.23 80.00   0.00
#> 5+8    3 -392.10 790.23 80.01   0.00
#> 2+7    3 -392.26 790.55 80.32   0.00
#> 7+14   3 -392.40 790.84 80.61   0.00
#> 7+8    3 -392.44 790.92 80.69   0.00
#> 8+14   3 -392.51 791.05 80.83   0.00
#> 2+14   3 -392.53 791.10 80.87   0.00
#> 2+8    3 -392.60 791.23 81.00   0.00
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
#> (Intercept)      2.336e+00  4.950e-01   4.957e-01   4.712  2.4e-06 ***
#> elevation       -8.362e-03  1.326e-03   1.327e-03   6.299  < 2e-16 ***
#> market           9.255e-05  2.557e-05   2.559e-05   3.616 0.000299 ***
#> urban           -8.886e-06  6.092e-05   6.093e-05   0.146 0.884045    
#> pub_building     7.530e-07  1.124e-05   1.124e-05   0.067 0.946572    
#> roughness       -4.301e-06  2.778e-04   2.779e-04   0.015 0.987652    
#> aspect          -1.004e-06  7.416e-05   7.418e-05   0.014 0.989202    
#> river2          -5.952e-08  4.275e-06   4.276e-06   0.014 0.988894    
#> slope           -2.061e-05  1.599e-03   1.599e-03   0.013 0.989719    
#> tree_cov        -1.289e-06  1.597e-04   1.597e-04   0.008 0.993559    
#> gas             -2.084e-09  3.569e-07   3.571e-07   0.006 0.995344    
#> buildings       -1.763e-07  4.576e-05   4.579e-05   0.004 0.996927    
#> flii_2016       -2.138e-06  6.090e-04   6.093e-04   0.004 0.997200    
#> population_2026 -1.701e-06  5.069e-04   5.072e-04   0.003 0.997324    
#> river1          -3.694e-09  1.618e-06   1.619e-06   0.002 0.998180    
#> road             8.585e-11  3.795e-07   3.802e-07   0.000 0.999820    
#>  
#> (conditional average) 
#>                   Estimate Std. Error Adjusted SE z value Pr(>|z|)    
#> (Intercept)      2.336e+00  4.950e-01   4.957e-01   4.712 2.40e-06 ***
#> elevation       -8.362e-03  1.325e-03   1.326e-03   6.305  < 2e-16 ***
#> market           9.523e-05  2.045e-05   2.048e-05   4.649 3.30e-06 ***
#> urban           -4.006e-04  1.020e-04   1.022e-04   3.920 8.87e-05 ***
#> pub_building     1.565e-04  4.320e-05   4.327e-05   3.616 0.000299 ***
#> roughness       -1.575e-02  5.896e-03   5.905e-03   2.666 0.007666 ** 
#> aspect          -4.784e-03  1.825e-03   1.828e-03   2.617 0.008871 ** 
#> river2          -2.628e-04  1.080e-04   1.081e-04   2.430 0.015092 *  
#> slope           -1.074e-01  4.235e-02   4.241e-02   2.532 0.011335 *  
#> tree_cov        -1.657e-02  7.288e-03   7.300e-03   2.269 0.023243 *  
#> gas             -4.864e-05  2.467e-05   2.471e-05   1.968 0.049037 *  
#> buildings       -7.814e-03  5.634e-03   5.643e-03   1.385 0.166124    
#> flii_2016       -1.188e-01  8.058e-02   8.071e-02   1.472 0.141013    
#> population_2026 -9.735e-02  7.232e-02   7.244e-02   1.344 0.178977    
#> river1          -3.574e-04  3.544e-04   3.550e-04   1.007 0.314071    
#> road             1.396e-05  1.524e-04   1.526e-04   0.091 0.927149    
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
| (Intercept)  |         10.51         | 4.18 – 28.23 | **\<0.001** |
|  elevation   |         0.99          | 0.99 – 0.99  | **\<0.001** |
|    market    |         1.00          | 1.00 – 1.00  | **\<0.001** |
| Observations |          745          |              |             |
|   R² Tjur    |         0.093         |              |             |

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
    #>  date     2026-12-20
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
  url = {https://dlizcano.github.io/cameratrap/posts/2026-12-07-regression1/},
  langid = {en}
}
```

For attribution, please cite this work as:

Lizcano, Diego. 2026. “Finding the Best Predictors.” December 6. <https://dlizcano.github.io/cameratrap/posts/2026-12-07-regression1/>.
