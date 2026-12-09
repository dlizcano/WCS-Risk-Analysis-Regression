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
library(brms)            # Bayesian modeling through Stan
library(emmeans)         # Calculate marginal effects in fancy ways
library(tidybayes)       # Manipulate Stan objects in a tidy way
library(broom)           # Convert model objects to data frames
library(broom.mixed)     # Convert brms model objects to data frames
library(scales)          # For formatting numbers with commas, percents, and dollars
library(patchwork)       # For combining plots
library(ggh4x)           # For nested facets in ggplot
library(ggtext)          # Use markdown and HTML in ggplot text
library(MetBrewer)       # Use pretty artistic colors
# library(gapminder)       # Country-year panel data from the Gapminder project
# library(palmerpenguins)  # Penguin data!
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
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(family = "Jost", face = "bold"),
          axis.title = element_text(family = "Jost Medium"),
          strip.text = element_text(family = "Jost", face = "bold",
                                    size = rel(1), hjust = 0),
          strip.background = element_rect(fill = "grey80", color = NA))
}

# Use the cmdstanr backend for Stan because it's faster and more modern than the
# default rstan You need to install the cmdstanr package first
# (https://mc-stan.org/cmdstanr/) and then run cmdstanr::install_cmdstan() to
# install cmdstan on your computer.
options(mc.cores = 6,
        brms.backend = "cmdstanr")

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
    deforestation_percent = poly1_final.percent_overlap,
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

print(correlated_pairs[order(-abs(correlated_pairs$r)), ])
#>                    var1            var2          r
#> 1 deforestation_percent deforested_area  1.0000000
#> 5             roughness           slope  0.9958900
#> 2                market              ID -0.9305895
#> 4             flii_2022        tree_cov  0.7419183
#> 3             flii_2022            road  0.7060146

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

Lets remove roughness and flii_2022

## Distribution of deforestation by mining on 100 ha hexagons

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
  geom_histogram(aes(fill = is_zero), binwidth = 5000, 
                 boundary = 0, color = "white") +
  geom_vline(xintercept = 0) + 
  scale_x_continuous(labels = (scale_cut = cut_short_scale())) +
  scale_fill_manual(values = c(clrs[4], clrs[1]), 
                    guide = guide_legend(reverse = TRUE)) +
  labs(x = "Deforestation area", y = "Count", fill = "Is zero?",
       subtitle = "Exponentially shaped, with a bunch of zeros") +
  theme_nice() +
  theme(legend.position = "bottom")

plot_dist_unlogged
```

[![](index_files/figure-html/unnamed-chunk-2-1.png)](index_files/figure-html/unnamed-chunk-2-1.png)

Code

``` downlit


plot_dist_logged <- regre_table |> 
  mutate(log_Deforest = ifelse(is_zero, -0.1, log_Deforest)) |> 
  ggplot(aes(x = log_Deforest)) +
  geom_histogram(aes(fill = is_zero), binwidth = 0.5, 
                 boundary = 0, color = "white") +
  geom_vline(xintercept = 0) +
  scale_x_continuous(labels = label_math(e^.x)) +
  scale_fill_manual(values = c(clrs[4], clrs[1]), 
                    guide = guide_legend(reverse = TRUE)) +
  labs(x = "Deforestation area", y = "Count", fill = "Is zero?",
       subtitle = "Normally shaped, with a bunch of zeros;\nit's hard to interpret intuitively though") +
  theme_nice() +
  theme(legend.position = "bottom")


plot_dist_logged
```

[![](index_files/figure-html/unnamed-chunk-2-2.png)](index_files/figure-html/unnamed-chunk-2-2.png)

## Which model predicts Deforestation area the best?

Information-theoretic approaches provide methods for model selection and (multi)model inference that differ quite a bit from more traditional methods based on null hypothesis testing (e.g., Anderson, 2008; Burnham & Anderson, 2002). These methods can also be used in the meta-analytic context when model fitting is based on likelihood methods.

We will now examine the fit and plausibility of various models, focusing on models that contain none, one, and up to nine of these possible predictors covariates.

With level = 1, we stick to models with main effects only. This implies that there are $2^9$ = 512 possible models in the candidate set to consider. Since we want to keep the results for all these models (the default is to only keep up to 100 model fits), We set confsetsize=512.

With crit=“AICc”, we select the Akaike Information Criterion corrected by small sample size, in this case: the AICc that we would like to compute for each model and that should be used for model selection and multimodel inference.

Code

``` downlit

dat_table <- regre_table |> dplyr::select (deforested_area, urban, river1, road, gas, market, elevation, tree_cov, slope, population_2026) # |> scale() |> as.data.frame()

full <- lm(deforested_area~., data=dat_table)

# Now we can fit all 512 models and examine those models whose AICc value is no more than 2 units away from that of the best model with:

options(na.action = "na.fail")

res <- MuMIn::dredge(full, 
              rank = "AICc", 
              beta="none", # are standardized?
              # extra = c("R^2"),
              m.lim = c(1, 2))

# subset(res, delta <= 2, recalc.weights=FALSE)
summary(MuMIn::model.avg(res))
#> 
#> Call:
#> model.avg(object = res)
#> 
#> Component model call: 
#> lm(formula = deforested_area ~ <45 unique rhs>, data = dat_table)
#> 
#> Component models: 
#>    df   logLik     AICc  delta weight
#> 48  4 -9287.52 18583.09   0.00      1
#> 68  4 -9308.38 18624.82  41.73      0
#> 89  4 -9314.09 18636.23  53.14      0
#> 58  4 -9317.51 18643.08  59.99      0
#> 8   3 -9318.87 18643.78  60.69      0
#> 28  4 -9318.22 18644.49  61.40      0
#> 38  4 -9318.39 18644.83  61.74      0
#> 18  4 -9318.68 18645.41  62.31      0
#> 78  4 -9318.87 18645.80  62.71      0
#> 12  4 -9366.42 18740.90 157.81      0
#> 19  4 -9367.17 18742.39 159.30      0
#> 17  4 -9367.28 18742.61 159.52      0
#> 79  4 -9367.29 18742.63 159.54      0
#> 27  4 -9368.58 18745.22 162.13      0
#> 13  4 -9369.32 18746.69 163.59      0
#> 15  4 -9369.33 18746.71 163.62      0
#> 1   3 -9370.41 18746.86 163.76      0
#> 7   3 -9370.48 18746.99 163.90      0
#> 57  4 -9369.71 18747.47 164.38      0
#> 14  4 -9370.10 18748.26 165.17      0
#> 47  4 -9370.26 18748.56 165.47      0
#> 16  4 -9370.38 18748.82 165.72      0
#> 37  4 -9370.46 18748.98 165.89      0
#> 67  4 -9370.47 18749.00 165.90      0
#> 59  4 -9370.67 18749.40 166.31      0
#> 9   3 -9371.90 18749.82 166.73      0
#> 49  4 -9370.93 18749.91 166.82      0
#> 29  4 -9371.29 18750.64 167.55      0
#> 39  4 -9371.52 18751.08 167.99      0
#> 69  4 -9371.78 18751.62 168.52      0
#> 23  4 -9376.11 18760.28 177.19      0
#> 25  4 -9376.34 18760.73 177.64      0
#> 26  4 -9376.44 18760.94 177.85      0
#> 2   3 -9377.80 18761.63 178.54      0
#> 56  4 -9376.98 18762.02 178.93      0
#> 35  4 -9377.18 18762.42 179.33      0
#> 6   3 -9378.40 18762.83 179.74      0
#> 3   3 -9378.57 18763.17 180.08      0
#> 36  4 -9377.67 18763.39 180.30      0
#> 24  4 -9377.80 18763.65 180.56      0
#> 5   3 -9379.07 18764.17 181.07      0
#> 46  4 -9378.37 18764.78 181.69      0
#> 34  4 -9378.55 18765.15 182.06      0
#> 45  4 -9378.96 18765.97 182.87      0
#> 4   3 -9380.21 18766.46 183.37      0
#> 
#> Term codes: 
#>       elevation             gas          market population_2026          river1 
#>               1               2               3               4               5 
#>            road           slope        tree_cov           urban 
#>               6               7               8               9 
#> 
#> Model-averaged coefficients:  
#> (full average) 
#>                   Estimate Std. Error Adjusted SE z value Pr(>|z|)    
#> (Intercept)      2.471e+05  1.593e+04   1.595e+04  15.489   <2e-16 ***
#> population_2026 -1.558e+04  1.930e+03   1.933e+03   8.059   <2e-16 ***
#> tree_cov        -3.152e+03  2.177e+02   2.181e+02  14.456   <2e-16 ***
#> road             1.360e-08  4.719e-04   4.719e-04   0.000        1    
#> urban            2.405e-11  1.486e-05   1.486e-05   0.000        1    
#> river1          -1.323e-12  5.041e-06   5.043e-06   0.000        1    
#> gas              3.725e-14  2.297e-07   2.299e-07   0.000        1    
#> market           1.302e-14  9.383e-08   9.391e-08   0.000        1    
#> elevation       -2.887e-13  3.160e-06   3.164e-06   0.000        1    
#> slope            5.607e-13  1.179e-04   1.181e-04   0.000        1    
#>  
#> (conditional average) 
#>                   Estimate Std. Error Adjusted SE z value Pr(>|z|)    
#> (Intercept)      2.471e+05  1.593e+04   1.595e+04  15.489  < 2e-16 ***
#> population_2026 -1.558e+04  1.930e+03   1.933e+03   8.059  < 2e-16 ***
#> tree_cov        -3.152e+03  2.177e+02   2.181e+02  14.456  < 2e-16 ***
#> road             1.564e+01  3.397e+00   3.403e+00   4.596  4.3e-06 ***
#> urban            8.315e+00  2.684e+00   2.689e+00   3.093  0.00198 ** 
#> river1          -1.404e+01  8.514e+00   8.528e+00   1.646  0.09970 .  
#> gas              8.023e-01  7.024e-01   7.035e-01   1.140  0.25410    
#> market           3.323e-01  3.380e-01   3.385e-01   0.982  0.32621    
#> elevation       -9.810e+00  1.559e+01   1.562e+01   0.628  0.52991    
#> slope            2.323e+01  7.583e+02   7.595e+02   0.031  0.97560    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

plot(res)
```

[![](index_files/figure-html/unnamed-chunk-3-1.png)](index_files/figure-html/unnamed-chunk-3-1.png)

The graph shows the number of times the covariable was selected in each of the 512 models

## Now we refit best linear model

Code

``` downlit

# 8. Refit best linear model
bestmodel <- MuMIn::get.models(res, 1)[[1]]
z <- lm(bestmodel, data = dat_table)
sjPlot::tab_model(summary(z))
```

|                  |                 |                       |             |
|:----------------:|:---------------:|:---------------------:|:-----------:|
|                  | deforested_area |                       |             |
|    Predictors    |    Estimates    |          CI           |      p      |
|   (Intercept)    |    247091.54    | 215824.79 – 278358.28 | **\<0.001** |
| population 2026  |    -15578.59    | -19367.26 – -11789.93 | **\<0.001** |
|     tree cov     |    -3152.31     |  -3579.72 – -2724.91  | **\<0.001** |
|   Observations   |       745       |                       |             |
| R² / R² adjusted |  0.221 / 0.218  |                       |             |

### Checking best models assumptions

Code

``` downlit
library(see)
library(performance)
result2 <- check_normality(z)

plot(result2, type = "density")
```

[![](index_files/figure-html/unnamed-chunk-5-1.png)](index_files/figure-html/unnamed-chunk-5-1.png)

Code

``` downlit
result2
#> Warning: Non-normality of residuals detected (p < .001).

plot(result2, type = "qq")
```

[![](index_files/figure-html/unnamed-chunk-5-2.png)](index_files/figure-html/unnamed-chunk-5-2.png)

Code

``` downlit
plot(result2, type = "pp")
```

[![](index_files/figure-html/unnamed-chunk-5-3.png)](index_files/figure-html/unnamed-chunk-5-3.png)

Code

``` downlit


result3 <- check_heteroscedasticity(z)
plot(result3)
```

[![](index_files/figure-html/unnamed-chunk-5-4.png)](index_files/figure-html/unnamed-chunk-5-4.png)

Code

``` downlit




out <- check_model(z)
plot(out, type = "discrete_both")
```

[![](index_files/figure-html/unnamed-chunk-5-5.png)](index_files/figure-html/unnamed-chunk-5-5.png)

Do not meet normality and the posterior predictive check is not that good. But is normality is that important…?

### Lets see the trends

Code

``` downlit

visreg ::visreg(z, xvar = c("population_2026", "tree_cov"  ))
```

[![](index_files/figure-html/unnamed-chunk-6-1.png)](index_files/figure-html/unnamed-chunk-6-1.png)

[![](index_files/figure-html/unnamed-chunk-6-2.png)](index_files/figure-html/unnamed-chunk-6-2.png)

## A GLM global model with best performing covariates

Code

``` downlit
library(modelsummary)
library(ggplot2)

mod <- glm(deforested_area ~ 
            scale(population_2026) + 
            scale(tree_cov) + 
            scale(urban) + 
            scale(road) +
            scale(river1) ,
          data = dat_table)

# Plot sorted coefficients (omitting the intercept)
modelplot(mod, coef_omit = "Intercept") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red")
```

[![](index_files/figure-html/unnamed-chunk-7-1.png)](index_files/figure-html/unnamed-chunk-7-1.png)

## Adding interactions

Code

``` downlit
# put in a table
dat2 <- regre_table |> dplyr::select(tree_cov, 
                                     urban, 
                                     road, 
                                     river1, 
                                     deforested_area, 
                                     population_2026)

# 12. Include all two-way interactions
z <- lm(deforested_area ~ (.)^2, data = dat2)
z2 <- MASS::stepAIC(z, upper = ~., lower = ~1, direction = "both")
#> Start:  AIC=16394.06
#> deforested_area ~ (tree_cov + urban + road + river1 + population_2026)^2
#> 
#>                            Df  Sum of Sq        RSS   AIC
#> - urban:population_2026     1 7.8179e+06 2.5725e+12 16392
#> - tree_cov:population_2026  1 2.0054e+08 2.5726e+12 16392
#> - road:river1               1 3.3485e+09 2.5758e+12 16393
#> - road:population_2026      1 3.9133e+09 2.5764e+12 16393
#> <none>                                   2.5724e+12 16394
#> - tree_cov:urban            1 1.9966e+10 2.5924e+12 16398
#> - urban:river1              1 2.0555e+10 2.5930e+12 16398
#> - urban:road                1 2.2593e+10 2.5950e+12 16399
#> - tree_cov:road             1 3.5857e+10 2.6083e+12 16402
#> - river1:population_2026    1 4.5042e+10 2.6175e+12 16405
#> - tree_cov:river1           1 1.3080e+11 2.7033e+12 16429
#> 
#> Step:  AIC=16392.06
#> deforested_area ~ tree_cov + urban + road + river1 + population_2026 + 
#>     tree_cov:urban + tree_cov:road + tree_cov:river1 + tree_cov:population_2026 + 
#>     urban:road + urban:river1 + road:river1 + road:population_2026 + 
#>     river1:population_2026
#> 
#>                            Df  Sum of Sq        RSS   AIC
#> - tree_cov:population_2026  1 3.7421e+08 2.5728e+12 16390
#> - road:river1               1 3.3407e+09 2.5758e+12 16391
#> - road:population_2026      1 4.5181e+09 2.5770e+12 16391
#> <none>                                   2.5725e+12 16392
#> + urban:population_2026     1 7.8179e+06 2.5724e+12 16394
#> - urban:river1              1 2.0705e+10 2.5932e+12 16396
#> - tree_cov:urban            1 2.2667e+10 2.5951e+12 16397
#> - urban:road                1 2.3453e+10 2.5959e+12 16397
#> - tree_cov:road             1 3.8810e+10 2.6113e+12 16401
#> - river1:population_2026    1 4.5164e+10 2.6176e+12 16403
#> - tree_cov:river1           1 1.3079e+11 2.7033e+12 16427
#> 
#> Step:  AIC=16390.17
#> deforested_area ~ tree_cov + urban + road + river1 + population_2026 + 
#>     tree_cov:urban + tree_cov:road + tree_cov:river1 + urban:road + 
#>     urban:river1 + road:river1 + road:population_2026 + river1:population_2026
#> 
#>                            Df  Sum of Sq        RSS   AIC
#> - road:river1               1 3.2204e+09 2.5761e+12 16389
#> - road:population_2026      1 5.2684e+09 2.5781e+12 16390
#> <none>                                   2.5728e+12 16390
#> + tree_cov:population_2026  1 3.7421e+08 2.5725e+12 16392
#> + urban:population_2026     1 1.8149e+08 2.5726e+12 16392
#> - urban:river1              1 2.0798e+10 2.5936e+12 16394
#> - tree_cov:urban            1 2.9032e+10 2.6019e+12 16397
#> - urban:road                1 3.0611e+10 2.6034e+12 16397
#> - tree_cov:road             1 3.8666e+10 2.6115e+12 16399
#> - river1:population_2026    1 4.6676e+10 2.6195e+12 16402
#> - tree_cov:river1           1 1.3135e+11 2.7042e+12 16425
#> 
#> Step:  AIC=16389.1
#> deforested_area ~ tree_cov + urban + road + river1 + population_2026 + 
#>     tree_cov:urban + tree_cov:road + tree_cov:river1 + urban:road + 
#>     urban:river1 + road:population_2026 + river1:population_2026
#> 
#>                            Df  Sum of Sq        RSS   AIC
#> - road:population_2026      1 5.8660e+09 2.5819e+12 16389
#> <none>                                   2.5761e+12 16389
#> + road:river1               1 3.2204e+09 2.5728e+12 16390
#> + tree_cov:population_2026  1 2.5396e+08 2.5758e+12 16391
#> + urban:population_2026     1 8.9032e+07 2.5760e+12 16391
#> - tree_cov:urban            1 2.7834e+10 2.6039e+12 16395
#> - urban:river1              1 2.8152e+10 2.6042e+12 16395
#> - urban:road                1 2.8956e+10 2.6050e+12 16395
#> - tree_cov:road             1 3.5884e+10 2.6119e+12 16397
#> - river1:population_2026    1 5.2992e+10 2.6290e+12 16402
#> - tree_cov:river1           1 1.2867e+11 2.7047e+12 16423
#> 
#> Step:  AIC=16388.8
#> deforested_area ~ tree_cov + urban + road + river1 + population_2026 + 
#>     tree_cov:urban + tree_cov:road + tree_cov:river1 + urban:road + 
#>     urban:river1 + river1:population_2026
#> 
#>                            Df  Sum of Sq        RSS   AIC
#> <none>                                   2.5819e+12 16389
#> + road:population_2026      1 5.8660e+09 2.5761e+12 16389
#> + road:river1               1 3.8181e+09 2.5781e+12 16390
#> + urban:population_2026     1 2.2519e+09 2.5797e+12 16390
#> + tree_cov:population_2026  1 1.5140e+09 2.5804e+12 16390
#> - tree_cov:urban            1 2.6668e+10 2.6086e+12 16395
#> - urban:river1              1 2.8304e+10 2.6102e+12 16395
#> - urban:road                1 3.2540e+10 2.6145e+12 16396
#> - tree_cov:road             1 4.4369e+10 2.6263e+12 16400
#> - river1:population_2026    1 5.0079e+10 2.6320e+12 16401
#> - tree_cov:river1           1 1.2591e+11 2.7078e+12 16422

sjPlot::tab_model(summary(z2))
```

|                          |                 |                       |             |
|:------------------------:|:---------------:|:---------------------:|:-----------:|
|                          | deforested_area |                       |             |
|        Predictors        |    Estimates    |          CI           |      p      |
|       (Intercept)        |    418447.95    | 343550.18 – 493345.72 | **\<0.001** |
|         tree cov         |    -6365.89     |  -7505.86 – -5225.93  | **\<0.001** |
|          urban           |     -28.84      |     -65.14 – 7.46     |    0.119    |
|           road           |     174.66      |    104.55 – 244.76    | **\<0.001** |
|          river1          |     -433.66     |   -578.45 – -288.88   | **\<0.001** |
|     population 2026      |    -27801.70    | -36750.86 – -18852.54 | **\<0.001** |
|     tree cov × urban     |      0.72       |      0.21 – 1.23      |  **0.006**  |
|     tree cov × road      |      -1.83      |     -2.84 – -0.82     | **\<0.001** |
|    tree cov × river1     |      6.47       |      4.35 – 8.60      | **\<0.001** |
|       urban × road       |      -0.01      |     -0.01 – -0.00     |  **0.002**  |
|      urban × river1      |      -0.03      |     -0.04 – -0.01     |  **0.005**  |
| river1 × population 2026 |      37.55      |     18.00 – 57.10     | **\<0.001** |
|       Observations       |       745       |                       |             |
|     R² / R² adjusted     |  0.315 / 0.304  |                       |             |

Too complex!

### Lets try stepwise model selection by AIC

Let’s try analyzing the data using stepAIC() from the MASS package instead. Despite its name the method is not carrying out stepwise multiple regression. Rather, it is using a stepwise search strategy (hopefully) to find the “best” model (the model minimizing the AIC score) given certain restrictions.

Code

``` downlit
z1 <- MASS::stepAIC(full, direction = "both")
#> Start:  AIC=16450.14
#> deforested_area ~ urban + river1 + road + gas + market + elevation + 
#>     tree_cov + slope + population_2026
#> 
#>                   Df  Sum of Sq        RSS   AIC
#> - gas              1 3.7770e+07 2.8186e+12 16448
#> - slope            1 2.8998e+08 2.8189e+12 16448
#> - market           1 1.3606e+09 2.8200e+12 16449
#> - river1           1 5.8858e+09 2.8245e+12 16450
#> - urban            1 6.0053e+09 2.8246e+12 16450
#> <none>                          2.8186e+12 16450
#> - elevation        1 1.4208e+10 2.8328e+12 16452
#> - road             1 7.0963e+10 2.8896e+12 16467
#> - population_2026  1 2.2887e+11 3.0475e+12 16506
#> - tree_cov         1 7.2832e+11 3.5469e+12 16619
#> 
#> Step:  AIC=16448.15
#> deforested_area ~ urban + river1 + road + market + elevation + 
#>     tree_cov + slope + population_2026
#> 
#>                   Df  Sum of Sq        RSS   AIC
#> - slope            1 2.9510e+08 2.8189e+12 16446
#> - market           1 1.4472e+09 2.8201e+12 16447
#> - river1           1 5.8561e+09 2.8245e+12 16448
#> - urban            1 6.0858e+09 2.8247e+12 16448
#> <none>                          2.8186e+12 16448
#> + gas              1 3.7770e+07 2.8186e+12 16450
#> - elevation        1 1.5255e+10 2.8339e+12 16450
#> - road             1 7.0954e+10 2.8896e+12 16465
#> - population_2026  1 2.2887e+11 3.0475e+12 16504
#> - tree_cov         1 7.5692e+11 3.5756e+12 16623
#> 
#> Step:  AIC=16446.22
#> deforested_area ~ urban + river1 + road + market + elevation + 
#>     tree_cov + population_2026
#> 
#>                   Df  Sum of Sq        RSS   AIC
#> - market           1 1.5597e+09 2.8205e+12 16445
#> - urban            1 5.9025e+09 2.8248e+12 16446
#> - river1           1 6.1939e+09 2.8251e+12 16446
#> <none>                          2.8189e+12 16446
#> + slope            1 2.9510e+08 2.8186e+12 16448
#> + gas              1 4.2897e+07 2.8189e+12 16448
#> - elevation        1 1.7310e+10 2.8362e+12 16449
#> - road             1 7.1257e+10 2.8902e+12 16463
#> - population_2026  1 2.3094e+11 3.0499e+12 16503
#> - tree_cov         1 7.8090e+11 3.5998e+12 16626
#> 
#> Step:  AIC=16444.64
#> deforested_area ~ urban + river1 + road + elevation + tree_cov + 
#>     population_2026
#> 
#>                   Df  Sum of Sq        RSS   AIC
#> - river1           1 5.7744e+09 2.8263e+12 16444
#> - urban            1 6.5654e+09 2.8270e+12 16444
#> <none>                          2.8205e+12 16445
#> + market           1 1.5597e+09 2.8189e+12 16446
#> + slope            1 4.0754e+08 2.8201e+12 16447
#> + gas              1 1.3998e+08 2.8203e+12 16447
#> - elevation        1 3.8223e+10 2.8587e+12 16453
#> - road             1 6.9864e+10 2.8903e+12 16461
#> - population_2026  1 2.3771e+11 3.0582e+12 16503
#> - tree_cov         1 7.8228e+11 3.6028e+12 16625
#> 
#> Step:  AIC=16444.16
#> deforested_area ~ urban + road + elevation + tree_cov + population_2026
#> 
#>                   Df  Sum of Sq        RSS   AIC
#> - urban            1 6.2456e+09 2.8325e+12 16444
#> <none>                          2.8263e+12 16444
#> + river1           1 5.7744e+09 2.8205e+12 16445
#> + market           1 1.1403e+09 2.8251e+12 16446
#> + slope            1 7.5364e+08 2.8255e+12 16446
#> + gas              1 6.3345e+07 2.8262e+12 16446
#> - elevation        1 3.9944e+10 2.8662e+12 16453
#> - road             1 7.3634e+10 2.8999e+12 16461
#> - population_2026  1 2.3897e+11 3.0652e+12 16503
#> - tree_cov         1 7.8535e+11 3.6116e+12 16625
#> 
#> Step:  AIC=16443.8
#> deforested_area ~ road + elevation + tree_cov + population_2026
#> 
#>                   Df  Sum of Sq        RSS   AIC
#> <none>                          2.8325e+12 16444
#> + urban            1 6.2456e+09 2.8263e+12 16444
#> + river1           1 5.4546e+09 2.8270e+12 16444
#> + market           1 1.7125e+09 2.8308e+12 16445
#> + slope            1 4.4267e+08 2.8321e+12 16446
#> + gas              1 6.9685e+07 2.8324e+12 16446
#> - elevation        1 3.6804e+10 2.8693e+12 16451
#> - road             1 9.8138e+10 2.9306e+12 16467
#> - population_2026  1 2.4616e+11 3.0787e+12 16504
#> - tree_cov         1 8.3358e+11 3.6661e+12 16634
sjPlot::tab_model(summary(z1))
```

|                  |                 |                       |             |
|:----------------:|:---------------:|:---------------------:|:-----------:|
|                  | deforested_area |                       |             |
|    Predictors    |    Estimates    |          CI           |      p      |
|   (Intercept)    |    283548.01    | 249105.30 – 317990.72 | **\<0.001** |
|       road       |      17.79      |     10.89 – 24.69     | **\<0.001** |
|    elevation     |     -49.32      |    -80.55 – -18.09    |  **0.002**  |
|     tree cov     |    -3483.07     |  -3946.42 – -3019.71  | **\<0.001** |
| population 2026  |    -15282.90    | -19024.22 – -11541.59 | **\<0.001** |
|   Observations   |       745       |                       |             |
| R² / R² adjusted |  0.248 / 0.244  |                       |             |

Code

``` downlit


out2 <- check_model(z1)
plot(out2, type = "discrete_both")
```

[![](index_files/figure-html/unnamed-chunk-9-1.png)](index_files/figure-html/unnamed-chunk-9-1.png)

### Model trends

Code

``` downlit

visreg::visreg(z1, xvar = c("road", "elevation", "tree_cov", "population_2026"))
```

[![](index_files/figure-html/unnamed-chunk-10-1.png)](index_files/figure-html/unnamed-chunk-10-1.png)

[![](index_files/figure-html/unnamed-chunk-10-2.png)](index_files/figure-html/unnamed-chunk-10-2.png)

[![](index_files/figure-html/unnamed-chunk-10-3.png)](index_files/figure-html/unnamed-chunk-10-3.png)

[![](index_files/figure-html/unnamed-chunk-10-4.png)](index_files/figure-html/unnamed-chunk-10-4.png)

## Which model is be the best?

#### Lets compare the models by performance

Using several “indicators”

Code

``` downlit
lm1 <- lm(deforested_area ~ tree_cov + population_2026, data = dat_table )

lm2 <- lm(deforested_area ~ road + elevation + tree_cov + 
    population_2026, data = dat_table)

lm3 <- lm(deforested_area ~ tree_cov + urban + road + river1 + 
    tree_cov:road + tree_cov:river1 + urban:road + urban:river1 + 
    road:river1, data = dat2)

result <- compare_performance(lm1, lm2, lm3)

DT::datatable(result)
```

Code

``` downlit

plot(result)
```

[![](index_files/figure-html/unnamed-chunk-11-2.png)](index_files/figure-html/unnamed-chunk-11-2.png)

## Model selection

## Regular OLS model on an unlogged outcome

## Hurdle regression model

A hurdle regression model is a two-part statistical model used when the data has lots of zeros, modeling whether a non-zero outcome happens in one step and how large that outcome is in a second step.

How the Two Parts Work:

- Hurdle (zero vs. positive) part: A binary model—usually logistic regression—predicts the probability of clearing the “hurdle” (getting a positive count rather than zero). A positive coefficient here means a higher chance of a non-zero outcome (fewer zeros).

- Count (positive) part: A zero-truncated count model—typically truncated Poisson or truncated negative binomial—models the size of the outcome only for observations that crossed the hurdle (count \> 0).

### Intercept-only hurdle model

Code

``` downlit

model_gdp_hurdle <- brm(
  bf(deforested_area  ~ road,
     hu ~ 1),
  data = dat2,
  family = hurdle_lognormal(),
  chains = CHAINS, iter = ITER, warmup = WARMUP, seed = BAYES_SEED,
  silent = 2
)

tidy(model_gdp_hurdle)
#> # A tibble: 4 × 8
#>   effect   component group    term         estimate std.error conf.low conf.high
#>   <chr>    <chr>     <chr>    <chr>           <dbl>     <dbl>    <dbl>     <dbl>
#> 1 fixed    cond      <NA>     (Intercept)   1.05e+1  0.219     1.01e+1 10.9     
#> 2 fixed    cond      <NA>     hu_(Interce…  1.22e+0  0.0874    1.05e+0  1.39    
#> 3 fixed    cond      <NA>     road         -9.96e-5  0.000235 -5.67e-4  0.000361
#> 4 ran_pars cond      Residual sd__Observa…  1.85e+0  0.105     1.66e+0  2.07

hu_intercept <- tidy(model_gdp_hurdle) |> 
  filter(term == "hu_(Intercept)") |> 
  pull(estimate)

# Logit scale intercept
hu_intercept
#> b_hu_Intercept 
#>       1.215335


# Transformed to a probability/proportion
plogis(hu_intercept)
#> b_hu_Intercept 
#>      0.7712416


# Exponential
pp_check(model_gdp_hurdle)
```

[![](index_files/figure-html/unnamed-chunk-12-1.png)](index_files/figure-html/unnamed-chunk-12-1.png)

Code

``` downlit

# Logged
pred <- posterior_predict(model_gdp_hurdle)
bayesplot::ppc_dens_overlay(y = log1p(dat2$deforested_area), 
                            yrep = log1p(pred[1:10,]))
```

[![](index_files/figure-html/unnamed-chunk-12-2.png)](index_files/figure-html/unnamed-chunk-12-2.png)

We can make a histogram of predicted draws from the model

Code

``` downlit
pred_gdp_hurdle <- model_gdp_hurdle |> 
  predicted_draws(newdata = tibble(road = 1000)) |>
  mutate(is_zero = .prediction == 0,
         .prediction = ifelse(is_zero, .prediction - 0.1, .prediction))

ggplot(pred_gdp_hurdle, aes(x = .prediction)) +
  geom_histogram(aes(fill = is_zero), binwidth = 2500, 
                 boundary = 0, color = "white") +
  geom_vline(xintercept = 0) + 
  scale_x_continuous(labels = (scale_cut = cut_short_scale())) +
  scale_fill_manual(values = c(clrs[4], clrs[1]), 
                    guide = guide_legend(reverse = TRUE)) +
  labs(x = "Deforestation", y = "Count", fill = "Is zero?",
       title = "Predicted deforestation per road Km from hurdle model") +
  coord_cartesian(xlim = c(-2500, 75000)) +
  theme_nice() +
  theme(legend.position = "bottom")
```

[![](index_files/figure-html/unnamed-chunk-13-1.png)](index_files/figure-html/unnamed-chunk-13-1.png)

### Hurdle model with additional terms

Code

``` downlit
model_def_hurdle_pop <- brm(
  bf(deforested_area  ~ road,
     hu ~ population_2026),
  data = dat2,
  family = hurdle_lognormal(),
  chains = CHAINS, iter = ITER, warmup = WARMUP, seed = BAYES_SEED,
  silent = 2
)

tidy(model_def_hurdle_pop)
#> # A tibble: 5 × 8
#>   effect   component group    term         estimate std.error conf.low conf.high
#>   <chr>    <chr>     <chr>    <chr>           <dbl>     <dbl>    <dbl>     <dbl>
#> 1 fixed    cond      <NA>     (Intercept)   1.05e+1  0.227     1.01e+1 10.9     
#> 2 fixed    cond      <NA>     hu_(Interce…  1.26e+0  0.107     1.04e+0  1.47    
#> 3 fixed    cond      <NA>     road         -1.08e-4  0.000240 -5.78e-4  0.000362
#> 4 fixed    cond      <NA>     hu_populati… -3.82e-2  0.0564   -1.45e-1  0.0708  
#> 5 ran_pars cond      Residual sd__Observa…  1.86e+0  0.103     1.67e+0  2.08

hurdle_intercept <- tidy(model_def_hurdle_pop) |> 
  filter(term == "hu_(Intercept)") |> 
  pull(estimate)

hurdle_lifeexp <- tidy(model_def_hurdle_pop) |> 
  filter(term == "hu_population_2026") |> 
  pull(estimate)

plogis(hurdle_intercept + hurdle_lifeexp) - plogis(hurdle_intercept)
#> b_hu_Intercept 
#>   -0.006657479
```

A one km increase in road distance thus decreases the probability of seeing a 0 in population by 0.6 percentage, on average.

Code

``` downlit
conditional_effects(model_def_hurdle_pop)
```

[![](index_files/figure-html/unnamed-chunk-15-1.png)](index_files/figure-html/unnamed-chunk-15-1.png)

[![](index_files/figure-html/unnamed-chunk-15-2.png)](index_files/figure-html/unnamed-chunk-15-2.png)

Code

``` downlit
conditional_effects(model_def_hurdle_pop, dpar = "hu")
```

[![](index_files/figure-html/unnamed-chunk-15-3.png)](index_files/figure-html/unnamed-chunk-15-3.png)

[![](index_files/figure-html/unnamed-chunk-15-4.png)](index_files/figure-html/unnamed-chunk-15-4.png)

## Package Citation

Code

``` downlit
pkgs <- cite_packages(output = "paragraph", out.dir = ".") #knitr::kable(pkgs)
pkgs
```

We used R v. 4.6.1 ([R Core Team 2026](#ref-base)) and the following R packages: bayesplot v. 1.17.0 ([Gabry et al. 2019](#ref-bayesplot2019b); [Säilynoja et al. 2022](#ref-bayesplot2022c), [2026](#ref-bayesplot2026d); [Gabry and Mahr 2026](#ref-bayesplot2026a); [Tesso and Vehtari 2026](#ref-bayesplot2026e)), brms v. 2.24.0 ([Bürkner 2017](#ref-brms2017), [2018](#ref-brms2018), [2021](#ref-brms2021)), broom.mixed v. 0.2.9.7 ([Bolker and Robinson 2026](#ref-broommixed)), corrplot v. 0.95 ([Wei and Simko 2024](#ref-corrplot)), corrr v. 0.4.5 ([Kuhn et al. 2025](#ref-corrr)), devtools v. 2.5.2 ([Wickham et al. 2026](#ref-devtools)), DT v. 0.34.0 ([Xie et al. 2025](#ref-DT)), emmeans v. 2.0.5 ([Lenth and Piaskowski 2026](#ref-emmeans)), ggh4x v. 0.3.1 ([van den Brand 2025](#ref-ggh4x)), ggtext v. 0.2.0 ([Wilke and Wiernik 2026](#ref-ggtext)), kableExtra v. 1.4.1 ([Zhu 2026](#ref-kableExtra)), MASS v. 7.3.66 ([Ripley and Venables 2002](#ref-MASS)), metafor v. 5.2.1 ([Viechtbauer 2010](#ref-metafor)), MetBrewer v. 0.2.0 ([Mills 2022](#ref-MetBrewer)), modelsummary v. 2.6.0 ([Arel-Bundock 2022](#ref-modelsummary)), MuMIn v. 1.48.19 ([Bartoń 2026](#ref-MuMIn)), patchwork v. 1.3.2 ([Pedersen 2025](#ref-patchwork)), performance v. 0.20.0 ([Lüdecke, Ben-Shachar, et al. 2021](#ref-performance)), pscl v. 1.5.9 ([Zeileis et al. 2008](#ref-pscl2008); [Jackman 2024](#ref-pscl2024)), quarto v. 1.5.1 ([Allaire and Dervieux 2025](#ref-quarto)), rmarkdown v. 2.31 ([Xie et al. 2018](#ref-rmarkdown2018), [2020](#ref-rmarkdown2020); [Allaire et al. 2026](#ref-rmarkdown2026)), scales v. 1.4.0 ([Wickham et al. 2025](#ref-scales)), see v. 0.15.0 ([Lüdecke, Patil, et al. 2021](#ref-see)), sjPlot v. 2.9.0 ([Lüdecke 2025](#ref-sjPlot)), styler v. 1.11.0 ([Müller et al. 2025](#ref-styler)), tidybayes v. 3.0.7 ([Kay 2024](#ref-tidybayes)), tidyverse v. 2.0.0 ([Wickham et al. 2019](#ref-tidyverse)), visreg v. 3.0.0 ([Breheny and Burchett 2017](#ref-visreg)).

## Sesion info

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
    #>  date     2026-12-09
    #>  pandoc   3.8.3 @ C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools/ (via rmarkdown)
    #>  quarto   1.11.9 @ C:\\Users\\usuario\\AppData\\Local\\Programs\\Quarto\\bin\\quarto.exe
    #> 
    #> ─ Packages ───────────────────────────────────────────────────────────────────────────────────────────────────────────
    #>  ! package        * version    date (UTC) lib source
    #>    abind            1.4-8      2024-09-12 [1] CRAN (R 4.6.0)
    #>    arrayhelpers     1.1-2      2026-07-24 [1] CRAN (R 4.6.2)
    #>    backports        1.5.1      2026-04-03 [1] CRAN (R 4.6.0)
    #>    bayesplot        1.17.0     2026-11-20 [1] CRAN (R 4.6.2)
    #>    bayestestR       0.20.0     2026-10-16 [1] CRAN (R 4.6.2)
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
    #>    cmdstanr         0.9.0      2025-03-30 [1] https://stan-dev.r-universe.dev (R 4.6.2)
    #>    coda             0.19-4.1   2024-01-31 [1] CRAN (R 4.6.1)
    #>    codetools        0.2-20     2024-03-31 [2] CRAN (R 4.6.1)
    #>    corrplot       * 0.95       2024-10-14 [1] CRAN (R 4.6.2)
    #>    corrr          * 0.4.5      2025-08-18 [1] CRAN (R 4.6.2)
    #>    crosstalk        1.2.2      2025-08-26 [1] CRAN (R 4.6.1)
    #>    curl             7.1.0      2026-04-22 [1] CRAN (R 4.6.1)
    #>    data.table       1.18.4     2026-05-06 [1] CRAN (R 4.6.1)
    #>    datawizard       1.5.0      2026-11-04 [1] CRAN (R 4.6.2)
    #>    devtools         2.5.2      2026-04-30 [1] CRAN (R 4.6.2)
    #>    digest           0.6.39     2025-11-19 [2] CRAN (R 4.6.1)
    #>    distributional   0.8.1      2026-06-27 [1] CRAN (R 4.6.1)
    #>    dplyr          * 1.2.1      2026-04-03 [1] CRAN (R 4.6.1)
    #>    DT             * 0.34.0     2025-09-02 [1] CRAN (R 4.6.1)
    #>    effectsize       1.0.3      2026-07-07 [1] CRAN (R 4.6.2)
    #>    ellipsis         0.3.3      2026-04-04 [1] CRAN (R 4.6.2)
    #>    emmeans        * 2.0.5      2026-11-23 [1] CRAN (R 4.6.2)
    #>    estimability     2.0.0      2026-06-26 [1] CRAN (R 4.6.2)
    #>    evaluate         1.0.5      2025-08-27 [2] CRAN (R 4.6.1)
    #>    farver           2.1.2      2024-05-13 [1] CRAN (R 4.6.1)
    #>    fastmap          1.2.0      2024-05-15 [2] CRAN (R 4.6.1)
    #>    forcats        * 1.0.1      2025-09-25 [1] CRAN (R 4.6.1)
    #>    fs               2.1.0      2026-04-18 [2] CRAN (R 4.6.1)
    #>    furrr            0.4.0      2026-03-31 [1] CRAN (R 4.6.1)
    #>    future           1.83.0     2026-12-05 [1] CRAN (R 4.6.2)
    #>    future.apply     1.20.2     2026-02-20 [1] CRAN (R 4.6.1)
    #>    generics         0.1.4      2025-05-09 [1] CRAN (R 4.6.1)
    #>    ggdist           3.3.3      2025-04-23 [1] CRAN (R 4.6.2)
    #>    ggh4x          * 0.3.1      2025-05-30 [1] CRAN (R 4.6.2)
    #>    ggplot2        * 4.0.3      2026-04-22 [1] CRAN (R 4.6.1)
    #>    ggrepel          0.9.8      2026-03-17 [1] CRAN (R 4.6.2)
    #>    ggtext         * 0.2.0      2026-08-28 [1] CRAN (R 4.6.2)
    #>    globals          0.20.0     2026-10-11 [1] CRAN (R 4.6.1)
    #>    glue             1.8.1      2026-04-17 [1] CRAN (R 4.6.1)
    #>    grateful       * 0.3.0      2025-09-04 [1] CRAN (R 4.6.1)
    #>    gridExtra        2.3.1      2026-06-25 [1] CRAN (R 4.6.2)
    #>    gridtext         0.1.6      2026-02-19 [1] CRAN (R 4.6.2)
    #>    gtable           0.3.6      2024-10-25 [1] CRAN (R 4.6.1)
    #>    hms              1.1.4      2025-10-17 [1] CRAN (R 4.6.1)
    #>    htmltools        0.5.9      2025-12-04 [2] CRAN (R 4.6.1)
    #>    htmlwidgets      1.6.4      2023-12-06 [1] CRAN (R 4.6.1)
    #>    inline           0.3.21     2025-01-09 [1] CRAN (R 4.6.2)
    #>    insight          1.7.0      2026-10-30 [1] CRAN (R 4.6.2)
    #>    jquerylib        0.1.4      2021-04-26 [2] CRAN (R 4.6.1)
    #>    jsonlite         2.0.0      2025-03-27 [2] CRAN (R 4.6.1)
    #>    kableExtra     * 1.4.1      2026-07-08 [1] CRAN (R 4.6.1)
    #>    knitr            1.51       2025-12-20 [2] CRAN (R 4.6.1)
    #>    labeling         0.4.3      2023-08-29 [1] CRAN (R 4.6.0)
    #>    later            1.4.8      2026-03-05 [1] CRAN (R 4.6.1)
    #>    lattice          0.22-9     2026-02-09 [2] CRAN (R 4.6.1)
    #>    lifecycle        1.0.5      2026-01-08 [2] CRAN (R 4.6.1)
    #>    listenv          1.1.0      2026-10-04 [1] CRAN (R 4.6.2)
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
    #>    modelsummary   * 2.6.0      2026-02-13 [1] CRAN (R 4.6.2)
    #>    MuMIn          * 1.48.19    2026-03-27 [1] CRAN (R 4.6.2)
    #>    mvtnorm          1.5-0      2026-11-24 [1] CRAN (R 4.6.2)
    #>    nlme             3.1-169    2026-03-27 [2] CRAN (R 4.6.1)
    #>    numDeriv       * 2016.8-1.1 2019-06-06 [1] CRAN (R 4.6.0)
    #>    otel             0.2.0      2025-08-29 [1] CRAN (R 4.6.1)
    #>    parallelly       1.48.0     2026-06-29 [1] CRAN (R 4.6.1)
    #>    parameters       0.31.0     2026-12-01 [1] CRAN (R 4.6.2)
    #>    patchwork      * 1.3.2      2025-08-25 [1] CRAN (R 4.6.1)
    #>    performance    * 0.20.0     2026-11-20 [1] CRAN (R 4.6.2)
    #>    pillar           1.11.1     2025-09-17 [1] CRAN (R 4.6.1)
    #>    pkgbuild         1.4.8      2025-05-26 [1] CRAN (R 4.6.2)
    #>    pkgconfig        2.0.3      2019-09-22 [1] CRAN (R 4.6.1)
    #>    pkgload          1.5.3      2026-06-15 [1] CRAN (R 4.6.2)
    #>    plyr             1.8.9      2023-10-02 [1] CRAN (R 4.6.1)
    #>    posterior        1.8.1      2026-11-26 [1] CRAN (R 4.6.2)
    #>    processx         3.9.0      2026-04-22 [1] CRAN (R 4.6.1)
    #>    ps               1.9.3      2026-04-20 [1] CRAN (R 4.6.1)
    #>    pscl           * 1.5.9      2024-01-31 [1] CRAN (R 4.6.2)
    #>    purrr          * 1.2.2      2026-04-10 [1] CRAN (R 4.6.1)
    #>    quarto         * 1.5.1      2025-09-04 [1] CRAN (R 4.6.2)
    #>    QuickJSR         1.11.0     2026-08-21 [1] CRAN (R 4.6.2)
    #>    R.cache          0.17.0     2025-05-02 [1] CRAN (R 4.6.2)
    #>    R.methodsS3      1.8.2      2022-06-13 [1] CRAN (R 4.6.1)
    #>    R.oo             1.27.1     2025-05-02 [1] CRAN (R 4.6.1)
    #>    R.utils          2.13.0     2025-02-24 [1] CRAN (R 4.6.2)
    #>    R6               2.6.1      2025-02-15 [2] CRAN (R 4.6.1)
    #>    RColorBrewer     1.1-3      2022-04-03 [1] CRAN (R 4.6.0)
    #>    Rcpp           * 1.1.1-1.1  2026-04-24 [1] CRAN (R 4.6.1)
    #>  D RcppParallel     6.2.1      2026-08-27 [1] CRAN (R 4.6.2)
    #>    readr          * 2.2.0      2026-02-19 [1] CRAN (R 4.6.1)
    #>    readxl         * 1.5.0      2026-05-16 [1] CRAN (R 4.6.1)
    #>    renv             1.2.3      2026-05-16 [1] CRAN (R 4.6.1)
    #>    reshape2         1.4.5      2025-11-12 [1] CRAN (R 4.6.1)
    #>    rlang            1.3.0      2026-07-05 [1] CRAN (R 4.6.2)
    #>    rmarkdown        2.31       2026-03-26 [2] CRAN (R 4.6.1)
    #>    rstan            2.32.7     2025-03-10 [1] CRAN (R 4.6.2)
    #>    rstantools       2.7.1      2026-08-29 [1] CRAN (R 4.6.2)
    #>    rstudioapi       0.19.0     2026-06-11 [1] CRAN (R 4.6.1)
    #>    S7               0.2.2      2026-04-22 [1] CRAN (R 4.6.1)
    #>    sass             0.4.10     2025-04-11 [2] CRAN (R 4.6.1)
    #>    scales         * 1.4.0      2025-04-24 [1] CRAN (R 4.6.1)
    #>    see            * 0.15.0     2026-10-16 [1] CRAN (R 4.6.2)
    #>    sessioninfo      1.2.4      2026-06-04 [1] CRAN (R 4.6.2)
    #>    sjlabelled       1.2.0      2022-04-10 [1] CRAN (R 4.6.2)
    #>    sjmisc           2.8.11     2025-07-30 [1] CRAN (R 4.6.2)
    #>    sjPlot         * 2.9.0      2025-07-10 [1] CRAN (R 4.6.2)
    #>    StanHeaders      2.39.1.1   2026-11-03 [1] CRAN (R 4.6.2)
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
    #>    tzdb             0.5.0      2025-03-15 [1] CRAN (R 4.6.1)
    #>    usethis          3.2.2      2026-09-10 [1] CRAN (R 4.6.2)
    #>    utf8             1.2.6      2025-06-08 [1] CRAN (R 4.6.1)
    #>    V8               8.2.0      2026-04-21 [1] CRAN (R 4.6.1)
    #>    vctrs            0.7.3      2026-04-11 [1] CRAN (R 4.6.1)
    #>    viridisLite      0.4.3      2026-02-04 [1] CRAN (R 4.6.1)
    #>    visreg         * 3.0.0      2026-07-28 [1] CRAN (R 4.6.2)
    #>    withr            3.0.3      2026-06-19 [1] CRAN (R 4.6.1)
    #>    xfun             0.60       2026-07-09 [1] CRAN (R 4.6.1)
    #>    xml2             1.6.0      2026-06-22 [1] CRAN (R 4.6.1)
    #>    xtable           1.8-8      2026-02-22 [1] CRAN (R 4.6.2)
    #>    yaml             2.3.12     2025-12-10 [2] CRAN (R 4.6.1)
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

Arel-Bundock, Vincent. 2022. “modelsummary: Data and Model Summaries in R.” *Journal of Statistical Software* 103 (1): 1–23. <https://doi.org/10.18637/jss.v103.i01>.

Bartoń, Kamil. 2026. *MuMIn: Multi-Model Inference*. <https://doi.org/10.32614/CRAN.package.MuMIn>.

Bolker, Ben, and David Robinson. 2026. *broom.mixed: Tidying Methods for Mixed Models*. <https://doi.org/10.32614/CRAN.package.broom.mixed>.

Breheny, Patrick, and Woodrow Burchett. 2017. “Visualization of Regression Models Using Visreg.” *The R Journal* 9 (2): 56–71. <https://doi.org/10.32614/RJ-2017-046>.

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1): 1–28. <https://doi.org/10.18637/jss.v080.i01>.

Bürkner, Paul-Christian. 2018. “Advanced Bayesian Multilevel Modeling with the R Package brms.” *The R Journal* 10 (1): 395–411. <https://doi.org/10.32614/RJ-2018-017>.

Bürkner, Paul-Christian. 2021. “Bayesian Item Response Modeling in R with brms and Stan.” *Journal of Statistical Software* 100 (5): 1–54. <https://doi.org/10.18637/jss.v100.i05>.

Gabry, Jonah, and Tristan Mahr. 2026. *bayesplot: Plotting for Bayesian Models*. <https://mc-stan.org/bayesplot/>.

Gabry, Jonah, Daniel Simpson, Aki Vehtari, Michael Betancourt, and Andrew Gelman. 2019. “Visualization in Bayesian Workflow.” *J. R. Stat. Soc. A* 182 (2): 389–402. <https://doi.org/10.1111/rssa.12378>.

Jackman, Simon. 2024. *pscl: Classes and Methods for R Developed in the Political Science Computational Laboratory*. University of Sydney. <https://github.com/atahk/pscl/>.

Kay, Matthew. 2024. *tidybayes: Tidy Data and Geoms for Bayesian Models*. <https://doi.org/10.5281/zenodo.1308151>.

Kuhn, Max, Simon Jackson, and Jorge Cimentada. 2025. *corrr: Correlations in r*. <https://doi.org/10.32614/CRAN.package.corrr>.

Lenth, Russell V., and Julia Piaskowski. 2026. *emmeans: Estimated Marginal Means, Aka Least-Squares Means*. <https://doi.org/10.32614/CRAN.package.emmeans>.

Lüdecke, Daniel. 2025. *sjPlot: Data Visualization for Statistics in Social Science*. <https://CRAN.R-project.org/package=sjPlot>.

Lüdecke, Daniel, Mattan S. Ben-Shachar, Indrajeet Patil, Philip Waggoner, and Dominique Makowski. 2021. “performance: An R Package for Assessment, Comparison and Testing of Statistical Models.” *Journal of Open Source Software* 6 (60): 3139. <https://doi.org/10.21105/joss.03139>.

Lüdecke, Daniel, Indrajeet Patil, Mattan S. Ben-Shachar, Brenton M. Wiernik, Philip Waggoner, and Dominique Makowski. 2021. “see: An R Package for Visualizing Statistical Models.” *Journal of Open Source Software* 6 (64): 3393. <https://doi.org/10.21105/joss.03393>.

Mills, Blake Robert. 2022. *MetBrewer: Color Palettes Inspired by Works at the Metropolitan Museum of Art*. <https://doi.org/10.32614/CRAN.package.MetBrewer>.

Müller, Kirill, Lorenz Walthert, and Indrajeet Patil. 2025. *styler: Non-Invasive Pretty Printing of r Code*. <https://doi.org/10.32614/CRAN.package.styler>.

Pedersen, Thomas Lin. 2025. *patchwork: The Composer of Plots*. <https://doi.org/10.32614/CRAN.package.patchwork>.

R Core Team. 2026. *R: A Language and Environment for Statistical Computing*. R Foundation for Statistical Computing. <https://doi.org/10.32614/R.manuals>.

Ripley, Brian D., and William N. Venables. 2002. *Modern Applied Statistics with s*. Fourth. Springer. <https://www.stats.ox.ac.uk/pub/MASS4/>.

Säilynoja, Teemu, Paul-Christian Bürkner, and Aki Vehtari. 2022. “Graphical Test for Discrete Uniformity and Its Applications in Goodness-of-Fit Evaluation and Multiple Sample Comparison.” *Statistics and Computing* 32 (2): 32. <https://doi.org/10.1007/s11222-022-10090-6>.

Säilynoja, Teemu, Andrew Johnson, Osvaldo Martin, and Aki Vehtari. 2026. “Recommendations for Visual Predictive Checks in Bayesian Workflow.” *Journal of Visualization and Interaction* 1 (1). <https://doi.org/10.54337/jovi.v1i1.11478>.

Tesso, Herman, and Aki Vehtari. 2026. “LOO-PIT Predictive Model Checking.” *arXiv Preprint arXiv:2603.02928*, ahead of print. <https://doi.org/10.48550/arXiv.2603.02928>.

van den Brand, Teun. 2025. *Ggh4x: Hacks for “ggplot2”*. <https://doi.org/10.32614/CRAN.package.ggh4x>.

Viechtbauer, Wolfgang. 2010. “Conducting Meta-Analyses in R with the metafor Package.” *Journal of Statistical Software* 36 (3): 1–48. <https://doi.org/10.18637/jss.v036.i03>.

Wei, Taiyun, and Viliam Simko. 2024. *R Package “corrplot”: Visualization of a Correlation Matrix*. <https://github.com/taiyun/corrplot>.

Wickham, Hadley, Mara Averick, Jennifer Bryan, et al. 2019. “Welcome to the tidyverse.” *Journal of Open Source Software* 4 (43): 1686. <https://doi.org/10.21105/joss.01686>.

Wickham, Hadley, Jim Hester, Winston Chang, and Jennifer Bryan. 2026. *devtools: Tools to Make Developing r Packages Easier*. <https://doi.org/10.32614/CRAN.package.devtools>.

Wickham, Hadley, Thomas Lin Pedersen, and Dana Seidel. 2025. *scales: Scale Functions for Visualization*. <https://doi.org/10.32614/CRAN.package.scales>.

Wilke, Claus O., and Brenton M. Wiernik. 2026. *ggtext: Improved Text Rendering Support for “ggplot2”*. <https://doi.org/10.32614/CRAN.package.ggtext>.

Xie, Yihui, J. J. Allaire, and Garrett Grolemund. 2018. *R Markdown: The Definitive Guide*. Chapman; Hall/CRC. <https://yihui.org/rmarkdown/>.

Xie, Yihui, Joe Cheng, Xianying Tan, and Garrick Aden-Buie. 2025. *DT: A Wrapper of the JavaScript Library “DataTables”*. <https://doi.org/10.32614/CRAN.package.DT>.

Xie, Yihui, Christophe Dervieux, and Emily Riederer. 2020. *R Markdown Cookbook*. Chapman; Hall/CRC. <https://yihui.org/rmarkdown-cookbook>.

Zeileis, Achim, Christian Kleiber, and Simon Jackman. 2008. “Regression Models for Count Data in R.” *Journal of Statistical Software* 27 (8). <https://www.jstatsoft.org/v27/i08/>.

Zhu, Hao. 2026. *kableExtra: Construct Complex Table with “kable” and Pipe Syntax*. <https://doi.org/10.32614/CRAN.package.kableExtra>.

## Citation

BibTeX citation:

``` quarto-appendix-bibtex
@online{j._lizcano2026,
  author = {J. Lizcano, Diego},
  title = {Regression Analysis},
  date = {2026-12-07},
  url = {https://dlizcano.github.io/cameratrap/posts/2026-12-07-regression1/},
  langid = {en}
}
```

For attribution, please cite this work as:

J. Lizcano, Diego. 2026. “Regression Analysis.” December 7. <https://dlizcano.github.io/cameratrap/posts/2026-12-07-regression1/>.
