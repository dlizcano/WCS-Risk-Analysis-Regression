This project examines where alluvial gold mining has cleared forest in the Napo River basin, Ecuador, and which landscape and access factors best explain that pattern. We work with 745 hexagons of 100 hectares (about 1 km²) and model the deforested area with a Bayesian two-part (hurdle) model that also accounts for spatial dependence between neighbouring hexagons.

## How the analysis is organised

The work is presented in three posts that follow the analysis from raw spatial data to a predictive map:

1.  [Data preparation](../2026-12-07-dataprep/) — building the 100-ha analysis units and extracting every covariate (terrain, forest condition, population, roads, rivers, markets, buildings) with R.
2.  [Finding the best predictors](../2026-12-07-regression1/) — screening correlated variables, comparing distributions, and selecting candidate predictors.
3.  [Bayesian hurdle regression](../2026-12-08-regression2/) — modelling occurrence and amount separately, adding spatial random effects, checking that the hurdle is justified, and mapping predicted risk.

> **NOTE:**
>
> **What this analysis does — and does not — show.** It describes where mining-related deforestation is concentrated and which factors are associated with it. Because some covariate layers date from the mining period or later, these are present-day (nowcast) associations rather than proof of cause.

![](./posts/2026-12-07-dataprep/img/preview.png)

##### Data preparation: extracting covariates for the regression analysis

Workflow from mapping data to extracting the relevant information for each hexagon

Diego J. Lizcano

Dec 7, 2026

![](./posts/2026-12-07-regression1/img/preview.png)

##### Finding the best predictors

Workflow from the covariate table to selecting the best predictors of mining-related deforestation area

Diego J. Lizcano

Dec 6, 2026

![](./posts/2026-12-08-regression2/img/preview.png)

##### Bayesian Hurdle regression

Workflow to predict deforestation by mining

Diego J. Lizcano

Dec 5, 2026

Back to top
