# Predicting fungal richness from environmental data

How many fungal species does an environmental sample contain, and which features of the site explain it? This project compares regression methods when there are few samples (50) and many correlated predictors (28).

Imad Asennane, course assignment in high-dimensional statistics, Master's in Image, Optimisation and Data Science (IOSD), University of Bordeaux.

## Method

- **Response:** log of Chao1F, an estimate of the number of fungal species that corrects for rare ones.
- **Predictors:** 26 environmental covariates (terrain, soil, land cover, satellite reflectance, air quality), plus mean temperature and precipitation for 1991-2020. The habitat (aquatic or terrestrial) is kept in every model.
- **Models:** forward stepwise selection (BIC), ridge, lasso, principal component regression (PCR) and partial least squares (PLS).
- **Validation:** 200 random splits, each holding out one aquatic and one terrestrial sample. All tuning is done on the training part.

## Results

| Model | Mean RMSE (log scale) |
|---|---|
| Null model | 1.294 |
| Habitat only | 1.019 |
| **Stepwise** | **0.789** |
| Lasso (min) | 0.825 |
| PCR | 0.837 |
| Ridge (min) | 0.851 |
| PLS | 0.872 |
| Lasso (1se) | 0.917 |
| Ridge (1se) | 0.934 |

- Every model with covariates has a lower mean error than habitat alone. Differences between these models are small compared with the variation from one split to another.
- Slope, the reflectance index `LS_PC2` and `NO2_mean` are the variables stepwise and lasso select most often. The two climate variables are never selected.
- A linear model with habitat and these three variables has R² = 0.70. An aquatic sample has about 5 times fewer estimated species than a terrestrial one, other variables being equal. These are associations, not causes.

**Limits**

- The 50 samples come from 27 sites. A test sample can share its site with a training sample, so the errors are optimistic for new sites.
- The three variables were chosen on the same data as the final model, so its R² and p-values are optimistic.

## Run it

```
install.packages(c("glmnet", "pls", "corrplot"))
```

Then `Rscript fungal_richness.R`. The script expects `devoir2026.csv`, the course data, which is not included. `municipality_climate.csv` holds the climate values (source: Open-Meteo, ERA5 reanalysis).

The results above come from the original report. The script is its R code translated from French; the translation was tested on simulated data, not rerun on the course data.
