# Probabilistic forecast with spatio-temporal species distribution models (SDMs)

We developed new approaches to forecasting with spatio-temporal SDMs, which allow for efficient predictions with spatio-temporal SDMs and quantifying the influence of different model components on prediction uncertainty. 
All these approaches are implemented with the function `project_model`, which includes the key argument `historical_uncertainty`.

Here, we demonstrate one of our approaches, the "process error resampling approach", using fisheries-independent survey data for Bering Sea capelin (Mallotus villosus) and generating forecasts to the next century. 
For Bering Sea capelin, we first fit a delta-Gamma model to biomass catch rate data and then use the fitted model to forecast the index of relative biomass to the next century.   

The process error resampling approach involves three steps. 
Step 1 consists of estimating uncertainty in the random effects of temporal, spatial and/or spatio-temporal variation using the precision (inner Hessian) matrix for random effects. 
Step 2 consists of resampling the temporal, spatial and/or spatio-temporal variation random effects from their estimated distribution to produce parameter draws. 
Finally, Step 3 consists of sampling values for random effects during the forecast period from their conditional distribution, starting from the resampled value of random effects in the most recent year of data.
To implement the process error resampling approach, the following setting is needed in the function `project_model`: `historical_uncertainty = "random"`.

Another approach to forecasting with spatio-temporal SDMs that we developed is the “conditional approach.” 
The conditional approach implements only Step 3 from the process error resampling approach, and conditions samples for random effects in the forecast period using as initial conditions the empirical Bayes predictions of random effects in the most recent year of data.  
To implement the conditional approach, the following setting is needed in the function `project_model`: `historical_uncertainty = "none"`.

We also developed approach to forecasting with spatio-temporal SDMs called the "mixed effects resampling approach," which considers uncertainty in both fixed and random effects for generating forecasts, using the joint precision matrix. 
The mixed effects resampling approach: (1) assumes that the collection of fixed and random effect parameters of a spatio-temporal SDM can be described by a multivariate normal (MVN) distribution with mean values equal to the maximum likelihood estimates and variability defined from a covariance dependency matrix; and (2) samples from this MVN distribution to produce forecasts. 
However, preliminary analyses revealed that the mixed effects resampling approach work for some fish populations, but not others; in brief, the mixed effects resampling approach works well when variances are relatively low, but poorly for fish populations when variances are high and likely non-normal. 
To implement the mixed effects resampling approach, the following setting is needed in the function `project_model`: `historical_uncertainty = "both"`.

Important considerations when generating forecasts with spatio-temporal SDMs are autoregressive structures on temporal and spatio-temporal variation. 

Regarding temporal variation, analysts may prefer to model temporal variation first as a first-order autoregressive (AR1) process and then, if the estimated degree of autocorrelation in temporal variation approaches one, as a random walk (RW) process. 
If modelling temporal variation as an AR1 or a RW process proves unwarranted (e.g., because the variance of temporal variation approaches zero), it can instead be modelled (1) as an independent and identically distributed (IID) random effect, which sets the variance of temporal variation to zero, or, as a last resort, (1) as a constant, fixed effect, which sets both the estimated degree of autocorrelation in temporal variation and the variance of temporal variation to zero.
Preliminary analyses are needed to identify the best autoregressive structures on temporal variation, allowing for both model estimation/convergence and sensible future predictions. 
For the Bering Sea capelin application below, preliminary analyses determined that temporal variation should be modelled as a random IID effect in both linear predictors of the spatio-temporal SDMs. 

Regarding spatio-temporal variation, analysts may model spatio-temporal variation as an AR1 process, a RW process, or an IID random effect.
However, analysts may prefer to model spatio-temporal variation as an AR1 process rather than as a RW process, because the latter results in the spatio-temporal variation term having a variance across space that increases progressively during the forecast period. Then, when spatio-temporal variation is extrapolated to calculate densities, forecasted indices of relative abundance are progressively dominated by the predicted density at a few (or single) extrapolation location(s). 
For the Bering Sea capelin application below, preliminary analyses determined that spatio-temporal variation should be modelled as an AR1 process in both linear predictors of the spatio-temporal SDMs. 

For more information about the approaches and their outcomes, please read: 

Grüss A, Allyn AJ, Thorson JT, Mills KE, Yasumiishi E, Pinkerton MH, Parsons, DM, Sibanda N. Probabilistic forecasts of fish abundances with spatio-temporal models to support fisheries management. Fish and Fisheries.

### Code demo 

```R
# Load package
library(VAST)

# Load data 
data("BS_capelin_forecasts")

# Make settings (turning off use_anisotropy to save time)
settings <- make_settings( n_x = 100,
  Region = Region,
  purpose = "index3",
  bias.correct = TRUE, 
  use_anisotropy = FALSE )
settings$RhoConfig[c( 'Beta1', 'Beta2' )] <- 1
settings$RhoConfig[c( 'Epsilon1', 'Epsilon2' )] <- 4
X1_formula <- ~ sst_anomaly
X1config_cp <- matrix( c( 3 ), nrow = 1, ncol = 1 )

# Fit the model
fit <- fit_model( settings = settings,
  Lat_i = sampling_data[,"Lat"],
  Lon_i = sampling_data[,"Lon"],
  t_i = sampling_data[,"Year"],
  b_i = as_units( sampling_data[,"Wt"], "kg" ),
  a_i = as_units( 0.01 * sampling_data[, "AreaSwept"], "km2" ),
  newtonsteps = 1,
  covariate_data = covariate_data,
  X1_formula = X1_formula, 
  X1config_cp = X1config_cp,
  getsd = TRUE,
  run_model = TRUE,
  upper = Inf,
  lower = -Inf,
  test_fit = FALSE,
  working_dir = getwd() )

# Generate projections (using 50 samples for example speed)
projected_index <- project_model( x = fit,
  what = "Index_ctl",
  n_proj = length((max(covariate_data$Year)+1):max(covariate_data_projections$Year)),
  n_samples = 50,
  new_covariate_data = covariate_data_projections,
  historical_uncertainty = "random",
  seed = 13 )

# Plot the projected index of relative biomass
B_tr <- sapply( projected_index, FUN = function( x ){ x$Index_ctl[1,,1] } )
Y_tr <- na.omit( ifelse( B_tr == 0, NA, B_tr ) )
Y_tq <- t( apply( Y_tr, MARGIN = 1, FUN = quantile, probs = c( 0.1, 0.5, 0.9 ) ) )   
plot_timeseries( y = Y_tq[,2], x = rownames( Y_tq ), ybounds = Y_tq[,c( 1, 3 )],
  fn = plot, bounds_type = "shading", bounds_args = list( col = rgb( 0, 0,1, 0.2 ) ), 
  type = "l", lwd = 2, log = "y", xlab = "Year", ylab = "Index of relative biomass" )
```
