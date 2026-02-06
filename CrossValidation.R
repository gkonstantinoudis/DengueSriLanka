############################################################
# Dengue prediction with INLA and rolling cross-validation
# Created: 06.02.2026
############################################################

## ---------------------------------------------------------
## 1. Load packages
## ---------------------------------------------------------

library(dplyr)
library(sf)
library(ggplot2)
library(lubridate)
library(INLA)
library(splines)
library(patchwork)
library(hrbrthemes)
library(tidyr)
library(stringr)
library(viridis)
library(terra)
library(exactextractr)
library(parallel)   # for parallel CV later
library(spdep)      # for spatial neighbors

## ---------------------------------------------------------
## 2. Set working directory and load data
## ---------------------------------------------------------

# set the working directory
# setwd("C:/Users/gkonstan/OneDrive - Imperial College London/Desktop/git dengue/")

# Main data (weekly dengue + meteorology)
dat <- readRDS("data/datGit.rds")

# Spatial polygons (districts / areas)
shp <- read_sf("data/LKA_GADM1_AmparaKalmunaiSplit.shp")

# Ensure consistent naming (fix spelling for one district)
shp$NAME_1[shp$NAME_1 %in% "Ratnapura"] <- "Rathnapura"

## ---------------------------------------------------------
## 3. Create spatial adjacency and IDs
## ---------------------------------------------------------

# 3.1 Create spatial IDs in data and shapefile
# Assumption: `dat$area` corresponds to `shp$NAME_1`
dat$id.space <- dat$area %>% as.factor() %>% as.numeric()
shp$id       <- shp$NAME_1 %>% as.factor() %>% as.numeric()

# Order shapefile by ID to match INLA expectations
shp <- shp[order(shp$id), ]

# 3.2 Create INLA-friendly adjacency file (W.adj)
W.nb <- poly2nb(shp)
nb2INLA("W.adj", W.nb)

## ---------------------------------------------------------
## 4. Create IDs for random effects (time, space, space-time)
## ---------------------------------------------------------

# Long-term elaborated trends (monthly scale; 6 years * 12 months = 72 groups)
dat$id.month  <- inla.group(dat$week, n = 6 * 12, idx.only = TRUE)
dat$id.month2 <- dat$id.month  # used as a fixed effect (or alternative coding)

# Soft long-term trends (year as numeric index)
dat$year    <- epiyear(dat$week)
dat$id.year <- dat$year - min(dat$year) + 1

# Seasonality (week-of-year index)
dat$id.week  <- week(dat$week)
dat$year_sc  <- scale(dat$year)

# Space-time interaction IDs (one per row)
dat$id_spacetime  <- seq_len(nrow(dat))
dat$id_spacetime2 <- seq_len(nrow(dat))

## ---------------------------------------------------------
## 5. Define priors for random effects
## ---------------------------------------------------------

# IID prior (PC prior on precision)
hyper.iid <- list(
  theta = list(prior = "pc.prec", param = c(1, 0.01))
)

# AR(1) prior (PC priors on precision and correlation)
hyper.ar <- list(
  theta1 = list(prior = "pc.prec", param = c(0.01, 0.01)),
  theta2 = list(prior = "pc.cor1", param = c(0.9, 0.9))
)

# BYM2 spatial prior (PC priors on variance and mixing)
hyper.bym <- list(
  theta1 = list("PCprior", c(1, 0.01)),
  theta2 = list("PCprior", c(0.5, 0.1))
)


## ---------------------------------------------------------
## 6. Baseline INLA model (no meteorology)
## ---------------------------------------------------------

# Baseline model:
# - Poisson counts with population offset
# - Weekly AR(1) seasonal effect
# - Monthly long-term trend as fixed effect (id.month2)
# - BYM2 spatial random effect
# - IID space-time noise

form_baseline <- ncases ~ offset(log(pop)) +
  # Temporal trends: seasonality
  f(id.week, model = "ar1", constr = TRUE, cyclic = TRUE,
    hyper = hyper.ar) +
  # Soft long-term trend
  id.month2 +
  # Spatial component (BYM2)
  f(id.space, model = "bym2", graph = "W.adj", scale.model = TRUE,
    constr = TRUE, hyper = hyper.bym) +
  # Space-time noise
  f(id_spacetime, model = "iid", constr = TRUE, hyper = hyper.iid)

# Fit baseline model once to obtain mode of hyperparameters (theta)
mod1 <- inla(
  formula            = as.formula(form_baseline),
  data               = dat,
  family             = "poisson",
  verbose            = TRUE,
  control.compute    = list(config = TRUE),
  control.mode       = list(restart = TRUE),
  num.threads        = 1,
  control.predictor  = list(link = 1)
)

## ---------------------------------------------------------
## 7. Meteorological lags (0–6 weeks) and scaling
## ---------------------------------------------------------

# Helper function: compute lagged values for 0–6 week windows
CalculateLags <- function(variable, lag.week) {
  # variable: name of column in dat (string)
  # lag.week: number of weeks to lag
  
  dat$var2assess <- dat[[variable]]
  
  dat %>%
    group_by(area, year) %>%
    arrange(week,.by_group = TRUE) %>%
    mutate(
      lagged.var = dplyr::lag(var2assess, n = lag.week)
    ) %>%
    pull(lagged.var)
}

# Compute mean of lags 0–6 (7-week moving average) for each climate variable
dat$temperature_0_6 <- lapply(0:6, CalculateLags, variable = "temperature.max") %>%
  do.call(cbind,.) %>%
  apply(1, mean, na.rm = TRUE)

dat$precip.mean_0_6 <- lapply(0:6, CalculateLags, variable = "total_precipitation") %>%
  do.call(cbind,.) %>%
  apply(1, mean, na.rm = TRUE)

dat$rhum_0_6 <- lapply(0:6, CalculateLags, variable = "rhum") %>%
  do.call(cbind,.) %>%
  apply(1, mean, na.rm = TRUE)

# Store SDs of unscaled covariates (for later interpretation of effects)
SCALED_SD <- c(
  sd(dat$temperature_0_6,   na.rm = TRUE),
  sd(dat$precip.mean_0_6,   na.rm = TRUE),
  sd(dat$rhum_0_6,          na.rm = TRUE)
)

# Standardize climate covariates (mean 0, sd 1)
dat$temperature_0_6 <- scale(dat$temperature_0_6)
dat$precip.mean_0_6 <- scale(dat$precip.mean_0_6)
dat$rhum_0_6        <- scale(dat$rhum_0_6)

## ---------------------------------------------------------
## 8. INLA models including meteorology
## ---------------------------------------------------------

### 8.1 Linear climate effects + basic temporal structure

form_climate_linear <- ncases ~ offset(log(pop)) +
  # Meteorology (linear, standardized)
  temperature_0_6 + rhum_0_6 + precip.mean_0_6 +
  # Seasonality (weekly AR1)
  f(id.week, model = "ar1", constr = TRUE, cyclic = TRUE,
    hyper = hyper.ar) +
  # Long-term trend
  id.month2 +
  # Space-time noise
  f(id_spacetime, model = "iid", constr = TRUE, hyper = hyper.iid) +
  # Spatial BYM2
  f(id.space, model = "bym2", graph = "W.adj", scale.model = TRUE,
    constr = TRUE, hyper = hyper.bym)

mod_2 <- inla(
  formula            = as.formula(form_climate_linear),
  data               = dat,
  family             = "poisson",
  verbose            = TRUE,
  control.compute    = list(config = TRUE),
  control.mode       = list(restart = TRUE),
  num.threads        = 1,
  control.predictor  = list(link = 1)
)

### 8.2 Flexible long-term trend + climate

form_flexlt <- ncases ~ offset(log(pop)) +
  # Meteorology (linear, standardized)
  temperature_0_6 + rhum_0_6 + precip.mean_0_6 +
  # Seasonality
  f(id.week, model = "ar1", constr = TRUE, cyclic = TRUE,
    hyper = hyper.ar) +
  # Long-term trend: fixed + AR(2) component
  id.month2 +
  f(id.month, model = "ar", order = 2, constr = TRUE,
    hyper = hyper.ar) +
  # Space-time noise
  f(id_spacetime, model = "iid", constr = TRUE, hyper = hyper.iid) +
  # Spatial BYM2
  f(id.space, model = "bym2", graph = "W.adj", scale.model = TRUE,
    constr = TRUE, hyper = hyper.bym)

mod3 <- inla(
  formula            = as.formula(form_flexlt),
  data               = dat,
  family             = "poisson",
  verbose            = TRUE,
  control.compute    = list(config = TRUE),
  control.mode       = list(restart = TRUE),
  num.threads        = 1,
  control.predictor  = list(link = 1)
)

### 8.3 Spatio-temporal interaction model

form_stint <- ncases ~ offset(log(pop)) +
  # Meteorology
  temperature_0_6 + rhum_0_6 + precip.mean_0_6 +
  # Seasonality
  f(id.week, model = "ar1", constr = TRUE, cyclic = TRUE,
    hyper = hyper.ar) +
  # Spatial BYM2
  f(id.space, model = "bym2", graph = "W.adj", scale.model = TRUE,
    constr = TRUE, hyper = hyper.bym) +
  # Spatio-temporal interaction: AR(2) by area
  f(id_spacetime2, model = "ar", order = 2, replicate = id.space,
    constr = TRUE, hyper = hyper.ar) +
  # Additional IID space-time noise
  f(id_spacetime, model = "iid", constr = TRUE, hyper = hyper.iid)

mod4 <- inla(
  formula            = as.formula(form_stint),
  data               = dat,
  family             = "poisson",
  verbose            = TRUE,
  control.compute    = list(config = TRUE),
  control.mode       = list(restart = TRUE),
  num.threads        = 1,
  control.predictor  = list(link = 1)
)

## ---------------------------------------------------------
## 9. Rolling cross-validation utilities
## ---------------------------------------------------------

# Increase INLA timeout (seconds)
inla.setOption(inla.timeout = 30000)

# Store “true” observed counts separately
dat$truth   <- dat$ncases
dat$week_cv <- as.numeric(as.factor(dat$week))

# 9.1 Select rolling CV windows by week
# cv_lag: length of prediction horizon (in weeks)
SelectWeeks <- function(dataset, cv_lag, year_start = 2022) {
  # First week used for CV within the selected year
  start_week <- dataset$week_cv[dataset$year == year_start] %>% min()
  
  weeks2check <- dataset$week_cv[dataset$week_cv >= start_week] %>% unique()
  week_max    <- max(weeks2check) - cv_lag + 1
  
  # For each k, we predict weeks k:(k + cv_lag - 1)
  id_week_models <- lapply(start_week:week_max, function(x) x:(x + cv_lag - 1))
  
  id_week_models
}

# 9.2 Function to fit INLA and draw predictive samples for held-out weeks
crossval <- function(form, dat_cv, n_sam = 200, initials) {
  set.seed(11)
  
  # Indices of held-out observations
  ind <- which(is.na(dat_cv$ncases))
  
  tryCatch({
    # Fit model with hyperparameter initial values
    mod <- inla(
      formula           = as.formula(form),
      data              = dat_cv,
      family            = "poisson",
      verbose           = FALSE,
      control.compute   = list(config = TRUE),
      control.mode      = list(restart = TRUE, theta = initials),
      num.threads       = 1,
      control.predictor = list(link = 1)
    )
    
    # Draw posterior samples of latent field and generate Poisson predictions
    post.samples <- inla.posterior.sample(n = n_sam, result = mod)
    lp_list      <- lapply(post.samples, function(x) exp(x$latent[ind]))
    
    data_return <- list(
      true_values = dat_cv$truth[ind],
      predictions = lapply(lp_list, function(x) rpois(n = length(ind),
                                                      lambda = x)),
      datainfo    = dat_cv[ind, ]
    )
    
    data_return
  }, error = function(e) {
    # If any error occurs in INLA, return NA to keep pipeline robust
    NA
  })
}

# 9.3 Wrapper to prepare one CV iteration (mask future weeks as NA)
runCV <- function(k, dataset, form, id_week_mod, initials) {
  # Restrict to data up to the last week in this window
  dataset_sub <- dataset[dataset$week_cv <= max(id_week_mod[[k]]), ]
  
  # Set outcome to NA for the prediction window (future weeks)
  dataset_sub$ncases[dataset_sub$week_cv >= min(id_week_mod[[k]])] <- NA
  
  crossval(form = form, dat_cv = dataset_sub, initials = initials)
}

# 9.4 Run CV scenario for a given horizon (mon = number of weeks ahead)
CVscenario <- function(mon, form, initials) {
  id_week_models <- SelectWeeks(dataset = dat, cv_lag = mon)
  
  res <- lapply(
    X         = seq_along(id_week_models),
    FUN       = runCV,
    dataset   = dat,
    form      = form,
    id_week_mod = id_week_models,
    initials  = initials
  )
  
  res
}

## ---------------------------------------------------------
## 10. Serial (non-parallel) CV for all models
## ---------------------------------------------------------

cv_period <- c(4, 9, 26, 52)  # 1 month, ~2 months, half-year, full-year horizons

## 10.1 Baseline model CV
t_0 <- Sys.time()
finres <- lapply(
  X       = cv_period,
  FUN     = CVscenario,
  form    = form_baseline,
  initials = mod1$mode$theta
)
t_1 <- Sys.time()
print(t_1 - t_0)  # ~3 hours

saveRDS(finres, file = "cv_mod_baseline_poissonsti.rds")

## 10.2 Linear climate model CV
t_0 <- Sys.time()
finres <- lapply(
  X       = cv_period,
  FUN     = CVscenario,
  form    = form_climate_linear,
  initials = mod_2$mode$theta
)
t_1 <- Sys.time()
print(t_1 - t_0)  # ~3 hours

saveRDS(finres, file = "cv_mod_climate_poissonsti.rds")

## 10.3 Flexible long-term trend model CV
t_0 <- Sys.time()
finres <- lapply(
  X       = cv_period,
  FUN     = CVscenario,
  form    = form_flexlt,
  initials = mod3$mode$theta
)
t_1 <- Sys.time()
print(t_1 - t_0)  # ~9 hours

saveRDS(finres, file = "cv_mod_flexlt_poissonsti.rds")

## 10.4 Spatio-temporal interaction model CV
t_0 <- Sys.time()
finres <- lapply(
  X       = cv_period,
  FUN     = CVscenario,
  form    = form_stint,
  initials = mod4$mode$theta
)
t_1 <- Sys.time()
print(t_1 - t_0)  # ~14 hours

saveRDS(finres, file = "cv_mod_stint_poissonsti.rds")

## ---------------------------------------------------------
## 11. Parallel CV for spatio-temporal interaction model (Windows)
## ---------------------------------------------------------

# Number of cores to use (adjust according to available hardware)
ncores <- 4

# Create a PSOCK cluster (works on Windows)
cl_inla <- makeCluster(ncores, methods = FALSE)

# Initial values for hyperparameters (from fitted spatio-temporal model)
init <- mod4$mode$theta

# CV horizons (weeks ahead)
k <- cv_period

# Wrapper to run one CV scenario (for a given horizon k)
par.fun <- function(k) {
  CVscenario(mon = k, form = form_stint, initials = init)
}

# Load required packages on each worker
clusterEvalQ(cl_inla, {
  library(dplyr)
  library(sf)
  library(lubridate)
  library(INLA)
  library(tidyr)
  library(stringr)
  library(spdep)
})

# Export required objects/functions to all workers
clusterExport(
  cl_inla,
  c("runCV", "SelectWeeks", "CVscenario", "crossval",
    "hyper.iid", "hyper.ar", "hyper.bym",
    "par.fun", "dat", "form_stint", "k", "init")
)

# Run parallel CV
t_0 <- Sys.time()
outpar <- parLapply(cl = cl_inla, X = k, fun = par.fun)
t_1 <- Sys.time()
print(t_1 - t_0)  # ~3 days (depending on machine)

# Shut down the cluster
stopCluster(cl_inla)

# Save parallel CV results
saveRDS(outpar, file = "cv_mod_stint_poissonsti_parallel.rds")



#################################################################################
#################################################################################
#################################################################################
#################################################################################
#################################################################################
