# 1. fit the model --------------------------------------------------------
library(DHARMa)
library(performance)
library(glmmTMB)
library(nlme)
#First determining if AR1 helps at all
model_gaussian <- tryCatch(
  lme(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit,
    random      = ~ 1 + Reactive + Contextual | subject,
    data        = dat,
    method      = "REML",
    control     = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
  ),
  error = function(e) { warning("nlme failed for ", m, ": ", e$message); NULL }
)

model_gaussian_ar1 <- tryCatch(
  lme(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit,
    random      = ~ 1 + Reactive + Contextual | subject,
    correlation = corAR1(form = ~ 1 | subject/visit),
    data        = dat,
    method      = "REML",
    control     = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
  ),
  error = function(e) { warning("nlme failed for ", m, ": ", e$message); NULL }
)


# check residuals and acf -------------------------------------------------
check_model(model_gaussian)
acf(residuals(model_gaussian))
check_model(model_gaussian_ar1)
acf(residuals(model_gaussian_ar1))
r2(model_gaussian)
r2(model_gaussian_ar1)
AIC(model_gaussian)
AIC(model_gaussian_ar1)
#conclusion: AR1 had lower AIC, but also lower R2 than the standard model, the ACF plot showed no improvements
#The residual homoscedasticity and linearity showed no difference.

# try the DHARMa, only works with GLMMTMB, so fit the equivalenet in glmmTMB -------------------------------------------------
model_gaussian_glmm <- tryCatch(
  glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual  || subject),
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = TRUE
  ),
  error = function(e) { warning("glmmTMB t failed for ", m, ": ", e$message); NULL }
)
summary(model_gaussian_glmm)
vc <- VarCorr(model_gaussian_glmm)
print(vc$cond) #look at cov of random effect
#this fits diagonal cov in random effect only, the resulting AIC is slightly higher than model_gaussian (10 difference)
#R2 is slightly worse (<0.01 difference)

model_gaussian_glmm_full <- tryCatch(
  glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual  | subject),
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = TRUE
  ),
  error = function(e) { warning("glmmTMB t failed for ", m, ": ", e$message); NULL }
)
vc <- VarCorr(model_gaussian_glmm_full)
print(vc$cond) #look at cov of random effect
#this did converge and yes the | vs || gives diagonal vs full covaraince matrix
#this leads to the same results as model_gaussian

model_gaussian_ar1_glmm <- tryCatch(
  glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual  | subject) +
      ar(time_point + 0 | subject/visit),
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = TRUE
  ),
  error = function(e) { warning("glmmTMB t failed for ", m, ": ", e$message); NULL }
)
vc <- VarCorr(model_gaussian_ar1_glmm)
print(vc$cond) #look at cov of random effect
#this will fail to converge

simulationOutput <- simulateResiduals(fittedModel = model_gaussian_glmm_full, plot = F)
plot(simulationOutput)
testDispersion(simulationOutput)
# checks if a GLM/GLMM model's residuals show more (over) or less (under) variance than expected, 
# indicating incorrect distributional assumptions. Look for a p-value < 0.05 (indicating significant 
# dispersion issues) and a ratio of variance/mean > 1 (overdispersion) or < 1 (underdispersion).
# figure looks for the redline should be in the middle ish.

testDispersion(model_gaussian_ar1_glmm)
simulationOutput <- simulateResiduals(fittedModel = model_gaussian_ar1_glmm, plot = F)
testDispersion(simulationOutput)
plot(simulationOutput)
#no difference in plots, disperse is slightly worse in AR1 model, but p still > 0.05

testDispersion(model_gaussian_glmm)
simulationOutput <- simulateResiduals(fittedModel = model_gaussian_glmm, plot = F)
testDispersion(simulationOutput)
plot(simulationOutput)
#same violations of normality but now also had outliers. dispersion is less

## overall conclusion, adding AR1 made no difference in the model fitting diagnostics (normality, homoscedasticity)
#simualted residual dispersion, no improvements in ACF as well. No difference in R2
#the only change is that AIC and BIC is lower in the AR1 model
#conclude that the AR1 term was not the solution
