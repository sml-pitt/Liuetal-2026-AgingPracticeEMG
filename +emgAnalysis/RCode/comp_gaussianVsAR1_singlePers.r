# 1. fit the model --------------------------------------------------------
library(DHARMa)
library(performance)
library(glmmTMB)
library(nlme)
#First determining if AR1 helps at all
model_gaussian <- tryCatch(
  lme(
    EarlyAda ~ Reactive * visit + Contextual * visit,
    random      = ~ 1 + Reactive + Contextual | subject,
    data        = dat,
    method      = "REML",
    control     = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
  ),
  error = function(e) { warning("nlme failed for ", m, ": ", e$message); NULL }
)

model_gaussian_ar1 <- tryCatch(
  lme(
    EarlyAda ~ Reactive * visit + Contextual *  visit,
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
check_model(model_gaussian_ar1)

acf(residuals(model_gaussian))
acf(residuals(model_gaussian_ar1))

r2(model_gaussian)
r2(model_gaussian_ar1)

AIC(model_gaussian)
AIC(model_gaussian_ar1)
#conclusion: AR1 had lower AIC, but also lower R2 than the standard model, the ACF plot showed no improvements (actually got worse)
#The residual homoscedasticity and linearity showed no difference.

# try the DHARMa, only works with GLMMTMB, so fit the equivalenet in glmmTMB -------------------------------------------------
model_gaussian_glmm_full <- tryCatch(
  glmmTMB(
    EarlyAda ~ Reactive * visit + Contextual *  visit,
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
    EarlyAda ~ Reactive * visit + Contextual * visit + 
      ar(time_point + 0 | visit),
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
simulationOutput <- simulateResiduals(fittedModel = model_gaussian_ar1_glmm, plot = F)

plot(simulationOutput)
plot(simulationOutput)

testDispersion(simulationOutput)
testDispersion(simulationOutput)
#AR1 here cannot be fitted with 1 person as the ar1 term was not meaningful
