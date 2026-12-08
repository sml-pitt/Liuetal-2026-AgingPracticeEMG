library(lme4)
library(lmerTest)
library(effectsize)

my_data <- read.csv("/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/Code_NIRS_Automaticity/+emgAnalysis/temp_matlab_to_r_data.csv")
my_data$Group   <- as.factor(my_data$Group)
my_data$Visit   <- as.factor(my_data$Visit)
my_data$Subject <- as.factor(my_data$Subject)

m <- lmer(Beta ~ Group * Visit + (1|Subject),
          data = my_data, REML = TRUE)

# --- Effect sizes ---
eta  <- as.data.frame(eta_squared(m))
omg_sqrd <- as.data.frame(omega_squared(m))
cohf <- as.data.frame(cohens_f(m))

out_fx <- data.frame(
  Term             = eta$Parameter,
  Eta2_partial     = eta$Eta2_partial,
  Eta2_CI_low      = eta$CI_low,
  Eta2_CI_high     = eta$CI_high,
  Omega2_partial   = omg_sqrd$Omega2_partial,
  Omega2_CI_low    = omg_sqrd$CI_low,
  Omega2_CI_high   = omg_sqrd$CI_high,
  Cohens_f         = cohf$Cohens_f,
  Cohens_f_CI_low  = cohf$CI_low,
  Cohens_f_CI_high = cohf$CI_high
)
write.csv(out_fx, "/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/Code_NIRS_Automaticity/+emgAnalysis/temp_r_effect_sizes.csv", row.names = FALSE)

# --- Beta estimates (fixed effects from lmerTest summary) ---
# summary(m)$coefficients gives: Estimate, Std.Error, df, t value, Pr(>|t|)
# lmerTest adds the df and p-value columns via Satterthwaite approximation
coef_tbl <- as.data.frame(summary(m)$coefficients)
coef_tbl$Term <- rownames(coef_tbl)
rownames(coef_tbl) <- NULL
names(coef_tbl) <- c("Estimate","SE","df","t_value","p_value","Term")
coef_tbl <- coef_tbl[, c("Term","Estimate","SE","df","t_value","p_value")]

# 95% CI on betas via confint (Wald intervals, fast)
ci_betas <- confint(m, method = "Wald")
# confint returns rows for random effects (.sig01, .sigma) then fixed effects
ci_fixed <- as.data.frame(ci_betas[rownames(ci_betas) %in% coef_tbl$Term, ])
ci_fixed$Term <- rownames(ci_fixed)
names(ci_fixed) <- c("CI_low","CI_high","Term")

out_beta <- merge(coef_tbl, ci_fixed, by = "Term", sort = FALSE)
# restore original row order (merge can shuffle)
out_beta <- out_beta[match(coef_tbl$Term, out_beta$Term), ]
write.csv(out_beta, "/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/Code_NIRS_Automaticity/+emgAnalysis/temp_r_betas.csv", row.names = FALSE)

cat("R_DONE\n")
