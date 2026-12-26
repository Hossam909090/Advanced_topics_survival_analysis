
library(dplyr)
library(survival)
library(ggplot2)

set.seed(12345)

n <- 500

adtte <- data.frame(
  USUBJID = sprintf("SUBJ%03d", 1:n),
  TRT01P = sample(
    c("Control", "Experimental"),
    n, replace = TRUE
  ),
  STAGE = sample(
    c("Early", "Advanced"),
    n, replace = TRUE
  )
)

# Baseline hazard differs by disease stage
# Control group hazard:
# Early stage = 0.002
# Advanced stage = 0.005

baseline_hazard <- ifelse(
  adtte$STAGE == "Early",
  0.002,
  0.005
)

# True treatment HR = 0.70
treatment_hr <- ifelse(
  adtte$TRT01P == "Experimental",
  0.70,
  1
)

# Simulate event times using exponential distribution
adtte$event_time <- rexp(
  n,
  rate = baseline_hazard * treatment_hr
)

# Simulate censoring times
adtte$censor_time <- runif(n, 100, 1000)

# Observed follow-up time
adtte$AVAL <- pmin(
  adtte$event_time,
  adtte$censor_time
)

# ADTTE censoring indicator:
# 0 = Event
# 1 = Censored

adtte$CNSR <- as.integer(
  adtte$event_time > adtte$censor_time
)

# Add ADTTE parameter information
adtte <- adtte %>%
  mutate(
    PARAMCD = "PFS",
    PARAM = "Progression-Free Survival"
  ) %>%
  select(
    USUBJID, PARAMCD, PARAM,
    AVAL, CNSR, TRT01P, STAGE
  )

head(adtte)

### Unstratified


cox_unstratified <- coxph(
  Surv(AVAL, 1 - CNSR) ~ TRT01P,
  data = adtte
)

summary(cox_unstratified)

### Covariate-adjusted

cox_adjusted <- coxph(
  Surv(AVAL, 1 - CNSR) ~ TRT01P + STAGE,
  data = adtte
)

summary(cox_adjusted)


### Stratified

cox_stratified <- coxph(
  Surv(AVAL, 1 - CNSR) ~ TRT01P + strata(STAGE),
  data = adtte
)

summary(cox_stratified)
