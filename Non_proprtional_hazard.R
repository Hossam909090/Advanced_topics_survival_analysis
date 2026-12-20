#### Author: Hossam Mohamed ####


library(survival)
library(survminer)
library(ggplot2)
library(dplyr)
library(survRM2)
library(mvtnorm)

install.packages("remotes")
remotes::install_github("phe9480/rgs")
library(rgs)

set.seed(20261212)

#### Simulate data set ####

# Sample size
n <- 600

# Treatment assignment
trt <- rep(c(0, 1), each = n / 2)

# Piecewise exponential event-time simulation
simulate_event <- function(trt) {
  
  # Control hazard
  lambda_control <- 0.08
  
  # Experimental hazard before and after month 6
  lambda_early <- 0.08
  lambda_late  <- 0.035
  
  # Generate exponential waiting time
  u <- runif(1)
  
  if (trt == 0) {
    
    event_time <- -log(u) / lambda_control
    
  } else {
    
    # Cumulative hazard accumulated during first 6 months
    H6 <- lambda_early * 6
    
    if (-log(u) <= H6) {
      
      event_time <- -log(u) / lambda_early
      
    } else {
      
      # Continue accumulating hazard after month 6
      event_time <- 6 +
        (-log(u) - H6) / lambda_late
    }
  }
  
  event_time
}

# Generate event times
event_time <- sapply(trt, simulate_event)

# Administrative censoring
censor_time <- 24

# Observed follow-up
time <- pmin(event_time, censor_time)

# Event indicator: 1 = progression/death, 0 = censored
status <- as.integer(event_time <= censor_time)

# Create analysis dataset
dat <- data.frame(
  USUBJID = sprintf("SUBJ%03d", 1:n),
  TRT = trt,
  TRTA = factor(
    trt,
    levels = c(0, 1),
    labels = c("Control", "Experimental")
  ),
  AVAL = time,
  CNSR = 1 - status
)

head(dat)

table(dat$TRTA, dat$CNSR)

summary(dat$AVAL)

##This simulation uses a treatment effect that changes at month 6. 
#It does not assume that the HR is constant throughout follow-up.
#Also, the administrative censoring at month 24 is common to both groups.

#### Assessing the proportional hazards assumption ####

# 1. km curves visual inspection

# Kaplan-Meier estimates
km_fit <- survfit(
  Surv(AVAL, 1 - CNSR) ~ TRTA,
  data = dat
)

# Plot KM curves
ggsurvplot(
  km_fit,
  data = dat,
  risk.table = TRUE,
  conf.int = TRUE,
  pval = FALSE,
  xlab = "Time (months)",
  ylab = "Progression-free survival probability",
  legend.title = "Treatment",
  legend.labs = c("Control", "Experimental"),
  break.time.by = 3,
  xlim = c(0, 24),
  ggtheme = theme_bw()
)

#2. Log-minus-log survival plot


# Extract KM estimates
km_summary <- summary(km_fit)

loglog_dat <- data.frame(
  time = km_summary$time,
  surv = km_summary$surv,
  strata = km_summary$strata
)

# Inspect the dataframe
head(loglog_dat)

# Calculate log-minus-log transformation
loglog_dat <- dplyr::filter(
  loglog_dat,
  time > 0,
  surv > 0,
  surv < 1
)

loglog_dat <- dplyr::mutate(
  loglog_dat,
  log_time = log(time),
  loglog_surv = log(-log(surv))
)
ggplot(
  loglog_dat,
  aes(
    x = log_time,
    y = loglog_surv,
    color = strata
  )
) +
  geom_step(linewidth = 1) +
  labs(
    x = "Log(Time)",
    y = "Log(-Log(Survival))",
    color = "Treatment",
    title = "Log-minus-log survival plot"
  ) +
  theme_bw()

#3: Cox model with treatment-by-time interaction

# Conventional Cox model
cox_ph <- coxph(
  Surv(AVAL, 1 - CNSR) ~ TRT,
  data = dat
)

summary(cox_ph)

# Cox model with treatment-by-log(time) interaction
cox_time <- coxph(
  Surv(AVAL, 1 - CNSR) ~ TRT + tt(TRT),
  data = dat,
  tt = function(x, t, ...) {
    x * log(pmax(t, 0.01))
  }
)

summary(cox_time)

# Extract interaction p-value
interaction_p <- summary(cox_time)$coefficients[
  "tt(TRT)", "Pr(>|z|)"
]

interaction_p
#we conclude that there is statistical evidence of a time-dependent treatment effect

#4: Schoenfeld residuals: an additional diagnostic
ph_test <- cox.zph(
  cox_ph,
  transform = "km"
)

print(ph_test)

# Plot Schoenfeld residuals
plot(
  ph_test,
  var = "TRT"
)

#### RMST ####
max_followup <- dat %>%
  group_by(TRTA) %>%
  summarise(
    max_time = max(AVAL),
    .groups = "drop"
  )

max_followup

# Common restriction time
tau <- min(max_followup$max_time)

tau

# Calculate RMST using survRM2

rmst_result <- rmst2(
  time = dat$AVAL,
  status = 1 - dat$CNSR,
  arm = dat$TRT,
  tau = tau
)

# Display results
print(rmst_result)

# Extract the unadjusted results
rmst_table <- rmst_result$unadjusted.result

rmst_table

# RMST difference row
rmst_diff <- rmst_table["RMST (arm=1)-(arm=0)", ]

estimate <- rmst_diff["Est."]
lower_ci <- rmst_diff["lower .95"]
upper_ci <- rmst_diff["upper .95"]

se <- (upper_ci - lower_ci) / (2 * qnorm(0.975))
# Calculate Z statistic
z_rmst <- as.numeric(estimate / se)

## If the hypothesis is that experimental arm is superior to control arm then use the below code to get one sided p-value

# One-sided p-value: experimental treatment is superior
p_one_sided <- pnorm(
  z_rmst,
  lower.tail = FALSE
)

# Report
rmst_summary <- data.frame(
  Tau = tau,
  RMST_difference = as.numeric(estimate),
  SE = as.numeric(se),
  Z = z_rmst,
  One_sided_p = p_one_sided
)

rmst_summary

#### MaxCombo test ####
# Add startification variable to the data
dat$STRATA <- factor(
  sample(
    c("High risk", "Low risk"),
    size = nrow(dat),
    replace = TRUE
  )
)


# MaxCombo with four FH weighting schemes

maxcombo_result <- rgs::wlr.maxcombo(
  time  = dat$AVAL,
  event = 1 - dat$CNSR,
  group = dat$TRT,
  strata1 = dat$STRATA,
  rho   = c(0, 1, 0, 1),
  gamma = c(0, 0, 1, 1),
  tau   = NULL,
  s.tau = c(0, 0, 0, 0),
  f.ws  = NULL,
  side  = "one.sided"
)
# Individual test statistics and MaxCombo results
maxcombo_result$test.results

# Correlation matrix
maxcombo_result$corr

# Display all four individual statistics
maxcombo_result$test.results

# Extract MaxCombo statistic and p-value
maxcombo_summary <- maxcombo_result$test.results %>%
  filter(test.side == 1) %>%
  select(z.max, p)

maxcombo_summary


#### time-dependent HRs  ####
cox_time <- coxph(
  Surv(AVAL, 1 - CNSR) ~ TRT + tt(TRT),
  data = dat,
  tt = function(x, t, ...) {
    x * log(pmax(t, 0.01))
  }
)

summary(cox_time)

beta1 <- coef(cox_time)["TRT"]
beta2 <- coef(cox_time)["tt(TRT)"]

times <- c(1, 3, 6, 12, 18, 24)

HR <- exp(
  beta1 + beta2 * log(times)
)

data.frame(
  Time = times,
  HR = HR
)

# Adding 95% CI


V <- vcov(cox_time)

logHR <- beta1 +
  beta2 * log(times)

se_logHR <- sqrt(
  V["TRT", "TRT"] +
    log(times)^2 * V["tt(TRT)", "tt(TRT)"] +
    2 * log(times) * V["TRT", "tt(TRT)"]
)

HR_results <- data.frame(
  Time = times,
  HR = exp(logHR),
  Lower_CI = exp(logHR - 1.96 * se_logHR),
  Upper_CI = exp(logHR + 1.96 * se_logHR)
)

HR_results
