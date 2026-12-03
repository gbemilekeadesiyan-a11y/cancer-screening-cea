# calibrate_crc.R
# Calibrates colorectal cancer onset (Healthy -> Preclinical) to SEER targets.
#
# Idea: nobody can observe when hidden cancer starts, so we tune the onset rate
# until what the model produces (diagnoses, and the ages they happen at)
# matches what SEER observed.
#
# Onset rises with age:  p_on(age) = a * exp(b * (age - 50))
# Two knobs (a, b), two kinds of target (how many cancers, and at what ages).
#
# Run from the repo root:  source("engine/calibrate_crc.R")

source("engine/model_crc.R")

# 01 Targets (from Francis's biology sheet, CRC tab) ----
#* Target 1: lifetime risk of diagnosis from age 50, for people alive at 50.
#*   SEER lifetime risk from birth = 3.9% (2021 to 2023).
#*   Share of cases diagnosed at 50+ is about 84.35% (half of the 45 to 54 group counted as 50+).
#*   Share of people alive at 50 = 93,113 / 100,000 (life table lx).
#*   So risk from 50 is about 0.039 * 0.8435 / 0.93113 = 3.53%.
target_lifetime <- 0.039 * 0.8435 / 0.93113

#* Target 2: share of 50+ diagnoses in each age group (SEER 21, 2019 to 2023).
#*   APPROXIMATION: these are cross-sectional shares of the whole population,
#*   not a single cohort. Replace with SEER*Explorer age-specific rates when
#*   Francis downloads them (Still_To_Get sheet).
v_groups <- list("50-54" = 50:54, "55-64" = 55:64, "65-74" = 65:74,
                 "75-84" = 75:84, "85+" = 85:99)
v_target_share <- c(15.9 / 2, 22.3, 25.9, 18.6, 9.6)
v_target_share <- v_target_share / sum(v_target_share)

# 02 Model outputs for a given (a, b) ----
model_outputs <- function(a, b) {
  l_p <- l_params
  l_p$p_H_Pre_a <- a
  l_p$p_H_Pre_b <- b
  m <- run_cohort("Usual care", l_p, lt)     # SEER reflects today's screening
  v_dx <- attr(m, "dx")
  ages <- as.numeric(names(v_dx))
  share <- sapply(v_groups, function(g) sum(v_dx[ages %in% g])) / sum(v_dx)
  list(lifetime = sum(v_dx), share = share)
}

# 03 How far off is the model? (goodness of fit) ----
#* Sum of squared relative errors: 0 means a perfect match.
#* Target 1 gets extra weight because it's the most reliable number.
gof <- function(theta) {
  a <- exp(theta[1])               # search on log scale so a stays positive
  b <- theta[2]
  out <- model_outputs(a, b)
  err_lifetime <- (out$lifetime - target_lifetime) / target_lifetime
  err_share    <- (out$share - v_target_share) / v_target_share
  5 * err_lifetime^2 + sum(err_share^2)
}

# 04 Search for the best (a, b) ----
#* Nelder-Mead: tries points, keeps the better ones, shrinks toward the best.
start <- c(log(l_params$p_H_Pre), 0.03)
fit <- optim(start, gof, method = "Nelder-Mead",
             control = list(maxit = 2000, reltol = 1e-10))
a_hat <- exp(fit$par[1])
b_hat <- fit$par[2]
best  <- model_outputs(a_hat, b_hat)

# 05 Report ----
cat("\nCalibrated onset:  p_on(age) = a * exp(b * (age - 50))\n")
cat(sprintf("  a = %.6f   b = %.4f   (goodness of fit = %.4f)\n", a_hat, b_hat, fit$value))
cat(sprintf("  Onset risk per year: age 50 = %.4f, 65 = %.4f, 80 = %.4f\n",
            onset_prob(50, modifyList(l_params, list(p_H_Pre_a = a_hat, p_H_Pre_b = b_hat))),
            onset_prob(65, modifyList(l_params, list(p_H_Pre_a = a_hat, p_H_Pre_b = b_hat))),
            onset_prob(80, modifyList(l_params, list(p_H_Pre_a = a_hat, p_H_Pre_b = b_hat)))))

cat(sprintf("\nLifetime diagnoses from 50: model %.2f%%  vs  target %.2f%%\n",
            100 * best$lifetime, 100 * target_lifetime))
cat("\nShare of diagnoses by age group:\n")
print(round(rbind(model = best$share, target = v_target_share) * 100, 1))
cat("\nPaste a and b into inputs.csv as p_H_Pre_a and p_H_Pre_b.\n")
