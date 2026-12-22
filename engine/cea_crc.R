# cea_crc.R
# Step 3: costs, QALYs, the ICER and the break-even device price (colorectal cancer).
#
# Run from the repo root:  source("engine/cea_crc.R")
#
# What is counted
#   - Treatment costs, by stage and years since diagnosis
#   - Device tests, and the workup after a device false positive
#   - QALYs, including the small loss from a device false positive
# What is left out
#   - The cost of FIT screening and its follow-up. Both strategies pay almost the
#     same amount, so it nearly cancels. Total costs are therefore not full totals;
#     the DIFFERENCE between strategies is what to read.
#   - End-of-life costs (no sourced number yet)

source("engine/model_crc.R")

# 01 Within-cycle correction: Simpson's 1/3 rule (same as DARTH) ----
#* Needs an even number of cycles. Ours is 50.
gen_wcc_simpson <- function(n) {
  stopifnot(n %% 2 == 0)
  w <- ifelse(seq(0, n) %% 2 == 1, 4 / 3, 2 / 3)
  w[c(1, n + 1)] <- 1 / 3
  w
}

# 02 Value of one year in each state, at a given age ----
state_costs <- function(age, l_params) {
  v <- setNames(numeric(n_states), v_names_states)
  payer <- if (age >= l_params$age_medicare) 1 / l_params$c_mult_commercial else 1
  for (stage in v_stages) {
    v[v_tunnel(stage)[1]]   <- l_params[[paste0("c_", stage, "_y1")]] * payer
    v[v_tunnel(stage)[2:5]] <- l_params[[paste0("c_", stage, "_y2_5")]] * payer
  }                                                 # year 6 and later: no cost
  v
}

state_utilities <- function(l_params) {
  v <- setNames(numeric(n_states), v_names_states)
  v[c("H", "Pre")] <- l_params$u_H
  for (stage in v_stages) {
    v[v_tunnel(stage)[1:5]] <- l_params$u_H * l_params[[paste0("um_", stage)]]
    v[v_tunnel(stage)[6]]   <- l_params$u_H         # back to the healthy value
  }
  v
}

# 03 Discounted totals per person for one strategy ----
evaluate_strategy <- function(strategy, l_params, lt) {
  m     <- run_cohort(strategy, l_params, lt)
  ages  <- n_age_init + 0:n_cycles
  v_dw  <- 1 / (1 + l_params$r_disc)^(0:n_cycles)
  v_wcc <- gen_wcc_simpson(n_cycles)

  # Builds up through the year: treatment and quality of life (corrected)
  m_cost <- t(sapply(ages, state_costs, l_params = l_params))
  treat  <- sum(rowSums(m * m_cost) * v_dw * v_wcc)
  qaly   <- sum((m %*% state_utilities(l_params)) * v_dw * v_wcc)

  # Happens at one moment: device tests and false positives (not corrected)
  tests <- fp <- 0
  if (strategy != "Usual care") {
    v_q     <- sapply(ages, get_qx, lt = lt)
    offered <- ages <= l_params$age_stop_device
    v_reach <- offered * (1 - v_q) * l_params$uptake_device * v_dw
    tests   <- sum((m[, "H"] + m[, "Pre"]) * v_reach)
    fp      <- sum(m[, "H"] * v_reach) * (1 - l_params$spec_device)
  }
  c(treatment = treat,
    workup    = fp * l_params$c_followup,
    device    = tests * l_params$c_device,
    cost      = treat + fp * l_params$c_followup + tests * l_params$c_device,
    qaly      = qaly - fp * l_params$q_loss_fp,
    tests     = tests)
}

# 04 Compare the two strategies ----
run_cea <- function(l_params, lt) {
  res <- sapply(v_names_str, evaluate_strategy, l_params = l_params, lt = lt)
  d   <- res[, 2] - res[, 1]
  #* Cost is a straight line in the device price, so break-even solves directly:
  #*   price * tests + other costs = threshold * extra QALYs
  break_even <- function(wtp) {
    unname((wtp * d["qaly"] - d["treatment"] - d["workup"]) / d["tests"])
  }
  list(totals = res, diff = d, icer = unname(d["cost"] / d["qaly"]),
       price_100k = break_even(l_params$wtp),
       price_150k = break_even(l_params$wtp_high))
}

cea <- run_cea(l_params, lt)

# 05 Scenarios ----
scenario <- function(...) {
  x <- run_cea(modifyList(l_params, list(...)), lt)
  c(d_cost = unname(x$diff["cost"]), d_qaly = unname(x$diff["qaly"]), icer = x$icer,
    price_100k = x$price_100k, price_150k = x$price_150k)
}
m_scen <- rbind(
  "Base case"                               = scenario(),
  "Commercial costs at all ages"            = scenario(age_medicare = 101),
  "Medicare costs at all ages"              = scenario(age_medicare = 0),
  "People who never take FIT"               = scenario(uptake_usual = 0))

# 06 Report and save ----
cat("\nDiscounted totals per person (FIT costs left out of both):\n")
print(round(cea$totals, 4))
cat(sprintf("\nExtra cost  $%.0f    Extra QALYs  %.5f    ICER  $%s per QALY\n",
            cea$diff["cost"], cea$diff["qaly"], format(round(cea$icer), big.mark = ",")))
cat(sprintf("Break-even device price:  $%.2f at $100k per QALY,  $%.2f at $150k\n\n",
            cea$price_100k, cea$price_150k))
print(round(m_scen, 4))

write.csv(round(cea$totals, 5), "results/crc_totals.csv")
write.csv(round(m_scen, 5), "results/crc_scenarios.csv")

# Cohort by age, for charts: share of people in each state, plus new diagnoses
df_trace <- do.call(rbind, lapply(v_names_str, function(s) {
  m <- l_m_M[[s]]
  data.frame(strategy = s, age = n_age_init + 0:n_cycles, round(collapse_trace(m), 7),
             new_diagnoses = round(c(attr(m, "dx"), NA), 7), row.names = NULL)
}))
write.csv(df_trace, "results/crc_trace.csv", row.names = FALSE)
