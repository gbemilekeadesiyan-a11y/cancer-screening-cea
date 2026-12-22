# sensitivity_crc.R
# One-way sensitivity analysis: change one input at a time from its low to its high
# value (columns in inputs.csv) and record the break-even device price.
# Writes results/crc_tornado_data.csv, ready to plot as a tornado.
#
# Run from the repo root:  source("engine/sensitivity_crc.R")   (takes about a minute)

source("engine/cea_crc.R")
source("engine/calibrate_crc.R")

# 01 Recalibrate onset for a changed input ----
#* These inputs change how many cancers usual care finds, so onset must be
#* retuned or the model would stop matching SEER.
v_recalibrate <- c("p_Pre_Clin", "uptake_usual", "sens_usual")

recalibrate <- function(l_p) {
  f <- function(theta) {
    l_q <- modifyList(l_p, list(p_H_Pre_a = exp(theta[1]), p_H_Pre_b = theta[2]))
    v_dx <- attr(run_cohort("Usual care", l_q, lt), "dx")
    ages <- as.numeric(names(v_dx))
    share <- sapply(v_groups, function(g) sum(v_dx[ages %in% g])) / sum(v_dx)
    5 * (sum(v_dx) / target_lifetime - 1)^2 + sum((share / v_target_share - 1)^2)
  }
  o <- optim(c(log(l_params$p_H_Pre_a), l_params$p_H_Pre_b), f,
             control = list(maxit = 500, reltol = 1e-8))
  modifyList(l_p, list(p_H_Pre_a = exp(o$par[1]), p_H_Pre_b = o$par[2]))
}

# 02 What to vary ----
v_labels <- c(sens_device  = "Device sensitivity",
              spec_device  = "Device specificity",
              p_Pre_Clin   = "Yearly chance hidden cancer causes symptoms",
              s_screen_Loc = "Share of screen-found cancers caught early",
              uptake_usual = "Yearly FIT uptake",
              sens_usual   = "FIT sensitivity",
              u_H          = "Healthy quality weight",
              c_followup   = "False-positive workup cost",
              q_loss_fp    = "QALYs lost per false positive",
              r_disc       = "Discount rate")
df_in  <- attr(l_params, "table")
v_cost <- grep("^c_(Loc|Reg|Dist)_", df_in$parameter, value = TRUE)

one_run <- function(params, bound) {
  rows <- df_in[match(params, df_in$parameter), ]
  l_p  <- modifyList(l_params, setNames(as.list(as.numeric(rows[[bound]])), params))
  if (any(params %in% v_recalibrate)) l_p <- recalibrate(l_p)
  run_cea(l_p, lt)$price_100k
}
one_row <- function(label, params) {
  rows <- df_in[match(params, df_in$parameter), ]
  single <- length(params) == 1
  data.frame(input = label,
             low_value  = if (single) as.character(rows$low)  else "-25%",
             high_value = if (single) as.character(rows$high) else "+25%",
             price_at_low  = one_run(params, "low"),
             price_at_high = one_run(params, "high"),
             range_type = if (any(grepl("ILLUSTRATIVE", rows$notes))) "illustrative" else "sourced")
}

# 03 Run and save ----
df_tornado <- do.call(rbind, c(
  lapply(names(v_labels), function(p) one_row(v_labels[[p]], p)),
  list(one_row("Treatment costs", v_cost))))
df_tornado$base_price <- cea$price_100k
df_tornado$swing <- abs(df_tornado$price_at_high - df_tornado$price_at_low)
df_tornado <- df_tornado[order(-df_tornado$swing), ]
v_num <- c("price_at_low", "price_at_high", "base_price", "swing")
df_tornado[v_num] <- round(df_tornado[v_num], 2)
write.csv(df_tornado, "results/crc_tornado_data.csv", row.names = FALSE)
print(df_tornado, row.names = FALSE)
