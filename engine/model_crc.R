# model_crc.R
# Colorectal cancer screening model: Markov cohort with tunnel states.
# This file moves people between states. Costs, QALYs and the ICER are in cea_crc.R.
# Structure follows the DARTH coding framework (Alarid-Escudero et al., 2023).
#
# Run from the repo root (open cancer-screening-cea.Rproj first):
#   source("engine/model_crc.R")

source("engine/load_inputs.R")

# 01 Setup ----
l_params <- load_inputs(cancer = "CRC")
lt       <- load_life_table()

#* The 7 health states are the same as before: Healthy, Preclinical, Localized,
#* Regional, Distant, Dead from cancer, Dead from other causes.
#* Costs and quality of life depend on YEARS SINCE DIAGNOSIS, but a Markov chain has
#* no memory. So each stage is split into tunnel states, like school grades:
#* Loc_1 (first year) -> Loc_2 -> ... -> Loc_5 -> Loc_6 (year 6 and later, stay here).
v_stages <- c("Loc", "Reg", "Dist")
n_tunnel <- 6
v_tunnel <- function(stage) paste0(stage, "_", 1:n_tunnel)

v_names_states <- c("H", "Pre",
                    v_tunnel("Loc"), v_tunnel("Reg"), v_tunnel("Dist"),
                    "D_can", "D_oth")
n_states <- length(v_names_states)      # 22 = 2 + 3 stages x 6 years + 2

v_names_str <- c("Usual care", "Usual care + device")

n_age_init <- l_params$n_age_init
n_cycles   <- l_params$n_age_max - n_age_init   # 50 cycles: age 50 to 100

# 02 Helper: other-cause death probability at a given age ----
get_qx <- function(age, lt) {
  age <- min(age, max(lt$age))          # ages past the table use the last row
  lt$qx[lt$age == age]
}

# 03a Cancer onset (Healthy -> Preclinical) by age ----
#* If calibrated values exist, onset grows exponentially with age:
#*   p_on(age) = a * exp(b * (age - starting age))
#* Otherwise fall back to the flat placeholder p_H_Pre.
onset_prob <- function(age, l_params) {
  a <- l_params$p_H_Pre_a
  b <- l_params$p_H_Pre_b
  if (!is.null(a) && !is.na(a) && !is.null(b) && !is.na(b)) {
    min(0.5, a * exp(b * (age - l_params$n_age_init)))
  } else {
    l_params$p_H_Pre
  }
}

# 03b Transition matrix for one age and one strategy ----
#* Order of events within a year (competing risks, DARTH style):
#*   1. Other-cause death happens first, with probability q (from the life table).
#*   2. Survivors face the cancer transitions.
#*   3. In the Preclinical state, screening comes before symptoms.
make_P <- function(age, strategy, l_params, lt) {
  p_on <- onset_prob(age, l_params)
  with(l_params, {
    q <- get_qx(age, lt)

    # Chance a person with preclinical cancer is caught by screening this year
    #* Screening stops after the last recommended age for each test
    p_det_usual <- if (age <= age_stop_usual) uptake_usual * sens_usual else 0
    if (strategy == "Usual care") {
      p_det <- p_det_usual
    } else {
      p_det_device <- if (age <= age_stop_device) uptake_device * sens_device else 0
      #* Assumption: FIT and the device catch cancers independently
      p_det <- 1 - (1 - p_det_usual) * (1 - p_det_device)
    }

    # Stage at clinical diagnosis, rescaled to sum to 1 (unknown stage dropped)
    v_stage <- c(s_Loc, s_Reg, s_Dist) / (s_Loc + s_Reg + s_Dist)
    # Stage of screen-detected cancers
    v_stage_screen <- c(s_screen_Loc, (1 - s_screen_Loc) * v_stage[2:3] / sum(v_stage[2:3]))

    P <- matrix(0, n_states, n_states,
                dimnames = list(v_names_states, v_names_states))

    # From Healthy
    P["H", "D_oth"] <- q
    P["H", "Pre"]   <- (1 - q) * p_on
    P["H", "H"]     <- (1 - q) * (1 - p_on)

    # From Preclinical (new diagnoses enter the first tunnel year)
    v_first_year <- paste0(v_stages, "_1")
    p_symptoms <- (1 - p_det) * p_Pre_Clin       # missed by screening, then symptoms
    P["Pre", "D_oth"]                 <- q
    P["Pre", v_first_year]            <- (1 - q) * (p_det * v_stage_screen +
                                                    p_symptoms * v_stage)
    P["Pre", "Pre"]                   <- (1 - q) * (1 - p_det - p_symptoms)

    # From each clinical stage: die, or survive into the next year since diagnosis
    # (no stage progression after diagnosis; year 6 and later stays in place)
    for (stage in v_stages) {
      p_d <- get(paste0("p_", stage, "_D"))
      v_t <- v_tunnel(stage)
      for (k in 1:n_tunnel) {
        k_next <- min(k + 1, n_tunnel)
        P[v_t[k], "D_oth"]     <- q
        P[v_t[k], "D_can"]     <- (1 - q) * p_d
        P[v_t[k], v_t[k_next]] <- (1 - q) * (1 - p_d)
      }
    }

    # Dead states are absorbing
    P["D_can", "D_can"] <- 1
    P["D_oth", "D_oth"] <- 1
    P
  })
}

# 04 Check a matrix is valid ----
check_P <- function(P, label = "") {
  if (any(P < 0 | P > 1)) stop("Probabilities outside [0, 1] in ", label)
  if (any(abs(rowSums(P) - 1) > 1e-10)) stop("Rows do not sum to 1 in ", label)
  invisible(TRUE)
}

# 05 Run the cohort for one strategy ----
#* Returns the cohort trace: one row per cycle (age), one column per state.
#* Attribute "dx" = new diagnoses (screen-detected + symptomatic) at each age.
run_cohort <- function(strategy, l_params, lt) {
  m_M <- matrix(0, n_cycles + 1, n_states,
                dimnames = list(paste("age", n_age_init + 0:n_cycles), v_names_states))
  m_M[1, "H"] <- 1                                  # everyone starts healthy at 50
  v_dx <- setNames(numeric(n_cycles), n_age_init + 0:(n_cycles - 1))
  for (t in 1:n_cycles) {
    P <- make_P(n_age_init + t - 1, strategy, l_params, lt)
    check_P(P, paste(strategy, "age", n_age_init + t - 1))
    m_M[t + 1, ] <- m_M[t, ] %*% P                  # same step as the tutorial
    v_dx[t] <- m_M[t, "Pre"] * sum(P["Pre", paste0(v_stages, "_1")])
  }
  attr(m_M, "dx") <- v_dx
  m_M
}

#* Adds the tunnel years back together, giving the familiar 7 states
collapse_trace <- function(m) {
  cbind(m[, c("H", "Pre")],
        sapply(v_stages, function(stage) rowSums(m[, v_tunnel(stage)])),
        m[, c("D_can", "D_oth")])
}

l_m_M <- lapply(v_names_str, run_cohort, l_params = l_params, lt = lt)
names(l_m_M) <- v_names_str

# 06 Quick look ----
if (sys.nframe() == 0 || interactive()) {
  cat("\nPreclinical row at age 50 (this is the row screening changes):\n")
  print(round(sapply(v_names_str, function(s) {
    make_P(50, s, l_params, lt)["Pre", c("Pre", paste0(v_stages, "_1"), "D_oth")]
  }), 4))

  cat("\nWhere the cohort ends up by age 100 (per 100,000 people):\n")
  end <- sapply(l_m_M, function(m) round(m[n_cycles + 1, c("D_can", "D_oth")] * 1e5))
  print(end)
}
