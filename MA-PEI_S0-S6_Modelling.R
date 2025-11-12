suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(deSolve)
  library(ggplot2); library(tidyr); library(stringr)
})


# 0) Age groups and population

age_labels <- c("1-19","20-44","45-64","65-84","85+")
pop_share  <- c(0.179, 0.347, 0.287, 0.169, 0.0174)
pop_share  <- pop_share / sum(pop_share)
N_total    <- 5.7e6
Na         <- length(age_labels)
N_age      <- pop_share * N_total
wpop       <- N_age / sum(N_age)


# 1) Contact matrix C (per-person per-day; row/col order matches age groups)

Cmat <- matrix(
  c(
    9.70264901, 3.35486291, 2.15967699, 0.65165559, 0.58582070,
    3.35486291, 9.94226928, 4.52715331, 0.89561143, 0.52335989,
    2.15967699, 4.52715331, 4.45220709, 0.84636663, 0.51612684,
    0.65165559, 0.89561143, 0.84636663, 0.86507231, 0.36052225,
    0.58582070, 0.52335989, 0.51612684, 0.36052225, 0.24505903
  ), nrow = Na, byrow = TRUE,
  dimnames = list(age_labels, age_labels)
)


# 2) Natural history parameters

incu_days  <- 2
sigma      <- 1 / incu_days                    # E -> I

infec_days <- c(5.0, 5.0, 5.5, 6.0, 6.5)       # Infectious period (days)
gamma_a    <- 1 / infec_days                   # I -> R (non-hospitalised)

los_H   <- c(5, 6, 7, 8, 10)                   # Length of stay in hospital (days)
H_out   <- 1 / los_H                           # Total outflow rate from H

omega_mean_days <- 365                         # Mean waning time for infection-derived immunity
omega_a <- rep(1 / omega_mean_days, Na)


# 3) IHR: Infection -> Hospitalisation (user-specified)

r_target_a <- c(0.005, 0.003, 0.005, 0.02, 0.20)   # 1–19, 20–44, 45–64, 65–84, 85+
ph_base <- (r_target_a * gamma_a) / pmax(1 - r_target_a, 1e-12)  # daily hospitalisation rate


# 4) IFR: Infection -> Death (assignment “CFR” used here as IFR)

IFR_a <- c(0.00010, 0.000241, 0.000562, 0.00175, 0.0476)

# p_d: probability of death after hospitalisation (HFR), inferred from IFR; truncated to [0, 0.999]
compute_pd_from_IFR <- function(IFR_a, gamma_a, ph_base) {
  pd <- IFR_a * (ph_base + gamma_a) / pmax(ph_base, 1e-12)
  pmin(pmax(pd, 0), 0.999)
}
p_d_a <- compute_pd_from_IFR(IFR_a, gamma_a, ph_base)


# 5) Transmission rate β calibration: R0 and spectral radius ρ(C)
#    R0 ≈ ρ( β·C·diag(1/(gamma+ph)) )

R0   <- 1.4
rhoC <- max(Re(eigen(Cmat, only.values = TRUE)$values))

gamma_eff_a   <- gamma_a + ph_base
gamma_eff_bar <- sum(wpop * gamma_eff_a)
beta_base     <- R0 * gamma_eff_bar / rhoC

K <- beta_base * Cmat %*% diag(1/as.numeric(gamma_eff_a))
R0_check <- max(Re(eigen(K, only.values = TRUE)$values))

message(sprintf("Target R0=%.2f | rho(C)=%.3f | beta=%.6f | Implied R0=%.3f",
                R0, rhoC, beta_base, R0_check))


# 6) Consistency check: IFR_pred ≈ IHR * p_d

check_tbl <- tibble(
  age_group  = age_labels,
  IHR        = r_target_a,
  IFR_input  = IFR_a,
  p_d        = round(p_d_a, 6),
  IFR_pred   = round(r_target_a * p_d_a, 6),
  rel_error  = round((r_target_a * p_d_a - IFR_a) / pmax(IFR_a, 1e-12), 3),
  flag       = ifelse(abs((r_target_a * p_d_a - IFR_a) / pmax(IFR_a, 1e-12)) > 0.05, "CHECK", "OK")
)
print(check_tbl)


# 7) Importation configuration (default ON)

import_on       <- TRUE                 # global switch
imp_mode        <- "E"                  # "E": imported into E; "I": imported into I
imp_rate_total  <- 15                   # total imported cases per day
imp_age_idx     <- which(age_labels %in% c("20-44","45-64"))  # working-age groups
imp_alloc       <- NULL                 # NULL: allocate by population share in target ages


# 8) Pack parameters into par

par <- list(
  Na = Na, N_age = N_age, Cmat = Cmat,
  beta = beta_base,
  sigma = sigma,
  gamma_a = gamma_a,
  ph_base = ph_base,
  H_out   = H_out,
  p_d_a   = p_d_a,
  omega_a = omega_a,
  # importation
  import_on = import_on,
  imp_mode = imp_mode,
  imp_rate_total = imp_rate_total,
  imp_age_idx = imp_age_idx,
  imp_alloc = imp_alloc
)


# 9) ODE: H→D + R→S (waning) + importation

rhs_S0_HD_waning_imp <- function(t, state, par) {
  with(as.list(par), {
    idx <- function(name) seq.int(map[[name]][1], map[[name]][2])
    
    S      <- state[idx("S")]
    E      <- state[idx("E")]
    I      <- state[idx("I")]
    H      <- state[idx("H")]
    R      <- state[idx("R")]
    D      <- state[idx("D")]
    CumInf <- state[idx("CumInf")]
    CumD   <- state[idx("CumD")]
    
    eps <- 1e-12
    N_alive <- S + E + I + H + R
    
    # Frequency-dependent FOI
    lambda <- beta * (Cmat %*% (I / pmax(N_alive, eps)))
    
    # Core flows
    new_E  <- as.numeric(S * lambda)
    E_to_I <- sigma * E
    H_to_R <- (1 - p_d_a) * H_out * H
    H_to_D <- p_d_a       * H_out * H
    R_to_S <- omega_a * R
    
    # Importation (fixed daily inflow)
    dS_imp <- dE_imp <- dI_imp <- rep(0, Na)
    if (isTRUE(import_on) && !is.null(imp_rate_total) && imp_rate_total > 0) {
      tgt <- imp_age_idx
      if (length(tgt)) {
        # Allocation weights for importation
        if (!is.null(imp_alloc)) {
          w_imp <- imp_alloc / sum(imp_alloc)
        } else {
          w_imp <- N_age[tgt] / sum(N_age[tgt])
        }
        imp_vec <- rep(0, Na)
        imp_vec[tgt] <- imp_rate_total * w_imp
        
        # Mass balance: subtract from S
        dS_imp <- -imp_vec
        if (!is.null(imp_mode) && imp_mode == "I") {
          dI_imp <-  imp_vec
        } else {
          dE_imp <-  imp_vec
        }
      }
    }

    
    # ODE system
    dS      <- - new_E + R_to_S + dS_imp
    dE      <-   new_E - E_to_I + dE_imp
    dI      <-   E_to_I - gamma_a * I - ph_base * I + dI_imp
    dH      <-   ph_base * I - H_out * H
    dR      <-   gamma_a * I + H_to_R - R_to_S
    dD      <-   H_to_D
    dCumInf <-   E_to_I
    dCumD   <-   H_to_D
    
    list(c(dS, dE, dI, dH, dR, dD, dCumInf, dCumD))
  })
}


# 10) Solver for S0 (with importation and waning)

run_S0_HD_waning_imp <- function(par, I0 = 50, E0 = 35, t_max = 1095, dt = 0.25,
                                 method = "lsoda", atol = 1e-8, rtol = 1e-8) {
  Na    <- par$Na
  times <- seq(0, t_max, by = dt)
  
  # Initial conditions: distribute E0/I0 by population weights
  w    <- par$N_age / sum(par$N_age)
  E0_v <- E0 * w
  I0_v <- I0 * w
  S0   <- par$N_age - E0_v - I0_v
  
  init <- c(S0, E0_v, I0_v, rep(0, Na), rep(0, Na), rep(0, Na), rep(0, Na), rep(0, Na))
  names(init) <- paste0(rep(c("S","E","I","H","R","D","CumInf","CumD"), each = Na),
                        "_", rep(1:Na, times = 8))
  
  map <- list(
    S      = c(1, Na),
    E      = c(Na+1, 2*Na),
    I      = c(2*Na+1, 3*Na),
    H      = c(3*Na+1, 4*Na),
    R      = c(4*Na+1, 5*Na),
    D      = c(5*Na+1, 6*Na),
    CumInf = c(6*Na+1, 7*Na),
    CumD   = c(7*Na+1, 8*Na)
  )
  par2 <- par; par2$map <- map
  
  out <- ode(y = init, times = times, func = rhs_S0_HD_waning_imp, parms = par2,
             method = method, atol = atol, rtol = rtol)
  as.data.frame(out)
}


# 11) Run baseline S0 with importation

res_S0_imp <- run_S0_HD_waning_imp(par)


# 12) Diagnostics and summary for S0

# Aggregate compartments
S <- rowSums(res_S0_imp[grepl("^S_",  names(res_S0_imp))])
E <- rowSums(res_S0_imp[grepl("^E_",  names(res_S0_imp))])
I <- rowSums(res_S0_imp[grepl("^I_",  names(res_S0_imp))])
H <- rowSums(res_S0_imp[grepl("^H_",  names(res_S0_imp))])
R <- rowSums(res_S0_imp[grepl("^R_",  names(res_S0_imp))])
D <- rowSums(res_S0_imp[grepl("^D_",  names(res_S0_imp))])
CumInf <- rowSums(res_S0_imp[grepl("^CumInf_", names(res_S0_imp))])

N0 <- S[1] + E[1] + I[1] + H[1] + R[1] + D[1]
Nt <- S + E + I + H + R + D

cat("Mass conservation drift (min..max):",
    round(min(Nt - N0)), "~", round(max(Nt - N0)), "\n")

attack_rate <- tail(CumInf,1) / N0
peak_I_t    <- res_S0_imp$time[which.max(I)]
peak_I_val  <- max(I)
peak_H_t    <- res_S0_imp$time[which.max(H)]
peak_H_val  <- max(H)

cat("Final attack rate:", round(attack_rate, 3), "\n")
cat("Peak I:", round(peak_I_val), "at day", peak_I_t, "\n")
cat("Peak H:", round(peak_H_val), "at day", peak_H_t, "\n")
cat("Peak H per 10k pop:", round(1e4 * peak_H_val / N0, 1), "\n")

overall_ifr <- tail(D,1) / tail(CumInf,1)
cat("Implied overall IFR:", signif(overall_ifr, 3), "\n")

H_beddays <- sum(0.5 * diff(res_S0_imp$time) * (head(H,-1) + tail(H,-1)))
cat("Hospital bed-days (approx):", round(H_beddays), "\n")

# 13) Plots for baseline S0

library(ggplot2)
library(viridis)
library(dplyr)
library(tidyr)

# Data prep

plot_df <- tibble(
  time = res_S0_imp$time,
  S = S, E = E, I = I, H = H, R = R, D = D
)

plot_long <- plot_df |>
  pivot_longer(
    cols = c(S, E, I, H, R, D),
    names_to = "Compartment",
    values_to = "Count"
  )

# Raw scale plot
p_SEIRHD <- ggplot(plot_long, aes(x = time, y = Count, color = Compartment)) +
  geom_line(linewidth = 0.6) +
  # Viridis discrete palette
  scale_color_viridis_d(
    option = "viridis",
    direction = 1,
    labels = c(
      "S" = "Susceptible",
      "E" = "Exposed",
      "I" = "Infectious",
      "H" = "Hospitalised",
      "R" = "Recovered",
      "D" = "Deaths"
    )
  ) +
  labs(
    title = "SEIR-H-D baseline with importation (S0 + import)",
    x = "Time (days)",
    y = "Number of individuals",
    color = "Compartment"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.8),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

print(p_SEIRHD)


library(dplyr)
library(ggplot2)
library(viridisLite)

# Compartment-specific scaling factors
scale_factors <- c(
  S = 1,
  E = 5,
  I = 5,
  H = 100,
  R = 1,
  D = 100
)

plot_long_scaled <- plot_long %>%
  mutate(
    scale_factor = scale_factors[Compartment],
    Count_scaled = Count * scale_factor
  )

# Scaled plot
p_SEIRHD_S <- ggplot(plot_long_scaled, aes(x = time, y = Count_scaled, color = Compartment)) +
  geom_line(linewidth = 0.6) +
  scale_color_viridis_d(
    option = "viridis",
    direction = 1,
    labels = c(
      "S" = "Susceptible",
      "E" = "Exposed (scaled)",
      "I" = "Infectious (scaled)",
      "H" = "Hospitalised (scaled)",
      "R" = "Recovered",
      "D" = "Deaths (scaled)"
    )
  ) +
  labs(
    title = "SEIR-H-D baseline with importation (S0 + import)",
    x = "Time (days)",
    y = "Scaled number of individuals",
    color = "Compartment"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x / 1000, "K")
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "right",
    legend.justification = "center",
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

print(p_SEIRHD_S)


library(dplyr)
library(tidyr)
library(ggplot2)
library(viridisLite)

# Daily infections / hospitalisations by age + Total
get_mat <- function(prefix) {
  cols <- grep(paste0("^", prefix, "_"), names(res_S0_imp), value = TRUE)
  as.matrix(res_S0_imp[, cols, drop = FALSE])
}
E_mat <- get_mat("E")
I_mat <- get_mat("I")

incidence_age <- sigma * E_mat                  # persons/day
admit_age     <- sweep(I_mat, 2, ph_base, `*`)  # I->H

incidence_tot <- rowSums(incidence_age)
admit_tot     <- rowSums(admit_age)

df_inc_age <- as.data.frame(incidence_age)
colnames(df_inc_age) <- age_labels
df_inc_age$time <- res_S0_imp$time

df_adm_age <- as.data.frame(admit_age)
colnames(df_adm_age) <- age_labels
df_adm_age$time <- res_S0_imp$time

df_inc_long <- df_inc_age %>%
  pivot_longer(-time, names_to = "age_group", values_to = "count") %>%
  mutate(metric = "Daily infections")

df_adm_long <- df_adm_age %>%
  pivot_longer(-time, names_to = "age_group", values_to = "count") %>%
  mutate(metric = "Daily hospital admissions")

df_inc_tot <- tibble(
  time = res_S0_imp$time,
  age_group = "Total",
  count = incidence_tot,
  metric = "Daily infections"
)
df_adm_tot <- tibble(
  time = res_S0_imp$time,
  age_group = "Total",
  count = admit_tot,
  metric = "Daily hospital admissions"
)

df_all <- bind_rows(df_inc_long, df_adm_long, df_inc_tot, df_adm_tot)

# ---- Use viridis for age groups; Total in grey ----
age_levels <- c(age_labels, "Total")
df_all$age_group <- factor(df_all$age_group, levels = age_levels)

vir_cols <- viridisLite::viridis(length(age_labels), option = "plasma")
col_map <- c(setNames(vir_cols, age_labels), "Total" = "grey50")

# ---- Plot: daily infections ----
df_infection <- df_all %>% filter(metric == "Daily infections")

p_age_daily_inf <- ggplot(df_infection, aes(x = time, y = count, color = age_group)) +
  geom_line(aes(linewidth = ifelse(age_group == "Total", 0.6, 0.6))) +
  scale_color_manual(values = col_map) +
  scale_linewidth_identity() +
  labs(
    title = "Daily infections by age group (with importation)",
    x = "Time (days)",
    y = "Number of infections per day",
    color = "Age group"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x / 1000, "K")
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.7),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

print(p_age_daily_inf)

# ---- Plot: daily hospital admissions ----
df_hosp <- df_all %>% filter(metric == "Daily hospital admissions")

p_age_daily_hosp <- ggplot(df_hosp, aes(x = time, y = count, color = age_group)) +
  geom_line(aes(linewidth = ifelse(age_group == "Total", 0.6, 0.6))) +
  scale_color_manual(values = col_map) +
  scale_linewidth_identity() +
  labs(
    title = "Daily hospital admissions by age group (with importation)",
    x = "Time (days)",
    y = "Number of admissions per day",
    color = "Age group"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.7),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

print(p_age_daily_hosp)


## Updated Table F3a: Age-specific contributions (incl. share of infections)
## Depends on: res_S0_imp, age_labels, N_age, get_mat()

library(dplyr)
library(tibble)

time <- res_S0_imp$time
Na   <- length(age_labels)

# --- Extract age-stratified compartments from model output ---
H_mat      <- get_mat("H")        # hospital occupancy by age (time x age)
D_mat      <- get_mat("D")        # deaths by age (time x age)
CumInf_mat <- get_mat("CumInf")   # cumulative infections by age (time x age)

# 1) Population shares
pop_share <- N_age / sum(N_age)

# 2) Final cumulative infections & age-specific attack rate
final_CumInf_age <- CumInf_mat[nrow(CumInf_mat), ]
attack_rate_age  <- final_CumInf_age / N_age

#    Share of infections by age
share_infections <- final_CumInf_age / sum(final_CumInf_age)

# 3) Age contributions at hospital peak
H_tot        <- rowSums(H_mat)
idx_peak_H   <- which.max(H_tot)
H_peak_age   <- H_mat[idx_peak_H, ]
share_Hpeak  <- H_peak_age / sum(H_peak_age)

# 4) Hospital bed-days by age
dt              <- diff(time)
H_beddays_age   <- colSums(0.5 * dt * (H_mat[-nrow(H_mat), ] + H_mat[-1, ]))
share_beddays   <- H_beddays_age / sum(H_beddays_age)

# 5) Share of deaths by age
D_final_age  <- D_mat[nrow(D_mat), ]
share_deaths <- D_final_age / sum(D_final_age)

# 6) Assemble Table F3a and convert to %
table_F3a <- tibble(
  `Age group`        = age_labels,
  pop_share          = pop_share,
  attack_rate        = attack_rate_age,
  share_infections   = share_infections,
  share_Hpeak        = share_Hpeak,
  share_beddays      = share_beddays,
  share_deaths       = share_deaths
) %>%
  mutate(
    `Population share (%)`           = 100 * pop_share,
    `Attack rate (%)`                = 100 * attack_rate,
    `Share of infections (%)`        = 100 * share_infections,
    `Share of hospital peak (%)`     = 100 * share_Hpeak,
    `Share of hospital bed-days (%)` = 100 * share_beddays,
    `Share of deaths (%)`            = 100 * share_deaths
  ) %>%
  select(
    `Age group`,
    `Population share (%)`,
    `Attack rate (%)`,
    `Share of infections (%)`,
    `Share of hospital peak (%)`,
    `Share of hospital bed-days (%)`,
    `Share of deaths (%)`
  ) %>%
  mutate(across(where(is.numeric), ~ round(., 1)))

print(table_F3a)

write.csv(
  table_F3a,
  file = "Table_F3a_age_specific_contributions_baseline_S0_updated.csv",
  row.names = FALSE
)



# 14) Summary table for reporting (S0)
time <- res_S0_imp$time
total_infected <- tail(CumInf, 1)
attack_rate    <- total_infected / sum(N_age)
total_deaths   <- tail(D, 1)
overall_ifr    <- total_deaths / total_infected

peak_I_day  <- time[which.max(I)]
peak_I_val  <- max(I)
peak_H_day  <- time[which.max(H)]
peak_H_val  <- max(H)

thresh_start <- 0.01 * peak_I_val
thresh_end   <- 0.001 * peak_I_val
start_day <- min(time[I > thresh_start])
end_day   <- max(time[I > thresh_end])
duration  <- end_day - start_day

baseline_summary <- tibble(
  Metric = c("Total population", "Total infected", "Attack rate",
             "Peak infection day", "Peak infectious count",
             "Peak hospital day", "Peak hospital occupancy",
             "Total deaths", "Overall IFR", "Epidemic duration (days)",
             "Importation on", "Import mode", "Import rate (per day)"),
  Value = c(sum(N_age),
            round(total_infected),
            sprintf("%.1f%%", 100 * attack_rate),
            round(peak_I_day, 1),
            round(peak_I_val),
            round(peak_H_day, 1),
            round(peak_H_val),
            round(total_deaths),
            sprintf("%.2f%%", 100 * overall_ifr),
            round(duration, 1),
            as.character(import_on),
            imp_mode,
            imp_rate_total)
)
print(baseline_summary)
write.csv(baseline_summary, "Baseline_outcomes_summary_with_import_S0.csv", row.names = FALSE)




## Scenario group S: Extreme comparison scenarios
## S0: No vaccination  (baseline: S0 + importation)
## S1: Only B          (VAC-B only throughout)
## S2: Only A          (VAC-A only throughout)
## S3: B then A        (B first, then A)
## S4: Elderly first   (Elderly priority, B→A)
## S5: Working-age first (Working-age priority, B→A)
## S6: School-age first  (School-age priority, B→A)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(tidyr)
})


# 0) Treat S0 results as baseline
#    Use summarise_outcomes() to get a unified summary format


# summarise_outcomes() — generic summary function
# Works for S0 or vaccine scenarios (auto-detect S vs SU/SA/SB)
# sigma, ph_base kept for backward compatibility (not used here)

summarise_outcomes <- function(res_obj, N_age, age_labels,
                               sigma = NULL, ph_base = NULL) {
  suppressPackageStartupMessages({
    library(dplyr); library(tidyr); library(stringr)
  })
  
  time <- res_obj$time
  dt   <- diff(time)[1]
  Na   <- length(age_labels)
  N0   <- sum(N_age)
  
  # Automatically detect S compartment prefix 
  if (any(grepl("^SU_", names(res_obj)))) {
    S_tot <- rowSums(res_obj[grepl("^SU_|^SA_|^SB_", names(res_obj))])
  } else {
    S_tot <- rowSums(res_obj[grepl("^S_", names(res_obj))])
  }
  E_tot <- rowSums(res_obj[grepl("^E_", names(res_obj))])
  I_tot <- rowSums(res_obj[grepl("^I_", names(res_obj))])
  H_tot <- rowSums(res_obj[grepl("^H_", names(res_obj))])
  R_tot <- rowSums(res_obj[grepl("^R_", names(res_obj))])
  D_tot <- rowSums(res_obj[grepl("^D_", names(res_obj))])
  CumInf_tot <- rowSums(res_obj[grepl("^CumInf_", names(res_obj))])
  
  # Core summary indicators
  total_infected <- tail(CumInf_tot, 1)
  attack_rate    <- total_infected / N0
  total_deaths   <- tail(D_tot, 1)
  overall_ifr    <- total_deaths / total_infected
  
  peak_I_day  <- time[which.max(I_tot)]
  peak_I_val  <- max(I_tot)
  peak_H_day  <- time[which.max(H_tot)]
  peak_H_val  <- max(H_tot)
  
  thresh_start <- 0.01 * peak_I_val
  thresh_end   <- 0.001 * peak_I_val
  start_day <- min(time[I_tot > thresh_start])
  end_day   <- max(time[I_tot > thresh_end])
  duration  <- end_day - start_day
  
  # Age-stratified matrices
  get_mat <- function(prefix) {
    cols <- grep(paste0("^", prefix, "_"), names(res_obj), value = TRUE)
    as.matrix(res_obj[, cols, drop = FALSE])
  }
  
  E_mat      <- get_mat("E")
  I_mat      <- get_mat("I")
  H_mat      <- get_mat("H")
  D_mat      <- get_mat("D")
  CumInf_mat <- get_mat("CumInf")
  
  # Incidence-based peak (based on d(CumInf)/dt)
  incidence <- c(NA, diff(rowSums(CumInf_mat)) / dt)
  peak_idx  <- which.max(incidence)
  peak_day  <- time[peak_idx]
  peak_inc  <- incidence[peak_idx]
  peak_inc_per100k <- 1e5 * peak_inc / N0
  
  # Final attack rates by age
  final_by_age <- tibble(
    age_group = age_labels,
    N_age     = as.numeric(N_age),
    CumInf    = as.numeric(CumInf_mat[nrow(CumInf_mat), ])
  ) %>% mutate(attack_rate = CumInf / N_age)
  
  # Disproportionate contributions by age
  peak_H_idx <- which.max(rowSums(H_mat))
  H_peak_age <- H_mat[peak_H_idx, ]
  share_H_peak <- H_peak_age / sum(H_peak_age)
  H_beddays_age <- colSums(0.5 * diff(time) *
                             (H_mat[-nrow(H_mat), ] + H_mat[-1, ]))
  share_beddays <- H_beddays_age / sum(H_beddays_age)
  D_final_age <- D_mat[nrow(D_mat), ]
  share_D <- D_final_age / sum(D_final_age)
  pop_share <- N_age / sum(N_age)
  
  contrib_tbl <- tibble(
    age_group = age_labels,
    pop_share = pop_share,
    share_Hpeak = share_H_peak,
    share_beddays = share_beddays,
    share_deaths = share_D
  ) %>%
    mutate(across(c(pop_share, share_Hpeak, share_beddays, share_deaths), ~round(., 3))) %>%
    mutate(
      dispro_Hpeak   = ifelse(share_Hpeak   > 1.2 * pop_share, "↑ disproportionate", ""),
      dispro_beddays = ifelse(share_beddays > 1.2 * pop_share, "↑ disproportionate", ""),
      dispro_deaths  = ifelse(share_deaths  > 1.2 * pop_share, "↑ disproportionate", "")
    )
  
  # Summary table
  summary_tbl <- tibble(
    Metric = c("Total population", "Total infected", "Attack rate",
               "Peak infection day", "Peak infectious count",
               "Peak hospital day", "Peak hospital occupancy",
               "Total deaths", "Overall IFR", "Epidemic duration (days)"),
    Value = c(N0,
              round(total_infected),
              sprintf("%.1f%%", 100 * attack_rate),
              round(peak_I_day, 1),
              round(peak_I_val),
              round(peak_H_day, 1),
              round(peak_H_val),
              round(total_deaths),
              sprintf("%.2f%%", 100 * overall_ifr),
              round(duration, 1))
  )
  
  list(
    summary_tbl   = summary_tbl,
    final_by_age  = final_by_age,
    contrib_tbl   = contrib_tbl,
    peak_inc_info = tibble(peak_day, peak_inc, peak_inc_per100k)
  )
}

# Baseline S0
out_S0 <- summarise_outcomes(res_S0_imp, N_age, age_labels, sigma, ph_base)


# 1) Add vaccine-related parameters to par_vax

# Vaccine efficacies (consistent with assignment: both 50% protection against infection)
VE_inf_A    <- rep(0.50, Na)  # infection protection
VE_severe_A <- rep(0.70, Na)  # severe disease protection
VE_death_A  <- rep(0.95, Na)  # death protection

VE_inf_B    <- rep(0.50, Na)
VE_severe_B <- rep(0.65, Na)
VE_death_B  <- rep(0.80, Na)

# Waning for vaccines: A shorter, B longer (example: 9 months vs 12 months half-life)
omega_VA <- rep(log(2) / (9 * 30),  Na)
omega_VB <- rep(log(2) / (12 * 30), Na)

# Build vaccine parameter list par_vax based on par
par_vax <- within(par, {
  VE_inf_A    <- VE_inf_A
  VE_severe_A <- VE_severe_A
  VE_death_A  <- VE_death_A
  
  VE_inf_B    <- VE_inf_B
  VE_severe_B <- VE_severe_B
  VE_death_B  <- VE_death_B
  
  omega_VA    <- omega_VA
  omega_VB    <- omega_VB
})


# Vaccine ODE: SEIR-H-D + R→S + vaccination (SU -> SA/SB) + importation
# Parameters: par_vax contains
#   Na, N_age, Cmat, beta, sigma, gamma_a, ph_base,
#   H_out, p_d_a, omega_a, VE_inf_A/B, VE_severe_A/B,
#   VE_death_A/B, omega_VA, omega_VB,
#   import_on, imp_mode, imp_rate_total, imp_age_idx, imp_alloc,
#   and map (added in run_VAX_GroupA)
rhs_VAX <- function(t, state, par, vA_fun, vB_fun) {
  with(as.list(par), {
    idx <- function(name) seq.int(map[[name]][1], map[[name]][2])
    
    # Unpack states
    SU     <- state[idx("SU")]      # unvaccinated susceptible
    SA     <- state[idx("SA")]      # susceptible vaccinated with A
    SB     <- state[idx("SB")]      # susceptible vaccinated with B
    E      <- state[idx("E")]
    I      <- state[idx("I")]
    H      <- state[idx("H")]
    R      <- state[idx("R")]
    D      <- state[idx("D")]
    CumInf <- state[idx("CumInf")]
    CumD   <- state[idx("CumD")]
    
    Na  <- length(SU)
    eps <- 1e-12
    
    # Total alive (exclude D)
    N_alive <- SU + SA + SB + E + I + H + R
    
    # FOI and infection protection
    lambda_base <- beta * (Cmat %*% (I / pmax(N_alive, eps))) # Na x 1
    lambda_U <- as.numeric(lambda_base)
    lambda_A <- as.numeric((1 - VE_inf_A) * lambda_base)
    lambda_B <- as.numeric((1 - VE_inf_B) * lambda_base)
    
    # New infections from each susceptible group
    new_E_U <- SU * lambda_U
    new_E_A <- SA * lambda_A
    new_E_B <- SB * lambda_B
    new_E   <- new_E_U + new_E_A + new_E_B
    
    # E, I transitions
    E_to_I <- sigma * E
    
    # I -> H: effective hospitalisation, approximated by SU/SA/SB fractions
    S_total <- SU + SA + SB
    frac_A <- ifelse(S_total > 0, SA / S_total, 0)
    frac_B <- ifelse(S_total > 0, SB / S_total, 0)
    frac_U <- pmax(0, 1 - frac_A - frac_B)
    
    ph_eff <- ph_base * (
      frac_U +
        frac_A * (1 - VE_severe_A) +
        frac_B * (1 - VE_severe_B)
    )
    
    # H -> R/D: effective death probability with VE_death
    p_d_eff <- p_d_a * (
      frac_U +
        frac_A * (1 - VE_death_A) +
        frac_B * (1 - VE_death_B)
    )
    
    H_to_R <- (1 - p_d_eff) * H_out * H
    H_to_D <-      p_d_eff  * H_out * H
    
    # Waning of immunity
    R_to_S   <- omega_a  * R
    SA_to_SU <- omega_VA * SA
    SB_to_SU <- omega_VB * SB
    
    # Importation (similar to S0)
    dSU_imp <- dE_imp <- dI_imp <- rep(0, Na)
    
    if (isTRUE(import_on) && !is.null(imp_rate_total) && imp_rate_total > 0) {
      tgt <- imp_age_idx
      if (length(tgt)) {
        if (!is.null(imp_alloc)) {
          w_imp <- imp_alloc / sum(imp_alloc)
        } else {
          w_imp <- N_age[tgt] / sum(N_age[tgt])
        }
        imp_vec <- rep(0, Na)
        imp_vec[tgt] <- imp_rate_total * w_imp   # imported cases per day
        
        # Remove from SU (assume imported cases are unvaccinated; can be changed if needed)
        dSU_imp <- -imp_vec
        
        if (!is.null(imp_mode) && imp_mode == "I") {
          dI_imp <-  imp_vec
        } else {
          dE_imp <-  imp_vec
        }
      }
    }

    
    # Vaccination flows with capacity cap to avoid negative SU
    vA_age_raw <- vA_fun(t, SU)  # target allocation (persons/day)
    vB_age_raw <- vB_fun(t, SU)
    
    if (length(vA_age_raw) != length(SU)) vA_age_raw <- rep(0, length(SU))
    if (length(vB_age_raw) != length(SU)) vB_age_raw <- rep(0, length(SU))
    vA_age_raw[!is.finite(vA_age_raw)] <- 0
    vB_age_raw[!is.finite(vB_age_raw)] <- 0
    
    cap     <- pmax(SU, 0)
    tot_out <- vA_age_raw + vB_age_raw
    scale_fac <- ifelse(tot_out > cap, cap / pmax(tot_out, eps), 1.0)
    
    vA_age <- vA_age_raw * scale_fac
    vB_age <- vB_age_raw * scale_fac
    
    # ODE system
    dSU     <- - (SU * lambda_U) - vA_age - vB_age + SA_to_SU + SB_to_SU + R_to_S + dSU_imp
    dSA     <- - (SA * lambda_A) + vA_age - SA_to_SU
    dSB     <- - (SB * lambda_B) + vB_age - SB_to_SU
    
    dE      <-   new_E - E_to_I + dE_imp
    dI      <-   E_to_I - gamma_a * I - ph_eff * I + dI_imp
    dH      <-   ph_eff * I - H_out * H
    dR      <-   gamma_a * I + H_to_R - R_to_S
    dD      <-   H_to_D
    dCumInf <-   E_to_I
    dCumD   <-   H_to_D
    
    list(c(dSU, dSA, dSB, dE, dI, dH, dR, dD, dCumInf, dCumD))
  })
}



# Age-priority index sets
elderly_idx <- which(age_labels %in% c("65-84","85+"))
work_idx    <- which(age_labels %in% c("20-44","45-64"))
school_idx  <- which(age_labels %in% c("1-19"))


# Generic priority-first allocation helper
alloc_priority_first <- function(SU, idx_priority, total_capacity) {
  n    <- length(SU)
  eps  <- 1e-12
  SUp  <- pmax(SU, 0)
  
  alloc <- numeric(n)
  
  SU_pri   <- SUp[idx_priority]
  sum_pri  <- sum(SU_pri)
  
  if (sum_pri > eps) {
    # 1) First allocate all capacity to priority groups (proportional to SU)
    alloc_pri <- total_capacity * SU_pri / sum_pri
    alloc[idx_priority] <- alloc_pri
  } else {
    # 2) If priority group is almost fully vaccinated, allocate capacity to whole population
    sum_all <- sum(SUp)
    if (sum_all > eps) {
      alloc <- total_capacity * SUp / sum_all
    }
  }
  alloc
}



# 2) Vaccination capacity & allocation by SU

N0 <- sum(N_age)

daily_capacity <- function(t) {
  if (t <= 100) {
    0.004 * N0   # 0–100 days: 0.4% per day
  } else {
    0.001 * N0   # after day 100: 0.1% per day
  }
}

# Allocate capacity proportional to SU
alloc_by_S <- function(SU) {
  w <- pmax(SU, 0); s <- sum(w)
  if (s <= 0) return(rep(0, length(SU)))
  w / s
}

# Shared A/B capacity functions for S4–S6 (B→A switching)
capA_S4 <- function(t) {
  if (t < 60) {
    0
  } else if (t <= 100) {
    0.002 * N0   # 0.2%/day
  } else {
    0.001 * N0   # 0.1%/day
  }
}

capB_S4 <- function(t) {
  if (t < 60) {
    0.004 * N0   # 0.4%/day
  } else if (t <= 100) {
    0.002 * N0   # 0.2%/day
  } else {
    0.001 * N0   # 0.1%/day
  }
}



# 3) Scenario group S vaccination strategies (S1–S6)

# S1: Only B — VAC-B only throughout, allocation proportional to SU
vA_S1 <- function(t, SU) 0
vB_S1 <- function(t, SU) daily_capacity(t) * alloc_by_S(SU)

# S2: Only A — VAC-A only, available from t >= 60 days
vA_S2 <- function(t, SU) {
  if (t < 60) {
    return(rep(0, length(SU)))
  }
  daily_capacity(t) * alloc_by_S(SU)
}
vB_S2 <- function(t, SU) 0

# S3: B first 60 days, then A only from day 61 onwards
vA_S3 <- function(t, SU) {
  if (t <= 60) {
    return(rep(0, length(SU)))
  }
  daily_capacity(t) * alloc_by_S(SU)
}

vB_S3 <- function(t, SU) {
  if (t <= 60) {
    return(daily_capacity(t) * alloc_by_S(SU))
  }
  rep(0, length(SU))
}

# S4: Elderly first + B→A switching
vA_S4 <- function(t, SU) {
  cap <- capA_S4(t)
  if (cap <= 0) return(rep(0, length(SU)))
  alloc_priority_first(SU, elderly_idx, cap)
}

vB_S4 <- function(t, SU) {
  cap <- capB_S4(t)
  if (cap <= 0) return(rep(0, length(SU)))
  alloc_priority_first(SU, elderly_idx, cap)
}

# S5: Working-age first (20–44, 45–64 priority)
vA_S5 <- function(t, SU) {
  cap <- capA_S4(t)
  if (cap <= 0) return(rep(0, length(SU)))
  alloc_priority_first(SU, work_idx, cap)
}

vB_S5 <- function(t, SU) {
  cap <- capB_S4(t)
  if (cap <= 0) return(rep(0, length(SU)))
  alloc_priority_first(SU, work_idx, cap)
}

# S6: School-age first (1–19 priority)
vA_S6 <- function(t, SU) {
  cap <- capA_S4(t)
  if (cap <= 0) return(rep(0, length(SU)))
  alloc_priority_first(SU, school_idx, cap)
}

vB_S6 <- function(t, SU) {
  cap <- capB_S4(t)
  if (cap <= 0) return(rep(0, length(SU)))
  alloc_priority_first(SU, school_idx, cap)
}




# 4) Vaccination solver for scenario group S: S1–S6

run_VAX_GroupA <- function(par_vax,
                           scen = c("S1","S2","S3","S4","S5","S6"),
                           I0 = 50, E0 = 60,
                           t_max = 1095, dt = 0.25,
                           method = "lsoda",
                           atol = 1e-8, rtol = 1e-8) {
  
  scen  <- match.arg(scen)
  Na    <- par_vax$Na
  times <- seq(0, t_max, by = dt)
  
  # Initial conditions: all susceptibles start as unvaccinated SU
  w    <- par_vax$N_age / sum(par_vax$N_age)
  E0_v <- E0 * w
  I0_v <- I0 * w
  
  SU0 <- par_vax$N_age - E0_v - I0_v
  SA0 <- rep(0, Na)
  SB0 <- rep(0, Na)
  
  init <- c(SU0, SA0, SB0, E0_v, I0_v,
            rep(0, Na),  # H
            rep(0, Na),  # R
            rep(0, Na),  # D
            rep(0, Na),  # CumInf
            rep(0, Na))  # CumD
  
  names(init) <- paste0(
    rep(c("SU","SA","SB","E","I","H","R","D","CumInf","CumD"), each = Na),
    "_", rep(1:Na, times = 10)
  )
  
  # Index map added to par_vax
  map <- list(
    SU     = c(1, Na),
    SA     = c(Na+1, 2*Na),
    SB     = c(2*Na+1, 3*Na),
    E      = c(3*Na+1, 4*Na),
    I      = c(4*Na+1, 5*Na),
    H      = c(5*Na+1, 6*Na),
    R      = c(6*Na+1, 7*Na),
    D      = c(7*Na+1, 8*Na),
    CumInf = c(8*Na+1, 9*Na),
    CumD   = c(9*Na+1, 10*Na)
  )
  par2 <- par_vax; par2$map <- map
  
  # Bind scenario-specific vaccination functions
  if (scen == "S1") {
    vA_fun <- vA_S1; vB_fun <- vB_S1
  } else if (scen == "S2") {
    vA_fun <- vA_S2; vB_fun <- vB_S2
  } else if (scen == "S3") {
    vA_fun <- vA_S3; vB_fun <- vB_S3
  } else if (scen == "S4") {
    vA_fun <- vA_S4; vB_fun <- vB_S4
  } else if (scen == "S5") {
    vA_fun <- vA_S5; vB_fun <- vB_S5
  } else if (scen == "S6") {
    vA_fun <- vA_S6; vB_fun <- vB_S6
  }
  
  out <- deSolve::ode(
    y     = init,
    times = times,
    func  = function(t, y, p) rhs_VAX(t, y, p, vA_fun, vB_fun),
    parms = par2,
    method = method,
    atol   = atol,
    rtol   = rtol
  )
  
  as.data.frame(out)
}


# 5) Run scenario group S: S1–S6

# S1: Only B
res_S1 <- run_VAX_GroupA(par_vax, scen = "S1")
out_S1 <- summarise_outcomes(res_S1, N_age, age_labels, sigma, ph_base)

# S2: Only A
res_S2 <- run_VAX_GroupA(par_vax, scen = "S2")
out_S2 <- summarise_outcomes(res_S2, N_age, age_labels, sigma, ph_base)

# S3: B → A switching
res_S3 <- run_VAX_GroupA(par_vax, scen = "S3")
out_S3 <- summarise_outcomes(res_S3, N_age, age_labels, sigma, ph_base)

# S4: Elderly first + B then A
res_S4 <- run_VAX_GroupA(par_vax, scen = "S4")
out_S4 <- summarise_outcomes(res_S4, N_age, age_labels, sigma, ph_base)

# S5: Working-age first
res_S5 <- run_VAX_GroupA(par_vax, scen = "S5")
out_S5 <- summarise_outcomes(res_S5, N_age, age_labels, sigma, ph_base)

# S6: School-age first
res_S6 <- run_VAX_GroupA(par_vax, scen = "S6")
out_S6 <- summarise_outcomes(res_S6, N_age, age_labels, sigma, ph_base)


# 6) Scenario group S summary table (S0–S6)

summary_groupS <- dplyr::bind_rows(
  dplyr::mutate(out_S0$summary_tbl, Scenario = "S0: No vaccination"),
  dplyr::mutate(out_S1$summary_tbl, Scenario = "S1: Only B"),
  dplyr::mutate(out_S2$summary_tbl, Scenario = "S2: Only A"),
  dplyr::mutate(out_S3$summary_tbl, Scenario = "S3: B then A"),
  dplyr::mutate(out_S4$summary_tbl, Scenario = "S4: Elderly first (B→A)"),
  dplyr::mutate(out_S5$summary_tbl, Scenario = "S5: Working-age first (B→A)"),
  dplyr::mutate(out_S6$summary_tbl, Scenario = "S6: School-age first (B→A)")
) %>%
  dplyr::select(Scenario, dplyr::everything())

# Fix scenario order
scenario_levels <- c(
  "S0: No vaccination",
  "S1: Only B",
  "S2: Only A",
  "S3: B then A",
  "S4: Elderly first (B→A)",
  "S5: Working-age first (B→A)",
  "S6: School-age first (B→A)"
)
summary_groupS$Scenario <- factor(summary_groupS$Scenario,
                                  levels = scenario_levels)

print(summary_groupS)

# Wide format
summary_groupS_wide <- summary_groupS %>%
  tidyr::pivot_wider(
    names_from  = Metric,
    values_from = Value
  ) %>%
  arrange(Scenario)

print(summary_groupS_wide)

write.csv(summary_groupS_wide,
          "GroupS_Summary_S0_to_S6_wide.csv",
          row.names = FALSE)



# 7) Multi-scenario comparisons of I(t) & H(t) (S0–S6)

sum_cols <- function(df, pattern) rowSums(df[grepl(pattern, names(df))])

extract_totals <- function(res_obj) {
  time <- res_obj$time
  
  if (any(grepl("^SU_", names(res_obj)))) {
    S_tot <- rowSums(res_obj[grepl("^SU_|^SA_|^SB_", names(res_obj))])
  } else {
    S_tot <- sum_cols(res_obj, "^S_")
  }
  
  E_tot <- sum_cols(res_obj, "^E_")
  I_tot <- sum_cols(res_obj, "^I_")
  H_tot <- sum_cols(res_obj, "^H_")
  R_tot <- sum_cols(res_obj, "^R_")
  D_tot <- sum_cols(res_obj, "^D_")
  
  tibble(
    time = time,
    S = S_tot, E = E_tot, I = I_tot,
    H = H_tot, R = R_tot, D = D_tot
  )
}

# Use res_S0_imp as baseline S0
tot_S0 <- extract_totals(res_S0_imp) %>% mutate(Scenario = "S0: No vaccination")
tot_S1 <- extract_totals(res_S1)     %>% mutate(Scenario = "S1: Only B")
tot_S2 <- extract_totals(res_S2)     %>% mutate(Scenario = "S2: Only A")
tot_S3 <- extract_totals(res_S3)     %>% mutate(Scenario = "S3: B then A")
tot_S4 <- extract_totals(res_S4)     %>% mutate(Scenario = "S4: Elderly first (B→A)")
tot_S5 <- extract_totals(res_S5)     %>% mutate(Scenario = "S5: Working-age first (B→A)")
tot_S6 <- extract_totals(res_S6)     %>% mutate(Scenario = "S6: School-age first (B→A)")

tot_groupS <- bind_rows(tot_S0, tot_S1, tot_S2, tot_S3, tot_S4, tot_S5, tot_S6) %>%
  mutate(Scenario = factor(Scenario, levels = scenario_levels))

# I(t) comparison (all S0–S6)
p_I_groupS <- ggplot(tot_groupS, aes(x = time, y = I, color = Scenario)) +
  geom_line(linewidth = 0.5) +
  scale_color_viridis_d(option = "viridis") +
  labs(
    title = "Total infectious individuals over time (Group S: S0–S6)",
    x = "Time (days)", y = "Number of infectious individuals"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.7),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

# H(t) comparison (all S0–S6)
p_H_groupS <- ggplot(tot_groupS, aes(x = time, y = H, color = Scenario)) +
  geom_line(linewidth = 0.5) +
  scale_color_viridis_d(option = "viridis") +
  labs(
    title = "Total hospital occupancy over time (Group S: S0–S6)",
    x = "Time (days)", y = "Number of hospitalised individuals"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.7),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

p_I_groupS
p_H_groupS


# 7b) Split multi-scenario plots into two panels
#   - Panel 1: S0 + S1–S3
#   - Panel 2: S0 + S4–S6
# Reuse tot_groupS

# Panel 1: S0 + S1–S3
group1_levels <- c(
  "S0: No vaccination",
  "S1: Only B",
  "S2: Only A",
  "S3: B then A"
)

tot_groupS_g1 <- tot_groupS %>%
  filter(Scenario %in% group1_levels) %>%
  mutate(Scenario = factor(Scenario, levels = group1_levels))

p_I_groupS_g1 <- ggplot(tot_groupS_g1, aes(x = time, y = I, color = Scenario)) +
  geom_line(linewidth = 0.5) +
  scale_color_viridis_d(option = "viridis") +
  labs(
    title = "Total infectious individuals over time\n(Group S1–S3 vs baseline S0)",
    x = "Time (days)", y = "Number of infectious individuals"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x / 1000, "K")
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.7),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

p_H_groupS_g1 <- ggplot(tot_groupS_g1, aes(x = time, y = H, color = Scenario)) +
  geom_line(linewidth = 0.5) +
  scale_color_viridis_d(option = "viridis") +
  labs(
    title = "Total hospital occupancy over time\n(Group S1–S3 vs baseline S0)",
    x = "Time (days)", y = "Number of hospitalised individuals"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x / 1000, "K")
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.7),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

# Panel 2: S0 + S4–S6
group2_levels <- c(
  "S0: No vaccination",
  "S4: Elderly first (B→A)",
  "S5: Working-age first (B→A)",
  "S6: School-age first (B→A)"
)

tot_groupS_g2 <- tot_groupS %>%
  filter(Scenario %in% group2_levels) %>%
  mutate(Scenario = factor(Scenario, levels = group2_levels))

p_I_groupS_g2 <- ggplot(tot_groupS_g2, aes(x = time, y = I, color = Scenario)) +
  geom_line(linewidth = 0.5) +
  scale_color_viridis_d(option = "viridis") +
  labs(
    title = "Total infectious individuals over time\n(Group S4–S6 vs baseline S0)",
    x = "Time (days)", y = "Number of infectious individuals"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x / 1000, "K")
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.7),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

p_H_groupS_g2 <- ggplot(tot_groupS_g2, aes(x = time, y = H, color = Scenario)) +
  geom_line(linewidth = 0.5) +
  scale_color_viridis_d(option = "viridis") +
  labs(
    title = "Total hospital occupancy over time\n(Group S4–S6 vs baseline S0)",
    x = "Time (days)", y = "Number of hospitalised individuals"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1000, by = 200),
    labels = paste0("Day ", seq(0, 1000, by = 200))
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x / 1000, "K")
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.7),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  )

p_I_groupS_g1
p_H_groupS_g1

p_I_groupS_g2
p_H_groupS_g2


# 8) Save all key figures
ggsave(filename = "p_SEIRHD_S.png",      plot = p_SEIRHD_S,     width = 8, height = 4, dpi = 300, units = "in")
ggsave(filename = "p_age_daily_inf.png", plot = p_age_daily_inf,width = 8, height = 4, dpi = 300, units = "in")
ggsave(filename = "p_age_daily_hosp.png",plot = p_age_daily_hosp,width = 8, height = 4, dpi = 300, units = "in")
ggsave(filename = "p_I_groupS.png",      plot = p_I_groupS,     width = 8, height = 4, dpi = 300, units = "in")
ggsave(filename = "p_H_groupS.png",      plot = p_H_groupS,     width = 8, height = 4, dpi = 300, units = "in")
ggsave(filename = "p_I_groupS_g1.png",   plot = p_I_groupS_g1,  width = 8, height = 4, dpi = 300, units = "in")
ggsave(filename = "p_H_groupS_g1.png",   plot = p_H_groupS_g1,  width = 8, height = 4, dpi = 300, units = "in")
ggsave(filename = "p_I_groupS_g2.png",   plot = p_I_groupS_g2,  width = 8, height = 4, dpi = 300, units = "in")
ggsave(filename = "p_H_groupS_g2.png",   plot = p_H_groupS_g2,  width = 8, height = 4, dpi = 300, units = "in")
