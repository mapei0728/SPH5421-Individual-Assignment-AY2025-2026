library(dplyr)
library(tibble)

## VE specs: low / base / high for each parameter
VE_specs_S5 <- tibble(
  param = c(
    "VE_inf_A", "VE_severe_A", "VE_death_A",
    "VE_inf_B", "VE_severe_B", "VE_death_B"
  ),
  label = c(
    "A: infection protection",
    "A: severe-disease protection",
    "A: death protection",
    "B: infection protection",
    "B: severe-disease protection",
    "B: death protection"
  ),
  # Read baseline from par_vax (assuming all age groups share the same value)
  base  = sapply(c(
    "VE_inf_A","VE_severe_A","VE_death_A",
    "VE_inf_B","VE_severe_B","VE_death_B"
  ), function(p) par_vax[[p]][1]),
  # Customizable low/high ranges (example values; tweak as needed)
  low   = c(0.40, 0.60, 0.90,
            0.40, 0.55, 0.75),
  high  = c(0.60, 0.80, 0.99,
            0.60, 0.75, 0.85)
)

VE_specs_S5

## helper: modify a single VE parameter
set_single_VE <- function(par_vax, param_name, new_value) {
  par_mod <- par_vax
  Na      <- par_mod$Na
  val     <- pmin(pmax(new_value, 0), 0.999)  # clip to [0, 0.999]
  par_mod[[param_name]] <- rep(val, Na)
  par_mod
}


## helper: extract an outcome from a simulation result
compute_outcome_S5 <- function(res_obj, outcome = c("cases","deaths","hosp"),
                               N_age) {
  outcome <- match.arg(outcome)
  time <- res_obj$time
  Na   <- length(N_age)
  
  get_mat <- function(prefix) {
    cols <- grep(paste0("^", prefix, "_"), names(res_obj), value = TRUE)
    as.matrix(res_obj[, cols, drop = FALSE])
  }
  
  H_mat      <- get_mat("H")
  D_mat      <- get_mat("D")
  CumInf_mat <- get_mat("CumInf")
  
  N0 <- sum(N_age)
  
  if (outcome == "cases") {
    # Final cumulative infections (% of population)
    total_inf <- sum(CumInf_mat[nrow(CumInf_mat), ])
    return(100 * total_inf / N0)
  }
  
  if (outcome == "deaths") {
    # Final cumulative deaths
    total_D <- sum(D_mat[nrow(D_mat), ])
    return(total_D)
  }
  
  if (outcome == "hosp") {
    # Peak hospital occupancy
    H_tot <- rowSums(H_mat)
    return(max(H_tot))
  }
}


tornado_S5 <- function(outcome = c("cases","deaths","hosp"),
                       file_prefix = "plot-tornado_S5_",
                       t_max = 1095, dt = 0.25) {
  outcome <- match.arg(outcome)
  
  require(grid)
  require(latex2exp)
  
  n_par <- nrow(VE_specs_S5)
  
  # outputs[i, ] = c(baseline, high, low)
  outputs <- matrix(NA_real_, n_par, 3)
  colnames(outputs) <- c("base","high","low")
  
  cat("Running S5 tornado for outcome =", outcome, "\n")
  
  for (i in seq_len(n_par)) {
    param_i <- VE_specs_S5$param[i]
    
    # 1) baseline
    par_base <- set_single_VE(par_vax, param_i, VE_specs_S5$base[i])
    res_base <- run_VAX_GroupA(
      par_vax = par_base,
      scen    = "S5",
      I0      = 50,
      E0      = 60,
      t_max   = t_max,
      dt      = dt
    )
    outputs[i, "base"] <- compute_outcome_S5(res_base, outcome, N_age)
    
    # 2) high
    par_high <- set_single_VE(par_vax, param_i, VE_specs_S5$high[i])
    res_high <- run_VAX_GroupA(
      par_vax = par_high,
      scen    = "S5",
      I0      = 50,
      E0      = 60,
      t_max   = t_max,
      dt      = dt
    )
    outputs[i, "high"] <- compute_outcome_S5(res_high, outcome, N_age)
    
    # 3) low
    par_low <- set_single_VE(par_vax, param_i, VE_specs_S5$low[i])
    res_low <- run_VAX_GroupA(
      par_vax = par_low,
      scen    = "S5",
      I0      = 50,
      E0      = 60,
      t_max   = t_max,
      dt      = dt
    )
    outputs[i, "low"] <- compute_outcome_S5(res_low, outcome, N_age)
    
    cat("  ", param_i, ": base =", outputs[i,"base"],
        " high =", outputs[i,"high"],
        " low =",  outputs[i,"low"], "\n")
  }
  
  # Sort by |high - low| descending
  diff_range <- abs(outputs[,"high"] - outputs[,"low"])
  ordering   <- rank(diff_range, ties.method = "first")
  
  # x axis range: 0 to a bit above the maximum
  x_max <- max(outputs, na.rm = TRUE)
  xlimits <- c(0, x_max * 1.05)
  ylimits <- c(0.5, n_par + 0.5)
  
  # Baseline value (should be identical across rows; use row 1)
  baseline_val <- outputs[1,"base"]
  
  # Store a tidy table for inspection
  tornado_tbl <- VE_specs_S5 %>%
    mutate(
      outcome = outcome,
      base    = outputs[,"base"],
      high    = outputs[,"high"],
      low     = outputs[,"low"],
      diff    = diff_range,
      order   = ordering
    )
  print(tornado_tbl)
  
  # plotting
  png(
    filename = paste0(file_prefix, outcome, ".png"),
    height   = 8, width = 8, units = "cm",
    res      = 900, pointsize = 8
  )
  
  LN   <- "lines"
  MARG <- c(4,4,1,1)
  
  # Layer 1: clip=TRUE for bars and baseline vertical line
  pushViewport(plotViewport(MARG, xscale = xlimits, yscale = ylimits, clip = TRUE))
  
  # Magenta (high) and lime (low) bars
  for (k in 1:n_par) {
    y0 <- ordering[k]
    
    # High bar: base -> high
    grid.polygon(
      x = outputs[k, c("base","base","high","high")],
      y = y0 + 0.4 * c(-1, 1, 1, -1),
      gp = gpar(col = NA, fill = "#482173"),
      default.units = "native"
    )
    
    # Low bar: base -> low
    grid.polygon(
      x = outputs[k, c("base","base","low","low")],
      y = y0 + 0.4 * c(-1, 1, 1, -1),
      gp = gpar(col = NA, fill = "#BDDF26"),
      default.units = "native"
    )
  }
  
  # Baseline vertical line
  grid.lines(
    x = unit(c(baseline_val, baseline_val), "native"),
    y = unit(c(0, n_par + 1), "native")
  )
  popViewport()
  
  # Layer 2: clip=FALSE for axes, frame, labels
  pushViewport(plotViewport(MARG, xscale = xlimits, yscale = ylimits, clip = FALSE))
  
  grid.lines(x = c(0,1,1,0,0), y = c(0,0,1,1,0))
  
  # y-axis ticks (labels will be drawn manually)
  grid.yaxis(at = 1:n_par, label = FALSE)
  
  # Parameter labels
  for (k in 1:n_par) {
    lab_k <- VE_specs_S5$label[k]
    grid.text(
      lab_k,
      x = unit(-1, LN),
      y = unit(ordering[k], "native"),
      hjust = 1
    )
  }
  
  # x-axis and label
  grid.xaxis()
  if (outcome == "cases") {
    grid.text("Cumulative infections (%)", y = unit(-3, LN))
  } else if (outcome == "deaths") {
    grid.text("Total deaths", y = unit(-3, LN))
  } else if (outcome == "hosp") {
    grid.text("Peak hospital occupancy", y = unit(-3, LN))
  }
  
  # Title (optional)
  main_title <- switch(
    outcome,
    cases = "S5 Tornado: cumulative infections (%)",
    deaths = "S5 Tornado: total deaths",
    hosp = "S5 Tornado: peak hospital occupancy"
  )
  grid.text(
    main_title,
    x = 0.5, y = unit(1, "npc") + unit(-1, LN)
  )
  
  popViewport()
  dev.off()
  
  invisible(tornado_tbl)
}


# Outcome 1: cumulative infections (%)
tornado_S5("cases")

# Outcome 2: total deaths
tornado_S5("deaths")

# Outcome 3: peak hospital occupancy
tornado_S5("hosp")


library(dplyr)
library(tidyr)
library(ggplot2)

# Tornado Plot for S5 (ggplot version) 
tornado_S5_simple <- function(outcome = c("cases","deaths","hosp")) {
  outcome <- match.arg(outcome)
  
  # 1. VE ranges for each parameter
  VE_specs <- data.frame(
    param = c("VE_inf_A","VE_severe_A","VE_death_A",
              "VE_inf_B","VE_severe_B","VE_death_B"),
    label = c("A: Infection protection",
              "A: Severe-disease protection",
              "A: Death protection",
              "B: Infection protection",
              "B: Severe-disease protection",
              "B: Death protection"),
    low  = c(0.4,0.6,0.9,0.4,0.55,0.75),
    base = c(0.5,0.7,0.95,0.5,0.65,0.8),
    high = c(0.6,0.8,0.99,0.6,0.75,0.85)
  )
  
  # 2. helper: modify a single VE parameter in par_vax 
  set_VE <- function(par, param, value) {
    par[[param]] <- rep(value, par$Na)
    par
  }
  
  # 3. compute outcome at low/base/high for each parameter
  calc_outcome <- function(par_vax_mod, outcome) {
    res <- run_VAX_GroupA(par_vax_mod, scen = "S5",
                          I0 = 50, E0 = 60, t_max = 365, dt = 0.5)
    compute_outcome_S5(res, outcome, N_age)
  }
  
  df <- data.frame()
  for (i in seq_len(nrow(VE_specs))) {
    p <- VE_specs[i,]
    par_low  <- set_VE(par_vax, p$param, p$low)
    par_base <- set_VE(par_vax, p$param, p$base)
    par_high <- set_VE(par_vax, p$param, p$high)
    df <- rbind(df, data.frame(
      label = p$label,
      base  = calc_outcome(par_base, outcome),
      low   = calc_outcome(par_low, outcome),
      high  = calc_outcome(par_high, outcome)
    ))
  }
  
  # 4. tidy + order by sensitivity range
  df <- df %>%
    mutate(range = abs(high - low)) %>%
    arrange(desc(range)) %>%
    mutate(param = factor(label, levels = rev(label)))
  
  seg_df <- df %>%
    pivot_longer(cols = c("low","high"), names_to = "type", values_to = "value") %>%
    mutate(
      type = ifelse(type == "low", "Lower VE", "Higher VE"),
      x_start = base, x_end = value
    )
  
  # 5. plot
  ggplot(seg_df, aes(y = param)) +
    geom_segment(aes(x = x_start, xend = x_end, colour = type),
                 linewidth = 5, lineend = "butt") +
    geom_vline(xintercept = df$base[1], linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = c("Higher VE" = "#482173", "Lower VE" = "#BDDF26")) +
    labs(
      x = switch(outcome,
                 cases = "Cumulative infections (%)",
                 deaths = "Total deaths",
                 hosp = "Peak hospital occupancy"),
      y = NULL,
      title = paste("S5 Tornado –", switch(outcome,
                                           cases = "Cumulative infections",
                                           deaths = "Total deaths",
                                           hosp = "Peak hospital occupancy"))
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "bottom",
      plot.margin = margin(5, 5, 5, 120)
    ) +
    coord_cartesian(clip = "off")
}


tornado_S5_simple("cases")
tornado_S5_simple("deaths")
tornado_S5_simple("hosp")

library(patchwork)

# Build the three tornado plot objects
p_cases  <- tornado_S5_simple("cases")
p_deaths <- tornado_S5_simple("deaths")
p_hosp   <- tornado_S5_simple("hosp")

# Arrange horizontally in one row
p_tornado <- p_cases + p_deaths + p_hosp + 
  plot_annotation(title = "Scenario S5 – Tornado Sensitivity Analysis") &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# Display
p_tornado

# Save high-resolution combined figure
ggsave("Tornado_S5_combined.png",
       plot = p_tornado,
       width = 20, height = 5, dpi = 300)


# Generate and save individual tornado figures

# 1) Outcome: cumulative infections (%)
p_cases <- tornado_S5_simple("cases")
ggsave("Tornado_S5_cases.png",
       plot   = p_cases,
       width  = 7, height = 5, dpi = 300)

# 2) Outcome: total deaths
p_deaths <- tornado_S5_simple("deaths")
ggsave("Tornado_S5_deaths.png",
       plot   = p_deaths,
       width  = 7, height = 5, dpi = 300)

# 3) Outcome: peak hospital occupancy
p_hosp <- tornado_S5_simple("hosp")
ggsave("Tornado_S5_hosp.png",
       plot   = p_hosp,
       width  = 7, height = 5, dpi = 300)



library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

## 1. VE ranges for each parameter 
VE_specs_S5 <- data.frame(
  param = c("VE_inf_A","VE_severe_A","VE_death_A",
            "VE_inf_B","VE_severe_B","VE_death_B"),
  label = c("A: infection protection",
            "A: severe-disease protection",
            "A: death protection",
            "B: infection protection",
            "B: severe-disease protection",
            "B: death protection"),
  low  = c(0.40, 0.60, 0.90,
           0.40, 0.55, 0.75),
  base = c(0.50, 0.70, 0.95,
           0.50, 0.65, 0.80),
  high = c(0.60, 0.80, 0.99,
           0.60, 0.75, 0.85)
)

## 2. helper: modify a single VE parameter in par_vax
set_VE_S5 <- function(par_vax, param_name, value) {
  par2 <- par_vax
  par2[[param_name]] <- rep(value, par2$Na)
  par2
}

## 3. extract time series (cases, deaths, hospital) from one S5 run
extract_ts_S5 <- function(res_obj, N_age) {
  time <- res_obj$time
  
  get_mat <- function(prefix) {
    cols <- grep(paste0("^", prefix, "_"), names(res_obj), value = TRUE)
    as.matrix(res_obj[, cols, drop = FALSE])
  }
  CumInf_mat <- get_mat("CumInf")
  D_mat      <- get_mat("D")
  H_mat      <- get_mat("H")
  
  N0 <- sum(N_age)
  CumInf_tot <- rowSums(CumInf_mat)
  D_tot      <- rowSums(D_mat)
  H_tot      <- rowSums(H_mat)
  
  tibble(
    time_day   = time,
    # Use 30 days as ~1 month for readability
    time_month = time_day / 30,
    cases_pct  = 100 * CumInf_tot / N0,
    deaths     = D_tot,
    hosp       = H_tot
  )
}


## 4. plot_S5_param(): curves for a single VE parameter (S5)

plot_S5_param <- function(param_name,
                          t_max = 1095,   # 3 years
                          dt    = 0.5,
                          save  = TRUE) {
  
  # Look up row in VE_specs_S5
  row <- VE_specs_S5[VE_specs_S5$param == param_name, ]
  if (nrow(row) == 0) stop("param_name not found in VE_specs_S5")
  
  # run base / high / low
  runs <- list()
  
  # baseline
  par_base <- set_VE_S5(par_vax, param_name, row$base)
  res_base <- run_VAX_GroupA(par_base, scen = "S5",
                             I0 = 50, E0 = 60,
                             t_max = t_max, dt = dt)
  runs[["Baseline"]] <- extract_ts_S5(res_base, N_age)
  
  # upper
  par_high <- set_VE_S5(par_vax, param_name, row$high)
  res_high <- run_VAX_GroupA(par_high, scen = "S5",
                             I0 = 50, E0 = 60,
                             t_max = t_max, dt = dt)
  runs[["Upper"]] <- extract_ts_S5(res_high, N_age)
  
  # lower
  par_low  <- set_VE_S5(par_vax, param_name, row$low)
  res_low  <- run_VAX_GroupA(par_low, scen = "S5",
                             I0 = 50, E0 = 60,
                             t_max = t_max, dt = dt)
  runs[["Lower"]] <- extract_ts_S5(res_low, N_age)
  
  # long format + scenario/metric labels 
  df_long <- bind_rows(
    lapply(names(runs), function(scen) {
      runs[[scen]] %>% mutate(scenario = scen)
    })
  ) %>%
    pivot_longer(
      cols = c(cases_pct, deaths, hosp),
      names_to = "metric",
      values_to = "value"
    ) %>%
    mutate(
      metric = factor(metric,
                      levels = c("cases_pct","deaths","hosp"),
                      labels = c("Cumulative infections (%)",
                                 "Cumulative deaths",
                                 "Hospital occupancy")),
      scenario = factor(scenario,
                        levels = c("Baseline","Upper","Lower"))
    )
  
  # split to three panels
  df_cases <- df_long %>% filter(metric == "Cumulative infections (%)")
  df_death <- df_long %>% filter(metric == "Cumulative deaths")
  df_hosp  <- df_long %>% filter(metric == "Hospital occupancy")
  
  # Shared colors
  cols_scen <- c("Baseline" = "black",
                 "Upper"    = "#482173",
                 "Lower"    = "#BDDF26")
  
  base_theme <- theme_classic(base_size = 6)
  
  # Panel 1: cumulative infections
  p1 <- ggplot(df_cases,
               aes(x = time_month, y = value, colour = scenario)) +
    geom_line(linewidth = 0.3) +
    scale_x_continuous(
      breaks = seq(0, 36, by = 6),        # tick every 6 months
      limits = c(0, 36),                  # 3-year horizon (36 months)
      expand = c(0, 0)
    ) +
    scale_colour_manual(values = cols_scen) +
    labs(x = "Time (months)",
         y = "Cumulative infections (%)",
         colour = NULL) +
    base_theme +
    theme(legend.position = "right")
  
  # Panel 2: cumulative deaths
  p2 <- ggplot(df_death,
               aes(x = time_month, y = value, colour = scenario)) +
    geom_line(linewidth = 0.3) +
    scale_x_continuous(
      breaks = seq(0, 36, by = 6),
      limits = c(0, 36),
      expand = c(0, 0)
    ) +
    scale_colour_manual(values = cols_scen) +
    labs(x = "Time (months)",
         y = "Cumulative deaths",
         colour = NULL) +
    base_theme +
    theme(legend.position = "right")
  
  # Panel 3: hospital occupancy
  p3 <- ggplot(df_hosp,
               aes(x = time_month, y = value, colour = scenario)) +
    geom_line(linewidth = 0.3) +
    scale_x_continuous(
      breaks = seq(0, 36, by = 6),
      limits = c(0, 36),
      expand = c(0, 0)
    ) +
    scale_colour_manual(values = cols_scen) +
    labs(x = "Time (months)",
         y = "Hospital occupancy",
         colour = NULL) +
    base_theme +
    theme(legend.position = "right")
  
  # stitch in one row
  p_combined <- (p1 | p2 | p3) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  
  # Title
  p_combined <- p_combined +
    plot_annotation(
      title = paste0("Scenario S5 – sensitivity to ",
                     row$label, " (", param_name, ")"),
      theme = theme(plot.title = element_text(hjust = 0.5))
    )
  
  print(p_combined)
  
  if (isTRUE(save)) {
    fname <- paste0("S5_sensitivity_", param_name, ".png")
    ggsave(fname, p_combined,
           width = 16, height = 6, units = "cm", dpi = 300)
    message("Saved to: ", fname)
  }
  
  invisible(p_combined)
}

## 5. Calls: Vaccine A and Vaccine B parameters
# Vaccine A
plot_S5_param("VE_inf_A")
plot_S5_param("VE_severe_A")
plot_S5_param("VE_death_A")

# Vaccine B
plot_S5_param("VE_inf_B")
plot_S5_param("VE_severe_B")
plot_S5_param("VE_death_B")

library(patchwork)

# Vaccine A
p_A1 <- plot_S5_param("VE_inf_A")
p_A2 <- plot_S5_param("VE_severe_A")
p_A3 <- plot_S5_param("VE_death_A")

# Stack three rows (each param: three panels)
p_all_A <- (p_A1 / p_A2 / p_A3) +
  plot_annotation(
    title = "Scenario S5 – Vaccine A sensitivity analysis",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  )

ggsave("S5_sensitivity_A_9plots.png", p_all_A,
       width = 16, height = 12, units = "cm", dpi = 300)


# Vaccine B
p_B1 <- plot_S5_param("VE_inf_B")
p_B2 <- plot_S5_param("VE_severe_B")
p_B3 <- plot_S5_param("VE_death_B")

p_all_B <- (p_B1 / p_B2 / p_B3) +
  plot_annotation(
    title = "Scenario S5 – Vaccine B sensitivity analysis",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  )

ggsave("S5_sensitivity_B_9plots.png", p_all_B,
       width = 16, height = 12, units = "cm", dpi = 300)
