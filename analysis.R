library(tidyverse)
library(RColorBrewer)
library(rstatix)
library(patchwork)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
figure_font <- theme(text = element_text(family = "Arial"))

#Build functions----
##Formatting----
fmt_p <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "n/a",
    p < 0.001 ~ "< 0.001",
    TRUE ~ sprintf("%.3f", p)
  )
}

##TRWP settling model----
calculate_Re <- function(W, Deqi, v) {
  W * Deqi / v
}

calculate_Cd <- function(Re, CSF, Density_run, water_density, P) {
  if (Density_run > water_density) {
    #Non-fiber, denser than water (Waldschläger eq. 10)
    return(3 / (CSF * (Re^(1 / 3))))
  } else {
    #Non-fiber, less dense than water (Waldschläger eq. for rising particles)
    return(((20 / Re) + (10 / sqrt(Re)) + sqrt(1.195 - CSF)) * ((6 / P)^(1 - CSF)))
  }
}

calculate_W <- function(Cd, Deqi, delta, g) {
  sqrt((4 / 3) * (Deqi / Cd) * abs(delta) * g)
}

calculate_rouse_at_length <- function(
  length_um,
  density_kg_m3,
  lw_ratio,
  lh_ratio,
  max_iterations = 100
) {
  a <- length_um / 1e6
  b <- a * lw_ratio
  c <- a * lh_ratio
  CSF <- c / sqrt(a * b)
  Deqi <- (a * b * c)^(1 / 3)
  delta <-
    (water_density - density_kg_m3) /
      water_density
  W <- 0.02
  for (iter in seq_len(max_iterations)) {
    Re <- calculate_Re(W = W, Deqi = Deqi, v = v)
    Cd <- calculate_Cd(
      Re = Re,
      CSF = CSF,
      Density_run = density_kg_m3,
      water_density = water_density,
      P = P
    )
    W <- calculate_W(Cd = Cd, Deqi = Deqi, delta = delta, g = g)
  }
  W / (kappa * B * u_star)
}

##Observed Rouse fits----
#Zero means remain in plots but cannot enter log-linear fits
prepare_rouse_data <- function(data, concentration_col, height = h_value) {
  data %>%
    filter(
      is.finite(.data[[concentration_col]]), .data[[concentration_col]] > 0,
      is.finite(mid_depth_cm), mid_depth_cm > 0, mid_depth_cm < height
    ) %>%
    mutate(
      eta = (height - mid_depth_cm) / mid_depth_cm,
      log_eta = log(eta), log_C = log(.data[[concentration_col]])
    )
}

rouse_statistics <- function(fit) {
  fit_summary <- summary(fit)
  tibble(
    intercept = coef(fit)[["(Intercept)"]],
    Z = coef(fit)[["log_eta"]],
    r_squared = fit_summary$r.squared,
    p_Z = fit_summary$coefficients["log_eta", "Pr(>|t|)"],
    n_fit = nobs(fit)
  )
}

fit_rouse_by_class <- function(data) {
  d <- prepare_rouse_data(data, "trwp_per_L")
  rouse_statistics(lm(log_C ~ log_eta, data = d))
}

rouse_curve <- function(intercept, Z, heights, concentration_col, height = h_value) {
  tibble(
    mid_depth_cm = heights,
    eta = (height - heights) / heights,
    !!concentration_col := exp(intercept + Z * log(eta))
  )
}

fit_sediment_component <- function(conc_col) {
  panel_points <- fines_points %>%
    transmute(depth_class, mid_depth_cm, concentration = .data[[conc_col]]) %>%
    filter(!is.na(concentration))
  panel_means <- panel_points %>%
    group_by(depth_class, mid_depth_cm) %>%
    summarise(mean_concentration = mean(concentration, na.rm = TRUE), .groups = "drop")
  fit_data <- prepare_rouse_data(panel_means, "mean_concentration")
  rouse_fit <- lm(log_C ~ log_eta, data = fit_data)
  stats <- rouse_statistics(rouse_fit)
  heights <- seq(min(panel_points$mid_depth_cm), max(panel_points$mid_depth_cm), length.out = 100)
  list(
    fit = rouse_fit,
    curve = rouse_curve(stats$intercept, stats$Z, heights, "concentration"),
    means = panel_means, Z = stats$Z, R2 = stats$r_squared, p = stats$p_Z
  )
}

##Reporting summaries----
summarize_flow_weighted <- function(data, ...) {
  data %>%
    group_by(...) %>%
    summarise(
      n_depths = n(), simple_mean = mean(conc),
      flow_weighted = sum(conc * w) / sum(w),
      pct_diff = 100 * (flow_weighted - simple_mean) / simple_mean,
      .groups = "drop"
    )
}

##Profile labels and panels----
normalize_trwp_class <- function(x) {
  case_when(
    as.character(x) %in%
      c("1-20 µm", "1.2-20 µm", "< 20 µm") ~
      "1.2-20 µm",
    as.character(x) == "20-100 µm" ~
      "20-100 µm",
    as.character(x) %in%
      c(">100 µm", "> 100 µm") ~
      ">100 µm",
    TRUE ~ as.character(x)
  )
}

make_trwp_count_panel <- function(size_bin, xmin = 0) {
  ggplot() +
    geom_col(
      data = filter(trwp_count_summary, size_class == size_bin),
      aes(x = mean_concentration_m3, y = mid_depth_cm, fill = size_class),
      orientation = "y",
      width = 3
    ) +
    geom_point(
      data = filter(trwp_count_data, size_class == size_bin),
      aes(x = concentration_m3, y = mid_depth_cm, fill = size_class),
      shape = 21,
      size = 2.8,
      stroke = 0.3,
      alpha = 0.85,
      position = position_jitter(height = 0.6, width = 0)
    ) +
    geom_line(
      data = filter(trwp_count_rouse_curves, size_class == size_bin),
      aes(x = concentration_m3, y = mid_depth_cm),
      color = "gray50",
      linetype = "dashed",
      linewidth = 0.8
    ) +
    geom_text(
      data = filter(trwp_count_rouse_labels, size_class == size_bin),
      aes(x = Inf, y = Inf, label = label),
      hjust = 1.08,
      vjust = 1.4,
      size = 4
    ) +
    facet_wrap(~size_class) +
    scale_fill_manual(values = trwp_count_colors, guide = "none") +
    scale_x_continuous(
      expand = expansion(mult = c(0, 0.05))
    ) +
    coord_cartesian(xlim = c(xmin, NA)) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 13) +
    theme(
      strip.text = element_text(size = 15)
    )
}

#Settling velocity: Ferguson & Church (2004)
#Diameter: µm; density: kg/m³; output: m/s

##Sediment settling model----
ssc_settling_velocity <- function(d_um, rho_p, rho_w = 1000, nu = 1e-6, C1 = 18, C2 = 1) {
  D <- d_um * 1e-6
  R <- (rho_p - rho_w) / rho_w

  (R * 9.81 * D^2) /
    (C1 * nu + sqrt(0.75 * C2 * R * 9.81 * D^3))
}

#Calculate SSC scenarios and normalized Rouse profiles

#h_m: total water depth, m
#u_star: shear velocity, m/s (not mean flow velocity)
#heights_cm: your sampling heights ABOVE THE BED, cm
#a_m: reference height, m; defaults to lowest sampling height

#Use the same h, u_star, kappa, beta, and reference height as your TRWP calculations for a consistent comparison

make_ssc_rouse <- function(
  h_m,
  u_star,
  heights_cm,
  a_m = min(heights_cm) / 100,
  kappa = 0.41,
  beta = 1,
  rho_w = 1000,
  nu = 1e-6,
  n_grid = 300
) {
  stopifnot(
    length(h_m) == 1, is.finite(h_m), h_m > 0,
    length(u_star) == 1, is.finite(u_star), u_star > 0,
    length(a_m) == 1, is.finite(a_m),
    a_m > 0, a_m < h_m,
    length(heights_cm) > 0,
    all(is.finite(heights_cm)),
    all(heights_cm > 0),
    all(heights_cm / 100 < h_m),
    kappa > 0, beta > 0
  )

  bin_levels <- c("100-250", "250-500", "500-1000", "1000-2000")
  bins <- tibble(
    size_class = factor(bin_levels, levels = bin_levels),
    d_min_um = c(100, 250, 500, 1000),
    d_max_um = c(250, 500, 1000, 2000)
  )

  scenarios <- crossing(
    bins,
    scenario = c("slow", "central", "fast")
  ) %>%
    mutate(
      diameter_um = case_when(
        scenario == "slow" ~ d_min_um,
        scenario == "central" ~ sqrt(d_min_um * d_max_um),
        scenario == "fast" ~ d_max_um
      ),
      density_kg_m3 = case_when(
        scenario == "slow" ~ 1300,
        scenario == "central" ~ 1975,
        scenario == "fast" ~ 2650
      ),
      ws_m_s = ssc_settling_velocity(diameter_um, density_kg_m3, rho_w = rho_w, nu = nu),
      ws_mm_s = ws_m_s * 1000,
      rouse_P = ws_m_s / (beta * kappa * u_star)
    )

  #Include both a smooth plotting grid and exact sampling heights
  #Avoid z = 0 and z = h, where the Rouse expression has endpoints
  grid_cm <- sort(unique(c(
    seq(
      min(heights_cm),
      max(heights_cm),
      length.out = n_grid
    ),
    heights_cm,
    a_m * 100
  )))

  curves <- crossing(scenarios, height_cm = grid_cm) %>%
    mutate(
      z_m = height_cm / 100,
      #C(z)/Ca = [((h-z)/z) * (a/(h-a))]^P
      C_over_Ca = (
        ((h_m - z_m) / z_m) *
          (a_m / (h_m - a_m))
      )^rouse_P,
      at_sample_height = height_cm %in% heights_cm
    )

  #Pointwise bounds remain correctly ordered even below a
  envelope <- curves %>%
    select(size_class, height_cm, scenario, C_over_Ca) %>%
    pivot_wider(names_from = scenario, values_from = C_over_Ca) %>%
    mutate(
      lower_ratio = pmin(slow, central, fast),
      central_ratio = central,
      upper_ratio = pmax(slow, central, fast)
    ) %>%
    select(size_class, height_cm, lower_ratio, central_ratio, upper_ratio) %>%
    arrange(size_class, height_cm)

  list(
    scenarios = scenarios,
    curves = curves,
    envelope = envelope,
    sampled_curves = curves %>% filter(at_sample_height),
    reference_height_m = a_m
  )
}

##Observed–modeled comparisons----
comparison_class <- function(x) {
  x <- as.character(x)
  x <- gsub("μ", "µ", x, fixed = TRUE)
  x <- gsub("–", "-", x, fixed = TRUE)
  x <- gsub("[[:space:]]+", "", x)
  x <- sub("µm$", "", x)

  case_when(
    x %in% c("1-20", "1.2-20", "<20") ~ "1.2-20",
    TRUE ~ x
  )
}

#Observed concentrations remain unchanged when relative = FALSE
make_comparison_data <- function(
  observed,
  parameters,
  class_levels,
  h_cm,
  n_grid = 300,
  relative = FALSE
) {
  observed <- observed %>%
    filter(size_class %in% class_levels) %>%
    arrange(size_class, height_cm)

  parameters <- parameters %>%
    filter(size_class %in% class_levels)

  stopifnot(
    all(class_levels %in% observed$size_class),
    all(class_levels %in% parameters$size_class),
    !anyDuplicated(parameters$size_class),
    all(is.finite(observed$concentration)),
    all(observed$concentration > 0),
    all(is.finite(observed$height_cm)),
    all(observed$height_cm > 0),
    all(observed$height_cm < h_cm),
    all(is.finite(as.matrix(
      parameters[c("Z_min", "Z_central", "Z_max")]
    )))
  )

  #Height-weighted mean over the sampled interval
  interval_mean <- function(z, concentration) {
    stopifnot(
      length(z) >= 2,
      all(diff(z) > 0)
    )

    sum(
      diff(z) *
        (
          head(concentration, -1) +
            tail(concentration, -1)
        ) / 2
    ) / (max(z) - min(z))
  }

  parts <- lapply(class_levels, function(bin) {
    obs <- observed %>%
      filter(size_class == bin) %>%
      arrange(height_cm)

    pars <- parameters %>%
      filter(size_class == bin)

    z <- seq(
      min(obs$height_cm),
      max(obs$height_cm),
      length.out = n_grid
    )

    observed_mean <- interval_mean(obs$height_cm, obs$concentration)

    eta <- (h_cm - z) / z

    normalized_profile <- function(Z) {
      log_profile <- Z * log(eta)

      #Improve numerical stability
      profile <- exp(log_profile - max(log_profile))
      profile / interval_mean(z, profile)
    }

    C_slow <- normalized_profile(pars$Z_min)
    C_central <- normalized_profile(pars$Z_central)
    C_fast <- normalized_profile(pars$Z_max)

    #Give each modeled scenario the same interval mean as the observed fit when relative = FALSE
    scale_factor <- if (relative) 1 else observed_mean

    modeled <- tibble(
      size_class = bin,
      height_cm = z,
      concentration_lower = scale_factor *
        pmin(C_slow, C_central, C_fast),
      concentration_central = scale_factor * C_central,
      concentration_upper = scale_factor *
        pmax(C_slow, C_central, C_fast)
    )

    if (relative) {
      obs <- obs %>%
        mutate(concentration = concentration / observed_mean)
    }

    list(
      observed = obs,
      modeled = modeled,
      normalization = tibble(
        size_class = bin,
        bottom_height_cm = min(z),
        top_height_cm = max(z),
        observed_interval_mean = observed_mean
      )
    )
  })

  list(
    observed = bind_rows(lapply(parts, `[[`, "observed")) %>%
      mutate(
        size_class = factor(size_class, levels = class_levels)
      ),
    modeled = bind_rows(lapply(parts, `[[`, "modeled")) %>%
      mutate(
        size_class = factor(size_class, levels = class_levels)
      ),
    normalization = bind_rows(
      lapply(parts, `[[`, "normalization")
    )
  )
}

make_profile_labels <- function(observed_coefs, modeled_parameters) {
  observed_coefs %>%
    left_join(modeled_parameters, by = "size_class") %>%
    mutate(
      label = sprintf(
        paste0(
          "Observed profile\n",
          "Z = %+.2f\n",
          "Modeled profile\n",
          "Z = %+.2f (%.2f – %.2f)"
        ),
        Z_observed,
        Z_central,
        Z_min,
        Z_max
      )
    ) %>%
    select(size_class, label)
}

#Read panel limits from observed bar plots
get_original_limits <- function(original_plot, bin) {
  built <- ggplot_build(original_plot)

  panel_layout <- built$layout$layout

  matching_row <- which(
    comparison_class(panel_layout$size_class) == bin
  )

  stopifnot(length(matching_row) == 1)

  panel_id <- as.integer(panel_layout$PANEL[matching_row])
  panel <- built$layout$panel_params[[panel_id]]

  list(x = panel$x.range, y = panel$y.range)
}

make_original_scale_panel <- function(
  comparison,
  labels,
  bin,
  original_plot,
  colors,
  x_title = NULL,
  y_title = NULL,
  title = NULL,
  label_vjust = 1.1
) {
  limits <- get_original_limits(original_plot, bin)

  modeled <- comparison$modeled %>%
    filter(as.character(size_class) == bin) %>%
    arrange(height_cm) %>%
    mutate(size_class = paste0(bin, " µm"))

  observed <- comparison$observed %>%
    filter(as.character(size_class) == bin) %>%
    arrange(height_cm) %>%
    mutate(size_class = paste0(bin, " µm"))

  panel_label <- labels %>%
    filter(as.character(size_class) == bin) %>%
    mutate(size_class = paste0(bin, " µm"))

  panel_color <- unname(colors[bin])

  ggplot() +
    geom_ribbon(
      data = modeled,
      aes(y = height_cm, xmin = concentration_lower, xmax = concentration_upper),
      orientation = "y",
      fill = panel_color,
      alpha = 0.30
    ) +
    geom_path(
      data = modeled,
      aes(x = concentration_central, y = height_cm, linetype = "Central prediction"),
      color = panel_color,
      linewidth = 1.1
    ) +
    geom_path(
      data = observed,
      aes(x = concentration, y = height_cm, linetype = "Observed fit"),
      color = "gray35",
      linewidth = 0.9
    ) +
    geom_text(
      data = panel_label,
      aes(x = Inf, y = Inf, label = label),
      hjust = 1.05,
      vjust = label_vjust,
      size = 3.4
    ) +
    facet_wrap(~size_class) +
    scale_linetype_manual(
      name = NULL,
      breaks = c("Central prediction", "Observed fit"),
      values = c("Central prediction" = "solid", "Observed fit" = "dashed")
    ) +
    scale_y_continuous(breaks = c(10, 20, 30)) +

    #Retain the original panel limits without deleting model data
    coord_cartesian(xlim = limits$x, ylim = limits$y, expand = FALSE) +
    labs(title = title, x = x_title, y = y_title) +
    theme_minimal(base_size = 13, base_family = "Arial") +
    theme(
      panel.grid.minor = element_blank(),
      strip.text = element_text(size = 14),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
      legend.position = "bottom"
    )
}

add_profile_key <- function(plot, key_height = 0.10, key = profile_key) {
  clean_plot <- plot &
    theme(
      legend.position = "none",
      plot.caption = element_blank()
    )

  wrap_plots(
    clean_plot,
    key,
    ncol = 1,
    heights = c(1, key_height)
  )
}

##Correlation panels----
make_correlation_panel <- function(plot_data, stats_data, title_text, x_text, y_text) {
  ggplot(
    plot_data,
    aes(x = ssc_concentration, y = trwp_concentration, color = depth_class)
  ) +
    #Descriptive visual guide; inferential test is Spearman
    geom_smooth(
      aes(group = 1),
      method = "lm",
      formula = y ~ x,
      se = FALSE,
      color = "gray60",
      linetype = "dashed",
      linewidth = 0.8
    ) +
    geom_point(size = 3.2, alpha = 0.9) +
    geom_text(
      data = stats_data,
      aes(x = Inf, y = Inf, label = plot_label),
      inherit.aes = FALSE,
      hjust = 1.1,
      vjust = if (title_text %in% c(
        "250-500 µm",
        "500-1000 µm",
        "Mineral sediment (>1.2 µm)"
      )) 2.5 else 1.3,
      size = 4
    ) +
    scale_color_manual(
      values = correlation_depth_colors,
      breaks = correlation_depth_order,
      limits = correlation_depth_order,
      name = "Depth"
    ) +
    labs(title = title_text, x = x_text, y = y_text) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid.minor = element_blank()
    )
}

#Bold column-heading function
make_correlation_header <- function(header_text) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = header_text, size = 7, fontface = "bold") +
    xlim(0, 1) +
    ylim(0, 1) +
    theme_void() +
    theme(
      plot.margin = margin(0, 0, 0, 0)
    )
}

##Graphical abstract panels----
ga_panel <- function(bars, curves, size_bin, bar_column, curve_column,
                     color, show_height = FALSE) {
  bars <- bars %>%
    filter(as.character(size_class) == size_bin) %>%
    transmute(mid_depth_cm, concentration = .data[[bar_column]])
  curves <- curves %>%
    filter(as.character(size_class) == size_bin) %>%
    transmute(mid_depth_cm, concentration = .data[[curve_column]]) %>%
    arrange(mid_depth_cm)

  stopifnot(
    nrow(bars) > 0, nrow(curves) > 0,
    all(is.finite(bars$concentration)),
    all(is.finite(curves$concentration))
  )

  #One normalizer per panel preserves the relative bar lengths and curve shape
  normalizer <- max(c(bars$concentration, curves$concentration))
  stopifnot(normalizer > 0)
  bars$concentration <- bars$concentration / normalizer
  curves$concentration <- curves$concentration / normalizer

  p <- ggplot() +
    geom_col(
      data = bars, aes(concentration, mid_depth_cm),
      orientation = "y", width = 3.2, fill = color, alpha = 0.85
    ) +
    geom_path(
      data = curves, aes(concentration, mid_depth_cm),
      color = "#454545", linetype = "dashed",
      linewidth = 0.65, lineend = "round"
    ) +
    scale_y_continuous(
      breaks = c(0, h_value), labels = c("Bed", "Surface")
    ) +
    scale_x_continuous(breaks = NULL) +
    coord_cartesian(
      xlim = c(0, 1.08), ylim = c(0, h_value), expand = FALSE
    ) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 12, base_family = ga_font) +
    theme(
      axis.ticks = element_blank(),
      axis.text.y = element_text(size = 7),
      axis.line = element_line(color = "#707070", linewidth = 0.35),
      panel.background = element_rect(fill = "transparent", color = NA),
      plot.background = element_rect(fill = "transparent", color = NA),
      plot.margin = margin(4, 8, 4, 4)
    )

  if (!show_height) p <- p + theme(axis.text.y = element_blank())
  p
}

ga_text_band <- function(label, size = 4, bold = TRUE) {
  ggplot() +
    annotate(
      "text",
      x = 0.5, y = 0.5, label = label, size = size,
      family = ga_font, fontface = if (bold) "bold" else "plain"
    ) +
    xlim(0, 1) +
    ylim(0, 1) +
    ga_band_theme
}



#Field measurements and hydraulics----
##Sampling data and velocity profile----
field_data <- read.csv("data/field_data.csv")

#Net-sample volumes and heights
field_data_net <- field_data %>%
  filter(sample_type == "Net") %>%
  select(
    sample_ID,
    water_volume_m3,
    bottom_depth_cm,
    top_depth_cm,
    mid_depth_cm,
    depth_class,
    mean_velocity_m_s
  )

depth_order <- c("bottom", "mid low", "mid mid", "mid high", "surface")

#Filter field_data to velocity profile data only
field_data_velocity <- field_data %>%
  filter(sample_type == "Net") %>%
  select(sample_ID, depth_class, mid_depth_cm, mean_velocity_m_s)

#Average by depth class (mid_depth_cm is consistent within each class)
velocity_profile <- field_data_velocity %>%
  group_by(depth_class, mid_depth_cm) %>%
  summarise(mean_velocity_m_s = mean(mean_velocity_m_s, na.rm = TRUE), .groups = "drop")

#Fit log-law
#Fit law of the wall to derive shear velocity (u*) (since velocity depth profile was measured)
#u(z) = (u* / κ) * ln(z / z₀)
#Rearranged for lm(): u = (u*/κ) * ln(z) + (u*/κ) * (-ln(z₀))
loglaw_fit <- lm(mean_velocity_m_s ~ log(mid_depth_cm), data = velocity_profile)

cat(sprintf("R² of log-law fit = %.3f\n", summary(loglaw_fit)$r.squared))

#R2 = 0.91 (good fit, move forward plotting idealized curve)

#Extract u* from the slope (slope = u* / κ)
kappa <- 0.4 #von Karman constant

u_star <- coef(loglaw_fit)[["log(mid_depth_cm)"]] * kappa

cat(sprintf("Fitted u* = %.4f m/s\n", u_star))

velocity_profile <- velocity_profile %>%
  mutate(
    depth_class = factor(depth_class, levels = depth_order),
    y_pos_plot = (as.numeric(depth_class) - 1) * 2 + 1.5
  ) %>%
  arrange(mid_depth_cm)

#Total water depth (cm)
h_value <- 38.1

#Add depth measurements from field_data (net sampling mid points, different from grabs)
ss_depth_lookup <- field_data %>%
  filter(sample_type == "Net") %>%
  select(depth_class, mid_depth_cm) %>%
  distinct()

#Add depth measurements from field_data
depth_lookup <- field_data %>%
  filter(sample_type == "Net") %>%
  select(depth_class, mid_depth_cm) %>%
  distinct() %>%
  #Use the measured 36 cm height for surface bulk-water grabs
  mutate(mid_depth_cm = if_else(depth_class == "surface", 36, mid_depth_cm))



#TRWP concentrations----
##Net-sample particle counts----
coarse_particle_counts <- read.csv("data/coarse_particle_counts.csv")

#Calculate size-specific concentration for each replicate
size_specific_concentration <- coarse_particle_counts %>%
  filter(
    !is.na(count),
    size_class_um != "100-250"
  ) %>%
  group_by(sample_ID, size_class_um) %>%
  summarise(
    count = sum(count, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    field_data_net %>%
      select(sample_ID, depth_class, water_volume_m3),
    by = "sample_ID"
  ) %>%
  mutate(concentration_m3 = count / water_volume_m3)

#Read in 100-250 µm coarse particle count data
coarse_100_250um <- read.csv("data/coarse_100_250um.csv")

coarse_count_levels <- c("100-250", "250-500", "500-1000")

#Combine the new 100–250 µm data with the existing larger classes
coarse_count_profile <- bind_rows(
  coarse_100_250um %>%
    transmute(sample_ID, size_class_um, depth_class, concentration_m3),
  size_specific_concentration %>%
    filter(
      size_class_um %in% c("250-500", "500-1000")
    ) %>%
    transmute(sample_ID, size_class_um, depth_class, concentration_m3)
) %>%
  #Drops the unfinished NA rows now; they will automatically enter the analysis once concentrations are added
  filter(is.finite(concentration_m3)) %>%
  mutate(
    size_class_um = factor(size_class_um, levels = coarse_count_levels)
  ) %>%
  left_join(ss_depth_lookup, by = "depth_class")

#Mean count concentration at each depth
coarse_count_summary <- coarse_count_profile %>%
  group_by(depth_class, size_class_um, mid_depth_cm) %>%
  summarise(
    mean_concentration_m3 = mean(concentration_m3, na.rm = TRUE),
    n = sum(!is.na(concentration_m3)),
    .groups = "drop"
  )

##Py-GC/MS calibration and sample processing----
cal_data <- read.csv("data/cals.csv")

#Add SBR_ug column to fines_cal
cal_data <- cal_data %>%
  mutate(
    SBR_ug = sample_ID %>%
      str_extract("^[0-9]+p[0-9]+") %>%
      str_replace("p", ".") %>%
      as.numeric()
  )

#Separate fines (50 split) vs ultrafines (20 split) cals
fines_cal_curve <- cal_data %>%
  filter(split == "50")

ultrafines_cal_curve <- cal_data %>%
  filter(split == "20")

#Linear model fit
lm_fines <- lm(IS_normalized_area ~ SBR_ug, data = fines_cal_curve)
lm_ultra <- lm(IS_normalized_area ~ SBR_ug, data = ultrafines_cal_curve)

summary(lm_fines)
summary(lm_ultra)

###Calibration curve plots----
plot_cal_curve <- function(data, model, title_text) {
  intercept <- unname(coef(model)[1])
  slope <- unname(coef(model)[2])
  
  eq_label <- sprintf(
    "y = %.4fx %s %.4f\nR² = %.4f",
    slope,
    ifelse(intercept < 0, "−", "+"),
    abs(intercept),
    summary(model)$r.squared
  )
  
  ggplot(data, aes(SBR_ug, IS_normalized_area)) +
    geom_point(size = 3, color = "black") +
    geom_abline(
      intercept = intercept,
      slope = slope,
      color = "black",
      linewidth = 1
    ) +
    annotate(
      "text",
      x = -Inf, y = Inf,
      label = eq_label,
      hjust = -0.1, vjust = 1.5,
      size = 5
    ) +
    labs(
      title = title_text,
      x = "SBR (µg)",
      y = "IS normalized area"
    ) +
    theme_minimal(base_family = "Arial")
}

fines_curve <- plot_cal_curve(
  fines_cal_curve, lm_fines,
  "50:1 split ratio cal curve"
)

ultrafines_curve <- plot_cal_curve(
  ultrafines_cal_curve, lm_ultra,
  "20:1 split ratio cal curve"
)

print(fines_curve)
print(ultrafines_curve)


py_data <- read.csv("data/py_data.csv")

py_data <- py_data %>%
  add_column(
    "IS_normalized_area" = (py_data$area_4_vinylcyclohexene) /
      (py_data$area_d6_vinylcyclohexene)
  )

#Assign depth + blank categories
py_data <- py_data %>%
  mutate(
    category = case_when(
      str_starts(sample_ID, "NoiseBlank") ~ "LOD blank",
      str_starts(sample_ID, "DI") ~ "lab blank",
      str_starts(sample_ID, "EB") ~ "field/procedural blank",
      str_starts(sample_ID, "SM") ~ "field/procedural blank",
      str_starts(sample_ID, "MH") ~ "mid high",
      str_starts(sample_ID, "ML") ~ "mid low",
      str_starts(sample_ID, "MM") ~ "mid mid",
      str_starts(sample_ID, "B") ~ "bottom",
      str_starts(sample_ID, "S") ~ "surface",
      TRUE ~ NA_character_
    )
  ) %>% #Assign size classes
  mutate(
    size_raw = str_extract(sample_ID, "(100|20)um"),
    size_class = case_when(
      category %in% c("lab blank", "LOD blank") ~ "all",
      str_detect(size_raw, "100um") ~ "> 100 µm",
      str_detect(size_raw, "20um") ~ "20-100 µm",
      split == "20" & category %in% c(
        "bottom", "mid low", "mid mid", "mid high", "surface", "field/procedural blank"
      ) ~ "1.2-20 µm",
      TRUE ~ NA_character_
    )
  ) %>%
  select(-size_raw)

#Extract model coefficients
fines_intercept <- coef(lm_fines)[1]
fines_slope <- coef(lm_fines)[2]

#Split data and calculate SBR mass
#Rearrange model so SBR_ug = (IS_normalized_area - intercept) / slope
fines_data <- py_data %>%
  filter(split == "50") %>%
  mutate(
    SBR_ug = (IS_normalized_area - fines_intercept) / fines_slope
  )

#Pull out LOD blank rows into their own table, then remove from fines_data_parsed
fines_LOD_blanks <- fines_data %>%
  filter(category == "LOD blank")
fines_data_parsed <- fines_data %>%
  filter(category != "LOD blank")

fines_LOD_signal <- mean(fines_LOD_blanks$IS_normalized_area, na.rm = TRUE) +
  (3 * sd(fines_LOD_blanks$IS_normalized_area, na.rm = TRUE))
fines_LOQ_signal <- mean(fines_LOD_blanks$IS_normalized_area, na.rm = TRUE) +
  (10 * sd(fines_LOD_blanks$IS_normalized_area, na.rm = TRUE))

fines_LOD_signal
fines_LOQ_signal

#Convert signal thresholds to mass thresholds
fines_LOD_mass <- (fines_LOD_signal - fines_intercept) / fines_slope
fines_LOQ_mass <- (fines_LOQ_signal - fines_intercept) / fines_slope

fines_LOD_mass
fines_LOQ_mass

#Separate out fines data from 3 coarse samples with known particle counts (also run with 50 split)
coarse_py_masses <- fines_data_parsed %>%
  filter(is.na(size_class))

fines_data_parsed <- fines_data_parsed %>%
  filter(!is.na(size_class))

#Set ordering for plotting
fines_plot_data <- fines_data_parsed %>%
  mutate(
    category = factor(
      category,
      levels = c(
        "surface",
        "mid high",
        "mid mid",
        "mid low",
        "bottom",
        "field/procedural blank",
        "lab blank"
      )
    ),
    size_class = factor(
      size_class,
      levels = c("> 100 µm", "20-100 µm", "all")
    )
  )

#Read in water volume
bulk_water_data <- read.csv("data/bulk_water_data.csv")

#Create join keys
bulk_water_data_keyed <- bulk_water_data %>%
  mutate(join_key = str_extract(sample_ID, "[^-]+-[^-]+(?=\\s*$)")) #Sample key, e.g. B1-G(a)

fines_plot_data_mass_keyed <- fines_plot_data %>%
  mutate(join_key = str_extract(sample_ID, "^[^-]+-[^-]+")) #Extracts the first "X-Y" segment, e.g. "B1-G(a)"

fines_plot_data_mass_joined <- fines_plot_data_mass_keyed %>%
  left_join(
    bulk_water_data_keyed %>% select(join_key, water_vol_mL),
    by = "join_key"
  ) %>%
  select(-join_key) %>%
  mutate(SBR_per_L_raw = SBR_ug / (water_vol_mL / 1000))

#Procedural blanks; values below LOQ contribute zero
fines_blank_data <- fines_plot_data_mass_joined %>%
  filter(category == "field/procedural blank") %>%
  mutate(SBR_per_L_raw = ifelse(SBR_ug < fines_LOQ_mass, 0, SBR_per_L_raw)) #Zero out all below LOQ

#Size-resolved blank means
blanks_20um <- fines_blank_data %>%
  filter(str_detect(sample_ID, "-20um"))

blank_sub_20um_SBR_ug_L <- mean(blanks_20um$SBR_per_L_raw) #Mean 20um blank = 0.250736 µg/L

blanks_100um <- fines_blank_data %>%
  filter(str_detect(sample_ID, "-100um"))

blank_sub_100um_SBR_ug_L <- mean(blanks_100um$SBR_per_L_raw) #Mean 100um blank = 1.259276 µg/L

fines_plot_data_mass <- fines_plot_data_mass_joined %>%
  filter(!(category == "field/procedural blank" | category == "lab blank")) %>%
  mutate(
    SBR_per_L = ifelse(
      str_detect(sample_ID, "-20um"),
      SBR_per_L_raw - blank_sub_20um_SBR_ug_L,
      SBR_per_L_raw - blank_sub_100um_SBR_ug_L
    )
  )

#Conversion constants
styrene_cal_standard <- 0.30
styrene_tire_average <- 0.15

sbr_br_correction <-
  (1 - styrene_cal_standard) /
    (1 - styrene_tire_average)

sbr_br_fraction_low <- 0.093 #Produces upper tread estimate
sbr_br_fraction_high <- 0.113 #Produces lower tread estimate
tread_fraction_trwp <- 0.50

#Convert SBR to tread and total TRWP mass.
fines_plot_data_mass <- fines_plot_data_mass %>%
  mutate(
    #Convert SBR-calibrated mass to estimated combined SBR + BR
    sbr_br_per_L = SBR_per_L * sbr_br_correction,
    #Tire-tread concentration bounds
    tread_per_L_max = sbr_br_per_L / sbr_br_fraction_low,
    tread_per_L_min = sbr_br_per_L / sbr_br_fraction_high,
    tread_per_L = (tread_per_L_max + tread_per_L_min) / 2,
    #Total TRWP concentration, including mineral encrustation
    trwp_per_L_max = tread_per_L_max / tread_fraction_trwp,
    trwp_per_L_min = tread_per_L_min / tread_fraction_trwp,
    trwp_per_L = tread_per_L / tread_fraction_trwp,
    #Explicit estimated mineral-encrustation concentration
    encrustation_per_L_max = trwp_per_L_max - tread_per_L_max,
    encrustation_per_L_min = trwp_per_L_min - tread_per_L_min,
    encrustation_per_L = trwp_per_L - tread_per_L
  )

#Also calculate masses for coarse particles of known count
coarse_py_masses <- coarse_py_masses %>%
  mutate(
    sbr_br_ug = SBR_ug * sbr_br_correction,
    tread_ug_max = sbr_br_ug / sbr_br_fraction_low,
    tread_ug_min = sbr_br_ug / sbr_br_fraction_high,
    tread_ug = (tread_ug_max + tread_ug_min) / 2,
    trwp_ug_max = tread_ug_max / tread_fraction_trwp,
    trwp_ug_min = tread_ug_min / tread_fraction_trwp,
    trwp_ug = tread_ug / tread_fraction_trwp,
    encrustation_ug_max = trwp_ug_max - tread_ug_max,
    encrustation_ug_min = trwp_ug_min - tread_ug_min,
    encrustation_ug = trwp_ug - tread_ug
  )

#Average masses per depth
fines_summary_mass <- fines_plot_data_mass %>%
  group_by(category, size_class) %>%
  summarise(
    mean_SBR_per_L = mean(SBR_per_L, na.rm = TRUE),
    mean_tread_per_L = mean(tread_per_L, na.rm = TRUE),
    mean_trwp_per_L = mean(trwp_per_L, na.rm = TRUE),
    min_tread_per_L = mean(tread_per_L_min, na.rm = TRUE),
    min_trwp_per_L = mean(trwp_per_L_min, na.rm = TRUE),
    max_tread_per_L = mean(tread_per_L_max, na.rm = TRUE),
    max_trwp_per_L = mean(trwp_per_L_max, na.rm = TRUE),
    .groups = "drop"
  )

#Extract model coefficients
ultra_intercept <- coef(lm_ultra)[1]
ultra_slope <- coef(lm_ultra)[2]

#Split data and calculate SBR mass
#Rearrange model so SBR_ug = (IS_normalized_area - intercept) / slope
ultrafines_data <- py_data %>%
  filter(split == "20") %>%
  mutate(
    SBR_ug = (IS_normalized_area - ultra_intercept) / ultra_slope
  )

#Pull out LOD blank rows into their own table, then remove from ultrafines_data
ultrafines_LOD_blanks <- ultrafines_data %>%
  filter(category == "LOD blank")
ultrafines_data_parsed <- ultrafines_data %>%
  filter(category != "LOD blank") %>%
  filter(IS_normalized_area > 0)

ultrafines_LOD_signal <- mean(ultrafines_LOD_blanks$IS_normalized_area, na.rm = TRUE) +
  (3 * sd(ultrafines_LOD_blanks$IS_normalized_area, na.rm = TRUE))
ultrafines_LOQ_signal <- mean(ultrafines_LOD_blanks$IS_normalized_area, na.rm = TRUE) +
  (10 * sd(ultrafines_LOD_blanks$IS_normalized_area, na.rm = TRUE))

ultrafines_LOD_signal
ultrafines_LOQ_signal

#Set ordering for plotting
ultrafines_plot_data <- ultrafines_data_parsed %>%
  mutate(
    category = factor(
      category,
      levels = c(
        "surface",
        "mid high",
        "mid mid",
        "mid low",
        "bottom",
        "field/procedural blank",
        "lab blank"
      )
    ),
    size_class = factor(
      size_class,
      levels = c("1.2-20 µm", "all")
    )
  )

ultrafines_plot_data_clean <- ultrafines_plot_data %>%
  filter(
    !grepl("blank", as.character(category), ignore.case = TRUE)
  )

ultrafines_summary <- ultrafines_plot_data_clean %>%
  group_by(category, size_class) %>%
  summarise(
    total_IS_normalized_area = sum(IS_normalized_area, na.rm = TRUE),
    .groups = "drop"
  )

##Pooled 1.2–20 µm concentrations----
#All ultrafine blanks are below LOQ; no subtraction applies
#Summarize mean masses for bar lengths
ultrafines_plot_data_mass <- ultrafines_plot_data %>%
  filter(IS_normalized_area > ultrafines_LOQ_signal)

#Sum water volumes once per physical water sample
ultrafines_water_vol <- fines_plot_data_mass_joined %>%
  mutate(
    join_key = str_extract(sample_ID, "^[^-]+-[^-]+")
  ) %>%
  select(join_key, category, water_vol_mL) %>%
  distinct(join_key, .keep_all = TRUE) %>%
  group_by(category) %>%
  summarise(
    total_water_vol_mL = sum(water_vol_mL, na.rm = TRUE),
    n_water_samples = n_distinct(join_key),
    .groups = "drop"
  ) %>%
  mutate(
    total_water_vol_mL = if_else(
      category == "field/procedural blank",
      4500,
      total_water_vol_mL
    )
  ) %>%
  filter(category != "lab blank")

#Summarize summed bar lengths
ultrafines_summary_mass <- ultrafines_plot_data_mass %>%
  group_by(category, size_class) %>%
  summarise(
    #Numerator includes only measurements above LOQ
    total_SBR_ug = sum(SBR_ug, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(ultrafines_water_vol, by = "category") %>%
  mutate(
    #Denominator includes total sampled water volume
    SBR_per_L = total_SBR_ug / (total_water_vol_mL / 1000),
    #Convert SBR-calibrated mass to combined SBR + BR
    sbr_br_per_L = SBR_per_L * sbr_br_correction,
    #Tire-tread concentration bounds
    tread_per_L_max = sbr_br_per_L / sbr_br_fraction_low,
    tread_per_L_min = sbr_br_per_L / sbr_br_fraction_high,
    tread_per_L = (tread_per_L_max + tread_per_L_min) / 2,
    #Total TRWP concentration
    trwp_per_L_max = tread_per_L_max / tread_fraction_trwp,
    trwp_per_L_min = tread_per_L_min / tread_fraction_trwp,
    trwp_per_L = tread_per_L / tread_fraction_trwp,
    #Estimated mineral encrustation
    encrustation_per_L_max = trwp_per_L_max - tread_per_L_max,
    encrustation_per_L_min = trwp_per_L_min - tread_per_L_min,
    encrustation_per_L = trwp_per_L - tread_per_L
  )

##Depth-resolved TRWP concentration tables----
#Total water depth (cm)
#Join depth measurements with TRWP concentration data (replicate)
profile_data <- fines_plot_data_mass %>%
  left_join(depth_lookup, by = c("category" = "depth_class")) %>%
  mutate(h = h_value)
profile_data_ultrafines <- ultrafines_summary_mass %>%
  left_join(depth_lookup, by = c("category" = "depth_class")) %>%
  mutate(h = h_value)

##TRWP concentration-depth profiles by size class (1.2-20, 20-100, >100 µm), with Rouse fits
#1.2-20 µm: averages only (no per-replicate data), reuse ultrafines profile
ultrafines_plot <- profile_data_ultrafines %>%
  mutate(size_class = "1.2-20 µm")

#20-100 µm and >100 µm: replicate-level data already in profile_data
fines_plot <- profile_data

#bars: mean concentration per depth x size_class
trwp_summary_bars <- bind_rows(
  ultrafines_plot %>% select(depth_class = category, size_class, trwp_per_L, mid_depth_cm),
  fines_plot %>%
    group_by(category, size_class) %>%
    summarise(trwp_per_L = mean(trwp_per_L), .groups = "drop") %>%
    left_join(depth_lookup, by = c("category" = "depth_class")) %>%
    rename(depth_class = category)
) %>%
  mutate(size_class = factor(size_class, levels = c("1.2-20 µm", "20-100 µm", "> 100 µm")))

#points: replicate-level, only available for 20-100 and >100 µm
trwp_points <- fines_plot %>%
  mutate(size_class = factor(size_class, levels = c("1.2-20 µm", "20-100 µm", "> 100 µm")))

##Coarse TRWP count tables----
##Net-sample TRWP counts: 100-250, 250-500, and 500-1000 µm
trwp_count_levels <- c("100-250 µm", "250-500 µm", "500-1000 µm")

trwp_count_colors <- c(
  "100-250 µm"  = "#c7e9f1",
  "250-500 µm"  = "#7fcdbb",
  "500-1000 µm" = "#5996CF"
)

#Combine the newly picked 100-250 µm data with the existing larger classes
trwp_count_data <- bind_rows(
  coarse_100_250um %>%
    transmute(
      sample_ID,
      depth_class,
      size_class = "100-250 µm",
      concentration_m3 = as.numeric(concentration_m3)
    ),
  size_specific_concentration %>%
    filter(size_class_um %in% c("250-500", "500-1000")) %>%
    transmute(
      sample_ID,
      depth_class,
      size_class = paste0(size_class_um, " µm"),
      concentration_m3 = as.numeric(concentration_m3)
    )
) %>%
  #Removes the unfinished NA rows now; they will enter automatically later
  #when concentrations are added
  filter(is.finite(concentration_m3)) %>%
  mutate(
    size_class = factor(size_class, levels = trwp_count_levels)
  ) %>%
  left_join(ss_depth_lookup, by = "depth_class")

#Mean concentration at each depth
trwp_count_summary <- trwp_count_data %>%
  group_by(depth_class, size_class, mid_depth_cm) %>%
  summarise(
    mean_concentration_m3 = mean(concentration_m3, na.rm = TRUE),
    sd_concentration_m3 = sd(concentration_m3, na.rm = TRUE),
    n_replicates = sum(
      !is.na(concentration_m3)
    ),
    .groups = "drop"
  )



#Suspended sediment concentrations----
##Sediment inputs and particle size distributions----
psa_data <- read.csv("data/psa_data.csv")
ss_mass_coarse <- read.csv("data/ss_mass_coarse.csv")
ss_mass_fines <- read.csv("data/ss_mass_fines.csv")

#Mean SSC across PSA replicates for each depth × size fraction
mass_by_depth_size <- ss_mass_coarse %>%
  rename(size_class = size_fraction_um) %>%
  group_by(depth_class, size_class) %>%
  summarise(
    mean_g_m3 = mean(ss_g_m3, na.rm = TRUE),
    sd_g_m3   = sd(ss_g_m3, na.rm = TRUE),
    n         = n_distinct(psa_sample_ID),
    se_g_m3   = sd_g_m3 / sqrt(n),
    .groups   = "drop"
  )

#Total PSA mass per depth x size class, pooled across whatever replicates exist
mass_100_2000_by_depth <- mass_by_depth_size %>%
  group_by(depth_class) %>%
  summarise(
    mean_g_m3_100_2000 = sum(mean_g_m3),
    .groups = "drop"
  ) %>%
  left_join(depth_lookup, by = "depth_class")

#Mass weight of each size class within each depth (should sum to 1 per depth)
mass_weights <- mass_by_depth_size %>%
  group_by(depth_class) %>%
  mutate(mass_weight = mean_g_m3 / sum(mean_g_m3)) %>%
  ungroup()

#Average PSD across sample replicates, per depth x size class x diameter
psd_avg <- psa_data %>%
  filter(is.finite(vol_pct)) %>% #removes empty 2000-µm endpoint
  group_by(depth_class, size_class, diameter_um) %>%
  summarise(
    vol_pct = mean(vol_pct),
    .groups = "drop"
  )

#Apply mass weights to averaged PSDs, sum across size classes -> combined PSD per depth
combined_psd <- psd_avg %>%
  left_join(mass_weights, by = c("depth_class", "size_class")) %>%
  mutate(weighted_vol_pct = vol_pct * mass_weight) %>%
  group_by(depth_class, diameter_um) %>%
  summarise(vol_pct = sum(weighted_vol_pct), .groups = "drop")

#Compute D50 per depth from the combined PSD's cumulative distribution
d50_by_depth <- combined_psd %>%
  arrange(depth_class, diameter_um) %>%
  group_by(depth_class) %>%
  mutate(cum_pct = cumsum(vol_pct)) %>%
  summarise(d50 = approx(cum_pct, diameter_um, xout = 50)$y, .groups = "drop")

depth_colors <- c(
  "surface"  = "#c7e9f1",
  "mid high" = "#7fcdbb",
  "mid mid"  = "#5996CF",
  "mid low"  = "#08519c",
  "bottom"   = "#1D2951"
)

#Compute D10, D25, D50, D75, D90 per depth
psd_quantiles_by_depth <- combined_psd %>%
  arrange(depth_class, diameter_um) %>%
  group_by(depth_class) %>%
  mutate(cum_pct = cumsum(vol_pct)) %>%
  summarise(
    d10 = approx(cum_pct, diameter_um, xout = 10)$y,
    d25 = approx(cum_pct, diameter_um, xout = 25)$y,
    d50 = approx(cum_pct, diameter_um, xout = 50)$y,
    d75 = approx(cum_pct, diameter_um, xout = 75)$y,
    d90 = approx(cum_pct, diameter_um, xout = 90)$y,
    .groups = "drop"
  ) %>%
  mutate(depth_class = factor(depth_class,
    levels = c("surface", "mid high", "mid mid", "mid low", "bottom")
  ))

##Replicate-specific sediment size fractions----
subbin_breaks <- c(250, 500, 1000, 2000)
subbin_labels <- c("250-500", "500-1000", "1000-2000")

#Measured concentration for each 250–2000 µm replicate
mass_250_2000_rep <- ss_mass_coarse %>%
  filter(size_fraction_um == "250-2000") %>%
  mutate(
    sample_replicate = as.integer(
      str_extract(psa_sample_ID, "(?<=PSA)\\d+")
    )
  ) %>%
  select(depth_class, sample_replicate, mass_g_m3 = ss_g_m3)

#Assign the PSA channels from each replicate to the three sub-bins
psd_250_2000_rep_binned <- psa_data %>%
  filter(
    size_class == "250-2000",
    is.finite(vol_pct),
    diameter_um >= 250,
    diameter_um < 2000
  ) %>%
  mutate(
    sub_bin = cut(
      diameter_um,
      breaks = subbin_breaks,
      labels = subbin_labels,
      right = FALSE
    )
  )

#Calculate the sub-bin proportions separately for every replicate
subbin_proportions_rep <- psd_250_2000_rep_binned %>%
  group_by(depth_class, sample_replicate, sub_bin) %>%
  summarise(
    vol_pct_in_bin = sum(vol_pct),
    .groups = "drop"
  ) %>%
  group_by(depth_class, sample_replicate) %>%
  mutate(
    proportion = vol_pct_in_bin / sum(vol_pct_in_bin)
  ) %>%
  ungroup()

#Apply each replicate's proportions to its measured mass concentration
subbin_mass_rep <- subbin_proportions_rep %>%
  inner_join(
    mass_250_2000_rep,
    by = c("depth_class", "sample_replicate")
  ) %>%
  mutate(sub_bin_mass_g_m3 = mass_g_m3 * proportion) %>%
  select(depth_class, sample_replicate, sub_bin, sub_bin_mass_g_m3)

#Measured 100–250 µm replicate concentrations
mass_100_250_rep <- ss_mass_coarse %>%
  filter(size_fraction_um == "100-250") %>%
  transmute(
    depth_class,
    sample_replicate = as.integer(
      str_extract(psa_sample_ID, "(?<=PSA)\\d+")
    ),
    size_class = "100-250",
    conc_g_m3 = ss_g_m3
  )

#PSD-derived replicate concentrations for the three larger sub-bins
mass_subbins_rep <- subbin_mass_rep %>%
  transmute(
    depth_class,
    sample_replicate,
    size_class = as.character(sub_bin),
    conc_g_m3 = sub_bin_mass_g_m3
  )

#All replicate-level concentrations
coarse_plot_data_mass_all <- bind_rows(mass_100_250_rep, mass_subbins_rep) %>%
  mutate(
    depth_class = factor(
      depth_class,
      levels = c("surface", "mid high", "mid mid", "mid low", "bottom")
    ),
    size_class = factor(
      size_class,
      levels = c("1000-2000", "500-1000", "250-500", "100-250")
    )
  ) %>%
  distinct(depth_class, conc_g_m3, .keep_all = TRUE)

#Mean concentrations used for the bars
coarse_summary_mass <- coarse_plot_data_mass_all %>%
  group_by(depth_class, size_class) %>%
  summarise(
    mean_conc_g_m3 = mean(conc_g_m3, na.rm = TRUE),
    .groups = "drop"
  )

size_class_colors <- c(
  "100-250"   = "#c7e9f1",
  "250-500"   = "#7fcdbb",
  "500-1000"  = "#5996CF",
  "1000-2000" = "#08519c"
)

##Bulk-water sediment components----
#Mean mineral/organic concentration per depth, for the stacked bar
fines_summary_stack <- ss_mass_fines %>%
  group_by(depth_class) %>%
  summarise(mean_msc = mean(msc_mg_L), mean_omc = mean(omc_mg_L), .groups = "drop") %>%
  pivot_longer(cols = c(mean_msc, mean_omc), names_to = "component", values_to = "conc_mg_L") %>%
  mutate(
    component = recode(component, mean_msc = "Mineral sediment", mean_omc = "Organic matter"),
    component = factor(component, levels = c("Organic matter", "Mineral sediment"))
  ) %>%
  left_join(depth_lookup, by = "depth_class")

#per-replicate total SSC points
fines_points <- ss_mass_fines %>%
  left_join(depth_lookup, by = "depth_class")



#Observed and theoretical profiles----
##Theoretical TRWP settling scenarios----
#Settling velocity calculated using Waldschläger & Schüttrumpf (2019)
#Three density scenarios: 1.1, 1.44, and 2.0 g/cm3
#Shape parameters: L:W = 0.55, L:H = 0.40, Powers Roundness = 4.6 (fragment)
#Constants
g <- 9.81 #m/s2
v <- 1.00e-6 #m2/s (kinematic viscosity of water)
water_density <- 998 #kg/m3
kappa <- 0.4 #von Karman constant
B <- 1 #dimensionless coefficient
u_star <- 0.068 #m/s (from log-law fit)

#Particle shape parameters (Waldschläger & Schüttrumpf 2019)
P <- 4.6 #Powers Roundness (fragment)

#Baseline particle proportions
base_lw_ratio <- 0.55
base_lh_ratio <- 0.40

#Preserve the baseline height-to-width relationship
height_width_ratio <- base_lh_ratio / base_lw_ratio

#Particle lengths to evaluate (µm -> m)
feret_lengths_um <- seq(from = 10, to = 1500, length.out = 300)

#Densities to evaluate (g/cm3 -> kg/m3)
densities <- c(1.1, 1.44, 2.0) * 1000 #kg/m3

#Paired density and shape scenarios
particle_scenarios <- tribble(
  ~density_kg_m3, ~density_label, ~lw_ratio, ~axial_ratio_label,
  1100,           "1.1 g/cm³",    0.30,      "0.30",
  1440,           "1.44 g/cm³",   0.55,      "0.55",
  2000,           "2 g/cm³",      0.70,      "0.70"
) %>%
  mutate(lh_ratio = lw_ratio * height_width_ratio)

max_iterations <- 100

results <- pmap_dfr(
  particle_scenarios,
  function(density_kg_m3, density_label, lw_ratio, axial_ratio_label, lh_ratio) {
    particles <- tibble(feret_length_um = feret_lengths_um) %>%
      mutate(
        density_kg_m3 = density_kg_m3,
        density_label = density_label,
        #Scenario-specific shape information
        lw_ratio = lw_ratio,
        lh_ratio = lh_ratio,
        axial_ratio_label = axial_ratio_label,
        #Particle dimensions in meters
        a = feret_length_um / 1e6,
        b = a * lw_ratio,
        c = a * lh_ratio,
        #Corey Shape Factor
        CSF = c / sqrt(a * b),
        #Equivalent spherical diameter
        Deqi = (a * b * c)^(1 / 3),
        #Relative density
        delta = (
          water_density - density_kg_m3
        ) / water_density,
        #Initial settling-velocity estimate
        W = 0.02
      )

    df <- as.data.frame(particles)
    n <- nrow(df)

    for (iter in seq_len(max_iterations)) {
      for (i in seq_len(n)) {
        df$Re[i] <- calculate_Re(W = df$W[i], Deqi = df$Deqi[i], v = v)

        df$Cd[i] <- calculate_Cd(
          Re = df$Re[i],
          CSF = df$CSF[i],
          Density_run = df$density_kg_m3[i],
          water_density = water_density,
          P = P
        )

        df$W[i] <- calculate_W(
          Cd = df$Cd[i],
          Deqi = df$Deqi[i],
          delta = df$delta[i],
          g = g
        )
      }
    }

    as_tibble(df) %>%
      mutate(
        rouse = W / (kappa * B * u_star)
      )
  }
)

results <- results %>%
  mutate(
    #Derive labels from numeric values to avoid text mismatches
    density_label = factor(
      density_kg_m3,
      levels = c(1100, 1440, 2000),
      labels = c("1.1 g/cm³", "1.44 g/cm³", "2.0 g/cm³")
    ),
    axial_ratio_label = factor(
      sprintf("%.2f", lw_ratio),
      levels = c("0.30", "0.55", "0.70")
    )
  )

density_colors <- c(
  "1.1 g/cm³"  = "#7fcdbb",
  "1.44 g/cm³" = "#2171B5",
  "2.0 g/cm³"  = "#1D2951"
)

rouse_envelope <- results %>%
  group_by(feret_length_um) %>%
  summarise(
    rouse_min = min(rouse, na.rm = TRUE),
    rouse_max = max(rouse, na.rm = TRUE),
    .groups = "drop"
  )

rouse_y_max <- max(results$rouse, na.rm = TRUE) * 1.02

##Modeled TRWP depth profiles----
#Modeled relative Rouse profiles
#Particle-size classes and nominal midpoints
particle_bins <- tribble(
  ~size_class, ~lower_um, ~upper_um,
  "1.2-20 µm", 1.2, 20,
  "20-100 µm", 20, 100,
  "100-250 µm", 100, 250,
  "250-500 µm", 250, 500,
  "500-1000 µm", 500, 1000
) %>%
  mutate(
    midpoint_um = sqrt(lower_um * upper_um),
    size_class = factor(
      size_class,
      levels = c("1.2-20 µm", "20-100 µm", "100-250 µm", "250-500 µm", "500-1000 µm")
    )
  )

#Relative positions of the five actual sampling heights
modeled_depths <- ss_depth_lookup %>%
  distinct(depth_class, mid_depth_cm) %>%
  mutate(z_h = mid_depth_cm / h_value) %>%
  arrange(z_h)

#Lowest sampled relative height used as the reference concentration
z_h_reference <- min(modeled_depths$z_h)

eta_reference <-
  (1 - z_h_reference) /
    z_h_reference

#Convert bin boundaries and midpoints to long format
particle_bin_lengths <- particle_bins %>%
  pivot_longer(
    cols = c(lower_um, midpoint_um, upper_um),
    names_to = "size_position",
    values_to = "length_um"
  )

#Every particle size crossed with every density/shape scenario
bin_model_grid <- crossing(particle_bin_lengths, particle_scenarios) %>%
  mutate(
    Z = pmap_dbl(
      list(length_um, density_kg_m3, lw_ratio, lh_ratio),
      calculate_rouse_at_length
    )
  )

#Midpoint particle size under the middle density/shape scenario
central_bin_Z <- bin_model_grid %>%
  filter(size_position == "midpoint_um", density_kg_m3 == 1440) %>%
  select(size_class, representative_length_um = length_um, Z)

#All bin-edge and scenario profiles at sampled depths
all_depth_profiles <- crossing(bin_model_grid, modeled_depths) %>%
  mutate(
    eta = (1 - z_h) / z_h,
    relative_concentration =
      (eta / eta_reference)^Z
  )

#Envelope based on the two bin edges and all three scenarios
profile_bounds <- all_depth_profiles %>%
  filter(
    size_position %in% c("lower_um", "upper_um")
  ) %>%
  group_by(size_class, depth_class, z_h) %>%
  summarise(
    relative_min = min(relative_concentration, na.rm = TRUE),
    relative_max = max(relative_concentration, na.rm = TRUE),
    .groups = "drop"
  )

#Central bar values
central_depth_profiles <- crossing(central_bin_Z, modeled_depths) %>%
  mutate(
    eta = (1 - z_h) / z_h,
    relative_concentration =
      (eta / eta_reference)^Z
  ) %>%
  left_join(
    profile_bounds,
    by = c("size_class", "depth_class", "z_h")
  )

dz_cm <- 7.62 #layer thickness represented by each 3-in sample window

relative_depth_curve <- tibble(
  z_h = seq(
    min(modeled_depths$z_h),
    max(modeled_depths$z_h),
    length.out = 200
  )
)

central_profile_curves <- crossing(central_bin_Z, relative_depth_curve) %>%
  mutate(
    eta = (1 - z_h) / z_h,
    relative_concentration =
      (eta / eta_reference)^Z
  )

central_profile_labels <- central_bin_Z %>%
  mutate(
    label = sprintf("Z = %.2f", Z)
  )

modeled_profile_colors <- c(
  "1.2-20 µm"   = "#c7e9f1",
  "20-100 µm"   = "#7fcdbb",
  "100-250 µm"  = "#a6cee3",
  "250-500 µm"  = "#5996CF",
  "500-1000 µm" = "#08519c"
)

##Observed TRWP mass profiles----
#Fit each size class using one mean concentration per depth
trwp_rouse_coefs <- trwp_summary_bars %>%
  group_by(size_class) %>%
  group_modify(~ fit_rouse_by_class(.x)) %>%
  ungroup()

print(trwp_rouse_coefs)

z_seq <- seq(3.81, 36, length.out = 100)

trwp_rouse_curves <- trwp_rouse_coefs %>%
  mutate(curve = map2(intercept, Z, ~ rouse_curve(.x, .y, z_seq, "trwp_per_L"))) %>%
  select(size_class, curve) %>%
  unnest(curve)

##Observed coarse sediment profiles----
##Fit Rouse profiles to each size class of coarse SS data
#Actual net-sampling heights for suspended sediment
ss_depth_lookup <- field_data %>%
  filter(sample_type == "Net") %>%
  select(depth_class, mid_depth_cm) %>%
  distinct()

#Join net-sampling heights.
coarse_profile_data <- coarse_plot_data_mass_all %>%
  left_join(ss_depth_lookup, by = "depth_class") %>%
  mutate(h = h_value)

#Keep replicate concentrations for plotting
coarse_rouse_data <- coarse_profile_data

#Prepare depth means for log-linear Rouse fitting
coarse_rouse_means <- coarse_summary_mass %>%
  left_join(ss_depth_lookup, by = "depth_class") %>%
  prepare_rouse_data("mean_conc_g_m3")

rouse_coefs <- coarse_rouse_means %>%
  group_by(size_class) %>%
  group_modify(~ rouse_statistics(lm(log_C ~ log_eta, data = .x))) %>%
  ungroup() %>%
  rename(P = Z)

print(rouse_coefs)

#Predict concentrations across sampled heights
z_seq <- seq(
  min(ss_depth_lookup$mid_depth_cm),
  max(ss_depth_lookup$mid_depth_cm),
  length.out = 100
)

rouse_curves <- rouse_coefs %>%
  mutate(curve = map2(intercept, P, ~ rouse_curve(.x, .y, z_seq, "conc_g_m3"))) %>%
  select(size_class, curve) %>%
  unnest(curve)

coarse_rouse_data <- coarse_rouse_data %>%
  mutate(size_class = factor(size_class, levels = c("100-250", "250-500", "500-1000", "1000-2000")))

rouse_curves <- rouse_curves %>%
  mutate(size_class = factor(size_class, levels = c("100-250", "250-500", "500-1000", "1000-2000")))

#Mean concentrations at sampled heights
rouse_summary_data <- coarse_summary_mass %>%
  left_join(ss_depth_lookup, by = "depth_class") %>%
  mutate(
    size_class = factor(
      size_class,
      levels = c("100-250", "250-500", "500-1000", "1000-2000")
    )
  )

rouse_labels <- rouse_coefs %>%
  mutate(
    size_class = factor(
      size_class,
      levels = c("100-250", "250-500", "500-1000", "1000-2000")
    ),
    label = sprintf(
      "Z = %+.2f\nR² = %.2f\n%s",
      P,
      r_squared,
      ifelse(
        p_Z < 0.001,
        "p < 0.001",
        sprintf("p = %.3f", p_Z)
      )
    )
  )

##Observed bulk-water sediment profiles----
fines_total_result <- fit_sediment_component("ssc_mg_L")
fines_organic_result <- fit_sediment_component("omc_mg_L")
fines_mineral_result <- fit_sediment_component("msc_mg_L")

fines_rouse_results <- tibble(
  component = c("Total suspended sediment", "Organic matter", "Mineral sediment"),
  Z = c(fines_total_result$Z, fines_organic_result$Z, fines_mineral_result$Z),
  R2 = c(fines_total_result$R2, fines_organic_result$R2, fines_mineral_result$R2)
)

fines_rouse_results

##Observed TRWP count profiles----
trwp_count_rouse_data <- prepare_rouse_data(trwp_count_summary, "mean_concentration_m3")
trwp_count_rouse_coefs <- trwp_count_rouse_data %>%
  group_by(size_class) %>%
  group_modify(~ rouse_statistics(lm(log_C ~ log_eta, data = .x))) %>%
  ungroup()

print(trwp_count_rouse_coefs)

#Generate fitted curves
z_seq <- seq(
  min(ss_depth_lookup$mid_depth_cm, na.rm = TRUE),
  max(ss_depth_lookup$mid_depth_cm, na.rm = TRUE),
  length.out = 100
)

trwp_count_rouse_curves <- trwp_count_rouse_coefs %>%
  mutate(curve = map2(intercept, Z, ~ rouse_curve(.x, .y, z_seq, "concentration_m3"))) %>%
  select(size_class, curve) %>%
  unnest(curve)

trwp_count_rouse_labels <- trwp_count_rouse_coefs %>%
  mutate(label = sprintf("Z = %+.2f\nR² = %.2f\np = %s", Z, r_squared, fmt_p(p_Z)))

##Combined TRWP profile tables----
trwp_mass_levels <- c("1.2-20 µm", "20-100 µm", ">100 µm")

trwp_mass_colors <- c(
  "1.2-20 µm" = "#c7e9f1",
  "20-100 µm" = "#7fcdbb",
  ">100 µm"   = "#5996CF"
)

trwp_mass_bars_combined <- trwp_summary_bars %>%
  mutate(
    size_class = factor(
      normalize_trwp_class(size_class),
      levels = trwp_mass_levels
    )
  )

#Add upper and lower bounds from Sv= 9.3%-11.3% range
trwp_mass_bounds_combined <- bind_rows(
  #1.2-20 µm pooled ultrafine concentrations
  ultrafines_summary_mass %>%
    transmute(
      depth_class = as.character(category),
      size_class = "1.2-20 µm",
      trwp_per_L_min,
      trwp_per_L_max
    ),
  #20-100 and >100 µm mean concentrations
  fines_summary_mass %>%
    transmute(
      depth_class = as.character(category),
      size_class = normalize_trwp_class(size_class),
      trwp_per_L_min = min_trwp_per_L,
      trwp_per_L_max = max_trwp_per_L
    )
) %>%
  filter(size_class %in% trwp_mass_levels, depth_class %in% depth_lookup$depth_class)

trwp_mass_bars_combined <- trwp_mass_bars_combined %>%
  mutate(
    depth_class = as.character(depth_class),
    size_class = as.character(size_class)
  ) %>%
  left_join(
    trwp_mass_bounds_combined,
    by = c("depth_class", "size_class")
  ) %>%
  mutate(
    size_class = factor(size_class, levels = trwp_mass_levels)
  )

trwp_mass_points_combined <- trwp_points %>%
  mutate(
    size_class = factor(
      normalize_trwp_class(size_class),
      levels = trwp_mass_levels
    )
  )

trwp_mass_curves_combined <- trwp_rouse_curves %>%
  mutate(
    size_class = factor(
      normalize_trwp_class(size_class),
      levels = trwp_mass_levels
    )
  )

trwp_mass_labels_combined <- trwp_rouse_coefs %>%
  mutate(
    size_class = factor(
      normalize_trwp_class(size_class),
      levels = trwp_mass_levels
    ),
    label = sprintf("Z = %+.2f\nR² = %.2f\np = %s", Z, r_squared, fmt_p(p_Z))
  )

trwp_mass_labels_combined <- trwp_mass_labels_combined %>%
  mutate(
    label_y = if_else(
      as.character(size_class) == ">100 µm",
      17,
      Inf
    ),
    label_vjust = if_else(
      as.character(size_class) == ">100 µm",
      0.5,
      2
    )
  )

##Bulk-water sediment profile tables----
fines_component_levels <- c(
  "Total suspended sediment (>1.2 µm)",
  "Particulate OM (>1.2 µm)",
  "Mineral sediment (>1.2 µm)"
)

fines_component_colors <- c(
  "Total suspended sediment (>1.2 µm)" = "#5996CF",
  "Particulate OM (>1.2 µm)" = "#c7e9f1",
  "Mineral sediment (>1.2 µm)" = "#08519C"
)

sediment_components <- setNames(
  list(fines_total_result, fines_organic_result, fines_mineral_result),
  fines_component_levels
)
sediment_columns <- setNames(c("ssc_mg_L", "omc_mg_L", "msc_mg_L"), fines_component_levels)

fines_ssc_bars_combined <- imap_dfr(
  sediment_components, ~ mutate(.x$means, component = .y)
) %>%
  mutate(component = factor(component, levels = fines_component_levels))

fines_ssc_points_combined <- imap_dfr(
  sediment_columns,
  ~ transmute(fines_points, depth_class, mid_depth_cm,
    concentration = .data[[.x]], component = .y
  )
) %>%
  mutate(component = factor(component, levels = fines_component_levels))

fines_ssc_curves_combined <- imap_dfr(
  sediment_components, ~ mutate(.x$curve, component = .y)
) %>%
  mutate(component = factor(component, levels = fines_component_levels))

#Rouse statistics for panel annotations
fines_ssc_labels_combined <- tibble(
  component = fines_component_levels,
  Z = c(fines_total_result$Z, fines_organic_result$Z, fines_mineral_result$Z),
  r_squared = c(fines_total_result$R2, fines_organic_result$R2, fines_mineral_result$R2),
  p_Z = c(fines_total_result$p, fines_organic_result$p, fines_mineral_result$p)
) %>%
  mutate(
    component = factor(component, levels = fines_component_levels),
    label = sprintf("Z = %+.2f\nR² = %.2f\np = %s", Z, r_squared, fmt_p(p_Z))
  )

##Net-sample sediment profile tables----
net_ssc_levels <- c("100-250", "250-500", "500-1000")

net_ssc_colors <- c(
  "100-250"  = "#c7e9f1",
  "250-500"  = "#7fcdbb",
  "500-1000" = "#5996CF"
)

net_ssc_summary <- rouse_summary_data %>%
  filter(
    as.character(size_class) %in% net_ssc_levels
  ) %>%
  mutate(
    size_class = factor(
      as.character(size_class),
      levels = net_ssc_levels
    )
  )

net_ssc_points <- coarse_rouse_data %>%
  filter(
    as.character(size_class) %in% net_ssc_levels
  ) %>%
  mutate(
    size_class = factor(
      as.character(size_class),
      levels = net_ssc_levels
    )
  )

net_ssc_curves <- rouse_curves %>%
  filter(
    as.character(size_class) %in% net_ssc_levels
  ) %>%
  mutate(
    size_class = factor(
      as.character(size_class),
      levels = net_ssc_levels
    )
  )

net_ssc_labels <- rouse_coefs %>%
  filter(
    as.character(size_class) %in% net_ssc_levels
  ) %>%
  mutate(
    size_class = factor(
      as.character(size_class),
      levels = net_ssc_levels
    ),
    label = sprintf("Z = %+.2f\nR² = %.2f\np = %s", P, r_squared, fmt_p(p_Z))
  )

##Theoretical sediment profiles----
#Calculate SSC predictions using existing hydraulic values
ssc_predictions <- make_ssc_rouse(
  h_m = h_value / 100, #cm -> m
  u_star = u_star,
  heights_cm = modeled_depths$mid_depth_cm,
  a_m = z_h_reference * h_value / 100,
  kappa = kappa,
  beta = B,
  rho_w = water_density,
  nu = v
)

#Settling velocities and theoretical Rouse numbers
ssc_scenarios <- ssc_predictions$scenarios

#Smooth curves for all three scenarios
ssc_profile_curves <- ssc_predictions$curves

#Lower, central, and upper predictions for shaded bands
ssc_profile_bounds <- ssc_predictions$envelope

#Predictions at the actual sampling heights
ssc_sampled_profiles <- ssc_predictions$sampled_curves
ssc_scenarios

##Observed–modeled comparison tables----
ssc_comparison_levels <- c("100-250", "250-500", "500-1000", "1000-2000")
count_comparison_levels <- c("100-250", "250-500", "500-1000")
mass_comparison_levels <- c("1.2-20", "20-100", ">100")

ssc_comparison_colors <- c(
  "100-250" = "#c7e9f1",
  "250-500" = "#7fcdbb",
  "500-1000" = "#5996CF",
  "1000-2000" = "#08519c"
)

mass_comparison_colors <- c(
  "1.2-20" = "#c7e9f1",
  "20-100" = "#7fcdbb",
  ">100" = "#5996CF"
)

#Retain existing observed fitted curves
ssc_observed <- rouse_curves %>%
  transmute(
    size_class = comparison_class(size_class),
    height_cm = mid_depth_cm,
    concentration = conc_g_m3
  )

count_observed <- trwp_count_rouse_curves %>%
  transmute(
    size_class = comparison_class(size_class),
    height_cm = mid_depth_cm,
    concentration = concentration_m3
  )

mass_observed <- trwp_mass_curves_combined %>%
  transmute(
    size_class = comparison_class(size_class),
    height_cm = mid_depth_cm,
    concentration = trwp_per_L
  )

ssc_model_parameters <- ssc_predictions$scenarios %>%
  mutate(size_class = comparison_class(size_class)) %>%
  group_by(size_class) %>%
  summarise(
    Z_min = min(rouse_P),
    Z_central = rouse_P[scenario == "central"],
    Z_max = max(rouse_P),
    .groups = "drop"
  )

#Bounds span bin edges and paired density/shape scenarios
trwp_model_parameters <- bin_model_grid %>%
  mutate(size_class = comparison_class(size_class)) %>%
  group_by(size_class) %>%
  summarise(
    Z_min = min(
      Z[size_position %in% c("lower_um", "upper_um")]
    ),
    Z_central = Z[
      size_position == "midpoint_um" &
        density_kg_m3 == 1440
    ],
    Z_max = max(
      Z[size_position %in% c("lower_um", "upper_um")]
    ),
    .groups = "drop"
  )

#Finite-range theoretical comparator for the observed >100 µm mass fraction
mass_coarse_lower_um <- 100
mass_coarse_upper_um <- 1000

mass_coarse_sizes <- tibble(
  size_position = c("lower_um", "midpoint_um", "upper_um"),
  length_um = c(
    mass_coarse_lower_um,
    sqrt(mass_coarse_lower_um * mass_coarse_upper_um),
    mass_coarse_upper_um
  )
)

mass_coarse_grid <- crossing(mass_coarse_sizes, particle_scenarios) %>%
  mutate(
    Z = pmap_dbl(
      list(length_um, density_kg_m3, lw_ratio, lh_ratio),
      calculate_rouse_at_length
    )
  )

mass_coarse_parameters <- mass_coarse_grid %>%
  summarise(
    size_class = ">100",
    Z_min = min(
      Z[size_position %in% c("lower_um", "upper_um")]
    ),
    Z_central = Z[
      size_position == "midpoint_um" &
        density_kg_m3 == 1440
    ],
    Z_max = max(
      Z[size_position %in% c("lower_um", "upper_um")]
    )
  )

mass_model_parameters <- bind_rows(
  trwp_model_parameters %>%
    filter(size_class %in% c("1.2-20", "20-100")),
  mass_coarse_parameters
)

ssc_comparison <- make_comparison_data(
  observed = ssc_observed,
  parameters = ssc_model_parameters,
  class_levels = ssc_comparison_levels,
  h_cm = h_value,
  relative = FALSE
)

count_comparison <- make_comparison_data(
  observed = count_observed,
  parameters = trwp_model_parameters,
  class_levels = count_comparison_levels,
  h_cm = h_value,
  relative = FALSE
)

mass_comparison <- make_comparison_data(
  observed = mass_observed,
  parameters = mass_model_parameters,
  class_levels = mass_comparison_levels,
  h_cm = h_value,
  relative = FALSE
)

ssc_comparison_labels <- make_profile_labels(
  observed_coefs = rouse_coefs %>%
    transmute(
      size_class = comparison_class(size_class),
      Z_observed = P
    ),
  modeled_parameters = ssc_model_parameters
)

count_comparison_labels <- make_profile_labels(
  observed_coefs = trwp_count_rouse_coefs %>%
    transmute(
      size_class = comparison_class(size_class),
      Z_observed = Z
    ),
  modeled_parameters = trwp_model_parameters
)

mass_comparison_labels <- make_profile_labels(
  observed_coefs = trwp_mass_labels_combined %>%
    transmute(
      size_class = comparison_class(size_class),
      Z_observed = Z
    ),
  modeled_parameters = mass_model_parameters
)



#Statistical tests and reporting summaries----
##Modeled surface-sampling bias----
#Modeled surface-sampling underestimate stats (flow-weighted)
expected_surface_bias <- central_depth_profiles %>%
  mutate(
    #Assign sampling depths (cm above bed)
    mid_depth_cm = case_when(
      depth_class == "bottom" ~ 3.81,
      depth_class == "mid low" ~ 11.43,
      depth_class == "mid mid" ~ 19.05,
      depth_class == "mid high" ~ 26.67,
      depth_class == "surface" ~ 36.00
    ),
    #Predict velocity at each sampling depth
    u_fit = predict(
      loglaw_fit,
      newdata = tibble(mid_depth_cm = mid_depth_cm)
    ),
    #Flow weights (velocity × layer thickness)
    w = u_fit * dz_cm
  ) %>%
  group_by(size_class) %>%
  summarise(
    representative_length_um = first(representative_length_um),
    Z = first(Z),
    #Flow-weighted mean of the five modeled concentrations
    flow_weighted_mean_concentration = weighted.mean(
      relative_concentration,
      w = w,
      na.rm = TRUE
    ),
    #Modeled concentration at surface sampling height
    surface_concentration = relative_concentration[
      depth_class == "surface"
    ][1],
    .groups = "drop"
  ) %>%
  mutate(
    #Positive = percent underestimated by surface sampling
    surface_underestimate_pct =
      100 * (
        flow_weighted_mean_concentration - surface_concentration
      ) / flow_weighted_mean_concentration,
    #Signed version:
    #Negative = underestimate; positive = overestimate
    surface_sampling_bias_pct =
      100 * (
        surface_concentration - flow_weighted_mean_concentration
      ) / flow_weighted_mean_concentration
  )

expected_surface_bias

##TRWP flow-weighted concentrations and depth tests----
h_cm <- 38.1 #total flow depth
#Assumed layer thickness for the surface grab (cm)
#A layer centered at 36 cm would be at most 4.2 cm thick
dz_cm_surface_trwp <- 7.62

conc_long <- bind_rows(
  coarse_count_summary %>%
    transmute(
      depth_class = as.character(depth_class),
      size_bin = paste(size_class_um, "µm"),
      conc = mean_concentration_m3, mid_depth_cm, units = "per m3", source = "coarse"
    ),
  trwp_summary_bars %>%
    transmute(
      depth_class = as.character(depth_class),
      size_bin = size_class,
      conc = trwp_per_L, mid_depth_cm, units = "per L", source = "trwp"
    )
) %>%
  mutate(
    u_fit = predict(loglaw_fit, newdata = tibble(mid_depth_cm = mid_depth_cm)),
    dz    = if_else(source == "trwp" & depth_class == "surface", dz_cm_surface_trwp, dz_cm),
    w     = u_fit * dz
  )

fw_results <- summarize_flow_weighted(conc_long, size_bin, units)

print(fw_results, n = Inf)

depth_levels <- c("bottom", "mid low", "mid mid", "mid high", "surface")

reps_long <- bind_rows(
  coarse_count_profile %>%
    transmute(
      depth_class = as.character(depth_class),
      size_bin = paste(size_class_um, "µm"),
      conc = concentration_m3
    ),
  trwp_points %>%
    transmute(
      depth_class = as.character(category),
      size_bin = size_class,
      conc = trwp_per_L
    )
) %>%
  filter(!is.na(conc)) %>%
  mutate(depth_class = factor(depth_class, levels = depth_levels))

#Keep only bin x depth cells with replicates (drops 1.2-20 µm if present)
reps_long <- reps_long %>%
  add_count(size_bin, depth_class, name = "n_rep") %>%
  filter(n_rep >= 2)

kw_results <- reps_long %>%
  group_by(size_bin) %>%
  kruskal_test(conc ~ depth_class)

dunn_results <- reps_long %>%
  group_by(size_bin) %>%
  dunn_test(conc ~ depth_class, p.adjust.method = "holm") #Holm applied within each size bin (10 pairs)

print(kw_results)

print(
  dunn_results %>%
    dplyr::select(size_bin, group1, group2, n1, n2, statistic, p, p.adj, p.adj.signif),
  n = Inf
)

##Sediment flow-weighted concentrations and depth tests----
#Depths for the coarse table (not stored in coarse_summary_mass)
depth_lookup <- velocity_profile %>%
  mutate(depth_class = as.character(depth_class)) %>%
  distinct(depth_class, mid_depth_cm)

dz_cm_surface_fines <- dz_cm_surface_trwp #same grab-sampler layer assumption as the TRWP bulk samples

coarse_long <- coarse_summary_mass %>%
  mutate(depth_class = as.character(depth_class)) %>%
  left_join(depth_lookup, by = "depth_class") %>%
  transmute(depth_class,
    ss_bin = paste0(size_class, " µm"),
    conc = mean_conc_g_m3, mid_depth_cm, units = "g/m3", source = "coarse"
  )

fines_long <- fines_summary_stack %>%
  transmute(
    depth_class = as.character(depth_class),
    ss_bin = recode(component,
      "Mineral sediment" = "Mineral (>1.2 µm)",
      "Organic matter"   = "Organic matter (>1.2 µm)"
    ),
    conc = conc_mg_L, mid_depth_cm, units = "mg/L", source = "fines"
  )

fines_total <- fines_long %>%
  group_by(depth_class, mid_depth_cm, units, source) %>%
  summarise(conc = sum(conc), .groups = "drop") %>%
  mutate(ss_bin = "Total (>1.2 µm)")

ss_conc_long <- bind_rows(coarse_long, fines_long, fines_total) %>%
  mutate(
    u_fit = predict(loglaw_fit, newdata = tibble(mid_depth_cm = mid_depth_cm)),
    dz    = if_else(source == "fines" & depth_class == "surface", dz_cm_surface_fines, dz_cm),
    w     = u_fit * dz
  )

ss_fw_results <- summarize_flow_weighted(ss_conc_long, ss_bin, units)

print(ss_fw_results, n = Inf)

ss_reps_long <- bind_rows(
  coarse_plot_data_mass_all %>%
    transmute(
      depth_class = as.character(depth_class),
      ss_bin = paste0(size_class, " µm"),
      conc = conc_g_m3
    ),
  fines_points %>%
    transmute(
      depth_class = as.character(depth_class),
      `Total (>1.2 µm)` = ssc_mg_L,
      `Mineral (>1.2 µm)` = msc_mg_L,
      `Organic matter (>1.2 µm)` = omc_mg_L
    ) %>%
    pivot_longer(-depth_class, names_to = "ss_bin", values_to = "conc")
) %>%
  filter(!is.na(conc)) %>%
  mutate(depth_class = factor(depth_class, levels = depth_levels))

ss_kw <- ss_reps_long %>%
  group_by(ss_bin) %>%
  kruskal_test(conc ~ depth_class)

ss_dunn <- ss_reps_long %>%
  group_by(ss_bin) %>%
  dunn_test(conc ~ depth_class, p.adjust.method = "holm")

print(ss_kw)

print(
  ss_dunn %>%
    dplyr::select(ss_bin, group1, group2, n1, n2, statistic, p, p.adj, p.adj.signif),
  n = Inf
)

##TRWP–sediment correlations----
#Size-matched coarse TRWP and SSC depth means
coarse_correlation_data <- trwp_count_summary %>%
  transmute(
    depth_class = as.character(depth_class),
    size_class = str_remove(
      as.character(size_class),
      fixed(" µm")
    ),
    trwp_concentration = mean_concentration_m3
  ) %>%
  inner_join(
    net_ssc_summary %>%
      transmute(
        depth_class = as.character(depth_class),
        size_class = as.character(size_class),
        ssc_concentration = mean_conc_g_m3
      ),
    by = c("depth_class", "size_class")
  ) %>%
  mutate(
    group = paste0(size_class, " µm"),
    collection_method = "Net"
  )

#Total TRWP >1.2 µm at each depth
fine_trwp_total <- trwp_mass_bars_combined %>%
  group_by(depth_class) %>%
  summarise(
    n_size_classes = sum(!is.na(trwp_per_L)),
    trwp_concentration = sum(trwp_per_L, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  #Prevent a partial total if one class is absent
  filter(n_size_classes == 3) %>%
  mutate(
    depth_class = as.character(depth_class)
  )

#Total SSC >1.2 µm from mineral + organic concentrations
fine_ssc_total <- fines_summary_stack %>%
  group_by(depth_class) %>%
  summarise(
    n_components = sum(!is.na(conc_mg_L)),
    ssc_concentration = sum(conc_mg_L, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  #Prevent a partial total if either component is missing
  filter(n_components == 2) %>%
  transmute(
    depth_class = as.character(depth_class),
    group = "Total suspended sediment (>1.2 µm)",
    ssc_concentration
  )

#Organic-matter concentrations
fine_ssc_organic <- fines_summary_stack %>%
  filter(component == "Organic matter") %>%
  transmute(
    depth_class = as.character(depth_class),
    group = "Particulate OM (>1.2 µm)",
    ssc_concentration = conc_mg_L
  )

#Mineral-sediment concentrations
fine_ssc_mineral <- fines_summary_stack %>%
  filter(component == "Mineral sediment") %>%
  transmute(
    depth_class = as.character(depth_class),
    group = "Mineral sediment (>1.2 µm)",
    ssc_concentration = conc_mg_L
  )

#Combine the three fine SSC variables
fine_ssc_correlation_groups <- bind_rows(
  fine_ssc_total,
  fine_ssc_organic,
  fine_ssc_mineral
)

#Join each SSC variable to total fine TRWP by depth
fine_correlation_data <- fine_trwp_total %>%
  select(depth_class, trwp_concentration) %>%
  inner_join(fine_ssc_correlation_groups, by = "depth_class") %>%
  mutate(collection_method = "Bulk water")

#Combine
correlation_data <- bind_rows(
  coarse_correlation_data %>%
    select(depth_class, group, collection_method, ssc_concentration, trwp_concentration),
  fine_correlation_data %>%
    select(depth_class, group, collection_method, ssc_concentration, trwp_concentration)
) %>%
  mutate(
    group = factor(
      group,
      levels = c(
        "100-250 µm",
        "250-500 µm",
        "500-1000 µm",
        "Total suspended sediment (>1.2 µm)",
        "Particulate OM (>1.2 µm)",
        "Mineral sediment (>1.2 µm)"
      )
    )
  )

#Calculate Spearman correlations
correlation_stats <- correlation_data %>%
  group_by(group) %>%
  group_modify(
    ~ {
      d <- .x %>%
        filter(
          is.finite(ssc_concentration),
          is.finite(trwp_concentration)
        )

      test <- cor.test(d$ssc_concentration, d$trwp_concentration, method = "spearman")

      tibble(
        n = nrow(d),
        rho = unname(test$estimate),
        p_value = test$p.value
      )
    }
  ) %>%
  ungroup() %>%
  mutate(
    p_BH = p.adjust(p_value, method = "BH"),
    plot_label = sprintf("\u03c1 = %.2f\np = %.3f\nn = %d", rho, p_value, n)
  )

##Arithmetic means and TRWP share of SSC----
#Average depth means equally; flow-weighted results are calculated separately
average_trwp_counts <- trwp_count_summary %>%
  group_by(size_class) %>%
  summarise(
    average_concentration_m3 = mean(mean_concentration_m3, na.rm = TRUE),
    .groups = "drop"
  )

average_trwp_mass <- trwp_mass_bars_combined %>%
  group_by(size_class) %>%
  summarise(
    average_concentration_ug_L = mean(trwp_per_L, na.rm = TRUE),
    n_depths = sum(!is.na(trwp_per_L)),
    .groups = "drop"
  )

component_means <- fines_summary_stack %>%
  group_by(component) %>%
  summarise(mean_conc_mg_L = mean(conc_mg_L, na.rm = TRUE), .groups = "drop")

fines_overall_means <- bind_rows(
  component_means,
  component_means %>%
    summarise(component = "Combined", mean_conc_mg_L = sum(mean_conc_mg_L))
)

mean_total_trwp_ug_L <- sum(average_trwp_mass$average_concentration_ug_L, na.rm = TRUE)

mean_total_ssc_mg_L <- fines_overall_means %>%
  filter(component == "Combined") %>%
  pull(mean_conc_mg_L)

trwp_percent_of_ssc <- tibble(
  mean_trwp_ug_L = mean_total_trwp_ug_L,
  mean_ssc_mg_L = mean_total_ssc_mg_L,
  mean_ssc_ug_L = mean_ssc_mg_L * 1000,
  trwp_percent_of_ssc = 100 * mean_trwp_ug_L / mean_ssc_ug_L
)

print(average_trwp_counts)
print(average_trwp_mass)
print(fines_overall_means)
print(trwp_percent_of_ssc)

##Measured sampling biases and combined concentrations----
#Start from original, unrounded depth-specific concentrations
trwp_qa_data <- conc_long %>%
  mutate(depth_class = as.character(depth_class)) %>%
  filter(
    source == "trwp" |
      (source == "coarse" &
        size_bin %in% c("100-250 µm", "250-500 µm", "500-1000 µm"))
  ) %>%
  select(source, units, size_bin, depth_class, conc, w)

#Make sure there's only one mean concentration per depth and size
stopifnot(!anyDuplicated(
  trwp_qa_data[c("source", "size_bin", "depth_class")]
))

#Sum size fractions at each depth BEFORE calculating averages
trwp_qa_totals <- trwp_qa_data %>%
  group_by(source, units, depth_class) %>%
  summarise(
    conc = sum(conc),
    w = first(w),
    .groups = "drop"
  ) %>%
  mutate(size_bin = "TOTAL")

#Calculate means and biases for individual bins AND totals
trwp_qa_results <- bind_rows(trwp_qa_data, trwp_qa_totals) %>%
  group_by(source, units, size_bin) %>%
  summarise(
    n_depths = n_distinct(depth_class),
    simple_mean = mean(conc),
    flow_weighted = weighted.mean(conc, w),
    surface_conc = conc[depth_class == "surface"][1],
    bottom_conc = conc[depth_class == "bottom"][1],
    .groups = "drop"
  ) %>%
  mutate(
    #Positive = overestimation; negative = underestimation
    surface_bias_pct =
      100 * (surface_conc / flow_weighted - 1),
    #Positive = bottom enrichment relative to flow-weighted mean
    bottom_enrichment_pct =
      100 * (bottom_conc / flow_weighted - 1)
  )

#Round for display only
trwp_qa_results %>%
  mutate(
    across(
      c(
        simple_mean, flow_weighted, surface_conc,
        bottom_conc, surface_bias_pct, bottom_enrichment_pct
      ),
      ~ round(.x, 3)
    )
  ) %>%
  print(n = Inf)

##Daily flux and equivalent freeway emissions----

#Daily TRWP flux
#1 µg/L = 1 mg/m3
trwp_conc <- trwp_qa_results %>%
  filter(source == "trwp", size_bin == "TOTAL") %>%
  pull(flow_weighted)

discharge_m3_s <- 3.11

trwp_flux_kg_day <- trwp_conc * discharge_m3_s * 86400 / 1e6

#Assume TRWPs consist of 50% tire wear by mass
tw_flux_kg_day <- trwp_flux_kg_day * 0.5

#Daily tire wear emissions from I-405
AADT <- 274000
truck_fraction <- 0.0447
n_trucks <- round(AADT * truck_fraction)
n_passenger <- AADT - n_trucks

#Tire wear emission factors (mg/vehicle/km)
passenger_EF <- 92
truck_EF_min <- 116
truck_EF_max <- 960

#Total tire wear generated per km of freeway per day
emissions_min_kg_km_day <- (
  n_passenger * passenger_EF +
    n_trucks * truck_EF_min
) / 1e6

emissions_max_kg_km_day <- (
  n_passenger * passenger_EF +
    n_trucks * truck_EF_max
) / 1e6

#Equivalent freeway length (km)
#Higher emissions = less freeway needed
freeway_km_min <- tw_flux_kg_day / emissions_max_kg_km_day

freeway_km_max <- tw_flux_kg_day / emissions_min_kg_km_day

#Consolidated results
freeway_flux_results <- tibble(
  trwp_conc_ug_L = trwp_conc,
  trwp_flux_kg_day = trwp_flux_kg_day,
  tw_flux_kg_day = tw_flux_kg_day,
  passenger_vehicles_day = n_passenger,
  trucks_day = n_trucks,
  emissions_min_kg_km_day = emissions_min_kg_km_day,
  emissions_max_kg_km_day = emissions_max_kg_km_day,
  freeway_km_min = freeway_km_min,
  freeway_km_max = freeway_km_max
)

print(freeway_flux_results, width = Inf)


##Particle identification and count-to-mass reporting----
coarse_py_masses

#MH2-100-250um (n = 111 particles)
#312.0472 ug TRWP
#2.811236 ug/particle average
#S1-all (100-1000um) (n = 779 particles)
#2759.605 ug TRWP (1238.5926 ug + 1521.0120 ug A and B samples)
#3.542497 ug/particle average

#Directly measured particle masses
#500-1000 µm = 56.435 µg/particle (n = 7)
#250-500 µm = 9.849 µg/particle (n = 166)

#Wilson CI for Py-GC/MS confirmed picked particles
x <- 140; n <- 141

prop.test(x, n, correct = FALSE)$conf.int #Wilson score interval, no continuity correction

#Calculate geometric mean particle diameters for count-to-mass conversion
size_midpoints <- tibble(
  size_range = c(
    "100-250 µm", "100-1000 µm",
    "250-500 µm", "500-1000 µm"
  ),
  lower_um = c(100, 100, 250, 500),
  upper_um = c(250, 1000, 500, 1000)
) %>%
  mutate(
    geo_mean_um = sqrt(lower_um * upper_um)
  )

print(size_midpoints)

##Measured and modeled particle masses----
measured_mass_data <- tribble(
  ~size_range, ~length_um, ~mass_ug, ~method, ~n_particles,
  "100–250 µm", 158, 1.405618, "Py-GC/MS (no mineral encrustation)", 111, #No mineral encrustation
  "100–1000 µm", 316, 1.771249, "Py-GC/MS (no mineral encrustation)", 779, #No mineral encrustation
  "100–250 µm", 158, 2.811236, "Py-GC/MS", 111,
  "100–1000 µm", 316, 3.542497, "Py-GC/MS", 779,
  "250–500 µm", 354, 9.849, "Directly measured mass", 166,
  "500–1000 µm", 707, 56.435, "Directly measured mass", 7
) %>%
  mutate(
    method = factor(
      method,
      levels = c("Directly measured mass", "Py-GC/MS", "Py-GC/MS (no mineral encrustation)")
    )
  )

#Read in mock data from MaTCH (uses Tanoiri et al. 2021 volume equation, and same 3 density values as earlier)
match_mock_data <- read_csv("data/match_mock_data.csv") %>%
  mutate(
    density = factor(
      density_mg_um3,
      levels = c(1.10e-9, 1.44e-9, 2.00e-9),
      labels = c("1.1 g/cm³", "1.44 g/cm³", "2.0 g/cm³")
    ),
    axial_ratio = factor(
      density_mg_um3,
      levels = c(1.10e-9, 1.44e-9, 2.00e-9),
      labels = c("0.30", "0.55", "0.70")
    ),
    mass_ug = mass_mg * 1000
  )



#Manuscript figures----
##Figure 3A: conceptual Rouse profiles----
rouse_profiles <- tibble(
  Z = c(-1.0, -0.4, NA, 0.4, 1.0, 8), #<- updated Z values
  label = c(
    "Surface", "Rising\nSuspended", "Washload",
    "Settling\nSuspended", "Bed Load", "Immobile"
  )
)

z_norm <- seq(0.011, 0.99, length.out = 800)

a_norm <- 0.01 #reference height near bed

#Build all profiles except washload
conceptual_profile_data <- rouse_profiles |>
  filter(label != "Washload") |>
  rowwise() |>
  reframe(
    z_norm = z_norm,
    label  = label,
    Z      = Z,
    C_raw  = ((a_norm / z_norm) * ((1 - z_norm) / (1 - a_norm)))^Z
  ) |>
  group_by(label) |>
  mutate(
    C_norm = (C_raw - min(C_raw)) / (max(C_raw) - min(C_raw))
  ) |>
  ungroup()

#Add washload as a true vertical line at x = 1
washload_data <- tibble(z_norm = z_norm, C_norm = 1, label = "Washload")

conceptual_profile_data <- bind_rows(conceptual_profile_data, washload_data) |>
  mutate(
    label = factor(label, levels = rouse_profiles$label)
  )

blues_colors <- brewer.pal(9, "Blues")[c(3, 5, 4, 6, 7, 9)]

names(blues_colors) <- rouse_profiles$label

#Manual label placement to better match Cowger et al. 2021
label_data <- tibble(
  label = factor(
    c(
      "Surface", "Rising\nSuspended", "Washload",
      "Settling\nSuspended", "Bed Load", "Immobile"
    ),
    levels = rouse_profiles$label
  ),
  x_pos = c(0.14, 0.30, 0.985, 0.30, 0.14, 0.045),
  y_pos = c(0.90, 0.78, 0.54, 0.234, 0.10, 0.04),
  angle = c(10, 32, 0, -30, -10, 0),
  hjust = c(0, 0, 1, 0, 0, 0)
)

rouse_conceptual_plot <- ggplot(conceptual_profile_data, aes(x = C_norm, y = z_norm, color = label)) +
  geom_line(linewidth = 1.3) +
  geom_text(
    data = label_data,
    aes(x = x_pos, y = y_pos, label = label, color = label, angle = angle),
    hjust = label_data$hjust,
    size = 3.8,
    fontface = "bold",
    lineheight = 0.85,
    show.legend = FALSE
  ) +
  scale_color_manual(values = blues_colors) +
  scale_x_continuous(
    name   = "Normalized Concentration",
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1.0),
    expand = c(0, 0.01)
  ) +
  scale_y_continuous(
    name   = "Normalized Depth",
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  labs(
    title    = "Conceptual Rouse Concentration Depth Profiles",
    subtitle = "Adapted from Cowger et al. 2021"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position  = "none",
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

rouse_conceptual_plot
ggsave("figures/rouse_profile_conceptual.png", plot = rouse_conceptual_plot, width = 6, height = 5, dpi = 600)

##Figure 3B: modeled Rouse numbers----
rouse_density_plot <- ggplot(
  results,
  aes(x = feret_length_um, y = rouse, color = density_label, group = density_label)
) +

  #Transport-regime shading
  annotate(
    "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = -Inf,
    ymax = 0.8,
    fill = "#C6DBEF",
    alpha = 0.4
  ) +
  annotate(
    "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = 0.8,
    ymax = 2.5,
    fill = "#6BAED6",
    alpha = 0.4
  ) +
  annotate(
    "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = 2.5,
    ymax = Inf,
    fill = "#2171B5",
    alpha = 0.4
  ) +
  annotate(
    "text",
    x = 1450,
    y = 0.4,
    label = "Washload",
    hjust = 1,
    size = 3.5,
    color = "grey20"
  ) +
  annotate(
    "text",
    x = 1450,
    y = 1.44,
    label = "Settling suspended load",
    hjust = 1,
    size = 3.5,
    color = "grey20"
  ) +
  annotate(
    "text",
    x = 1450,
    y = 3.75,
    label = "Bed load",
    hjust = 1,
    size = 3.5,
    color = "grey20"
  ) +

  #Combined density-and-shape envelope
  geom_ribbon(
    data = rouse_envelope,
    aes(x = feret_length_um, ymin = rouse_min, ymax = rouse_max),
    inherit.aes = FALSE,
    fill = "grey70",
    alpha = 0.25
  ) +

  #Scenario lines
  #The linetype mapping generates the second legend,
  #while all three plotted lines remain solid
  geom_line(
    aes(linetype = axial_ratio_label),
    linewidth = 1.2
  ) +
  scale_color_manual(
    values = density_colors,
    name = "Particle density",
    guide = guide_legend(order = 1)
  ) +
  scale_linetype_manual(
    values = c("0.30" = "solid", "0.55" = "solid", "0.70" = "solid"),
    name = "Axial ratio\n(width/length)",
    guide = guide_legend(
      order = 2,
      override.aes = list(
        color = unname(density_colors),
        linewidth = 1.2
      )
    )
  ) +
  scale_x_continuous(
    name = "Length (µm)",
    limits = c(0, 1500),
    breaks = c(0, 500, 1000, 1500),
    labels = scales::label_number(big.mark = ""),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    name = "Rouse Number (Z)",
    limits = c(0, rouse_y_max),
    breaks = scales::breaks_pretty(n = 6),
    expand = c(0, 0)
  ) +
  labs(title = "Rouse Number vs. TRWP Particle Size") +
  theme_bw(base_size = 13) +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.background = element_rect(
      fill = alpha("white", 0.8),
      color = NA
    ),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 20, 5, 5)
  )

rouse_density_plot

rouse_density_plot <- rouse_density_plot &
  figure_font

ggsave(
  "figures/rouse_density_envelope.png",
  plot = rouse_density_plot,
  width = 7,
  height = 5,
  dpi = 600,
  bg = "white"
)

##Figure 3C: modeled relative depth profiles----
modeled_rouse_profiles <- ggplot() +
  #Central modeled concentrations
  geom_col(
    data = central_depth_profiles,
    aes(x = relative_concentration, y = z_h, fill = size_class),
    orientation = "y",
    width = 0.10
  ) +

  #Range across bin edges and density/shape scenarios
  geom_errorbarh(
    data = central_depth_profiles,
    aes(xmin = relative_min, xmax = relative_max, y = z_h),
    height = 0.025,
    linewidth = 0.6,
    color = "gray35"
  ) +

  #Smooth central Rouse profile
  geom_line(
    data = central_profile_curves,
    aes(x = relative_concentration, y = z_h),
    color = "gray45",
    linetype = "dashed",
    linewidth = 0.8
  ) +

  #Central modeled Rouse number
  geom_text(
    data = central_profile_labels,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1,
    vjust = 1.5,
    size = 4
  ) +
  facet_wrap(~size_class, ncol = 1) +
  scale_fill_manual(values = modeled_profile_colors, guide = "none") +
  scale_x_continuous(
    #name = "Relative concentration, C(z)/C(zref) (zref/h = 0.1)",
    name = "Relative concentration, C(z)/C(zref)",
    limits = c(0, 1.02),
    breaks = seq(0, 1, by = 0.25),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    name = expression(
      "Relative height above bed (" * z / h * ")"
    ),
    limits = c(0, 1),
    breaks = modeled_depths$z_h,
    labels = scales::label_number(accuracy = 0.1),
    expand = c(0, 0)
  ) +
  labs(
    title = "Modeled TRWP Relative Rouse Profiles",
  ) +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

modeled_rouse_profiles

modeled_rouse_profiles <- modeled_rouse_profiles &
  figure_font

ggsave(
  "figures/modeled_relative_rouse_profiles.png",
  plot = modeled_rouse_profiles,
  width = 7,
  height = 12,
  dpi = 600,
  bg = "white"
)

##Build shared observed-profile panels----
p_trwp_mass <- ggplot() +
  geom_col(
    data = trwp_mass_bars_combined,
    aes(x = trwp_per_L, y = mid_depth_cm, fill = size_class),
    orientation = "y",
    width = 3
  ) +
  geom_errorbarh(
    data = trwp_mass_bars_combined,
    aes(
      xmin = trwp_per_L_min,
      xmax = trwp_per_L_max,
      y = mid_depth_cm,
      color = size_class
    ),
    height = 1,
    linewidth = 0.6,
    show.legend = FALSE
  ) +
  geom_point(
    data = trwp_mass_points_combined,
    aes(x = trwp_per_L, y = mid_depth_cm, fill = size_class),
    shape = 21,
    size = 2.8,
    stroke = 0.3,
    alpha = 0.85,
    position = position_jitter(height = 0.6, width = 0)
  ) +
  geom_line(
    data = trwp_mass_curves_combined,
    aes(x = trwp_per_L, y = mid_depth_cm),
    color = "gray50",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_text(
    data = trwp_mass_labels_combined,
    aes(x = Inf, y = label_y, label = label, vjust = label_vjust),
    hjust = 1.1,
    size = 4,
    color = "black"
  ) +
  facet_wrap(~size_class, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = trwp_mass_colors, guide = "none") +
  scale_color_manual(
    values = c(
      "1.2-20 µm" = "#78AAB4",
      "20-100 µm" = "#4D9E90",
      ">100 µm"   = "#1D4F7A"
    ),
    guide = "none"
  ) +
  scale_y_continuous(
    limits = c(0, h_value),
    breaks = c(10, 20, 30)
  ) +
  labs(
    x = "TRWP concentration (µg/L)",
    y = "Height above bed (cm)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank()
  )

#Choose the left boundary for each panel here
p_count_small <- make_trwp_count_panel("100-250 µm", xmin = 0)
p_count_medium <- make_trwp_count_panel("250-500 µm", xmin = 0)
p_count_large <- make_trwp_count_panel("500-1000 µm", xmin = 0)

#Put the column heading on the top panel
p_count_small <- p_count_small +
  labs(title = "TRWP") +
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    plot.title.position = "plot"
  )

#Put axis titles on the middle and bottom panels
p_count_medium <- p_count_medium +
  labs(y = "Height above bed (cm)")

p_count_large <- p_count_large +
  labs(
    x = expression(TRWP ~ concentration ~ (particles / m^3))
  )

p_trwp_counts <- wrap_plots(
  p_count_small,
  p_count_medium,
  p_count_large,
  ncol = 1,
  heights = c(1, 1, 1)
)

#Three vertically faceted SSC panels
p_ss_fines <- ggplot() +
  geom_col(
    data = fines_ssc_bars_combined,
    aes(x = mean_concentration, y = mid_depth_cm, fill = component),
    orientation = "y",
    width = 3
  ) +
  geom_point(
    data = fines_ssc_points_combined,
    aes(x = concentration, y = mid_depth_cm, fill = component),
    shape = 21,
    color = "gray25",
    size = 2.8,
    stroke = 0.3,
    alpha = 0.85,
    position = position_jitter(height = 0.6, width = 0)
  ) +
  geom_line(
    data = fines_ssc_curves_combined,
    aes(x = concentration, y = mid_depth_cm),
    color = "gray50",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_text(
    data = fines_ssc_labels_combined,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1,
    vjust = 1.2,
    size = 4,
    color = "black"
  ) +
  facet_wrap(
    ~component,
    ncol = 1,
    scales = "fixed",
    labeller = labeller(
      component = function(x) {
        sub("Total suspended sediment", "Total", x, fixed = TRUE)
      }
    )
  ) +
  scale_fill_manual(values = fines_component_colors, guide = "none") +
  scale_y_continuous(
    limits = c(0, h_value),
    breaks = c(10, 20, 30)
  ) +
  labs(
    #Blank title reserves the same space occupied by the TRWP heading
    title = "\u00A0",
    x = "Suspended sediment concentration (mg/L)",
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(
      size = 20,
      face = "bold",
      margin = margin(t = 3, b = 5)
    ),
    plot.title = element_text(
      size = 20,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    plot.title.position = "plot"
  )

p_ss_coarse <- ggplot() +
  geom_col(
    data = net_ssc_summary,
    aes(x = mean_conc_g_m3, y = mid_depth_cm, fill = size_class),
    orientation = "y",
    width = 3
  ) +
  geom_point(
    data = net_ssc_points,
    aes(x = conc_g_m3, y = mid_depth_cm, fill = size_class),
    shape = 21,
    size = 2.8,
    stroke = 0.3,
    alpha = 0.85,
    position = position_jitter(height = 0.6, width = 0)
  ) +
  geom_line(
    data = net_ssc_curves,
    aes(x = conc_g_m3, y = mid_depth_cm),
    color = "gray50",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_text(
    data = net_ssc_labels,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.08,
    vjust = 1.4,
    size = 4
  ) +
  facet_wrap(
    ~size_class,
    ncol = 1,
    scales = "free_x",
    labeller = labeller(
      size_class = ~ paste0(.x, " µm")
    )
  ) +
  scale_fill_manual(values = net_ssc_colors, guide = "none") +
  labs(
    title = "Suspended sediment",
    x = expression(
      Suspended ~ sediment ~ concentration ~ (g / m^3)
    ),
    y = NULL
  ) +
  theme_minimal(base_size = 13)

#Add bolded labels
p_trwp_counts <- p_trwp_counts +
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    strip.text = element_text(size = 15),
    plot.title.position = "plot"
  )

p_ss_coarse <- p_ss_coarse +
  labs(title = "Suspended sediment") +
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    strip.text = element_text(size = 15),
    plot.title.position = "plot"
  )

#Fine-figure column headings and matching subheading sizes
#Column-title size matches the coarse figure
fine_column_title_size <- 18

fine_subheading_size <- 15

p_trwp_mass <- p_trwp_mass +
  labs(title = "TRWP") +
  theme(
    plot.title = element_text(
      size = fine_column_title_size,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    strip.text = element_text(
      size = fine_subheading_size,
      face = "plain",
      margin = margin(t = 3, b = 5)
    ),
    plot.title.position = "plot"
  )

p_ss_fines <- p_ss_fines +
  labs(title = "Suspended sediment") +
  theme(
    plot.title = element_text(
      size = fine_column_title_size,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    strip.text = element_text(
      size = fine_subheading_size,
      face = "bold",
      margin = margin(t = 3, b = 5)
    ),
    plot.title.position = "plot"
  )

net_trwp_ss_plot <-
  (p_trwp_counts | p_ss_coarse) +
  plot_layout(widths = c(1, 1))

net_trwp_ss_plot

net_trwp_ss_plot <- net_trwp_ss_plot &
  figure_font

bulk_water_trwp_ss_plot <-
  (p_trwp_mass | p_ss_fines) +
  plot_layout(
    widths = c(1, 1)
  )

bulk_water_trwp_ss_plot

bulk_water_trwp_ss_plot <- bulk_water_trwp_ss_plot &
  figure_font

##Build coarse sediment panel used to match comparison axes----
ss_coarse_rouse <- ggplot() +
  geom_col(
    data = rouse_summary_data,
    aes(x = mean_conc_g_m3, y = mid_depth_cm, fill = size_class),
    orientation = "y", width = 3
  ) +
  geom_point(
    data = coarse_rouse_data,
    aes(x = conc_g_m3, y = mid_depth_cm, fill = size_class),
    shape = 21, size = 2.8, stroke = 0.3, alpha = 0.85,
    position = position_jitter(height = 0.6, width = 0)
  ) +
  geom_line(
    data = rouse_curves,
    aes(x = conc_g_m3, y = mid_depth_cm),
    color = "gray50", linetype = "dashed", linewidth = 0.8
  ) +
  geom_text(
    data = rouse_labels,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1,
    vjust = 1.1,
    size = 4,
    color = "black"
  ) +
  facet_wrap(~size_class,
    ncol = 2, scales = "free_x",
    labeller = labeller(size_class = ~ paste0(.x, " \u00b5m"))
  ) +
  scale_fill_manual(values = size_class_colors, guide = "none") +
  labs(
    x = expression(Suspended ~ sediment ~ concentration ~ (g / m^3)),
    y = "Height above bed (cm)"
  ) +
  theme_minimal(base_size = 13)

ss_coarse_rouse

ss_coarse_rouse <- ss_coarse_rouse &
  figure_font

##Build shared observed–modeled panels----
ssc_panels <- lapply(
  ssc_comparison_levels,
  function(bin) {
    make_original_scale_panel(
      comparison = ssc_comparison,
      labels = ssc_comparison_labels,
      bin = bin,
      original_plot = ss_coarse_rouse,
      colors = ssc_comparison_colors,
      x_title = "Suspended sediment concentration (g/m³)",
      y_title = "Height above bed (cm)"
    )
  }
)

ssc_theoretical_observed_base <- (
  wrap_plots(ssc_panels, ncol = 2, guides = "collect", axis_titles = "collect")
) &
  theme(legend.position = "none")

original_count_panels <- list(p_count_small, p_count_medium, p_count_large)

net_panels <- list()

for (i in seq_along(count_comparison_levels)) {
  bin <- count_comparison_levels[i]

  net_panels[[2 * i - 1]] <- make_original_scale_panel(
    comparison = count_comparison,
    labels = count_comparison_labels,
    bin = bin,
    original_plot = original_count_panels[[i]],
    colors = ssc_comparison_colors,
    title = if (i == 1) "TRWP" else NULL,
    x_title = if (i == 3) {
      "TRWP concentration (particles/m³)"
    } else NULL,
    y_title = if (i == 2) {
      "Height above bed (cm)"
    } else NULL
  )

  net_panels[[2 * i]] <- make_original_scale_panel(
    comparison = ssc_comparison,
    labels = ssc_comparison_labels,
    bin = bin,
    original_plot = p_ss_coarse,
    colors = ssc_comparison_colors,
    title = if (i == 1) "Suspended sediment" else NULL,
    x_title = if (i == 3) {
      "Suspended sediment concentration (g/m³)"
    } else NULL
  )
}

net_theoretical_observed <- (
  wrap_plots(net_panels, ncol = 2, guides = "collect") #+
  #plot_annotation(caption = comparison_caption)
) &
  theme(legend.position = "bottom")

mass_panels <- lapply(
  seq_along(mass_comparison_levels),
  function(i) {
    make_original_scale_panel(
      comparison = mass_comparison,
      labels = mass_comparison_labels,
      bin = mass_comparison_levels[i],
      original_plot = p_trwp_mass,
      colors = mass_comparison_colors,
      label_vjust = if (i %in% c(1, 2)) 1.45 else 1.1,
      title = if (i == 1) "TRWP" else NULL,
      x_title = if (i == 3) {
        "TRWP concentration (µg/L)"
      } else NULL,
      y_title = if (i == 2) {
        "Height above bed (cm)"
      } else NULL
    )
  }
)

mass_theoretical_observed <- wrap_plots(
  mass_panels,
  ncol = 1,
  guides = "collect"
) &
  theme(legend.position = "none")

profile_key <- ggplot() +

  #Observed profile: gray dashed line
  annotate(
    "segment",
    x = 0.04, xend = 0.15,
    y = 0.50, yend = 0.50,
    color = "gray35",
    linetype = "dashed",
    linewidth = 0.9
  ) +
  annotate(
    "text",
    x = 0.18, y = 0.50,
    label = "Observed profiles",
    hjust = 0,
    size = 4,
    family = "Arial"
  ) +

  #Modeled profiles: three vertically stacked colored lines
  annotate(
    "segment",
    x = 0.57, xend = 0.68,
    y = 0.78, yend = 0.78,
    color = "#c7e9f1",
    linewidth = 1.2
  ) +
  annotate(
    "segment",
    x = 0.57, xend = 0.68,
    y = 0.50, yend = 0.50,
    color = "#7fcdbb",
    linewidth = 1.2
  ) +
  annotate(
    "segment",
    x = 0.57, xend = 0.68,
    y = 0.22, yend = 0.22,
    color = "#08519c",
    linewidth = 1.2
  ) +
  annotate(
    "text",
    x = 0.71, y = 0.50,
    label = "Modeled profiles",
    hjust = 0,
    size = 4,
    family = "Arial"
  ) +
  coord_cartesian(
    xlim = c(0, 1.08),
    ylim = c(0, 1),
    expand = FALSE,
    clip = "off"
  ) +
  theme_void() +
  theme(
    plot.margin = margin(5, 10, 5, 10)
  )

profile_key_ssc <- profile_key

#Remove the three existing modeled-color segments.
#Keep the observed line and both text labels.
profile_key_ssc$layers <- profile_key_ssc$layers[c(1, 2, 6)]

profile_key_ssc <- profile_key_ssc +
  annotate(
    "segment",
    x = rep(0.57, 4),
    xend = rep(0.68, 4),
    y = c(0.86, 0.62, 0.38, 0.14),
    yend = c(0.86, 0.62, 0.38, 0.14),
    color = c("#c7e9f1", "#7fcdbb", "#5996CF", "#08519c"),
    linewidth = 1.2
  )

ssc_theoretical_observed <- add_profile_key(
  ssc_theoretical_observed_base,
  key_height = 0.12,
  key = profile_key_ssc
)

net_theoretical_observed <- add_profile_key(net_theoretical_observed, key_height = 0.08)

#Figure 5B panels without the key or caption----
mass_theoretical_observed <- wrap_plots(
  mass_panels,
  ncol = 1,
  guides = "collect"
) &
  theme(legend.position = "none")

mass_profile_key <- profile_key 

#Display updated figures
ssc_theoretical_observed
net_theoretical_observed
mass_theoretical_observed

##Figure 4A: coarse concentration profiles----
ggsave(
  "figures/TRWP_SS_net_profiles.png",
  net_trwp_ss_plot,
  width = 10,
  height = 8,
  dpi = 600,
  bg = "white"
)

##Figure 4B: coarse observed–modeled profiles----
ggsave(
  "figures/TRWP_SSC_net_theoretical_vs_observed.png",
  plot = net_theoretical_observed,
  width = 10,
  height = 9,
  dpi = 600,
  bg = "white"
)

##Figure 5A: bulk-water concentration profiles----
ggsave(
  "figures/TRWP_SS_bulk_water_profiles.png",
  plot = bulk_water_trwp_ss_plot,
  width = 8,
  height = 8,
  dpi = 600,
  bg = "white"
)

##Figure 5B: TRWP mass observed–modeled profiles and separate key----
ggsave(
  "figures/TRWP_mass_theoretical_vs_observed.png",
  plot = mass_theoretical_observed,
  width = 4,
  height = 8,
  dpi = 600,
  bg = "white"
)

ggsave(
  "figures/TRWP_mass_theoretical_vs_observed_key.png",
  plot = mass_profile_key,
  width = 4,
  height = 0.5,
  dpi = 600,
  bg = "white"
)



#Supplementary figures----
##Figure S3: total coarse sediment concentration----
ssc_all <- ggplot(
  mass_100_2000_by_depth,
  aes(
    x = mean_g_m3_100_2000,
    y = forcats::fct_reorder(depth_class, mid_depth_cm)
  )
) +
  geom_col(
    width = 0.55,
    fill = "#5996CF"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = expression("Coarse SSC (g/m"^3 * ") (100-2000 µm)"),
    y = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(size = 16),
    axis.line.x = element_line(color = "grey50", linewidth = 0.4),
    plot.margin = margin(10, 20, 10, 10)
  )

ssc_all

ssc_all <- ssc_all &
  figure_font

ggsave("figures/SS_coarse_all.png", ssc_all, width = 8, height = 5, dpi = 600, bg = "white")

##Figure S4: coarse sediment particle size distributions----
combined_psd_plot <- combined_psd %>%
  mutate(depth_class = factor(depth_class,
    levels = c("surface", "mid high", "mid mid", "mid low", "bottom")
  )) %>%
  ggplot(aes(x = diameter_um, y = vol_pct, color = depth_class)) +
  geom_line(linewidth = 0.7) +
  geom_vline(
    data = d50_by_depth %>%
      mutate(depth_class = factor(depth_class,
        levels = c("surface", "mid high", "mid mid", "mid low", "bottom")
      )),
    aes(xintercept = d50, color = depth_class, linetype = "Median (D50)"),
    linewidth = 0.6, show.legend = c(color = FALSE, linetype = TRUE)
  ) +
  scale_x_log10() +
  coord_cartesian(xlim = c(10, 2000)) +
  scale_color_manual(values = depth_colors) +
  scale_linetype_manual(
    name = NULL,
    values = c("Median (D50)" = "dashed"),
    guide = guide_legend(override.aes = list(color = "black"))
  ) +
  labs(
    x = "Diameter (µm, log scale)",
    y = "Differential Volume (%)",
    color = "Depth"
  ) +
  theme_bw()

combined_psd_plot

combined_psd_plot <- combined_psd_plot &
  figure_font

ggsave("figures/SS_psd_coarse.png", combined_psd_plot, width = 8, height = 5, dpi = 600, bg = "white")

##Figure S5: sediment particle size quantiles----
#Box and whisker plot representing D10, D25, median (D50), D75, and D90
box_plot <- ggplot(psd_quantiles_by_depth, aes(y = depth_class, color = depth_class, fill = depth_class)) +
  geom_boxplot(
    aes(xmin = d10, xlower = d25, xmiddle = d50, xupper = d75, xmax = d90),
    stat = "identity",
    orientation = "y",
    width = 0.5,
    color = NA,
    alpha = 0.25
  ) +
  geom_boxplot(
    aes(xmin = d10, xlower = d25, xmiddle = d50, xupper = d75, xmax = d90),
    stat = "identity",
    orientation = "y",
    width = 0.5,
    linewidth = 1.1,
    fill = NA
  ) +
  scale_x_log10() +
  scale_y_discrete(limits = rev) +
  scale_color_manual(values = depth_colors, guide = "none") +
  scale_fill_manual(values = depth_colors, guide = "none") +
  labs(
    x = "Diameter (µm, log scale)",
    y = NULL #,
  ) +
  theme_minimal() +
  theme(panel.grid.major.y = element_blank())

box_plot

box_plot <- box_plot &
  figure_font

ggsave("figures/SS_whisker_coarse.png", box_plot, width = 8, height = 5, dpi = 600, bg = "white")

##Figure S6A: coarse sediment profiles----
ggsave("figures/SS_rouse_coarse.png", ss_coarse_rouse, width = 8, height = 5, dpi = 600, bg = "white")

##Figure S6B: sediment observed–modeled profiles----
ggsave(
  "figures/SSC_theoretical_vs_observed.png",
  plot = ssc_theoretical_observed,
  width = 9,
  height = 6,
  dpi = 600,
  bg = "white"
)

##Figure S7: TRWP–sediment correlations----
#Make plot
correlation_depth_colors <- c(
  "surface"  = "#c7e9f1",
  "mid high" = "#7fcdbb",
  "mid mid"  = "#5996CF",
  "mid low"  = "#08519c",
  "bottom"   = "#1D2951"
)

correlation_depth_order <- c("bottom", "mid low", "mid mid", "mid high", "surface")

coarse_groups <- c("100-250 µm", "250-500 µm", "500-1000 µm")

coarse_correlation_plots <- map(
  coarse_groups,
  function(current_group) {
    make_correlation_panel(
      plot_data = correlation_data %>%
        filter(group == current_group),
      stats_data = correlation_stats %>%
        filter(group == current_group),
      title_text = current_group,
      x_text = expression(
        SSC ~ (g / m^3)
      ),
      y_text = expression(
        TRWP ~ (particles / m^3)
      )
    )
  }
)

#Fine correlation panels
fine_groups <- c(
  "Total suspended sediment (>1.2 µm)",
  "Particulate OM (>1.2 µm)",
  "Mineral sediment (>1.2 µm)"
)

fine_correlation_plots <- map(
  fine_groups,
  function(current_group) {
    make_correlation_panel(
      plot_data = correlation_data %>%
        filter(group == current_group),
      stats_data = correlation_stats %>%
        filter(group == current_group),
      title_text = current_group,
      x_text = "Suspended sediment concentration (mg/L)",
      y_text = "TRWP concentration (µg/L)"
    )
  }
)

#Create each three-panel column
coarse_correlation_column <- (
  make_correlation_header("Coarse") /
    wrap_plots(coarse_correlation_plots, ncol = 1)
) +
  plot_layout(
    heights = c(0.12, 1)
  )

fine_correlation_column <- (
  make_correlation_header("Fine") /
    wrap_plots(fine_correlation_plots, ncol = 1)
) +
  plot_layout(
    heights = c(0.12, 1)
  )

#Combine the two columns
correlation_figure <- (
  coarse_correlation_column |
    fine_correlation_column
) +
  plot_layout(
    widths = c(1, 1),
    guides = "collect"
  ) &
  theme(legend.position = "right")

correlation_figure

ggsave(
  "figures/TRWP_SSC_correlations.png",
  plot = correlation_figure,
  width = 11,
  height = 12,
  dpi = 600,
  bg = "white"
)

##Figure S8: ultrafine Py-GC/MS peak areas----
ultrafines_raw_peak <- ggplot(
  ultrafines_summary,
  aes(x = total_IS_normalized_area, y = category)
) +
  geom_col(
    width = 0.75,
    fill = "#7fcdbb"
  ) +
  geom_point(
    data = ultrafines_plot_data_clean,
    aes(x = IS_normalized_area, y = category),
    shape = 21,
    fill = "#7fcdbb",
    color = "black",
    size = 2.8,
    stroke = 0.3,
    position = position_jitter(height = 0.12, width = 0)
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = "Summed IS normalized area", y = NULL) +
  theme_minimal() +
  theme(
    text = element_text(family = "Arial"),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11),
    legend.position = "none"
  ) +
  geom_vline(
    xintercept = ultrafines_LOD_signal,
    linetype = "dotted",
    color = "black",
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = ultrafines_LOQ_signal,
    linetype = "dotted",
    color = "black",
    linewidth = 0.8
  )

ultrafines_raw_peak

ultrafines_raw_peak <- ultrafines_raw_peak &
  figure_font

ggsave("figures/ultrafines_raw_peak_area.png", ultrafines_raw_peak, width = 7, height = 5, dpi = 900, bg = "white")

##Figure S9: particle size–mass comparison----
method_colors <- c(
  "Directly measured mass" = "#237c6d",
  "Py-GC/MS" = "#7fcdbb",
  "Py-GC/MS (no mineral encrustation)" = "#c9eae2"
)

density_colors <- c(
  "1.1 g/cm³"  = "#9ecae1",
  "1.44 g/cm³" = "#2171B5",
  "2.0 g/cm³"  = "#1D2951"
)

mass_log <- ggplot(
  match_mock_data,
  aes(x = length_um, y = mass_ug, color = density, group = density)
) +
  geom_line(linewidth = 0.8) +

  #First legend: particle density
  scale_color_manual(
    values = density_colors,
    name = "Particle density",
    guide = guide_legend(order = 1)
  ) +

  #Begin second color scale
  ggnewscale::new_scale_color() +

  #Invisible lines used to generate the axial-ratio legend
  geom_line(
    data = match_mock_data,
    aes(x = length_um, y = mass_ug, color = axial_ratio, group = axial_ratio),
    inherit.aes = FALSE,
    linewidth = 0.8,
    alpha = 0,
    show.legend = TRUE
  ) +

  #Second legend: axial ratio
  scale_color_manual(
    values = setNames(
      unname(density_colors),
      c("0.30", "0.55", "0.70")
    ),
    name = "Axial Ratio\n(width/length)",
    guide = guide_legend(
      order = 2,
      override.aes = list(alpha = 1, linewidth = 0.8)
    )
  ) +

  #Begin third color scale
  ggnewscale::new_scale_color() +

  #Measured-mass data
  geom_point(
    data = measured_mass_data,
    aes(x = length_um, y = mass_ug, color = method),
    inherit.aes = FALSE,
    size = 3
  ) +

  #Third legend: mass measurement method
  scale_color_manual(
    values = method_colors,
    name = "Mass measurement method",
    guide = guide_legend(order = 3)
  ) +
  scale_y_log10() +
  scale_x_log10() +
  labs(
    x = "Particle length (µm)",
    y = "Particle mass (µg)"
  ) +
  theme_classic() +
  theme(legend.position = "right")

mass_log

mass_log <- mass_log &
  figure_font

ggsave("figures/size_vs_mass_log.png", mass_log, width = 8, height = 5, dpi = 600, bg = "white")



#Graphical abstract----
#Uses the depth means and fitted curves already calculated above
#Size increases within each row; corresponding columns have different bins
#Fine TRWPs use mass concentrations (left 2); coarse TRWPs use particle counts (right 2)
ga_colors <- c("#A6D5E2", "#7fcdbb", "#5996CF", "#08519c")
ga_font <- "sans"


##TRWP panels: 1.2–20, 20–100, 100–250, and 250–500 µm----
ga_trwp <- c(
  lapply(seq_along(c("1.2-20 µm", "20-100 µm")), function(i) {
    ga_panel(
      trwp_mass_bars_combined, trwp_mass_curves_combined,
      c("1.2-20 µm", "20-100 µm")[i],
      "trwp_per_L", "trwp_per_L", ga_colors[i],
      show_height = i == 1
    )
  }),
  lapply(seq_along(c("100-250 µm", "250-500 µm")), function(i) {
    ga_panel(
      trwp_count_summary, trwp_count_rouse_curves,
      c("100-250 µm", "250-500 µm")[i],
      "mean_concentration_m3", "concentration_m3", ga_colors[i + 2]
    )
  })
)

##Suspended sediment panels: 100–250 through 1000–2000 µm----
ga_ss_bins <- c("100-250", "250-500", "500-1000", "1000-2000")
ga_ss <- lapply(seq_along(ga_ss_bins), function(i) {
  ga_panel(
    rouse_summary_data, rouse_curves, ga_ss_bins[i],
    "mean_conc_g_m3", "conc_g_m3", ga_colors[i],
    show_height = i == 1
  )
})

##Shared headings and particle-size arrow----
ga_band_theme <- theme_void(base_family = ga_font) +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    plot.background = element_rect(fill = "transparent", color = NA)
  )

ga_size_arrow <- ggplot() +
  annotate("text", x = 0.12, y = 0.25, label = "Fine", size = 3.2, family = ga_font) +
  annotate("text", x = 0.88, y = 0.25, label = "Coarse", size = 3.2, family = ga_font) +
  annotate(
    "segment",
    x = 0.23, xend = 0.77, y = 0.25, yend = 0.25,
    arrow = grid::arrow(length = grid::unit(0.10, "inches")),
    linewidth = 0.45
  ) +
  coord_cartesian(
    xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off"
  ) +
  ga_band_theme

##Shared legend----
ga_legend <- ggplot() +
  annotate(
    "rect",
    xmin = 0.22, xmax = 0.28,
    ymin = 0.35, ymax = 0.65,
    fill = ga_colors[3], alpha = 0.85
  ) +
  annotate(
    "text",
    x = 0.30, y = 0.5,
    label = "Observed mean",
    hjust = 0, size = 3.0, family = ga_font
  ) +
  annotate(
    "segment",
    x = 0.56, xend = 0.62,
    y = 0.5, yend = 0.5,
    color = "#454545", linetype = "dashed",
    linewidth = 0.65, lineend = "round"
  ) +
  annotate(
    "text",
    x = 0.64, y = 0.5,
    label = "Fitted profile",
    hjust = 0, size = 3.0, family = ga_font
  ) +
  coord_cartesian(
    xlim = c(0, 1), ylim = c(0, 1), expand = FALSE
  ) +
  ga_band_theme

##Assemble the single figure----
ga_plot <- patchwork::wrap_plots(
  A = ga_size_arrow,
  B = ga_text_band("TRWP"),
  C = ga_trwp[[1]], D = ga_trwp[[2]],
  E = ga_trwp[[3]], F = ga_trwp[[4]],
  G = ga_text_band("Suspended sediment"),
  H = ga_ss[[1]], I = ga_ss[[2]],
  J = ga_ss[[3]], K = ga_ss[[4]],
  L = ga_text_band("Relative concentration", size = 3.2, bold = FALSE),
  M = ga_legend,
  design = "AAAA\nBBBB\nCDEF\nGGGG\nHIJK\nLLLL\nMMMM",
  heights = c(0.40, 0.24, 1, 0.30, 1, 0.25, 0.22)
) & theme(plot.background = element_rect(fill = "transparent", color = NA))

if (interactive()) print(ga_plot)

##Save only the combined figure----
dir.create("figures", showWarnings = FALSE)
ggsave(
  "figures/graphical_abstract.png",
  plot = ga_plot,
  width = 7, height = 4, dpi = 600, bg = "transparent"
)
