library(tidyverse)
library(RColorBrewer)

field_data <- read.csv("data/input_data/field_data.csv")
coarse_particle_counts <- read.csv("data/input_data/coarse_particle_counts.csv")

#Calculate Coarse Concentrations ----
#Build coarse_concentration from coarse_particle_counts
coarse_concentration <- coarse_particle_counts %>%
  filter(size_class_um != "100-250") %>%
  group_by(sample_ID) %>%
  summarise(
    coarse_counts = sum(count, na.rm = TRUE),
    .groups = "drop"
  )

#Filter field_data to Net samples and keep the needed columns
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

#Join field data onto coarse_concentration and calculate concentration
coarse_concentration <- coarse_concentration %>%
  left_join(field_data_net, by = "sample_ID") %>%
  mutate(
    concentration_m3 = coarse_counts / water_volume_m3
  ) %>%
  filter(!coarse_counts == 0)

#Make coarse concentration depth plot ----
#Create summary table for bar heights (mean concentration by depth)
coarse_summary <- coarse_concentration %>%
  group_by(mid_depth_cm) %>%
  summarise(
    mean_concentration_m3 = mean(concentration_m3),
    .groups = "drop"
  )

#Plot mean bars with replicate points overlaid
ggplot() +
  geom_col(
    data = coarse_summary,
    aes(
      x = mean_concentration_m3,
      y = factor(mid_depth_cm, levels = sort(unique(mid_depth_cm)))
    ),
    fill = RColorBrewer::brewer.pal(9, "Blues")[5]
  ) +
  geom_point(
    data = coarse_concentration,
    aes(
      x = concentration_m3,
      y = factor(mid_depth_cm, levels = sort(unique(mid_depth_cm)))
    ),
    color = RColorBrewer::brewer.pal(9, "Blues")[8],
    size  = 2.5,
    alpha = 0.9
  ) +
  scale_y_discrete(
    labels = function(x) sprintf("%.1f", as.numeric(x))
  ) +
  labs(
    title = "Coarse (>250 µm) TRWP Concentration (#/m³) vs. Depth",
    x     = "Concentration (#/m³)",
    y     = "Depth (cm from bed)"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none")

ggsave("figures/coarse_depth_profile.jpg", last_plot(), width = 7, height = 4, dpi = 600, bg = "white")

#Significance Testing ----
#Kruskal–Wallis test
kruskal.test(concentration_m3 ~ factor(mid_depth_cm), data = coarse_concentration) #p-value = 0.1651, not significant (> 0.05)

#Dunn's test
library(FSA)
dunnTest(
  concentration_m3 ~ factor(mid_depth_cm),
  data = coarse_concentration,
  method = "bh"   #Benjamini-Hochberg correction
) #Again not significant, no pairwise comparison with p </= 0.05

#Spearman's rank-order correlation test
cor.test(
  ~ mid_depth_cm + concentration_m3,
  data = coarse_concentration,
  method = "spearman",
  exact = FALSE
) #negative trend (rho = -0.4), insignificant (p = 0.17)

#Linear model
lm_depth <- lm(concentration_m3 ~ mid_depth_cm, data = coarse_concentration)
summary(lm_depth) #negative trend (slope = -0.26), insignificant (p = 0.13)




#TRWP settling data model fit ----
library(broom)
combined <- read.csv("data/dittmar_lofty_data_combined.csv")

# POWER LAW FIT: w_s = a * L^b
# Weighted regression — each dataset contributes equally (50/50)
# All data points included

fit_data <- combined |>
  filter(
    !is.na(feret_length_um),
    !is.na(displacement_velocity_mm_s),
    displacement_velocity_mm_s > 0,
    feret_length_um > 0
  ) |>
  mutate(dataset = if_else(str_detect(file_name, "lofty"), "Lofty", "Dittmar")) |>
  group_by(dataset) |>
  mutate(weight = 1 / n()) |>
  ungroup()

#Weighted log-log linear regression
fit <- lm(
  log(displacement_velocity_mm_s) ~ log(feret_length_um),
  data    = fit_data,
  weights = weight
)

a  <- exp(coef(fit)[1])
b  <- coef(fit)[2]
r2 <- summary(fit)$r.squared

cat(sprintf("w_s = %.4f * L^%.4f  (R² = %.3f)\n", a, b, r2))

#Prediction curve with 95% CI
pred_range <- tibble(
  feret_length_um = exp(seq(
    log(1),
    log(max(fit_data$feret_length_um, na.rm = TRUE)),
    length.out = 300
  ))
)

preds <- predict(fit, newdata = pred_range, interval = "confidence") |>
  as_tibble()

curve <- pred_range |>
  mutate(
    displacement_velocity_mm_s = exp(preds$fit),
    ci_lower                   = exp(preds$lwr),
    ci_upper                   = exp(preds$upr)
  )

#Scatter plot data
plot_data <- combined |>
  mutate(
    dataset = if_else(str_detect(file_name, "lofty"), "Lofty et al. 2026", "Dittmar et al. 2025")
  ) |>
  filter(
    !is.na(feret_length_um),
    !is.na(displacement_velocity_mm_s),
    displacement_velocity_mm_s > 0,
    feret_length_um > 0
  )

# Equation label
eq_label <- sprintf("w[s] == %.4f ~ L^%.4f ~ ~(R^2 == %.3f)", a, b, r2)

#Plot
ggplot() +
  geom_point(
    data = plot_data,
    aes(x = feret_length_um, y = displacement_velocity_mm_s, color = dataset),
    alpha = 0.35, size = 1.5
  ) +
  geom_ribbon(
    data = curve,
    aes(x = feret_length_um, ymin = ci_lower, ymax = ci_upper),
    fill = "#2D2D2D", alpha = 0.15,
    inherit.aes = FALSE
  ) +
  geom_line(
    data = curve,
    aes(x = feret_length_um, y = displacement_velocity_mm_s),
    color = "#2D2D2D", linewidth = 1,
    inherit.aes = FALSE
  ) +
  annotate("text", x = 1400, y = 4.5, label = eq_label,
           parse = TRUE, color = "#2D2D2D", size = 3.8, hjust = 0) +
  scale_color_manual(
    values = c("Lofty et al. 2026" = "#E07B54", "Dittmar et al. 2025" = "#4A90C4"),
    name   = NULL
  ) +
  scale_x_continuous(name = "Feret Length (µm)", labels = scales::comma) +
  scale_y_continuous(name = "Displacement Settling Velocity (mm/s)") +
  labs(
    title    = "Feret Length vs. Settling Velocity of TRWPs",
    subtitle = "Weighted power law fit with 95% CI — datasets weighted equally"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position  = c(0.15, 0.88),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave("figures/feret_vs_settling_weighted_powerlaw.png", width = 9, height = 6, dpi = 300)


#Start constructing Rouse profile ----
#Approximate settling velocity given curve
approx_settling <- tibble(feret_length_um = c(2500, 1000, 500, 250, 100, 20, 10)) |>
  mutate(
    displacement_velocity_mm_s = a * feret_length_um^b
  )


#Pull velocity profile data
velocity_profile <- field_data |>
  select(sample_ID, mid_depth_cm, depth_class, mean_velocity_m_s) |>
  filter(!is.na(mean_velocity_m_s))

#Fit law of the wall to derive shear velocity (u*) (since velocity depth profile was measured)
    #u(z) = (u* / κ) * ln(z / z₀)
    #Rearranged for lm(): u = (u*/κ) * ln(z) + (u*/κ) * (-ln(z₀))

kappa <- 0.4  #von Karman constant

loglaw_fit <- velocity_profile |>
  group_by(mid_depth_cm) |>
  summarise(mean_velocity_m_s = mean(mean_velocity_m_s, na.rm = TRUE)) |>
  lm(formula = mean_velocity_m_s ~ log(mid_depth_cm))

#Extract u* from the slope (slope = u* / κ)
u_star <- coef(loglaw_fit)[["log(mid_depth_cm)"]] * kappa

cat(sprintf("Fitted u* = %.4f m/s\n", u_star))
cat(sprintf("R² of log-law fit = %.3f\n", summary(loglaw_fit)$r.squared))

#Rouse number calculation
    #Z = w_s / (κ × B × u*)

kappa <- 0.4  # von Karman constant
B     <- 1    # dimensionless coefficient

rouse_params <- approx_settling |>
  mutate(
    # Convert w_s from mm/s to m/s
    w_s_m_s   = displacement_velocity_mm_s / 1000,
    # Calculate Rouse number
    rouse_number = w_s_m_s / (kappa * B * u_star)
  )

print(rouse_params)


#Re-calculate with settling velocity equation (Waldschläger) ----
#Theoretical settling velocity estimates using Waldschläger et al. 2019 iterative approach
    #Parameters: density = 1.45 g/cm3, L:W = 0.55, L:H = 0.40,
    #Power's Roundness = 4.6 (fragment), non-fiber morphology

# Constants
g             <- 9.81       # m/s2
v             <- 1.00e-6    # m2/s (kinematic viscosity of water)
water_density <- 998        # kg/m3
kappa         <- 0.4        # von Karman constant
B             <- 1          # dimensionless coefficient
u_star        <- 0.068      # m/s (from log-law fit)

# Particle parameters
density_g_cm3 <- 1.156
Density_run   <- density_g_cm3 * 1000  # kg/m3
P             <- 4.6        # Power's Roundness (fragment)
morphology    <- "fragment"

# Feret lengths to evaluate (convert um to m)
feret_lengths_um <- c(10, 20, 100, 250, 500, 1000, 2500)

# Build particle dataframe with axes derived from feret length
particles <- tibble(feret_length_um = feret_lengths_um) |>
  mutate(
    a = feret_length_um / 1e6,   # length (m)
    b = a * 0.55,                 # width (m)
    c = a * 0.40,                 # height (m)
    
    # Corey Shape Factor
    CSF = c / sqrt(a * b),
    
    # Equivalent diameter (non-fiber): (a*b*c)^(1/3)
    Deqi = (a * b * c)^(1/3),
    
    # Relative density
    water_density = water_density,
    Density_run   = Density_run,
    delta         = abs(water_density - Density_run) / water_density,
    
    # Dimensionless diameter
    D_dimless = Deqi * ((delta * g) / v^2)^(1/3),
    
    # Initial guess for W
    W = 0.02
  )

#Iterative calculation of Re, Cd, W

calculate_Re <- function(W, Deqi, v) {
  W * Deqi / v
}

calculate_Cd <- function(Re, CSF, Density_run, water_density) {
  # Non-fiber, denser than water (Waldschläger eq. 10)
  if (Density_run > water_density) {
    return(3 / (CSF * (Re^(1/3))))
  } else {
    return(((20 / Re) + (10 / sqrt(Re)) + sqrt(1.195 - CSF)) * ((6 / P)^(1 - CSF)))
  }
}

calculate_W <- function(Cd, Deqi, delta, g) {
  sqrt((4/3) * (Deqi / Cd) * delta * g)
}

# Run iteration
max_iterations <- 100
df <- as.data.frame(particles)
n  <- nrow(df)

for (iter in 1:max_iterations) {
  for (i in 1:n) {
    df$Re[i] <- calculate_Re(df$W[i], df$Deqi[i], v)
    df$Cd[i] <- calculate_Cd(df$Re[i], df$CSF[i], df$Density_run[i], df$water_density[i])
    df$W[i]  <- calculate_W(df$Cd[i], df$Deqi[i], df$delta[i], g)
  }
}

# ROUSE NUMBER CALCULATION & COMPARISON WITH EMPIRICAL ESTIMATES

theoretical_settling <- as_tibble(df) |>
  mutate(
    w_s_waldschlager_m_s  = W,
    w_s_waldschlager_mm_s = W * 1000,
    rouse_waldschlager    = w_s_waldschlager_m_s / (kappa * B * u_star)
  ) |>
  select(feret_length_um, Deqi, CSF, Re, Cd,
         w_s_waldschlager_mm_s, w_s_waldschlager_m_s, rouse_waldschlager)

approx_settling <- approx_settling |>
  mutate(
    w_s_m_s      = displacement_velocity_mm_s / 1000,
    rouse_number  = w_s_m_s / (kappa * B * u_star)
  )

#Join with empirical power law estimates from approx_settling
comparison <- theoretical_settling |>
  left_join(
    approx_settling |>
      rename(
        w_s_empirical_mm_s = displacement_velocity_mm_s,
        w_s_empirical_m_s  = w_s_m_s,
        rouse_empirical     = rouse_number
      ),
    by = "feret_length_um"
  )

# Print comparison
print(comparison |>
        select(feret_length_um,
               w_s_waldschlager_mm_s, rouse_waldschlager,
               w_s_empirical_mm_s,    rouse_empirical))

#Start plotting
# Rouse threshold reference lines
rouse_thresholds <- tibble(
  yintercept = c(0.8, 1.2, 2.5),
  label      = c("washload", "suspended load", "bed load")
)

comparison |>
  select(feret_length_um, rouse_waldschlager, rouse_empirical) |>
  pivot_longer(
    cols      = c(rouse_waldschlager, rouse_empirical),
    names_to  = "method",
    values_to = "rouse_number"
  ) |>
  mutate(
    method = case_when(
      method == "rouse_waldschlager" ~ "Waldschläger et al. 2019",
      method == "rouse_empirical"    ~ "Empirical"
    )
  ) |>
  ggplot(aes(x = feret_length_um, y = rouse_number, color = method)) +
  # Threshold shading
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0.8,
           fill = "#C6DBEF", alpha = 0.3) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.8, ymax = 1.2,
           fill = "#6BAED6", alpha = 0.3) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.2, ymax = 2.5,
           fill = "#2171B5", alpha = 0.3) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2.5, ymax = Inf,
           fill = "#084594", alpha = 0.3) +
  # Threshold labels
  annotate("text", x = 2400, y = 0.4,  label = "Washload",       hjust = 1, size = 3.5, color = "grey30") +
  annotate("text", x = 2400, y = 1.0,  label = "Suspended load", hjust = 1, size = 3.5, color = "grey30") +
  annotate("text", x = 2400, y = 1.8,  label = "Bed load",       hjust = 1, size = 3.5, color = "grey30") +
  annotate("text", x = 2400, y = 3.1,  label = "Immobile",       hjust = 1, size = 3.5, color = "grey30") +
  # Lines and points
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c("Waldschläger et al. 2019" = "#E63946",
               "Empirical"   = "#2D6A4F"),
    name   = NULL
  ) +
  scale_x_continuous(name = "Feret Length (µm)", labels = scales::comma) +
  scale_y_continuous(name = "Rouse Number (Z)") +
  labs(
    title    = "Rouse Number vs. Particle Size — Method Comparison",
    subtitle = "Shading = transport regime boundaries (Cowger et al. 2021)"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position   = c(0.25, 0.85),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    plot.title        = element_text(face = "bold"),
    panel.grid.minor  = element_blank()
  )

ggsave("figures/rouse_method_comparison_1p56g_cm3.png", width = 9, height = 6, dpi = 300)

#Waldashlager curve only
comparison |>
  select(feret_length_um, rouse_waldschlager) |>
  ggplot(aes(x = feret_length_um, y = rouse_waldschlager)) +
  # Threshold shading
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0.8,
           fill = "#C6DBEF", alpha = 0.3) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.8, ymax = 1.2,
           fill = "#6BAED6", alpha = 0.3) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.2, ymax = 2.5,
           fill = "#2171B5", alpha = 0.3) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2.5, ymax = Inf,
           fill = "#084594", alpha = 0.3) +
  # Threshold labels
  annotate("text", x = 2400, y = 0.4, label = "Washload",       hjust = 1, size = 3.5, color = "grey30") +
  annotate("text", x = 2400, y = 1.0, label = "Suspended load", hjust = 1, size = 3.5, color = "grey30") +
  annotate("text", x = 2400, y = 1.8, label = "Bed load",       hjust = 1, size = 3.5, color = "grey30") +
  annotate("text", x = 2400, y = 2.85, label = "Immobile", hjust = 1, size = 3.5, color = "grey30") +
  # Line and points
  geom_line(linewidth = 1.2, color = "black") +
  geom_point(size = 3, color = "black") +
  scale_x_continuous(name = "Feret Length (µm)", labels = scales::comma) +
  scale_y_continuous(name = "Rouse Number (Z)", limits = c(NA, 3)) +
  labs(
    title    = "Rouse Number vs. Particle Size",
    subtitle = "Transport regime boundaries from Cowger et al. 2021"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position  = "none",
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave("figures/rouse_waldschlager.png", width = 9, height = 6, dpi = 300)







#Make depth specific PSDs ----
#Set depth class order bottom to surface
depth_order <- c("bottom", "mid low", "mid mid", "mid high", "surface")

coarse_particle_counts |>
  filter(!is.na(count)) |>
  mutate(
    depth_class = factor(depth_class, levels = depth_order),
    size_class_um = factor(size_class_um, levels = c("100-250", "250-500", "500-1000", ">1000"))
  ) |>
  group_by(depth_class, size_class_um) |>
  summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop") |>
  ggplot(aes(x = depth_class, y = total_count, fill = size_class_um)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_brewer(palette = "Blues", direction = 1, name = "Size Class (µm)") +
  labs(
    title = "TRWP Size Distribution by Depth Class",
    x     = "Depth Class",
    y     = "Total Particle Count"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

#Re-plot normalizing concentration
coarse_particle_counts |>
  filter(!is.na(count)) |>
  mutate(
    depth_class   = factor(depth_class, levels = depth_order),
    size_class_um = factor(size_class_um, levels = c("250-500", "500-1000", ">1000"))
  ) |>
  group_by(depth_class, size_class_um) |>
  summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop") |>
  group_by(depth_class) |>
  mutate(proportion = total_count / sum(total_count) * 100) |>
  ungroup() |>
  ggplot(aes(x = depth_class, y = proportion, fill = size_class_um)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_brewer(palette = "Blues", direction = 1, name = "Size Class (µm)") +
  labs(
    title = "Relative TRWP Size Distribution by Depth Class",
    x     = "Depth Class",
    y     = "Proportion of Particles (%)"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

#Stacked proportional bar plot
coarse_particle_counts |>
  filter(!is.na(count)) |>
  mutate(
    depth_class   = factor(depth_class, levels = depth_order),
    size_class_um = factor(size_class_um, levels = c(">1000", "500-1000", "250-500"))
  ) |>
  group_by(depth_class, size_class_um) |>
  summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop") |>
  group_by(depth_class) |>
  mutate(proportion = total_count / sum(total_count) * 100) |>
  ungroup() |>
  ggplot(aes(x = proportion, y = depth_class, fill = size_class_um)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_brewer(palette = "Blues", direction = -1, name = "Size Class (µm)") +
  labs(
    title = "Relative TRWP Size Distribution by Depth Class",
    x     = "Proportion of Particles (%)",
    y     = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )
ggsave("figures/coarse_particle_distribution.jpg", last_plot(), width = 7, height = 4, dpi = 600, bg = "white")




