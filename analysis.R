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
    fill = RColorBrewer::brewer.pal(5, "YlGnBu")[3]
  ) +
  geom_point(
    data = coarse_concentration,
    aes(
      x = concentration_m3,
      y = factor(mid_depth_cm, levels = sort(unique(mid_depth_cm)))
    ),
    size = 2.5,
    alpha = 0.9
  ) +
  scale_y_discrete(
    labels = function(x) sprintf("%.1f", as.numeric(x))
  ) +
  labs(
    title = "Coarse (>250 um) TRWP Concentration (#/m3) vs. Depth",
    x = "Concentration (#/m3)",
    y = "Depth (cm from bed)"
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


