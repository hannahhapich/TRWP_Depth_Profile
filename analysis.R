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

#Size-specific coarse concentration bar plot ---
# Get mean proportion of each size class per depth class from coarse_particle_counts
size_proportions <- coarse_particle_counts %>%
  filter(!is.na(count), size_class_um != "100-250") %>%   # exclude fine fraction
  group_by(depth_class, size_class_um) %>%
  summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  group_by(depth_class) %>%
  mutate(proportion = total_count / sum(total_count)) %>%
  ungroup()

# Get mean total concentration per depth class from coarse_concentration
mean_conc <- coarse_concentration %>%
  group_by(depth_class) %>%
  summarise(mean_concentration_m3 = mean(concentration_m3, na.rm = TRUE), .groups = "drop")

# Define y positions matching plot's depth_class order
depth_order <- c("bottom", "mid low", "mid mid", "mid high", "surface")

# Join and compute mean concentration per size class
# Step 1: compute concentration per size bin per replicate
size_conc_per_rep <- coarse_particle_counts %>%
  filter(!is.na(count), size_class_um != "100-250") %>%
  left_join(
    coarse_concentration %>% select(sample_ID, concentration_m3),
    by = "sample_ID"
  ) %>%
  group_by(sample_ID, depth_class) %>%
  mutate(
    total_count_rep = sum(count, na.rm = TRUE),
    proportion_rep  = count / total_count_rep,
    size_conc_rep   = proportion_rep * concentration_m3
  ) %>%
  ungroup()

# Step 2: average size bin concentrations across replicates
stacked_summary <- size_conc_per_rep %>%
  group_by(depth_class, size_class_um) %>%
  summarise(size_conc = mean(size_conc_rep, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    depth_class   = factor(depth_class, levels = depth_order),
    size_class_um = factor(size_class_um, levels = c(">1000", "500-1000", "250-500"))
  )




#Replicate points (total concentration per sample)
coarse_points <- coarse_concentration %>%
  mutate(depth_class = factor(depth_class, levels = depth_order))

##Add velocity profile ----
#Filter field_data to velocity profile data only
field_data_velocity <- field_data %>%
  filter(sample_type == "Net") %>%
  select(
    sample_ID,
    depth_class,
    mid_depth_cm,
    mean_velocity_m_s
  )

#Average by depth class (mid_depth_cm is consistent within each class)
velocity_profile <- field_data_velocity %>%
  group_by(depth_class, mid_depth_cm) %>%
  summarise(mean_velocity_m_s = mean(mean_velocity_m_s, na.rm = TRUE), .groups = "drop")

# Fit log-law
#Fit law of the wall to derive shear velocity (u*) (since velocity depth profile was measured)
#u(z) = (u* / κ) * ln(z / z₀)
#Rearranged for lm(): u = (u*/κ) * ln(z) + (u*/κ) * (-ln(z₀))
loglaw_fit <- lm(mean_velocity_m_s ~ log(mid_depth_cm), data = velocity_profile)
cat(sprintf("R² of log-law fit = %.3f\n", summary(loglaw_fit)$r.squared))
#R2 = 0.91 (good fit, move forward plotting idealized curve)

#Extract u* from the slope (slope = u* / κ)
kappa         <- 0.4        # von Karman constant
u_star <- coef(loglaw_fit)[["log(mid_depth_cm)"]] * kappa
cat(sprintf("Fitted u* = %.4f m/s\n", u_star))

velocity_profile <- velocity_profile %>%
  mutate(y_pos_plot = (match(depth_class, depth_order) - 1) * 2 + 1.5)

# Generate smooth curve across depth range
curve_data <- tibble(
  mid_depth_cm = seq(min(velocity_profile$mid_depth_cm),
                     max(velocity_profile$mid_depth_cm),
                     length.out = 200)
) %>%
  mutate(
    mean_velocity = predict(loglaw_fit, newdata = tibble(mid_depth_cm = mid_depth_cm)),
    y_pos_plot = approx(
      x = velocity_profile$mid_depth_cm,
      y = velocity_profile$y_pos_plot,
      xout = mid_depth_cm,
      rule = 2
    )$y
  )

# Recalculate y_pos_plot for single-bar layout
velocity_profile_single <- velocity_profile %>%
  mutate(y_pos_plot = match(depth_class, depth_order))  # just 1, 2, 3, 4, 5

curve_data_single <- tibble(
  mid_depth_cm = seq(min(velocity_profile$mid_depth_cm),
                     max(velocity_profile$mid_depth_cm),
                     length.out = 200)
) %>%
  mutate(
    mean_velocity = predict(loglaw_fit, newdata = tibble(mid_depth_cm = mid_depth_cm)),
    y_pos_plot = approx(
      x = velocity_profile$mid_depth_cm,
      y = velocity_profile_single$y_pos_plot,
      xout = mid_depth_cm,
      rule = 2
    )$y
  )

#Function to adjust y-axis correlations for each concentration plot
make_vel_transforms <- function(x_max, velocity_summary, x_min = 0) {
  vel_min <- min(velocity_summary$mean_velocity_m_s)
  vel_max <- max(velocity_summary$mean_velocity_m_s)
  list(
    vel_to_x = function(v) (v - vel_min) / (vel_max - vel_min) * (x_max - x_min) + x_min,
    x_to_vel = function(x) (x - x_min) / (x_max - x_min) * (vel_max - vel_min) + vel_min
  )
}

#Per plot
transforms <- make_vel_transforms(
  x_max = max(coarse_points$concentration_m3, na.rm = TRUE) * 1.1,
  velocity_summary = velocity_profile
)

#Coarse concentration plot ---
ggplot() +
  geom_col(
    data = stacked_summary,
    aes(
      x    = size_conc,
      y    = depth_class,
      fill = size_class_um
    ),
    position = "stack"
  ) +
  geom_point(
    data = coarse_points,
    aes(
      x = concentration_m3,
      y = depth_class
    ),
    shape = 21,
    fill  = RColorBrewer::brewer.pal(9, "Blues")[5],
    size  = 2.5,
    alpha = 0.9
  ) +
  scale_fill_brewer(palette = "Blues", direction = -1, name = "Size Class (µm)") +
  geom_line(
    data = curve_data_single,
    aes(x = transforms$vel_to_x(mean_velocity), y = y_pos_plot),
    color = "gray70",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  scale_x_continuous(
    name = "TRWP concentration (particles/m³)",
    sec.axis = sec_axis(~ transforms$x_to_vel(.), name = "Mean velocity (m/s)",
                        breaks = seq(0.65, 1.05, by = 0.1))
  ) +
  labs(
    title = NULL,
    x     = "TRWP concentration (particles/m³)",
    y     = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave("figures/coarse_depth_profile_stacked.png", last_plot(), width = 8, height = 5, dpi = 600, bg = "white")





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






#Rouse Number vs. TRWP Particle Size — Density Envelope ----
#Settling velocity calculated using Waldschläger & Schüttrumpf (2019)
#Three density scenarios: 1.1, 1.44, and 2.0 g/cm3
#Shape parameters: L:W = 0.55, L:H = 0.40, Powers Roundness = 4.6 (fragment)
#Constants
g             <- 9.81       #m/s2
v             <- 1.00e-6    #m2/s (kinematic viscosity of water)
water_density <- 998        #kg/m3
kappa         <- 0.4        #von Karman constant
B             <- 1          #dimensionless coefficient
u_star        <- 0.068      #m/s (from log-law fit)

# Particle shape parameters (Waldschläger & Schüttrumpf 2019)
P          <- 4.6   #Powers Roundness (fragment)
lw_ratio   <- 0.55  #b/a (width/length)
lh_ratio   <- 0.40  #c/a (height/length)

#Particle lengths to evaluate (µm -> m)
feret_lengths_um <- c(10, 20, 100, 250, 500, 1000, 2000)

#Densities to evaluate (g/cm3 -> kg/m3)
densities <- c(1.1, 1.44, 2.0) * 1000  # kg/m3

#Helper functions

calculate_Re <- function(W, Deqi, v) {
  W * Deqi / v
}

calculate_Cd <- function(Re, CSF, Density_run, water_density, P) {
  if (Density_run > water_density) {
    #Non-fiber, denser than water (Waldschläger eq. 10)
    return(3 / (CSF * (Re^(1/3))))
  } else {
    #Non-fiber, less dense than water (Waldschläger eq. for rising particles)
    return(((20 / Re) + (10 / sqrt(Re)) + sqrt(1.195 - CSF)) * ((6 / P)^(1 - CSF)))
  }
}

calculate_W <- function(Cd, Deqi, delta, g) {
  sqrt((4/3) * (Deqi / Cd) * abs(delta) * g)
}

##Build and iterate for each density ----

max_iterations <- 100

results <- map_dfr(densities, function(rho) {
  
  particles <- tibble(feret_length_um = feret_lengths_um) |>
    mutate(
      density_kg_m3 = rho,
      a     = feret_length_um / 1e6,   # length (m)
      b     = a * lw_ratio,             # width (m)
      c     = a * lh_ratio,             # height (m)
      CSF   = c / sqrt(a * b),          # Corey Shape Factor
      Deqi  = (a * b * c)^(1/3),        # equivalent diameter (m)
      delta = (water_density - rho) / water_density,  # signed relative density
      W     = 0.02                       # initial guess (m/s)
    )
  
  df <- as.data.frame(particles)
  n  <- nrow(df)
  
  for (iter in 1:max_iterations) {
    for (i in 1:n) {
      df$Re[i] <- calculate_Re(df$W[i], df$Deqi[i], v)
      df$Cd[i] <- calculate_Cd(df$Re[i], df$CSF[i], df$density_kg_m3[i],
                               water_density, P)
      df$W[i]  <- calculate_W(df$Cd[i], df$Deqi[i], df$delta[i], g)
    }
  }
  
  as_tibble(df) |>
    mutate(
      # Signed: negative = rising (buoyant), positive = settling
      rouse = W / (kappa * B * u_star),
      density_label = paste0(rho / 1000, " g/cm³")
    )
})

##Plot ----

# Ordered factor for legend
results <- results |>
  mutate(density_label = factor(density_label,
                                levels = c("1.1 g/cm³", "1.44 g/cm³", "2 g/cm³")))

density_colors <- c(
  "1.1 g/cm³"  = "#7fcdbb",
  "1.44 g/cm³" = "#2171B5",
  "2 g/cm³"    = "#1D2951"
)

ggplot(results, aes(x = feret_length_um, y = rouse,
                    color = density_label, group = density_label)) +
  
  # Transport regime shading (Cowger et al. 2021 thresholds)
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0.8,
           fill = "#C6DBEF", alpha = 0.4) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.8,  ymax = 2.5,
           fill = "#6BAED6", alpha = 0.4) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2.5,  ymax = 5,
           fill = "#2171B5", alpha = 0.4) +
  #annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7.5,  ymax = Inf,
  #fill = "#084594", alpha = 0.4) +
  
  # Transport regime labels
  annotate("text", x = 1950, y = 0.4,  label = "Wash load",
           hjust = 1, size = 3.5, color = "grey20") +
  annotate("text", x = 1950, y = 1.65, label = "Settling suspended load",
           hjust = 1, size = 3.5, color = "grey20") +
  annotate("text", x = 1950, y = 3.75, label = "Bed load",
           hjust = 1, size = 3.5, color = "grey20") +
  
  # Density envelope shading between min and max
  geom_ribbon(
    data = results |>
      group_by(feret_length_um) |>
      summarise(rouse_min = min(rouse), rouse_max = max(rouse), .groups = "drop"),
    aes(x = feret_length_um, ymin = rouse_min, ymax = rouse_max),
    inherit.aes = FALSE,
    fill = "grey70", alpha = 0.25
  ) +
  
  # Lines and points
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  
  scale_color_manual(values = density_colors, name = "Particle density",
                     labels = c("1.1 g/cm³", "1.44 g/cm³", "2.0 g/cm³")) +
  scale_x_continuous(name = "Length (µm)", labels = scales::label_number(big.mark = ""), expand = c(0,0)) +
  scale_y_continuous(name = "Rouse Number (Z)", limits = c(0, 5), expand = c(0, 0)) +
  
  labs(
    title    = "Rouse Number vs. TRWP Particle Size",
    subtitle = "Density envelope based on reported environmental TRWP densities"
  ) +
  
  theme_bw(base_size = 13) +
  theme(
    legend.position   = c(0.14, 0.80),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    plot.title        = element_text(face = "bold"),
    panel.grid.minor  = element_blank(),
    plot.margin       = margin(5, 20, 5, 5)
  )

ggsave("figures/rouse_density_envelope.png", width = 7, height = 5, dpi = 300)






#Conceptual Rouse figure (adapted from Cowger et al. 2021) ----
rouse_profiles <- tibble(
  Z     = c(-1.0, -0.4, NA, 0.4, 1.0, 8),  # <- updated Z values
  label = c("Surface", "Rising\nSuspended", "Washload",
            "Settling\nSuspended", "Bed Load", "Immobile")
)

z_norm <- seq(0.011, 0.99, length.out = 800)
a_norm <- 0.01  # reference height near bed

# Build all profiles except washload
profile_data <- rouse_profiles |>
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

# Add washload as a true vertical line at x = 1
washload_data <- tibble(
  z_norm = z_norm,
  C_norm = 1,
  label  = "Washload"
)

profile_data <- bind_rows(profile_data, washload_data) |>
  mutate(
    label = factor(label, levels = rouse_profiles$label)
  )

blues_colors <- brewer.pal(9, "Blues")[c(3, 5, 4, 6, 7, 9)]
names(blues_colors) <- rouse_profiles$label

# Manual label placement to better match Cowger
label_data <- tibble(
  label = factor(
    c("Surface", "Rising\nSuspended", "Washload",
      "Settling\nSuspended", "Bed Load", "Immobile"),
    levels = rouse_profiles$label
  ),
  x_pos = c(0.14, 0.30, 0.985, 0.30, 0.14, 0.045),
  y_pos = c(0.90, 0.78, 0.54, 0.234, 0.10, 0.04),
  angle = c(10, 32, 0, -30, -10, 0),
  hjust = c(0, 0, 1, 0, 0, 0)
)

ggplot(profile_data, aes(x = C_norm, y = z_norm, color = label)) +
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

ggsave("figures/rouse_profile_conceptual.png", width = 6, height = 5, dpi = 300)





#Py data analysis ----
##Build cal curves ----
cal_data <- read.csv("data/input_data/cals.csv")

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

#Plot cal curves clean
# Function to make calibration curve plots
plot_cal_curve <- function(data, title_text) {
  
  # Fit linear model
  model <- lm(IS_normalized_area ~ SBR_ug, data = data)
  
  # Extract coefficients and R²
  intercept <- coef(model)[1]
  slope <- coef(model)[2]
  r2 <- summary(model)$r.squared
  
  # Equation label
  eq_label <- paste0(
    "y = ",
    round(slope, 4),
    "x + ",
    round(intercept, 4),
    "\nR² = ",
    round(r2, 4)
  )
  
  # Plot
  ggplot(
    data,
    aes(
      x = SBR_ug,
      y = IS_normalized_area
    )
  ) +
    geom_point(size = 3, color = "black") +
    stat_smooth(
      method = "lm",
      formula = y ~ x,
      color = "black",
      se = FALSE
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = eq_label,
      hjust = -0.1,
      vjust = 1.5,
      size = 5
    ) +
    labs(
      title = title_text,
      x = "SBR (µg)",
      y = "IS normalized area"
    ) +
    theme_minimal()
}

#Generate & save plots
plot_cal_curve(fines_cal_curve, "Fines cal curve (linear model, 50 split)")
ggsave("figures/fines_cal_curve.png", width = 5, height = 4, dpi = 900, bg = "white")

plot_cal_curve(ultrafines_cal_curve, "Ultrafines cal curve (linear model, 20 split)")
ggsave("figures/ultrafines_cal_curve.png", width = 5, height = 4, dpi = 900, bg = "white")





##Read in sample data ----
py_data <- read.csv("data/input_data/py_data.csv")
py_data <- py_data %>% add_column("IS_normalized_area" = (py_data$area_4_vinylcyclohexene)/(py_data$area_d6_vinylcyclohexene))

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
      split == "20" & category %in% c("bottom", "mid low", "mid mid", "mid high", "surface", "field/procedural blank") ~ "< 20 µm",
      TRUE ~ NA_character_
    )
  ) %>%
  select(-size_raw)


##Fines ----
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

###Calculate LOD and LOQ signal thresholds ----
fines_LOD_signal <- mean(fines_LOD_blanks$IS_normalized_area, na.rm = TRUE) +
  (3 * sd(fines_LOD_blanks$IS_normalized_area, na.rm = TRUE))

fines_LOQ_signal <- mean(fines_LOD_blanks$IS_normalized_area, na.rm = TRUE) +
  (10 * sd(fines_LOD_blanks$IS_normalized_area, na.rm = TRUE))

# Print values
fines_LOD_signal
fines_LOQ_signal

# Convert signal thresholds to mass thresholds
fines_LOD_mass <- (fines_LOD_signal - fines_intercept) / fines_slope
fines_LOQ_mass <- (fines_LOQ_signal - fines_intercept) / fines_slope

# Print values
fines_LOD_mass
fines_LOQ_mass

#Separate out fines data from 3 coarse samples with known particle counts (also run with 50 split)
coarse_py_masses <- fines_data_parsed %>%
  filter(is.na(size_class))

fines_data_parsed <- fines_data_parsed %>%
  filter(!is.na(size_class))

# Set ordering for plotting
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

# Summarize means for bar lengths
fines_summary <- fines_plot_data %>%
  group_by(category, size_class) %>%
  summarise(
    mean_IS_normalized_area = mean(IS_normalized_area, na.rm = TRUE),
    .groups = "drop"
  )

### Plot peak areas----
ggplot() +
  geom_col(
    data = fines_summary,
    aes(
      x = mean_IS_normalized_area,
      y = interaction(category, size_class, lex.order = TRUE),
      fill = size_class
    ),
    width = 0.75
  ) +
  geom_point(
    data = fines_plot_data,
    aes(
      x = IS_normalized_area,
      y = interaction(category, size_class, lex.order = TRUE),
      fill = size_class
    ),
    shape = 21,
    size = 2.8,
    stroke = 0.3,
    position = position_jitter(height = 0.12, width = 0)
  ) +
  scale_fill_manual(
    values = c(
      "> 100 µm" = "#2c7fb8",
      "20-100 µm" = "#7fcdbb",
      "all" = "#c7e9f1"
    )
  ) +
  scale_y_discrete(
    limits = rev,
    labels = c(
      "surface.> 100 µm" = "surface",
      "surface.20-100 µm" = "",
      "mid high.> 100 µm" = "mid high",
      "mid high.20-100 µm" = "",
      "mid mid.> 100 µm" = "mid mid",
      "mid mid.20-100 µm" = "",
      "mid low.> 100 µm" = "mid low",
      "mid low.20-100 µm" = "",
      "bottom.> 100 µm" = "bottom",
      "bottom.20-100 µm" = "",
      "field/procedural blank.> 100 µm" = "field/procedural blank",
      "field/procedural blank.20-100 µm" = "",
      "lab blank.all" = "lab blank"
    )
  ) +
  labs(
    x = "IS normalized area",
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
  ) +
  geom_vline(
    xintercept = fines_LOD_signal,
    linetype = "dotted",
    color = "black",
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = fines_LOQ_signal,
    linetype = "dotted",
    color = "black",
    linewidth = 0.8
  )

ggsave("figures/fines_raw_peak_area.png", width = 7, height = 5, dpi = 900, bg = "white")



###Calculate concentrations ----
#Read in water volume
bulk_water_data <- read.csv("data/input_data/bulk_water_data.csv")

#Create join keys
bulk_water_data_keyed <- bulk_water_data %>%
  mutate(join_key = str_extract(sample_ID, "[^-]+-[^-]+(?=\\s*$)")) #Extracts the last "X-Y" segment, e.g. "B1-G(a)"

fines_plot_data_mass_keyed <- fines_plot_data %>%
  mutate(join_key = str_extract(sample_ID, "^[^-]+-[^-]+")) #Extracts the first "X-Y" segment, e.g. "B1-G(a)"


# Left join
fines_plot_data_mass_joined <- fines_plot_data_mass_keyed %>%
  left_join(
    bulk_water_data_keyed %>% select(join_key, water_vol_mL),
    by = "join_key"
  ) %>%
  select(-join_key) %>%
  mutate(SBR_per_L_raw = SBR_ug/(water_vol_mL/1000))

###Blank subtraction ----
# Pull out lab + procedural blank rows into their own table, then remove from fines_plot_data_mass
fines_blank_data <- fines_plot_data_mass_joined %>%
  filter(category == "field/procedural blank") %>%
  mutate(SBR_per_L_raw = ifelse(SBR_ug < 1.007207, 0, SBR_per_L_raw)) #Zero out all below LOQ

#Size-resolved blank means
blanks_20um <- fines_blank_data %>% 
  filter(str_detect(sample_ID, "-20um"))
blank_sub_20um_SBR_ug_L <- mean(blanks_20um$SBR_per_L_raw) #Mean 20um blank = 0.250736 µg/L

blanks_100um <- fines_blank_data %>% 
  filter(str_detect(sample_ID, "-100um"))
blank_sub_100um_SBR_ug_L <- mean(blanks_100um$SBR_per_L_raw) #Mean 100um blank = 1.259276 µg/L

fines_plot_data_mass <- fines_plot_data_mass_joined %>%
  filter(!(category == "field/procedural blank" | category == "lab blank")) %>%
  mutate(SBR_per_L = ifelse(str_detect(sample_ID, "-20um"), SBR_per_L_raw - blank_sub_20um_SBR_ug_L, SBR_per_L_raw - blank_sub_100um_SBR_ug_L))



###Convert peak areas to masses ----
#Summarize mean masses for bar lengths, calculate concentrations
fines_plot_data_mass <- fines_plot_data_mass %>%
  mutate(
    tread_per_L_max = (SBR_per_L * ((1-0.03)/(1-0.15)))/(0.093), #From Rauert et al. 2021 (9.3% SBR)
    tread_per_L_min = (SBR_per_L * ((1-0.03)/(1-0.15)))/(0.113), #From Eisentraut et al. 2018 (11.3% SBR)
    tread_per_L = (tread_per_L_max + tread_per_L_min)/2,
    trwp_per_L_max = tread_per_L_max/0.5,
    trwp_per_L_min = tread_per_L_min/0.5,
    trwp_per_L = tread_per_L/0.5
  )

#Also calculate masses for coarse particles of known count
coarse_py_masses <- coarse_py_masses %>%
  mutate(
    tread_ug_max = (SBR_ug * ((1-0.03)/(1-0.15)))/(0.093), #From Rauert et al. 2021 (9.3% SBR)
    tread_ug_min = (SBR_ug * ((1-0.03)/(1-0.15)))/(0.113), #From Eisentraut et al. 2018 (11.3% SBR)
    tread_ug = (tread_ug_max + tread_ug_min)/2,
    trwp_ug_max = tread_ug_max/0.5,
    trwp_ug_min = tread_ug_min/0.5,
    trwp_ug = tread_ug/0.5
  )

#Per plot
transforms <- make_vel_transforms(
  x_max = max(fines_plot_data_mass$SBR_per_L, na.rm = TRUE) * 1.1,
  velocity_summary = velocity_profile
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

###Plot fines masses ----
#Plot SBR mass
ggplot() +
  geom_col(
    data = fines_summary_mass,
    aes(
      x = mean_SBR_per_L,
      y = interaction(category, size_class, lex.order = TRUE),
      fill = size_class
    ),
    width = 0.75
  ) +
  geom_point(
    data = fines_plot_data_mass,
    aes(
      x = SBR_per_L,
      y = interaction(category, size_class, lex.order = TRUE),
      fill = size_class
    ),
    shape = 21,
    size = 2.8,
    stroke = 0.3,
    position = position_jitter(height = 0.12, width = 0)
  ) +
  scale_fill_manual(
    values = c(
      "> 100 µm" = "#2c7fb8",
      "20-100 µm" = "#7fcdbb",
      "all" = "#c7e9f1"
    )
  ) +
  scale_y_discrete(
    limits = rev,
    labels = c(
      "surface.> 100 µm" = "surface",
      "surface.20-100 µm" = "",
      "mid high.> 100 µm" = "mid high",
      "mid high.20-100 µm" = "",
      "mid mid.> 100 µm" = "mid mid",
      "mid mid.20-100 µm" = "",
      "mid low.> 100 µm" = "mid low",
      "mid low.20-100 µm" = "",
      "bottom.> 100 µm" = "bottom",
      "bottom.20-100 µm" = "",
      "field/procedural blank.> 100 µm" = "field/procedural blank",
      "field/procedural blank.20-100 µm" = "",
      "lab blank.all" = "lab blank"
    )
  ) +
  geom_line(
    data = curve_data,
    aes(x = transforms$vel_to_x(mean_velocity), y = y_pos_plot),
    color = "gray70",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  scale_x_continuous(
    name = "SBR concentration (µg/L)",
    sec.axis = sec_axis(~ transforms$x_to_vel(.), name = "Mean velocity (m/s)",
                        breaks = seq(0.65, 1.05, by = 0.1))
  ) +
  labs(
    x = "SBR concentration (µg/L)",
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
  )

ggsave("figures/SBR_conc_fines.png", width = 8, height = 5, dpi = 300, bg = "white")


#Per plot
transforms <- make_vel_transforms(
  x_max = max(fines_plot_data_mass$tread_per_L, na.rm = TRUE) * 1.1,
  velocity_summary = velocity_profile
)

#Plot tread mass
ggplot() +
  geom_col(
    data = fines_summary_mass,
    aes(
      x = mean_tread_per_L,
      y = interaction(category, size_class, lex.order = TRUE),
      fill = size_class
    ),
    width = 0.75
  ) +
  geom_errorbarh(
    data = fines_summary_mass,
    aes(
      xmin = min_tread_per_L,
      xmax = max_tread_per_L,
      y = interaction(category, size_class, lex.order = TRUE),
      color = size_class
    ),
    height = 0.18,
    linewidth = 0.5,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c(
      "> 100 µm" = "#1d4f7a",
      "20-100 µm" = "#4d9e90"
    )
  ) +
  geom_point(
    data = fines_plot_data_mass,
    aes(
      x = tread_per_L,
      y = interaction(category, size_class, lex.order = TRUE),
      fill = size_class
    ),
    shape = 21,
    size = 2.8,
    stroke = 0.3,
    position = position_jitter(height = 0.12, width = 0)
  ) +
  scale_fill_manual(
    values = c(
      "> 100 µm" = "#2c7fb8",
      "20-100 µm" = "#7fcdbb",
      "all" = "#c7e9f1"
    )
  ) +
  scale_y_discrete(
    limits = rev,
    labels = c(
      "surface.> 100 µm" = "surface",
      "surface.20-100 µm" = "",
      "mid high.> 100 µm" = "mid high",
      "mid high.20-100 µm" = "",
      "mid mid.> 100 µm" = "mid mid",
      "mid mid.20-100 µm" = "",
      "mid low.> 100 µm" = "mid low",
      "mid low.20-100 µm" = "",
      "bottom.> 100 µm" = "bottom",
      "bottom.20-100 µm" = "",
      "field/procedural blank.> 100 µm" = "field/procedural blank",
      "field/procedural blank.20-100 µm" = "",
      "lab blank.all" = "lab blank"
    )
  ) +
  geom_line(
    data = curve_data,
    aes(x = transforms$vel_to_x(mean_velocity), y = y_pos_plot),
    color = "gray70",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  scale_x_continuous(
    name = "Tire tread concentration (µg/L)",
    sec.axis = sec_axis(~ transforms$x_to_vel(.), name = "Mean velocity (m/s)",
                        breaks = seq(0.65, 1.05, by = 0.1))
  ) +
  labs(
    x = "Tire tread concentration (µg/L)",
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
  )

ggsave("figures/tread_conc_fines.png", width = 8, height = 5, dpi = 300, bg = "white")


#Per plot
transforms <- make_vel_transforms(
  x_max = max(fines_plot_data_mass$trwp_per_L, na.rm = TRUE) * 1.1,
  velocity_summary = velocity_profile
)

#Plot TRWP mass
ggplot() +
  geom_col(
    data = fines_summary_mass,
    aes(
      x = mean_trwp_per_L,
      y = interaction(category, size_class, lex.order = TRUE),
      fill = size_class
    ),
    width = 0.75
  ) +
  geom_errorbarh(
    data = fines_summary_mass,
    aes(
      xmin = min_trwp_per_L,
      xmax = max_trwp_per_L,
      y = interaction(category, size_class, lex.order = TRUE),
      color = size_class
    ),
    height = 0.18,
    linewidth = 0.5,
    show.legend = FALSE
    #color = "gray25"
  ) +
  scale_color_manual(
    values = c(
      "> 100 µm" = "#1d4f7a",
      "20-100 µm" = "#4d9e90"
    )
  ) +
  geom_point(
    data = fines_plot_data_mass,
    aes(
      x = trwp_per_L,
      y = interaction(category, size_class, lex.order = TRUE),
      fill = size_class
    ),
    shape = 21,
    size = 2.8,
    stroke = 0.3,
    position = position_jitter(height = 0.12, width = 0)
  ) +
  scale_fill_manual(
    values = c(
      "> 100 µm" = "#2c7fb8",
      "20-100 µm" = "#7fcdbb",
      "all" = "#c7e9f1"
    )
  ) +
  scale_y_discrete(
    limits = rev,
    labels = c(
      "surface.> 100 µm" = "surface",
      "surface.20-100 µm" = "",
      "mid high.> 100 µm" = "mid high",
      "mid high.20-100 µm" = "",
      "mid mid.> 100 µm" = "mid mid",
      "mid mid.20-100 µm" = "",
      "mid low.> 100 µm" = "mid low",
      "mid low.20-100 µm" = "",
      "bottom.> 100 µm" = "bottom",
      "bottom.20-100 µm" = "",
      "field/procedural blank.> 100 µm" = "field/procedural blank",
      "field/procedural blank.20-100 µm" = "",
      "lab blank.all" = "lab blank"
    )
  ) +
  geom_line(
    data = curve_data,
    aes(x = transforms$vel_to_x(mean_velocity), y = y_pos_plot),
    color = "gray70",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  scale_x_continuous(
    name = "TRWP concentration (µg/L)",
    sec.axis = sec_axis(~ transforms$x_to_vel(.), name = "Mean velocity (m/s)",
                        breaks = seq(0.65, 1.05, by = 0.1))
  ) +
  labs(
    x = "TRWP Concentration (µg/L)",
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
  )

ggsave("figures/trwp_conc_fines.png", width = 8, height = 5, dpi = 300, bg = "white")







##Ultrafines ----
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

###Calculate LOD and LOQ signal thresholds ----
ultrafines_LOD_signal <- mean(ultrafines_LOD_blanks$IS_normalized_area, na.rm = TRUE) +
  (3 * sd(ultrafines_LOD_blanks$IS_normalized_area, na.rm = TRUE))

ultrafines_LOQ_signal <- mean(ultrafines_LOD_blanks$IS_normalized_area, na.rm = TRUE) +
  (10 * sd(ultrafines_LOD_blanks$IS_normalized_area, na.rm = TRUE))

# Print values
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
      levels = c("< 20 µm", "all")
    )
  )

#Summarize summed bar lengths
ultrafines_summary <- ultrafines_plot_data %>%
  group_by(category, size_class) %>%
  summarise(
    total_IS_normalized_area = sum(IS_normalized_area, na.rm = TRUE),
    .groups = "drop"
  )

### Plot peak areas----
ggplot(
  ultrafines_summary,
  aes(x = total_IS_normalized_area, y = category, fill = size_class)
) +
  geom_col(width = 0.75) +
  
  geom_point(
    data = ultrafines_plot_data,
    aes(
      x = IS_normalized_area,
      y = category,
      fill = size_class
    ),
    shape = 21,
    size = 2.8,
    stroke = 0.3,
    position = position_jitter(height = 0.12, width = 0)
  ) +
  
  scale_fill_manual(
    values = c(
      "< 20 µm" = "#7fcdbb"
    )
  ) +
  scale_y_discrete(limits = rev) +
  labs(
    x = "Summed IS normalized area",
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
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

ggsave("figures/ultrafines_raw_peak_area.png", width = 7, height = 5, dpi = 900, bg = "white")


# ***All blanks beneath LOQ, so no subtraction applies


###Calculate concentrations ----
#Summarize mean masses for bar lengths
ultrafines_plot_data_mass <- ultrafines_plot_data %>%
  filter(IS_normalized_area > ultrafines_LOQ_signal)

#Add water volume data to ultrafines
ultrafines_water_vol <- fines_plot_data_mass_joined %>%
  select(category,
         water_vol_mL) %>%
  distinct() %>%
  group_by(category) %>%
  summarise(total_water_vol_mL = sum(water_vol_mL, na.rm = TRUE)) %>% 
  mutate(total_water_vol_mL = if_else(category == "field/procedural blank", 4500, total_water_vol_mL)) %>%
  filter(!(category == "lab blank"))

#Summarize summed bar lengths
ultrafines_summary_mass <- ultrafines_plot_data_mass %>%
  group_by(category, size_class) %>%
  summarise(
    total_SBR_ug = sum(SBR_ug, na.rm = TRUE),
    .groups = "drop"
  ) %>% 
  left_join(ultrafines_water_vol, by = "category") %>%
  mutate(SBR_per_L = total_SBR_ug/(total_water_vol_mL/1000),
         tread_per_L_max = (SBR_per_L * ((1-0.03)/(1-0.15)))/(0.093), #From Rauert et al. 2021 (9.3% SBR)
         tread_per_L_min = (SBR_per_L * ((1-0.03)/(1-0.15)))/(0.113), #From Eisentraut et al. 2018 (11.3% SBR)
         tread_per_L = (tread_per_L_max + tread_per_L_min)/2,
         trwp_per_L_max = tread_per_L_max/0.5,
         trwp_per_L_min = tread_per_L_min/0.5,
         trwp_per_L = tread_per_L/0.5)

###Plot ultrafines masses ----
#Per plot
transforms <- make_vel_transforms(
  x_max = max(ultrafines_summary_mass$SBR_per_L, na.rm = TRUE) * 1.1,
  velocity_summary = velocity_profile
)

# Plot SBR mass
ggplot(
  ultrafines_summary_mass,
  aes(x = SBR_per_L, y = category)
) +
  geom_col(aes(fill = size_class), width = 0.75) +
scale_fill_manual(
  values = c(
    "< 20 µm" = "#7fcdbb",
    "all" = "#c7e9f1"
  )
) +
  scale_y_discrete(limits = rev) +
  
  labs(
    x = "SBR Concentration (µg/L)",
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  geom_line(
    data = curve_data_single,
    aes(x = transforms$vel_to_x(mean_velocity), y = y_pos_plot),
    color = "gray70",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  scale_x_continuous(
    name = "SBR concentration (µg/L)",
    sec.axis = sec_axis(~ transforms$x_to_vel(.), name = "Mean velocity (m/s)",
                        breaks = seq(0.65, 1.05, by = 0.1))
  ) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
  ) 

ggsave("figures/SBR_conc_ultrafines.png", width = 8, height = 5, dpi = 300, bg = "white")



#Per plot
transforms <- make_vel_transforms(
  x_max = max(ultrafines_summary_mass$tread_per_L, na.rm = TRUE) * 1.1,
  velocity_summary = velocity_profile
)

#Plot tread mass
ggplot(
  ultrafines_summary_mass,
  aes(x = tread_per_L, y = category)
) +
  geom_col(aes(fill = size_class), width = 0.75) +
  geom_errorbarh(
    data = ultrafines_summary_mass,
    aes(
      xmin = tread_per_L_min,
      xmax = tread_per_L_max,
      y = category,
      color = size_class
    ),
    height = 0.18,
    linewidth = 0.5,
    show.legend = FALSE
    #color = "gray25"
  ) +
  scale_color_manual(
    values = c(
      "< 20 µm" = "#4d9e90",
      "all" = "#c7e9f1"
    )
  ) +
  scale_fill_manual(
    values = c(
      "< 20 µm" = "#7fcdbb",
      "all" = "#c7e9f1"
    )
  ) +
  scale_y_discrete(limits = rev) +
  
  labs(
    x = "Tire tread concentration (µg/L)",
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  geom_line(
    data = curve_data_single,
    aes(x = transforms$vel_to_x(mean_velocity), y = y_pos_plot),
    color = "gray70",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  scale_x_continuous(
    name = "Tire tread concentration (µg/L)",
    sec.axis = sec_axis(~ transforms$x_to_vel(.), name = "Mean velocity (m/s)",
                        breaks = seq(0.65, 1.05, by = 0.1))
  ) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
  ) 

ggsave("figures/tread_conc_ultrafines.png", width = 8, height = 5, dpi = 300, bg = "white")


#Per plot
transforms <- make_vel_transforms(
  x_max = max(ultrafines_summary_mass$trwp_per_L, na.rm = TRUE) * 1.1,
  velocity_summary = velocity_profile
)

#Plot SBR mass
ggplot(
  ultrafines_summary_mass,
  aes(x = trwp_per_L, y = category)
) +
  geom_col(aes(fill = size_class), width = 0.75) +
  geom_errorbarh(
    data = ultrafines_summary_mass,
    aes(
      xmin = trwp_per_L_min,
      xmax = trwp_per_L_max,
      y = category,
      color = size_class
    ),
    height = 0.18,
    linewidth = 0.5,
    show.legend = FALSE
    #color = "gray25"
  ) +
  scale_color_manual(
    values = c(
      "< 20 µm" = "#4d9e90",
      "all" = "#c7e9f1"
    )
  ) +
  scale_fill_manual(
    values = c(
      "< 20 µm" = "#7fcdbb",
      "all" = "#c7e9f1"
    )
  ) +
  scale_y_discrete(limits = rev) +
  
  labs(
    x = "TRWP concentration (µg/L)",
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  geom_line(
    data = curve_data_single,
    aes(x = transforms$vel_to_x(mean_velocity), y = y_pos_plot),
    color = "gray70",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  scale_x_continuous(
    name = "TRWP concentration (µg/L)",
    sec.axis = sec_axis(~ transforms$x_to_vel(.), name = "Mean velocity (m/s)",
                        breaks = seq(0.65, 1.05, by = 0.1))
  ) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
  ) 

ggsave("figures/trwp_conc_ultrafines.png", width = 8, height = 5, dpi = 300, bg = "white")


#Fit TRWP data to Rouse curves----
##Fines ----
#Add depth measurements from field_data
depth_lookup <- field_data %>%
  filter(sample_type == "Net") %>%
  select(depth_class, mid_depth_cm) %>%
  distinct() %>%
  #if h/h0 = 0, surface samples disappear, so change to just below h0 (only for bulk water because grabs were taken at the surface interface)
  mutate(mid_depth_cm = if_else(depth_class == "surface", 36, mid_depth_cm))

#h = max mid_depth_cm across all depth classes (water surface)
h_value <- 38.1

#Join depth measurements with TRWP concentration data (replicate)
profile_data <- fines_plot_data_mass %>%
  left_join(depth_lookup, by = c("category" = "depth_class")) %>%
  mutate(h = h_value)

#Visualize replicates for each size class
ggplot(profile_data, aes(x = trwp_per_L, y = mid_depth_cm)) +
  geom_point(size = 2.5, alpha = 0.7, color = "steelblue") +
  facet_wrap(~ size_class, scales = "free_x") +
  labs(
    x = "TRWP concentration (ug/L)",
    y = "Height above bed (cm)",
    title = "Raw replicate TRWP concentration profiles by size class"
  ) +
  theme_minimal(base_size = 13)

#Visualize replicates on log-log scale for each size class
ggplot(profile_data, aes(x = trwp_per_L, y = mid_depth_cm)) +
  geom_point(size = 2.5, alpha = 0.7, color = "steelblue") +
  scale_x_log10() +
  facet_wrap(~ size_class, scales = "free_x") +
  labs(
    x = "TRWP concentration (ug/L, log scale)",
    y = "Height above bed (cm)",
    title = "Raw replicate TRWP concentration profiles by size class (log-x)"
  ) +
  theme_minimal(base_size = 13)

## >100um size class doesn't show any clear trends, so we'll just attempt to fit to the 20-100um class
#Filter to just the 20-100 um size class
fines_data <- profile_data %>%
  filter(size_class == "20-100 µm")

#Log-linear Rouse diagnostic
#eta = (h - z) / z
#log(C) = P * log(eta) + intercept
#Slope of this regression = estimate of Rouse number P

fines_data <- fines_data %>%
  mutate(
    eta = (h - mid_depth_cm) / mid_depth_cm,
    log_eta = log(eta),
    log_C = log(trwp_per_L)
  ) %>%
  filter(is.finite(log_eta), is.finite(log_C))

fit <- lm(log_C ~ log_eta, data = fines_data)

cat("Fitted P (slope):", coef(fit)[["log_eta"]], "\n")
#Slope (Rouse) = -0.11; washload

cat("R-squared:", summary(fit)$r.squared, "\n")
cat("Adjusted R-squared:", summary(fit)$adj.r.squared, "\n\n")
print(summary(fit))

#Plot: log_C vs log_eta with fitted line
ggplot(fines_data, aes(x = log_C, y = log_eta)) +
  geom_point(size = 2.5, alpha = 0.7, color = "steelblue") +
  geom_smooth(method = "lm", color = "firebrick", se = TRUE,
              orientation = "y") +
  scale_y_reverse() +
  labs(
    title = paste0("20-100 µm: log-linear Rouse fit (R² = ",
                   round(summary(fit)$r.squared, 3), ")"),
    x = "log(TRWP concentration)",
    y = "log(eta)  [log((h-z)/z)] (bed at bottom, surface at top)"
  ) +
  theme_minimal(base_size = 13)

##Ultrafines ----
#Join depth measurements with TRWP concentration data (averages, not replicates)
#NOTE: depth_lookup and h_value are already defined above from the fines block --
#reusing them here since field_data/depth classes are the same.
profile_data_ultrafines <- ultrafines_summary_mass %>%
  left_join(depth_lookup, by = c("category" = "depth_class")) %>%
  mutate(h = h_value)

#Visualize averages for the <20um size class
ggplot(profile_data_ultrafines, aes(x = trwp_per_L, y = mid_depth_cm)) +
  geom_point(size = 2.5, alpha = 0.7, color = "steelblue") +
  labs(
    x = "TRWP concentration (ug/L)",
    y = "Height above bed (cm)",
    title = "Mean TRWP concentration profile, < 20 µm"
  ) +
  theme_minimal(base_size = 13)

#Visualize on log-log scale
ggplot(profile_data_ultrafines, aes(x = trwp_per_L, y = mid_depth_cm)) +
  geom_point(size = 2.5, alpha = 0.7, color = "steelblue") +
  scale_x_log10() +
  labs(
    x = "TRWP concentration (ug/L, log scale)",
    y = "Height above bed (cm)",
    title = "Mean TRWP concentration profile, < 20 µm (log-x)"
  ) +
  theme_minimal(base_size = 13)

#Log-linear Rouse diagnostic
#eta = (h - z) / z
#log(C) = P * log(eta) + intercept
#Slope of this regression = estimate of Rouse number P
#NOTE: only 5 points here (one per depth class, since these are averages,
#not replicates) -- R2/slope will be on much thinner footing than the
#fines fit above.
ultrafines_data <- profile_data_ultrafines %>%
  mutate(
    eta = (h - mid_depth_cm) / mid_depth_cm,
    log_eta = log(eta),
    log_C = log(trwp_per_L)
  ) %>%
  filter(is.finite(log_eta), is.finite(log_C))
fit_ultrafines <- lm(log_C ~ log_eta, data = ultrafines_data)
cat("Fitted P (slope):", coef(fit_ultrafines)[["log_eta"]], "\n")
#Slope (Rouse) = -0.33; washload

cat("R-squared:", summary(fit_ultrafines)$r.squared, "\n")
cat("Adjusted R-squared:", summary(fit_ultrafines)$adj.r.squared, "\n\n")
print(summary(fit_ultrafines))

#Plot: log_C vs log_eta with fitted line
ggplot(ultrafines_data, aes(x = log_C, y = log_eta)) +
  geom_point(size = 2.5, alpha = 0.7, color = "steelblue") +
  geom_smooth(method = "lm", color = "firebrick", se = TRUE,
              orientation = "y") +
  scale_y_reverse() +
  labs(
    title = paste0("< 20 µm: log-linear Rouse fit (R² = ",
                   round(summary(fit_ultrafines)$r.squared, 3), ")"),
    x = "log(TRWP concentration)",
    y = "log(eta)  [log((h-z)/z)] (bed at bottom, surface at top)"
  ) +
  theme_minimal(base_size = 13)


##Faceted plots to match SSC ----
##TRWP concentration-depth profiles by size class (1-20, 20-100, >100 µm), with Rouse fits
trwp_size_colors <- c(
  "1-20 µm"   = "#c7e9f1",
  "20-100 µm" = "#7fcdbb",
  "> 100 µm"   = "#5996CF"
)

# 1-20 µm: averages only (no per-replicate data), reuse ultrafines profile
ultrafines_plot <- profile_data_ultrafines %>%
  mutate(size_class = "1-20 µm")

# 20-100 µm and >100 µm: replicate-level data already in profile_data
fines_plot <- profile_data

# bars: mean concentration per depth x size_class
trwp_summary_bars <- bind_rows(
  ultrafines_plot %>% select(depth_class = category, size_class, trwp_per_L, mid_depth_cm),
  fines_plot %>%
    group_by(category, size_class) %>%
    summarise(trwp_per_L = mean(trwp_per_L), .groups = "drop") %>%
    left_join(depth_lookup, by = c("category" = "depth_class")) %>%
    rename(depth_class = category)
) %>%
  mutate(size_class = factor(size_class, levels = c("1-20 µm", "20-100 µm", "> 100 µm")))

# points: replicate-level, only available for 20-100 and >100 µm
trwp_points <- fines_plot %>%
  mutate(size_class = factor(size_class, levels = c("1-20 µm", "20-100 µm", "> 100 µm")))

# Rouse fit helper
fit_rouse_by_class <- function(data) {
  d <- data %>%
    mutate(
      eta = (h_value - mid_depth_cm) / mid_depth_cm,
      log_eta = log(eta),
      log_C = log(trwp_per_L)
    ) %>%
    filter(is.finite(log_eta), is.finite(log_C))
  fit <- lm(log_C ~ log_eta, data = d)
  tibble(intercept = coef(fit)[["(Intercept)"]], Z = coef(fit)[["log_eta"]], r_squared = summary(fit)$r.squared)
}

trwp_rouse_coefs <- bind_rows(
  fit_rouse_by_class(ultrafines_plot) %>% mutate(size_class = "1-20 µm"),
  fit_rouse_by_class(fines_plot %>% filter(size_class == "20-100 µm")) %>% mutate(size_class = "20-100 µm"),
  fit_rouse_by_class(fines_plot %>% filter(size_class == "> 100 µm")) %>% mutate(size_class = "> 100 µm")
) %>%
  mutate(size_class = factor(size_class, levels = c("1-20 µm", "20-100 µm", "> 100 µm")))

print(trwp_rouse_coefs)

z_seq <- seq(3.81, 36, length.out = 100)
trwp_rouse_curves <- trwp_rouse_coefs %>%
  mutate(curve = pmap(list(intercept, Z), function(intercept, Z) {
    tibble(
      mid_depth_cm = z_seq,
      eta = (h_value - z_seq) / z_seq,
      trwp_per_L = exp(intercept + Z * log(eta))
    )
  })) %>%
  select(size_class, curve) %>%
  unnest(curve)

trwp_rouse_labels <- trwp_rouse_coefs %>%
  mutate(label = paste0("Z = ", ifelse(Z >= 0, "+", ""), round(Z, 2)))

ggplot() +
  geom_col(
    data = trwp_summary_bars,
    aes(x = trwp_per_L, y = mid_depth_cm, fill = size_class),
    orientation = "y", width = 3
  ) +
  geom_point(
    data = trwp_points,
    aes(x = trwp_per_L, y = mid_depth_cm, fill = size_class),
    shape = 21, size = 2.8, stroke = 0.3, alpha = 0.85,
    position = position_jitter(height = 0.6, width = 0)
  ) +
  geom_line(
    data = trwp_rouse_curves,
    aes(x = trwp_per_L, y = mid_depth_cm),
    color = "gray50", linetype = "dashed", linewidth = 0.8
  ) +
  geom_text(
    data = trwp_rouse_labels,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 3, size = 5, color = "black"
  ) +
  facet_wrap(~ size_class, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = trwp_size_colors, guide = "none") +
  labs(
    x = "TRWP concentration (µg/L)",
    y = "Height above bed (cm)"
    #title = "TRWP concentration-depth profiles by size class with Rouse fits"
  ) +
  theme_minimal(base_size = 13)
ggsave("figures/rouse_fit_TRWP_fines.png", width = 7, height = 9, dpi = 300, bg = "white")






#Suspended sediment analysis ----
psa_data <- read.csv("data/input_data/psa_data.csv")
ss_mass_coarse <- read.csv("data/input_data/ss_mass_coarse.csv")
ss_mass_fines <- read.csv("data/input_data/ss_mass_fines.csv")


##Reconstructing full PSDs for coarse SS ----
#Total PSA mass per depth x size class, pooled across whatever replicates exist
mass_by_depth_size <- ss_mass_coarse %>%
  group_by(depth_class, size_fraction_um) %>%
  summarise(total_g_m3 = sum(ss_g_m3), .groups = "drop") %>%
  rename(size_class = size_fraction_um)

#Mass weight of each size class within each depth (should sum to 1 per depth)
mass_weights <- mass_by_depth_size %>%
  group_by(depth_class) %>%
  mutate(mass_weight = total_g_m3 / sum(total_g_m3)) %>%
  ungroup()

#Average PSD across sample replicates, per depth x size class x diameter
psd_avg <- psa_data %>%
  group_by(depth_class, size_class, diameter_um) %>%
  summarise(vol_pct = mean(vol_pct), .groups = "drop")

#Apply mass weights to averaged PSDs, sum across size classes -> combined PSD per depth
combined_psd <- psd_avg %>%
  left_join(mass_weights, by = c("depth_class", "size_class")) %>%
  mutate(weighted_vol_pct = vol_pct * mass_weight) %>%
  group_by(depth_class, diameter_um) %>%
  summarise(vol_pct = sum(weighted_vol_pct), .groups = "drop")

###Visualize combined PSDs per depth ----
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

combined_psd %>%
  mutate(depth_class = factor(depth_class,
                              levels = c("surface", "mid high", "mid mid", "mid low", "bottom"))) %>%
  ggplot(aes(x = diameter_um, y = vol_pct, color = depth_class)) +
  geom_line(linewidth = 0.7) +
  geom_vline(data = d50_by_depth %>%
               mutate(depth_class = factor(depth_class,
                                           levels = c("surface", "mid high", "mid mid", "mid low", "bottom"))),
             aes(xintercept = d50, color = depth_class, linetype = "Median (D50)"),
             linewidth = 0.6, show.legend = c(color = FALSE, linetype = TRUE)) +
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
    color = "Depth",
    title = "Reconstructed PSD by depth (mass-weighted, 100–250 + 250–2000 µm)"
  ) +
  theme_bw()

ggsave("figures/SS_psd_coarse.png", width = 8, height = 5, dpi = 300, bg = "white")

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
                              levels = c("surface", "mid high", "mid mid", "mid low", "bottom")))

#Box and whisker plot representing D10, D25, median (D50), D75, and D90
  ggplot(psd_quantiles_by_depth, aes(y = depth_class, color = depth_class, fill = depth_class)) +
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
    y = NULL,
    title = "Particle size distribution summary by depth",
    subtitle = "Box = D25\u2013D75, line = median (D50); whiskers = D10\u2013D90"
  ) +
  theme_minimal() +
  theme(panel.grid.major.y = element_blank())

ggsave("figures/SS_whisker_coarse.png", width = 8, height = 5, dpi = 300, bg = "white")
  

##Split the 250-2000 µm mass into finer sub-bins using PSDs

#Known mass concentration for the 250-2000 fraction, per depth
mass_250_2000 <- ss_mass_coarse %>%
  filter(size_fraction_um == "250-2000") %>%
  group_by(depth_class) %>%
  summarise(mass_g_m3 = sum(ss_g_m3), .groups = "drop")

#Average PSD (across replicates) for just the 250-2000 fraction
psd_250_2000 <- psa_data %>%
  filter(size_class == "250-2000") %>%
  group_by(depth_class, diameter_um) %>%
  summarise(vol_pct = mean(vol_pct), .groups = "drop")

#Keep only channels within the fraction's own nominal range, assign sub-bins
subbin_breaks <- c(250, 500, 1000, 2000)
subbin_labels <- c("250-500", "500-1000", "1000-2000")

psd_250_2000_binned <- psd_250_2000 %>%
  filter(diameter_um >= 250, diameter_um < 2000) %>%
  mutate(sub_bin = cut(diameter_um, breaks = subbin_breaks, labels = subbin_labels, right = FALSE))

#Proportion of the fraction's in-range signal falling in each sub-bin, per depth
subbin_proportions <- psd_250_2000_binned %>%
  group_by(depth_class, sub_bin) %>%
  summarise(vol_pct_in_bin = sum(vol_pct), .groups = "drop") %>%
  group_by(depth_class) %>%
  mutate(proportion = vol_pct_in_bin / sum(vol_pct_in_bin)) %>%
  ungroup()

#Apply proportions to the known mass to get sub-bin mass concentrations
subbin_mass <- subbin_proportions %>%
  left_join(mass_250_2000, by = "depth_class") %>%
  mutate(sub_bin_mass_g_m3 = mass_g_m3 * proportion) %>%
  select(depth_class, sub_bin, sub_bin_mass_g_m3)




##Size-specific SS concentration depth profile ----
subbin_breaks <- c(250, 500, 1000, 2000)
subbin_labels <- c("250-500", "500-1000", "1000-2000")

#Known mass concentration for the 250-2000 fraction, per depth (mean across replicates)
mass_250_2000 <- ss_mass_coarse %>%
  filter(size_fraction_um == "250-2000") %>%
  group_by(depth_class) %>%
  summarise(mass_g_m3 = mean(ss_g_m3), .groups = "drop")

#Average PSD (across replicates) for just the 250-2000 fraction
psd_250_2000 <- psa_data %>%
  filter(size_class == "250-2000") %>%
  group_by(depth_class, diameter_um) %>%
  summarise(vol_pct = mean(vol_pct), .groups = "drop")

#Keep only channels within the fraction's own nominal range, assign sub-bins
psd_250_2000_binned <- psd_250_2000 %>%
  filter(diameter_um >= 250, diameter_um < 2000) %>%
  mutate(sub_bin = cut(diameter_um, breaks = subbin_breaks, labels = subbin_labels, right = FALSE))

#Proportion of the fraction's in-range signal falling in each sub-bin, per depth
subbin_proportions <- psd_250_2000_binned %>%
  group_by(depth_class, sub_bin) %>%
  summarise(vol_pct_in_bin = sum(vol_pct), .groups = "drop") %>%
  group_by(depth_class) %>%
  mutate(proportion = vol_pct_in_bin / sum(vol_pct_in_bin)) %>%
  ungroup()

#Apply proportions to the known (mean) mass to get sub-bin mass concentrations
subbin_mass <- subbin_proportions %>%
  left_join(mass_250_2000, by = "depth_class") %>%
  mutate(sub_bin_mass_g_m3 = mass_g_m3 * proportion) %>%
  select(depth_class, sub_bin, sub_bin_mass_g_m3)


###Build 4-class mass summary
    #(100-250 from measured mass, other 3 from PSD-derived split) 

fine_100_250_summary <- ss_mass_coarse %>%
  filter(size_fraction_um == "100-250") %>%
  group_by(depth_class) %>%
  summarise(mean_conc_g_m3 = mean(ss_g_m3), .groups = "drop") %>%
  mutate(size_class = "100-250")

subbin_summary <- subbin_mass %>%
  rename(mean_conc_g_m3 = sub_bin_mass_g_m3, size_class = sub_bin) %>%
  mutate(size_class = as.character(size_class))

coarse_summary_mass <- bind_rows(fine_100_250_summary, subbin_summary) %>%
  mutate(
    depth_class = factor(depth_class, levels = c("surface", "mid high", "mid mid", "mid low", "bottom")),
    size_class  = factor(size_class, levels = c("1000-2000", "500-1000", "250-500", "100-250"))
  )

coarse_plot_data_mass <- ss_mass_coarse %>%
  filter(size_fraction_um == "100-250") %>%
  rename(size_class = size_fraction_um, conc_g_m3 = ss_g_m3) %>%
  mutate(
    depth_class = factor(depth_class, levels = c("surface", "mid high", "mid mid", "mid low", "bottom")),
    size_class  = factor(size_class, levels = c("1000-2000", "500-1000", "250-500", "100-250"))
  )

###Per-replicate sub-bin masses for 250-2000 µm fraction

#Per-replicate mass, with sample_replicate parsed from psa_sample_ID
mass_250_2000_rep <- ss_mass_coarse %>%
  filter(size_fraction_um == "250-2000") %>%
  mutate(sample_replicate = as.integer(str_extract(psa_sample_ID, "(?<=PSA)\\d+"))) %>%
  select(depth_class, sample_replicate, mass_g_m3 = ss_g_m3)

#Per-replicate PSD (instrument replicates already averaged in psa_avg), 250-2000 only
psd_250_2000_rep_binned <- psa_avg %>%
  filter(size_class == "250-2000", diameter_um >= 250, diameter_um < 2000) %>%
  mutate(sub_bin = cut(diameter_um, breaks = subbin_breaks, labels = subbin_labels, right = FALSE))

#Proportion of in-range signal per sub-bin, per depth x replicate
subbin_proportions_rep <- psd_250_2000_rep_binned %>%
  group_by(depth_class, sample_replicate, sub_bin) %>%
  summarise(vol_pct_in_bin = sum(vol_pct), .groups = "drop") %>%
  group_by(depth_class, sample_replicate) %>%
  mutate(proportion = vol_pct_in_bin / sum(vol_pct_in_bin)) %>%
  ungroup()

#Apply proportions to per-replicate mass
subbin_mass_rep <- subbin_proportions_rep %>%
  inner_join(mass_250_2000_rep, by = c("depth_class", "sample_replicate")) %>%
  mutate(sub_bin_mass_g_m3 = mass_g_m3 * proportion) %>%
  select(depth_class, sample_replicate, sub_bin, sub_bin_mass_g_m3)


###Combine with 100-250 replicate points for plotting

coarse_plot_data_mass_all <- bind_rows(
  coarse_plot_data_mass %>% select(depth_class, size_class, conc_g_m3),
  subbin_mass_rep %>%
    rename(size_class = sub_bin, conc_g_m3 = sub_bin_mass_g_m3) %>%
    mutate(size_class = as.character(size_class))
) %>%
  mutate(
    depth_class = factor(depth_class, levels = c("surface", "mid high", "mid mid", "mid low", "bottom")),
    size_class  = factor(size_class, levels = c("1000-2000", "500-1000", "250-500", "100-250"))
  )

size_class_colors <- c(
  "100-250"   = "#c7e9f1",
  "250-500"   = "#7fcdbb",
  "500-1000"  = "#5996CF",
  "1000-2000" = "#08519c"
)

ggplot() +
  geom_col(
    data = coarse_summary_mass,
    aes(
      x = mean_conc_g_m3,
      y = interaction(depth_class, size_class, lex.order = TRUE),
      fill = size_class
    ),
    width = 0.75
  ) +
  geom_point(
    data = coarse_plot_data_mass_all,
    aes(
      x = conc_g_m3,
      y = interaction(depth_class, size_class, lex.order = TRUE),
      fill = size_class
    ),
    shape = 21,
    size = 2.8,
    stroke = 0.3,
    position = position_jitter(height = 0.12, width = 0)
  ) +
  scale_fill_manual(values = size_class_colors) +
  scale_y_discrete(
    limits = rev,
    labels = c(
      "surface.1000-2000"  = "surface",
      "surface.500-1000"   = "",
      "surface.250-500"    = "",
      "surface.100-250"    = "",
      "mid high.1000-2000" = "mid high",
      "mid high.500-1000"  = "",
      "mid high.250-500"   = "",
      "mid high.100-250"   = "",
      "mid mid.1000-2000"  = "mid mid",
      "mid mid.500-1000"   = "",
      "mid mid.250-500"    = "",
      "mid mid.100-250"    = "",
      "mid low.1000-2000"  = "mid low",
      "mid low.500-1000"   = "",
      "mid low.250-500"    = "",
      "mid low.100-250"    = "",
      "bottom.1000-2000"   = "bottom",
      "bottom.500-1000"    = "",
      "bottom.250-500"     = "",
      "bottom.100-250"     = ""
    )
  ) +
  labs(
    x = expression(TRWP~concentration~(g/m^3)),
    y = NULL,
    fill = "Size class"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11)
  )

###Rouse curve overlay on facet plot ----
##Fit Rouse profiles to each size class of coarse SS data

# join depth measurements (reuses depth_lookup / h_value already defined from TRWP Rouse fitting)
coarse_profile_data <- coarse_plot_data_mass_all %>%
  left_join(depth_lookup, by = "depth_class") %>%
  mutate(h = h_value)

# log-linear Rouse diagnostic setup: eta = (h - z) / z, log(C) = P * log(eta) + intercept
coarse_rouse_data <- coarse_profile_data %>%
  mutate(
    eta = (h - mid_depth_cm) / mid_depth_cm,
    log_eta = log(eta),
    log_C = log(conc_g_m3)
  ) %>%
  filter(is.finite(log_eta), is.finite(log_C))

# fit lm(log_C ~ log_eta) separately for each size class
rouse_coefs <- coarse_rouse_data %>%
  group_by(size_class) %>%
  nest() %>%
  mutate(
    fit       = map(data, ~ lm(log_C ~ log_eta, data = .x)),
    intercept = map_dbl(fit, ~ coef(.x)[["(Intercept)"]]),
    P         = map_dbl(fit, ~ coef(.x)[["log_eta"]]),
    r_squared = map_dbl(fit, ~ summary(.x)$r.squared)
  ) %>%
  select(size_class, intercept, P, r_squared) %>%
  ungroup()

print(rouse_coefs)

# generate a smooth predicted curve per size class across the depth range, back-transformed to concentration
z_seq <- seq(3.81, 36, length.out = 100)

rouse_curves <- rouse_coefs %>%
  mutate(curve = pmap(list(intercept, P), function(intercept, P) {
    tibble(
      mid_depth_cm = z_seq,
      eta          = (h_value - z_seq) / z_seq,
      conc_g_m3    = exp(intercept + P * log(eta))
    )
  })) %>%
  select(size_class, curve) %>%
  unnest(curve)

###Plot 2x2 faceted concentration-depth profiles with Rouse fit overlay ----

coarse_rouse_data <- coarse_rouse_data %>%
  mutate(size_class = factor(size_class, levels = c("100-250", "250-500", "500-1000", "1000-2000")))
rouse_curves <- rouse_curves %>%
  mutate(size_class = factor(size_class, levels = c("100-250", "250-500", "500-1000", "1000-2000")))

# mean concentration per depth x size class, joined to actual height-above-bed values
rouse_summary_data <- coarse_summary_mass %>%
  left_join(depth_lookup, by = "depth_class") %>%
  mutate(size_class = factor(size_class, levels = c("100-250", "250-500", "500-1000", "1000-2000")))

rouse_labels <- rouse_coefs %>%
  mutate(
    size_class = factor(size_class, levels = c("100-250", "250-500", "500-1000", "1000-2000")),
    label = paste0("Z = ", round(P, 2))
  )

ggplot() +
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
    hjust = 1.1, vjust = 1.5, size = 4, color = "black"
  ) +
  facet_wrap(~ size_class, ncol = 2, scales = "free_x",
             labeller = labeller(size_class = ~ paste0(.x, " \u00b5m"))) +
  scale_fill_manual(values = size_class_colors, guide = "none") +
  labs(
    x = expression(Suspended~sediment~concentration~(g/m^3)),
    y = "Height above bed (cm)"
    #title = "Concentration-depth profiles by size class with Rouse fits"
  ) +
  theme_minimal(base_size = 13)
ggsave("figures/SS_rouse_coarse.png", width = 8, height = 5, dpi = 300, bg = "white")


##Fines SSC ----
## Stacked bar (mineral vs organic) with Rouse fit, suspended sediment fines ----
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

# per-replicate total SSC points
fines_points <- fines_mass %>%
  left_join(depth_lookup, by = "depth_class")

# log-linear Rouse fit on total ssc_mg_L
fines_rouse_data <- fines_points %>%
  mutate(
    h = h_value,
    eta = (h - mid_depth_cm) / mid_depth_cm,
    log_eta = log(eta),
    log_C = log(ssc_mg_L)
  ) %>%
  filter(is.finite(log_eta), is.finite(log_C))

fines_fit <- lm(log_C ~ log_eta, data = fines_rouse_data)
fines_P <- coef(fines_fit)[["log_eta"]]
fines_intercept <- coef(fines_fit)[["(Intercept)"]]

z_seq <- seq(3.81, 3, length.out = 100)
fines_rouse_curve <- tibble(
  mid_depth_cm = z_seq,
  eta = (h_value - z_seq) / z_seq,
  ssc_mg_L = exp(fines_intercept + fines_P * log(eta))
)

component_colors <- c("Mineral sediment" = "#5996CF", "Organic matter" = "#c7e9f1")

ggplot() +
  geom_col(
    data = fines_summary_stack,
    aes(x = conc_mg_L, y = mid_depth_cm, fill = component),
    orientation = "y", width = 3, position = "stack"
  ) +
  geom_point(
    data = fines_points,
    aes(x = ssc_mg_L, y = mid_depth_cm),
    shape = 21, fill = "#c7e9f1", size = 2.8, stroke = 0.3, alpha = 0.85,
    position = position_jitter(height = 0.6, width = 0)
  ) +
  geom_line(
    data = fines_rouse_curve,
    aes(x = ssc_mg_L, y = mid_depth_cm),
    color = "gray50", linetype = "dashed", linewidth = 0.8
  ) +
  annotate("text", x = Inf, y = Inf, label = paste0("Z = ", round(fines_P, 2)),
           hjust = 1.1, vjust = 1.5, size = 5.5, color = "black") +
  scale_fill_manual(values = component_colors) +
  labs(
    x = "Suspended sediment concentration (mg/L)",
    y = "Height above bed (cm)",
    fill = NULL,
    title = "1-100 µm"
  ) +
  theme_minimal(base_size = 13)
ggsave("figures/SS_rouse_fines.png", width = 8, height = 5, dpi = 300, bg = "white")















#Conceptual Rouse profiles as bar-style concentration plots ----

h_value <- 38.1

sampling_depths <- tibble(
  mid_depth_cm = c(3.81, 11.43, 19.05, 26.67, 36.00),
  depth_label = c("0–3 in", "3–6 in", "6–9 in", "9–12 in", "surface grab")
)

make_rouse_concept <- function(P_vals, labels, file_name) {
  
  rouse_modes <- tibble(
    P = P_vals,
    transport_mode = factor(labels, levels = labels)
  )
  
  z_seq <- seq(min(sampling_depths$mid_depth_cm),
               max(sampling_depths$mid_depth_cm),
               length.out = 300)
  
  curves <- crossing(mid_depth_cm = z_seq, rouse_modes) %>%
    mutate(
      eta = (h_value - mid_depth_cm) / mid_depth_cm,
      conc = eta^P
    ) %>%
    group_by(transport_mode) %>%
    mutate(conc = conc / max(conc, na.rm = TRUE)) %>%
    ungroup()
  
  bars <- crossing(sampling_depths, rouse_modes) %>%
    mutate(
      eta = (h_value - mid_depth_cm) / mid_depth_cm,
      conc = eta^P
    ) %>%
    group_by(transport_mode) %>%
    mutate(conc = conc / max(conc, na.rm = TRUE)) %>%
    ungroup()
  
  p <- ggplot() +
    geom_col(
      data = bars,
      aes(x = conc, y = mid_depth_cm, fill = transport_mode),
      orientation = "y",
      width = 3,
      alpha = 0.45,
      show.legend = FALSE
    ) +
    geom_line(
      data = curves,
      aes(x = conc, y = mid_depth_cm),
      color = "gray50",
      linetype = "dashed",
      linewidth = 0.9
    ) +
    geom_point(
      data = bars,
      aes(x = conc, y = mid_depth_cm),
      size = 2.4,
      shape = 21,
      fill = "white",
      color = "gray35"
    ) +
    facet_wrap(~ transport_mode, ncol = 2) +
    scale_x_continuous(
      limits = c(0, 1),
      labels = scales::label_percent(accuracy = 1)
    ) +
    scale_y_continuous(
      limits = c(0, h_value),
      breaks = sampling_depths$mid_depth_cm,
      labels = sampling_depths$depth_label
    ) +
    labs(
      x = "Relative concentration\nscaled to profile maximum",
      y = "Sampling height above bed"
    ) +
    theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank())
  
  ggsave(file_name, p, width = 8, height = 5, dpi = 300, bg = "white")
  p
}

make_rouse_concept(
  P_vals = c(0.1, 0.4, 0.8, 2.5),
  labels = c("Washload\nP = 0.1",
             "Washload\nP = 0.4",
             "Washload/suspended\nboundary\nP = 0.8",
             "Suspended/bedload\nboundary\nP = 2.5"),
  file_name = "figures/conceptual_rouse_transport_modes.png"
)

make_rouse_concept(
  P_vals = c(-0.1, -0.4, -0.8, -2.5),
  labels = c("Washload\nP = -0.1",
             "Washload\nP = -0.4",
             "Washload/suspended\nboundary\nP = -0.8",
             "Suspended/surface load\nboundary\nP = -2.5"),
  file_name = "figures/conceptual_rising_rouse_transport_modes.png"
)



#Count to mass conversion ----
coarse_py_masses
#MH2-100-250um (n = 111 particles)
  #432.4083 ug TRWP
  #3.89557 ug/particle average
#S1-all (100-1000um) (n = 779 particles)
  #3824.024 ug TRWP (1716.3355 ug + 2107.6881 ug A and B samples)
  #4.908888 ug/particle average

#Directly measured particle masses
  #500-1000 µm = 56.435 µg/particle (n = 7)
  #250-500 µm = 9.849 µg/particle (n = 166)

#Add these measurement values to tibble


###CHANGE MEAN LENGTH VALUES LATER WHEN FULL PSDS ARE IN!



measured_mass_data <- tribble(
  ~size_range,    ~length_um, ~mass_ug,  ~method,                  ~n_particles,
  "100–250 µm",          175,  3.89557, "Py-GC/MS",                       111,
  "100–1000 µm",         192,  4.908888, "Py-GC/MS",                       779,
  "250–500 µm",          375,  9.849, "Directly measured mass",         166,
  "500–1000 µm",         750,  56.435, "Directly measured mass",           7
) %>%
  mutate(
    method = factor(
      method,
      levels = c("Py-GC/MS", "Directly measured mass")
    )
  )

method_colors <- c(
  "Py-GC/MS" = "#5996CF",
  "Directly measured mass" = "#1D2951"
)

#Read in mock data from MaTCH (uses Barchiesi et al. 2023 volume equation, and same 3 density values as earlier)
match_mock_data <- read_csv("data/input_data/match_mock_data.csv") %>%
  mutate(
    density = factor(
      density_mg_um3,
      levels = c(1.10e-9, 1.44e-9, 2.00e-9),
      labels = c("1.1 g/cm³", "1.44 g/cm³", "2 g/cm³")
    )
  )


#Plot linear
ggplot(
  match_mock_data,
  aes(
    x = length_um,
    y = mass_ug,
    color = density,
    group = density
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1, alpha = 0.7) +
  
  scale_color_manual(
    values = density_colors,
    name = "Particle density"
  ) +
  
  ggnewscale::new_scale_color() +
  
  geom_point(
    data = measured_mass_data,
    aes(
      x = length_um,
      y = mass_ug,
      color = method
    ),
    inherit.aes = FALSE,
    size = 3
  ) +
  
  scale_color_manual(
    values = method_colors,
    name = "Mass measurement method"
  ) +
  
  labs(
    x = "Particle length (µm)",
    y = "Particle mass (µg)"
  ) +
  
  theme_classic() +
  theme(
    legend.position = "right"
  )

ggsave("figures/size_vs_mass_linear.png", last_plot(), width = 8, height = 5, dpi = 600, bg = "white")



#Plot in log-log space
ggplot(
  match_mock_data,
  aes(
    x = length_um,
    y = mass_ug,
    color = density,
    group = density
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1, alpha = 0.7) +
  
  scale_color_manual(
    values = density_colors,
    name = "Particle density"
  ) +
  
  ggnewscale::new_scale_color() +
  
  geom_point(
    data = measured_mass_data,
    aes(
      x = length_um,
      y = mass_ug,
      color = method
    ),
    inherit.aes = FALSE,
    size = 3
  ) +
  
  scale_color_manual(
    values = method_colors,
    name = "Mass measurement method"
  ) +
  scale_y_log10() +
  labs(
    x = "Particle length (µm)",
    y = "Particle mass (µg)"
  ) +
  
  theme_classic() +
  theme(
    legend.position = "right"
  )

ggsave("figures/size_vs_mass_log.png", last_plot(), width = 8, height = 5, dpi = 600, bg = "white")






