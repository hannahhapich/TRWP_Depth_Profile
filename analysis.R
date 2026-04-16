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













