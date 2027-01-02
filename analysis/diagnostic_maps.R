# Diagnostic maps: knots, counts, covariates, integration grid.
# Sourced by 02_model.R. Draws plots only.

##----- Knot placement -----
knot_plot <- ggplot() + 
  geom_sf(data = city_poly, fill = 'white', linewidth = 2) +
  geom_sf(data = safe_zone, fill = 'darkgreen', alpha = 0.2) +

  geom_sf(data = covariate_buffer, fill = 'darkred', alpha = 0.4) +
  geom_sf(data = water_sf, fill = 'steelblue', alpha = 0.9, linewidth = 0.7) +
  #geom_sf(data = st_buffer(police_pols, dist=-0.1), fill = 'darkblue', alpha = 0.9, linewidth = 0.7) +
  geom_sf(data = roads_sf, linewidth = 0.7, color = 'black', 
          fill = 'black', alpha = 1) +
  geom_sf(data = mainroads_sf, linewidth = 1, color = 'black', 
          fill = 'black', alpha = 1) +
  geom_point(data = knots, aes(x=x, y=y)) +
  theme_minimal() +
  theme(
    legend.position = 'bottom',
    legend.box = 'vertical',  # Required to get side-by-side colorbars
    legend.direction = 'horizontal',  # Makes both bars horizontal
    plot.title = element_text(hjust = 0.5, size = 22, face = 'bold'),
    plot.subtitle = element_text(hjust = 0.5, size = 22, face = 'bold'),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(size = 18, face = 'bold'),
    legend.text = element_text(size = 16)
  ) +
  labs(title = 'Knot Placement', 
       subtitle = bquote(n[K] == .(round(nrow(knots), 0)) ~' ,'~ 
                         r == .(round(r, 2)) ~' ,'~ 
                         d(knots) == .(round(med_knot_dist, 2)) ~' km'
       )
  )
print(knot_plot)

##----- Assault counts and covariates -----
plt <- ggplot() +
  facet_wrap(~period) +
  geom_sf(data = ips_sf, aes(fill = N), color = NA, size = 0) +
  #geom_sf(data = my_acs, linewidth = 0.5, fill = adjustcolor('white', alpha = 0)) +
  geom_sf(data = st_buffer(water_sf, dist = 0.07), linewidth = 0.5, color = 'black', 
          fill = 'steelblue', alpha = 1) +
  geom_sf(data = filter(ips_sf, touches_bridge), aes(fill = N), color = NA, size = 0) +
  geom_sf(data = st_buffer(roads_sf, dist = 0.02), linewidth = 0.3, color = 'black',
          fill = 'darkgreen', alpha = 1) +
  geom_sf(data = st_buffer(mainroads_sf, dist = 0.07), linewidth = 0.5, color = 'black',
          fill = 'darkgreen', alpha = 1) +
  scale_fill_viridis_c(name = 'Number of Assaults',
                       option = 'inferno') +
  
  # the knot locations
  geom_point(data = knots,
             shape = 23,
             aes(x = x, y = y),
             fill = 'darkgreen', color = 'black', stroke = 0.5,
             size = 0.1, alpha = 0.9) +

  theme_minimal() +
  theme(
    legend.position = 'bottom',
    legend.box = 'vertical',  # Required to get side-by-side colorbars
    legend.direction = 'horizontal',  # Makes both bars horizontal
    plot.title = element_text(hjust = 0.5, size = 22, face = 'bold'),
    plot.subtitle = element_text(hjust = 0.5, size = 22, face = 'bold'),
    strip.text.x = element_text(size = 20, face = 'bold', color = 'white'),
    strip.text.y = element_text(size = 20, face = 'bold', color = 'white'),
    strip.background = element_rect(fill = 'darkred', color = NA),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(size = 18, face = 'bold'),
    legend.text = element_text(size = 16)
  ) +
  labs(title = sprintf('Number of Assaults (at %s Integration Points of Size %.2f km x %.2f km )', n_A, cell_size, cell_size),
       subtitle = bquote(n[A]:n[K] == .(round(n_A, 0))~':'~.(round(n_K, 0)) == .(round(n_A/n_K, 0)) ~' ,'~ 
                         r == .(round(r, 2)) ~' ,'~ 
                           Delta[A] == .(round(A_diff, 2)) ~ '%'
       ))
print(plt)

# Covariate maps
p2 <- plot_covariate_map("dist_police", ips_sf,
                         title = "Distance from Nearest Police Station",
                         legend_title = "Kilometers")

p3 <- plot_covariate_map("dist_roads", ips_sf,
                         title = "Distance from Nearest Main Road",
                         legend_title = "Kilometers")

p4 <- plot_covariate_map("dist_water", ips_sf,
                         title = "Distance from Nearest Body of Water",
                         legend_title = "Kilometers")

p5 <- plot_covariate_map("pop", ips_sf,
                         title = "Population by Integration Point",
                         legend_title = "People")

plt <- p2 | p3 | p4 | p5
print(plt)

##----- Integration grid -----
plt <- ggplot() +
  facet_wrap(~Offense) +
  geom_sf(aes(), data = my_acs, color = 'black', linewidth = 1, fill = 'white', inherit.aes = FALSE) + 
  geom_sf(data = st_buffer(water_sf, dist = 0.05), linewidth = 1.3, fill = 'steelblue', alpha = 1) +
  # observed points
  geom_point(data = filter(obs_pp, period %in% periods),
             aes(x = x, y = y),
             color = 'black', size = 2, alpha = 1) +
  
  # the integration grid locations
  geom_point(data = ips_locs,
             aes(x = x, y = y),
             color = 'darkred', size = 0.7, alpha = 0.7) +
  
  # the knot locations
  geom_point(data = knots,
             shape = 23,
             aes(x = x, y = y),
             fill = 'darkgreen', color = 'black', stroke = 0.5,
             size = 5, alpha = 0.9) +
  
  # Police stations
  geom_sf(data=police_pols,
          color = 'white', stroke = 0.7, fill = 'darkblue', inherit.aes = FALSE) +
  
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 30, face = 'bold'),
        plot.subtitle = element_text(hjust = 0.5, size = 36, face = 'bold'),
        strip.text.x = element_text(size = 20, face = 'bold', angle = 0, hjust = 0.5, vjust = 0.5, color = 'white'),
        strip.text.y = element_text(size = 20, face = 'bold', angle = 0, hjust = 1, color = 'white'),
        strip.background = element_rect(fill = 'darkred', color = NA),
        axis.ticks = element_blank(),
        axis.text = element_blank())  +
  labs(title = 'Integration Grid', x = NULL, y = NULL,
       subtitle = bquote(n[A]:n[K] == .(round(n_A, 0))~':'~.(round(n_K, 0)) == .(round(n_A/n_K, 0)) ~' ,'
                         ~ r == .(round(r, 2)) ~' ,'
                         ~ Delta[A] == .(round(A_diff, 2)) ~ '%'))

print(plt)
