#### packages ----
library(geobr) 
library(terra)
library(sf)
library(tidyverse)
library(viridis)
library(ggplot2)
library(rnaturalearth)
library(tmap)
library(ggmap)
library(raster)
library(ggnewscale)
library(biscale)
library(cowplot)
library(patchwork)

#### data  ----
LIFE <- rast("scaled_arable_0.25.tif")
LIFE <- project(LIFE, "EPSG:4674")

Squam <- readRDS("amaz_squamates.rds")
Anu <- readRDS("amaz_anurans.rds")
Bir <- readRDS("amaz_birds.rds")
Mam <- readRDS("amaz_mammals.rds")

#### First step - define the region of interest   

location <- read_biomes(year = 2019) %>% 
  filter(name_biome == "Amazônia")

location <- st_make_valid(location)

# Create a hexagonal grid
grid <- st_make_grid(location, cellsize = 1, square = FALSE) ## 1 = 111 km
grid_sf <- st_sf(grid_id = 1:length(grid), geometry = grid)

# location hexagonal

loc_hex <- st_intersection(grid_sf, location)

# Remove slivers/artifacts from the intersection
loc_hex <- st_collection_extract(loc_hex, "POLYGON")
loc_hex <- st_make_valid(loc_hex)

#Crop raster into Amazonia 
LIFE_cropped <- crop(LIFE, location)
LIFE_clipped <- mask(LIFE_cropped, location)

#### data extraction per hexagon ----
sf::sf_use_s2(FALSE)

#### Cast species richness to location 

Squam <- st_cast(Squam, "MULTIPOLYGON")
Squam <- st_make_valid(Squam)
Squam <- st_transform(Squam, st_crs(loc_hex))
loc_Squam <- st_intersection(loc_hex, Squam) ##### 
loc_Squam <- st_simplify(loc_Squam, dTolerance = 0.0001)

Squam_richness <- loc_Squam %>%
  st_drop_geometry() %>%
  group_by(grid_id) %>%
  summarise(Squam = sum(squamates_SR, na.rm = TRUE))

#_______
Anu <- st_cast(Anu, "MULTIPOLYGON")
Anu <- st_make_valid(Anu)
Anu <- st_transform(Anu, st_crs(loc_hex))
loc_Anu <- st_intersection(loc_hex, Anu) ##### 
loc_Anu <- st_simplify(loc_Anu, dTolerance = 0.0001)

Anu_richness <- loc_Anu %>%
  st_drop_geometry() %>%
  group_by(grid_id) %>%
  summarise(Anu = sum(anurans_SR, na.rm = TRUE))

#_______
Bir <- st_cast(Bir, "MULTIPOLYGON")
Bir <- st_make_valid(Bir)
Bir <- st_transform(Bir, st_crs(loc_hex))
loc_Bir <- st_intersection(loc_hex, Bir) ##### 
loc_Bir <- st_simplify(loc_Bir, dTolerance = 0.0001)

Bir_richness <- loc_Bir %>%
  st_drop_geometry() %>%
  group_by(grid_id) %>%
  summarise(Bir = sum(birds_SR, na.rm = TRUE))

#_______
Mam <- st_cast(Mam, "MULTIPOLYGON")
Mam <- st_make_valid(Mam)
Mam <- st_transform(Mam, st_crs(loc_hex))
loc_Mam <- st_intersection(loc_hex, Mam) ##### 
loc_Mam <- st_simplify(loc_Mam, dTolerance = 0.0001)

Mam_richness <- loc_Mam %>%
  st_drop_geometry() %>%
  group_by(grid_id) %>%
  summarise(Mam = sum(mammals_SR, na.rm = TRUE))

##Merge all
Squam_Anu <- merge(Squam_richness, Anu_richness, by = "grid_id", all = FALSE)
Squam_Anu_Bir <- merge(Squam_Anu, Bir_richness, by = "grid_id", all = FALSE)
All_SR <- merge(Squam_Anu_Bir, Mam_richness, by = "grid_id", all = FALSE)

#_________
columns_to_sum <- c("Squam", "Anu", "Mam", "Bir")

All_SR_totals <- All_SR %>%
  group_by(grid_id) %>% # Group by the 'grid_id' column
  mutate(
    SR_All_total = sum(c_across(all_of(columns_to_sum)), na.rm = TRUE) # Calculate sum of specific columns within each group
  )

## Calculate average LandMod per hexagon

location_hex_proj <- st_transform(loc_hex, crs(LIFE_clipped))

avg_LIFE_per_hexagon <- terra::extract(LIFE_clipped, vect(location_hex_proj), fun = mean, na.rm = TRUE)

avg_LIFE_per_hexagon$grid_id <- location_hex_proj$grid_id[avg_LIFE_per_hexagon$ID]

avg_LIFE_per_hexagon <- avg_Land_per_hexagon %>% dplyr::select(grid_id, all)

final_data_for_plot <- merge(All_SR_totals, avg_LIFE_per_hexagon, by = "grid_id", all = FALSE)

#result_full <- as.data.frame(final_data_for_plot, xy = TRUE)

sf <- full_join(final_data_for_plot, loc_hex)

your_data <- st_as_sf(sf)

bi_data_squam <- bi_class(your_data,  TerrestrialLIFE_2015_World, Squam, style = "quantile", dim = 3 )

bi_data_anu <- bi_class(your_data,  TerrestrialLIFE_2015_World, Anu, style = "quantile", dim = 3 )

bi_data_bir <- bi_class(your_data,  TerrestrialLIFE_2015_World, Bir, style = "quantile", dim = 3 )

bi_data_mam <- bi_class(your_data,  TerrestrialLIFE_2015_World, Mam, style = "quantile", dim = 3 )

bi_data_all <- bi_class(your_data,  SR_All_total, all, style = "quantile", dim = 3 )

#### data extraction per hexagon ----

sf::sf_use_s2(FALSE)


#combining HM & LU

bi_squam <- ggplot() +
  geom_sf(data = bi_data_squam, mapping = aes(fill = bi_class), color = NA, size = 0.0001, show.legend = FALSE) +
  bi_scale_fill(pal = "BlueYl", dim = 3) +
  #labs(
  # title = "Terrestrial Mean Species Abundance vs Species Richness of Reptiles") +
  bi_theme(
    base_size = 5
  )

bi_anu <- ggplot() +
  geom_sf(data = bi_data_anu, mapping = aes(fill = bi_class), color = NA, size = 0.0001, show.legend = FALSE) +
  bi_scale_fill(pal = "BlueYl", dim = 3) +
  # labs(
  #  title = "Terrestrial Mean Species Abundance vs Species Richness of Amphibians") +
  bi_theme(
    base_size = 5
  )

bi_bir <- ggplot() +
  geom_sf(data = bi_data_bir, mapping = aes(fill = bi_class), color = NA, size = 0.0001, show.legend = FALSE) +
  bi_scale_fill(pal = "BlueYl", dim = 3) +
  # labs(
  #  title = "Terrestrial Mean Species Abundance vs Species Richness of Birds") +
  bi_theme(
    base_size = 5
  )

bi_mam <- ggplot() +
  geom_sf(data = bi_data_mam, mapping = aes(fill = bi_class), color = NA, size = 0.0001, show.legend = FALSE) +
  bi_scale_fill(pal = "BlueYl", dim = 3) +
  # labs(
  #  title = "Terrestrial Mean Species Abundance vs Species Richness of Mammals") +
  bi_theme(
    base_size = 5
  )

bi_all <- ggplot() +
  geom_sf(data = bi_data_all, mapping = aes(fill = bi_class), color = NA, size = 0.0001, show.legend = FALSE) +
  bi_scale_fill(pal = "BlueYl", dim = 3) +
  # labs(
  #  title = "Terrestrial LIFE vs Total Species Richness") +
  bi_theme(
    base_size = 5
  )



bi_all_leg <- bi_legend(pal = "BlueYl",
                        dim = 3,
                        xlab = "SR",
                        ylab = "LIFE",
                        size = 10,
)

finalPlot_squam <- ggdraw() +
  draw_plot(bi_squam, 0, 0, 1, 1) + draw_plot(bi_all_leg, 0, 0, 0.2, 0.3)

finalPlot_anu <- ggdraw() +
  draw_plot(bi_anu, 0, 0, 1, 1) + draw_plot(bi_all_leg, 0, 0, 0.2, 0.3)

finalPlot_bir <- ggdraw() +
  draw_plot(bi_bir, 0, 0, 1, 1) +  draw_plot(bi_all_leg, 0, 0, 0.2, 0.3)

finalPlot_mam <- ggdraw() +
  draw_plot(bi_mam, 0, 0, 1, 1) + draw_plot(bi_all_leg, 0, 0, 0.2, 0.3)

finalPlot_all <- ggdraw() +
  draw_plot(bi_all, 0, 0, 1, 1) +
  draw_plot(bi_all_leg, 0, 0, 0.2, 0.3)

## Scatterplot comparing SR to LIFE (has 30 errors)

final_scatplot_squam <- ggplot(final_data_for_plot, aes(x=final_data_for_plot$TerrestrialLIFE_2015_World, y=final_data_for_plot$Squam)) +
  geom_point() +
  geom_smooth(method=lm , color="red", fill="#69b3a2", se=TRUE) +
  theme_minimal()

final_scatplot_anu <- ggplot(final_data_for_plot, aes(x=final_data_for_plot$TerrestrialLIFE_2015_World, y=final_data_for_plot$Anu)) +
  geom_point() +
  geom_smooth(method=lm , color="red", fill="#69b3a2", se=TRUE) +
  theme_minimal()

final_scatplot_bir <- ggplot(final_data_for_plot, aes(x=final_data_for_plot$TerrestrialLIFE_2015_World, y=final_data_for_plot$Bir)) +
  geom_point() +
  geom_smooth(method=lm , color="red", fill="#69b3a2", se=TRUE) +
  theme_minimal()

final_scatplot_mam <- ggplot(final_data_for_plot, aes(x=final_data_for_plot$TerrestrialLIFE_2015_World, y=final_data_for_plot$Mam)) +
  geom_point() +
  geom_smooth(method=lm , color="red", fill="#69b3a2", se=TRUE) +
  theme_minimal()

final_scatplot_all <- ggplot(final_data_for_plot, aes(x=final_data_for_plot$SR_All_total, y=final_data_for_plot$all)) +
  geom_point() +
  geom_smooth(method=lm , color="red", fill="#69b3a2", se=TRUE) +
  theme_minimal()

#Get R^2 value

#model <- lm(SR_All_total ~ TerrestrialLIFE_2015_World, data = final_data_for_plot)
#summary_model <- summary(model)
#r_squared_value <- summary_model$r.squared

#add r squared to graph rounded to two decimals

final_squam <- final_scatplot_squam + theme_bw(base_size = 5) + theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), plot.title = element_text(hjust = 0.5)) +
  labs(
    title = "Terrestrial Mean Species Abundance vs Species Richness of Reptiles",
    x = "Mean Species Abundance",
    y = "Species Richness"
  ) 

final_anu <- final_scatplot_anu + theme_bw(base_size = 5) + theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), plot.title = element_text(hjust = 0.5)) +
  labs(
    title = "Terrestrial Mean Species Abundance vs Species Richness of Amphibians",
    x = "Mean Species Abundance",
    y = "Species Richness"
  ) 

final_bir <- final_scatplot_bir + theme_bw(base_size = 5) + theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), plot.title = element_text(hjust = 0.5)) +
  labs(
    title = "Terrestrial Mean Species Abundance vs Species Richness of Birds",
    x = "Mean Species Abundance",
    y = "Species Richness"
  ) 

final_mam <- final_scatplot_mam + theme_bw(base_size = 5) + theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), plot.title = element_text(hjust = 0.5)) +
  labs(
    title = "Terrestrial Mean Species Abundance vs Species Richness of Mammals",
    x = "Mean Species Abundance",
    y = "Species Richness"
  ) 

final_all <- final_scatplot_all + theme_bw(base_size = 5) + theme(axis.text = element_text(size = 10), axis.title = element_text(size = 11), plot.title = element_text(hjust = 0.5)) +
  labs(
    title = "Terrestrial LIFE vs Terrestrial Species Richness",
    x = "Species Richness",
    y = "LIFE"
  ) 

#finalPlot_squam + final_squam + finalPlot_anu + final_anu + finalPlot_bir + final_bir + finalPlot_mam + final_mam + finalPlot_all + final_all + plot_layout(ncol = 2) 

p1 <- wrap_elements((
  (finalPlot_squam + labs(title = NULL)) |
    (final_squam + labs(title = NULL))
) +
  plot_layout(widths = c(1.05, 1)) +
  plot_annotation(
    title = "Terrestrial Mean Species Abundance vs Species Richness of Reptiles",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 13,
        margin = margin(b = 2)
      ),
      plot.margin = margin(0, 0, 0, 0)
    )
  ) &
  theme(
    plot.margin = margin(1, 1, 1, 1)
  ))

p1

p2 <- wrap_elements((
  (finalPlot_anu + labs(title = NULL)) |
    (final_anu + labs(title = NULL))
) +
  plot_layout(widths = c(1.05, 1)) +
  plot_annotation(
    title = "Terrestrial Mean Species Abundance vs Species Richness of Amphibians",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 11,
        margin = margin(b = 2)
      ),
      plot.margin = margin(0, 0, 0, 0)
    )
  ) &
  theme(
    plot.margin = margin(1, 1, 1, 1)
  ))

p2

p3 <- wrap_elements((
  (finalPlot_bir + labs(title = NULL)) |
    (final_bir + labs(title = NULL))
) +
  plot_layout(widths = c(1.05, 1)) +
  plot_annotation(
    title = "Terrestrial Mean Species Abundance vs Species Richness of Birds",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 11,
        margin = margin(b = 2)
      ),
      plot.margin = margin(0, 0, 0, 0)
    )
  ) &
  theme(
    plot.margin = margin(1, 1, 1, 1)
  ))

p3

p4 <- wrap_elements((
  (finalPlot_mam + labs(title = NULL)) |
    (final_mam + labs(title = NULL))
) +
  plot_layout(widths = c(1.05, 1)) +
  plot_annotation(
    title = "Terrestrial Mean Species Abundance vs Species Richness of Mammals",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 11,
        margin = margin(b = 2)
      ),
      plot.margin = margin(0, 0, 0, 0)
    )
  ) &
  theme(
    plot.margin = margin(1, 1, 1, 1)
  ))

p4

p5 <- wrap_elements((
  (finalPlot_all + labs(title = NULL)) |
    (final_all + labs(title = NULL))
) +
  plot_layout(widths = c(1.05, 1)) +
  plot_annotation(
    title = "Terrestrial LIFE vs Terrestrial Species Richness",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 11,
        margin = margin(b = 2)
      ),
      plot.margin = margin(0, 0, 0, 0)
    )
  ) &
  theme(
    plot.margin = margin(1, 1, 1, 1)
  ))

p5

#combined_plot <- (p1 / p2 / p3 / p4 / p5) +
# plot_layout(heights = c(1, 1, 1, 1, 1))

#ggsave(
# filename = 'HMSR.pdf',
#plot = combined_plot,
#width = 11,
#height = 18,
#units = "in",
#device = cairo_pdf,
#bg = "white"
#)

squam_model <- lm(TerrestrialLIFE_2015_World ~ Squam, data = final_data_for_plot)
summary_squam_model <- summary(squam_model)
squam_r_squared_value <- summary_squam_model$r.squared
squam_r_squared_value
squam_conf_int <- confint(squam_model, level = 0.95)
squam_conf_int

anu_model <- lm(TerrestrialLIFE_2015_World ~ Anu, data = final_data_for_plot)
summary_anu_model <- summary(anu_model)
anu_r_squared_value <- summary_anu_model$r.squared
anu_r_squared_value
anu_conf_int <- confint(anu_model, level = 0.95)
anu_conf_int

bir_model <- lm(TerrestrialLIFE_2015_World ~ Bir, data = final_data_for_plot)
summary_bir_model <- summary(bir_model)
bir_r_squared_value <- summary_bir_model$r.squared
bir_r_squared_value
bir_conf_int <- confint(bir_model, level = 0.95)
bir_conf_int

mam_model <- lm(TerrestrialLIFE_2015_World ~ Mam, data = final_data_for_plot)
summary_mam_model <- summary(mam_model)
mam_r_squared_value <- summary_mam_model$r.squared
mam_r_squared_value
mam_conf_int <- confint(mam_model, level = 0.95)
mam_conf_int

all_model <- lm(all ~ SR_All_total, data = final_data_for_plot)
summary_all_model <- summary(all_model)
all_r_squared_value <- summary_all_model$r.squared
all_r_squared_value
all_conf_int <- confint(all_model, level = 0.95)
all_conf_int



