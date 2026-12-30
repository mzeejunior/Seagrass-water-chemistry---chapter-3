# Figure 1: study sites
#
# (a) Kenya with an Africa locator; (b) Lamu; (c) Gazi Bay; (d) Shimoni.
# Seagrass and marine protected area layers are read from data/shapefiles
# (sources are given in the figure caption).
#
# Packages: sf, ggplot2, ggspatial, dplyr, patchwork, rnaturalearth,
# rnaturalearthdata

library(sf)
library(ggplot2)
library(ggspatial)
library(dplyr)
library(patchwork)
library(rnaturalearth)

sf_use_s2(FALSE)   # planar cropping

# Settings --------------------------------------------------------------
shp_dir <- "data/shapefiles"

col_land  <- "grey85"
col_sea   <- "#D6EAF5"
col_sg    <- "#3BAA35"
col_mpa   <- "grey20"
lab_size  <- 3.6      # place names, in mm (about 10 pt)
base_size <- 11       # axis text and titles, in pt

# Sampling sites (decimal degrees)
sites <- tibble::tribble(
  ~site,     ~panel, ~lon,     ~lat,
  "Lamu",    "b",    41.10238, -2.14477,
  "Gazi",    "c",    39.51909, -4.42765,
  "Shimoni", "d",    39.38597, -4.65067
)
sites_sf <- st_as_sf(sites, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

# Data ------------------------------------------------------------------
rd <- function(f) {
  st_read(file.path(shp_dir, f), quiet = TRUE) %>%
    st_transform(4326) %>%
    st_make_valid()
}
kenya    <- rd("KEN_outline.shp")
ocean    <- rd("World_Seas_IHO_v3.shp")
seagrass <- rd("2016_S2A_sg.shp")
mpa_gazi <- rd("diani_shp-polygons.shp")
mpa_shim <- bind_rows(rd("kisite_shp-polygons.shp"), rd("mpunguti_shp-polygons.shp"))
mpa_lamu <- rd("kiunga_shp-polygons.shp")

africa <- ne_countries(scale = "medium", continent = "Africa", returnclass = "sf")

# Shared theme
theme_map <- theme_bw(base_size = base_size) +
  theme(panel.background = element_rect(fill = col_land),
        panel.grid       = element_line(colour = "white", linewidth = 0.2),
        plot.title       = element_text(face = "bold", hjust = 0.5),
        axis.title       = element_blank(),
        plot.tag         = element_text(face = "bold", size = base_size + 3))

# Shared legend scales (the same names in every panel, so they merge)
scales_legend <- list(
  scale_fill_manual(name = NULL, values = c("Seagrass" = col_sg)),
  scale_colour_manual(name = NULL, values = c("Marine protected area" = col_mpa)),
  scale_shape_manual(name = NULL, values = c("Study site" = 21))
)

# Zoomed site panel -----------------------------------------------------
zoom_map <- function(site_name, title, xlim, ylim, mpa, places,
                     scale_loc = "br", x_breaks, y_breaks) {
  bb   <- st_bbox(c(xmin = xlim[1], xmax = xlim[2],
                    ymin = ylim[1], ymax = ylim[2]), crs = 4326)
  crop <- function(x) suppressWarnings(st_crop(x, bb))

  ggplot() +
    geom_sf(data = crop(ocean), fill = col_sea, colour = NA) +
    geom_sf(data = crop(seagrass), aes(fill = "Seagrass"), colour = NA) +
    geom_sf(data = crop(mpa), aes(colour = "Marine protected area"),
            fill = NA, linewidth = 0.5, linetype = "dashed") +
    geom_text(data = places, aes(lon, lat, label = name),
              size = lab_size, fontface = places$face, lineheight = 0.9) +
    geom_sf(data = filter(sites_sf, site == site_name), aes(shape = "Study site"),
            size = 5, fill = "red", colour = "black", stroke = 1.1) +
    annotation_scale(location = scale_loc, width_hint = 0.3,
                     text_cex = 0.9, height = unit(0.18, "cm")) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    scale_x_continuous(breaks = x_breaks) +
    scale_y_continuous(breaks = y_breaks) +
    scales_legend +
    labs(title = title) +
    theme_map
}

# Place names
pl_lamu <- tibble::tribble(
  ~name,                 ~lon,      ~lat,      ~face,
  "Lamu",                40.888254, -2.270924, "plain",
  "Manda",               40.951425, -2.245537, "plain",
  "Pate",                41.000673, -2.134726, "plain",
  "Siyu",                41.06609,  -2.113599, "plain",
  "Faza",                41.10651,  -2.06571,  "plain",
  "Indian\nOcean",       41.16,     -2.235,    "italic"
)
pl_gazi <- tibble::tribble(
  ~name,          ~lon,      ~lat,      ~face,
  "Gazi",         39.50499,  -4.42500,  "plain",
  "Chale\nIsland", 39.5525,  -4.44450,  "plain",
  "Msambweni",    39.480034, -4.475184, "plain",
  "Indian\nOcean", 39.565,   -4.48,     "italic"
)
pl_shim <- tibble::tribble(
  ~name,          ~lon,      ~lat,      ~face,
  "Shimoni",      39.383833, -4.636,    "plain",
  "Wasini",       39.372263, -4.663543, "plain",
  "Indian\nOcean", 39.47,    -4.62,     "italic"
)

p_lamu <- zoom_map("Lamu", "Lamu (Pate Island)",
                   xlim = c(40.80, 41.20), ylim = c(-2.30, -2.00), mpa = mpa_lamu,
                   places = pl_lamu,
                   x_breaks = c(40.9, 41.0, 41.1), y_breaks = c(-2.25, -2.15, -2.05))

p_gazi <- zoom_map("Gazi", "Gazi Bay",
                   xlim = c(39.46, 39.58), ylim = c(-4.50, -4.40), mpa = mpa_gazi,
                   places = pl_gazi,
                   x_breaks = c(39.48, 39.52, 39.56), y_breaks = c(-4.48, -4.44, -4.40))

p_shim <- zoom_map("Shimoni", "Shimoni",
                   xlim = c(39.25, 39.50), ylim = c(-4.75, -4.50), mpa = mpa_shim,
                   places = pl_shim, scale_loc = "br",
                   x_breaks = c(39.30, 39.38, 39.46), y_breaks = c(-4.70, -4.60, -4.52))

# Overview panel (Kenya) with an Africa locator -------------------------
# Site labels sit in the ocean, joined to each site by a short line.
site_labels <- sites %>%
  mutate(label   = paste0(site, " (", panel, ")"),
         lab_lon = c(41.9, 40.7, 40.7),
         lab_lat = c(-1.5, -3.7, -5.2))

p_kenya <- ggplot() +
  geom_sf(data = africa, fill = "grey93", colour = "grey60", linewidth = 0.2) +
  geom_sf(data = kenya, fill = col_land, colour = "grey30", linewidth = 0.3) +
  geom_segment(data = site_labels,
               aes(x = lon, y = lat, xend = lab_lon - 0.1, yend = lab_lat),
               colour = "grey20", linewidth = 0.4) +
  geom_sf(data = sites_sf, aes(shape = "Study site"),
          size = 2.8, fill = "red", colour = "black", stroke = 0.9,
          show.legend = FALSE) +
  geom_text(data = site_labels, aes(lab_lon, lab_lat, label = label),
            hjust = 0, size = lab_size, fontface = "bold") +
  annotate("text", x = 37.8, y = 1.0, label = "KENYA",
           size = lab_size + 1, fontface = "bold", colour = "grey30") +
  annotate("text", x = 45.1, y = -3.1, label = "Indian\nOcean",
           size = lab_size, fontface = "italic", lineheight = 0.9) +
  annotation_north_arrow(location = "bl", which_north = "true",
                         height = unit(1, "cm"), width = unit(1, "cm"),
                         style = north_arrow_fancy_orienteering(text_size = 8)) +
  coord_sf(xlim = c(33.5, 46.5), ylim = c(-6.0, 5.5), expand = FALSE) +
  scale_x_continuous(breaks = c(34, 38, 42)) +
  scale_y_continuous(breaks = c(-4, 0, 4)) +
  scales_legend +
  labs(title = "Kenya") +
  theme_map +
  theme(panel.background = element_rect(fill = col_sea))

p_africa <- ggplot() +
  geom_sf(data = africa, fill = "grey85", colour = "white", linewidth = 0.1) +
  geom_sf(data = filter(africa, admin == "Kenya"), fill = "grey30", colour = NA) +
  coord_sf(expand = FALSE) +
  theme_void() +
  theme(panel.background = element_rect(fill = "white", colour = "grey40"))

p_a <- p_kenya +
  inset_element(p_africa, left = 0.62, bottom = 0.66, right = 0.99, top = 0.99,
                ignore_tag = TRUE)

# Assemble and save (180 mm = full page width) --------------------------
fig1 <- (p_a + p_lamu) / (p_gazi + p_shim) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position = "bottom",
        legend.text = element_text(size = base_size))

dir.create("Output", showWarnings = FALSE)
ggsave("Output/Figure1_study_sites.png",  fig1, width = 180, height = 200, units = "mm", dpi = 600)
ggsave("Output/Figure1_study_sites.tiff", fig1, width = 180, height = 200, units = "mm", dpi = 600,
       compression = "lzw")
ggsave("Output/Figure1_study_sites.pdf",  fig1, width = 180, height = 200, units = "mm")
