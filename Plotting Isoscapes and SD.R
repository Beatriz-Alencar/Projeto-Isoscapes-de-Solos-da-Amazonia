

rm(list = ls())
gc(reset = TRUE)
graphics.off()

# =========================================================
# 0) PACOTES
# =========================================================
library(terra)
library(sf)
library(ggplot2)
library(viridis)
library(ggspatial)
library(dplyr)
library(scales)
library(patchwork)
library(grid)

# =========================================================
# 1) CAMINHOS GENÉRICOS
# =========================================================
base_dir   <- "SEU/DIRETORIO/BASE"
shp_path   <- file.path(base_dir, "shapefiles", "lm_bioma_250.shp")
csv_path   <- file.path(base_dir, "dados", "measured_d13C_soil_data.csv")
raster_dir <- file.path(base_dir, "rasters")
out_dir    <- file.path(base_dir, "figuras")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# =========================================================
# 2) ENTRADAS
# =========================================================
raster_mean_file <- file.path(raster_dir, "d13C_amazon_soil_isoscape.tif")
raster_sd_file   <- file.path(raster_dir, "d13C_amazon_soil_isoscape_SD.tif")

# =========================================================
# 3) LEITURA DOS DADOS
# =========================================================
biomas_sf <- st_read(shp_path, quiet = TRUE)
measured_data  <- read.csv(csv_path, stringsAsFactors = FALSE, sep = ";")

# Ajustes (caso necessários)
# names(measured_data)[names(measured_data) == "Longitude"] <- "longitude"
# names(measured_data)[names(measured_data) == "Latitude"]  <- "latitude"

# =========================================================
# 4) FUNÇÃO PARA PREPARAR RASTER
# =========================================================
prepare_raster_for_plot <- function(r, biomas_sf, agg_fact = 6) {
  
  crs_rast <- crs(r, proj = TRUE)
  
  biomas_sf_rast <- st_transform(biomas_sf, crs_rast)
  biomas_vect    <- vect(biomas_sf_rast)
  
  r_mask <- r |>
    crop(biomas_vect) |>
    mask(biomas_vect)
  
  r_wgs <- project(r_mask, "EPSG:4326")
  biomas_sf_wgs <- st_transform(biomas_sf_rast, 4326)
  
  r_low <- aggregate(r_wgs, fact = agg_fact, fun = mean, na.rm = TRUE)
  
  r_df <- as.data.frame(r_low, xy = TRUE, na.rm = TRUE)
  names(r_df)[3] <- "value"
  
  list(
    raster_df = r_df,
    biomas_sf_wgs = biomas_sf_wgs,
    bbox = st_bbox(biomas_sf_wgs)
  )
}

# =========================================================
# 5) FUNÇÃO PARA MONTAR O MAPA
# =========================================================
plot_isoscape <- function(r_df,
                          biomas_sf_wgs,
                          bbox,
                          legend_title,
                          legend_direction = -1,
                          point_data = NULL,
                          point_fill_var = NULL,
                          point_size = 2,
                          point_width = 0.15,
                          point_height = 0.40) {
  
  p <- ggplot() +
    geom_raster(data = r_df, aes(x = x, y = y, fill = value)) +
    geom_sf(data = biomas_sf_wgs, fill = NA, color = "black", linewidth = 0.1) +
    labs(x = "Longitude", y = "Latitude") +
    scale_fill_viridis_c(
      option = "turbo",
      direction = legend_direction,
      name = legend_title
    ) +
    coord_sf(
      xlim = c(bbox["xmin"], bbox["xmax"]),
      ylim = c(bbox["ymin"], bbox["ymax"]),
      expand = FALSE,
      crs = st_crs(4326),
      label_graticule = "SW",
      label_axes = "SW"
    ) +
    annotation_scale(
      location   = "br",
      width_hint = 0.22,
      bar_cols   = c("grey30", "white"),
      text_cex   = 0.7,
      line_width = 0.6,
      height     = unit(0.15, "cm"),
      style      = "bar"
    ) +
    annotation_north_arrow(
      location    = "tr",
      which_north = "true",
      pad_x       = unit(0.25, "cm"),
      pad_y       = unit(0.25, "cm"),
      style       = north_arrow_minimal(text_size = 8, line_width = 0.7)
    ) +
    guides(
      fill = guide_colourbar(
        barheight = unit(30, "pt"),
        barwidth  = unit(6, "pt"),
        frame.colour = NA,
        ticks = FALSE
      )
    ) +
    theme_bw() +
    theme(
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.7),
      axis.text        = element_text(size = 9),
      axis.title       = element_text(size = 10),
      legend.title     = element_text(size = 8.5),
      legend.text      = element_text(size = 7.5),
      legend.position  = c(0.07, 0.095),
      legend.justification = c(0, 0),
      legend.direction = "vertical",
      legend.box.background = element_rect(
        fill = alpha("white", 0.8),
        colour = "black",
        linewidth = 0.1
      ),
      legend.background = element_blank(),
      legend.key        = element_rect(fill = NA, colour = NA),
      legend.margin     = margin(2, 2, 2, 2),
      legend.spacing.y  = unit(2, "pt"),
      plot.margin       = margin(t = 1, r = 2, b = 1, l = 2)
    )
  
  if (!is.null(point_data) && !is.null(point_fill_var)) {
    p <- p +
      geom_jitter(
        data = point_data,
        aes(
          x = longitude,
          y = latitude,
          fill = .data[[point_fill_var]]
        ),
        colour = "black",
        shape  = 21,
        size   = point_size,
        stroke = 0.6,
        width  = point_width,
        height = point_height
      )
  }
  
  p
}

# =========================================================
# 6) LER RASTERS
# =========================================================
r_mean <- rast(raster_mean_file)
r_sd   <- rast(raster_sd_file)

# =========================================================
# 7) PREPARAR DADOS PARA PLOT
# =========================================================
mean_obj <- prepare_raster_for_plot(r_mean, biomas_sf, agg_fact = 6)
sd_obj   <- prepare_raster_for_plot(r_sd, biomas_sf, agg_fact = 6)

# =========================================================
# 8) PLOTS
# =========================================================
p_mean <- plot_isoscape(
  r_df = mean_obj$raster_df,
  biomas_sf_wgs = mean_obj$biomas_sf_wgs,
  bbox = mean_obj$bbox,
  legend_title = expression(delta^{13} * C[soil] ~ ("\u2030")),
  legend_direction = -1,
  point_data = measured_data,
  point_fill_var = "d13C_soil"
)

p_sd <- plot_isoscape(
  r_df = sd_obj$raster_df,
  biomas_sf_wgs = sd_obj$biomas_sf_wgs,
  bbox = sd_obj$bbox,
  legend_title = expression("SD" ~ delta^{13} * C[soil] ~ ("\u2030")),
  legend_direction = 1
)

# =========================================================
# 9) FIGURA FINAL
# =========================================================
fig_ab <- p_mean + p_sd +
  plot_annotation(tag_levels = list(c("A)", "B)"))) &
  theme(
    plot.tag = element_text(size = 11, face = "bold"),
    plot.tag.position = c(0.02, 0.98)
  )

fig_ab

# =========================================================
# 10) EXPORTAR
# =========================================================
ggsave(
  filename = file.path(out_dir, "d13C_amazon_soil_isoscape_SD.png"),
  plot = fig_ab,
  width = 18,
  height = 8.8,
  units = "cm",
  dpi = 500,
  bg = "white"
)