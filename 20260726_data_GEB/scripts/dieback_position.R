# Accumulated mangrove disturbance by elevation, 2010-2024

suppressPackageStartupMessages({
  library(terra); library(data.table); library(ggplot2)
})

# ---- settings ----
path <- c(
  dtm  = "./data/gis_files/limmen_DTM_2017.tif",
  live = "./data/gis_files/20250829v6e_limmen_classification_raw.tif",
  dead = "./data/gis_files/20250829v6e_limmen_dieback_total_class.tif",
  sea  = "./data/gis_files/seaward_shapefile/seaward.shp"
)

missing <- path[!file.exists(path)]
if (length(missing)) stop("Missing input: ", paste(missing, collapse = ", "))

out <- "./outputs/disturbance_elevation"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

file <- c(
  heat_csv = file.path(out, "elevation_sparse_mixed.csv"),
  heat_png = file.path(out, "heatmap_elevation_sparse_mixed.png"),
  mean_csv = file.path(out, "disturbance_elevation_through_time.csv"),
  all_png  = file.path(out, "mean_disturbance_elevation_all_mangroves.png"),
  cls_png  = file.path(out, "mean_disturbance_elevation_by_class.png")
)

years <- 2010:2024
layer_names <- paste0("class_", years)
live_codes <- 1:6
dead_codes <- 11:16
classes <- c("Rhizophora", "Dense Avicennia", "Sparse Avicennia", "Mixed")
focus <- c("Sparse Avicennia", "Mixed")
zones <- c("Seaward", "Landward")

elev_lim <- c(0, 2)
bin_w <- 0.05
breaks <- seq(elev_lim[1], elev_lim[2], by = bin_w)
mids <- head(breaks, -1) + bin_w / 2

# ---- helpers ----
class_name <- function(x) fifelse(
  x == 1, "Rhizophora",
  fifelse(
    x == 2, "Sparse Avicennia",
    fifelse(
      x %in% c(3, 6), "Dense Avicennia",
      fifelse(x == 5, "Mixed", NA_character_)
    )
  )
)

bin_mid <- function(x) {
  i <- findInterval(x, breaks, rightmost.closed = TRUE)
  y <- rep(NA_real_, length(x))
  ok <- which(is.finite(x) & !is.na(i) & i >= 1L & i <= length(mids))
  y[ok] <- mids[i[ok]]
  y
}

weighted_sd <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  
  x <- x[ok]
  w <- w[ok]
  m <- weighted.mean(x, w)
  
  sqrt(sum(w * (x - m)^2) / sum(w))
}

theme_base <- function() {
  theme_minimal(base_size = 13) +
    theme(
      panel.grid = element_blank(),
      panel.background = element_rect(fill = "#FAFAFA", colour = NA),
      strip.background = element_rect(fill = "#D9D9D9", colour = NA),
      strip.text = element_text(face = "bold"),
      axis.text = element_text(colour = "#333333"),
      legend.position = "top"
    )
}

align <- function(r, template, method) {
  if (!same.crs(r, template))
    r <- project(r, template, method = method)
  
  if (!compareGeom(r, template, stopOnError = FALSE))
    r <- resample(r, template, method = method)
  
  r
}

# ---- read and align ----
live <- rast(path["live"])
dead <- rast(path["dead"])
dtm <- rast(path["dtm"])

stopifnot(
  all(layer_names %in% names(live)),
  all(layer_names %in% names(dead))
)

live <- live[[layer_names]]
dead <- dead[[layer_names]]
template <- live[[1]]

dead <- align(dead, live, "near")
dtm <- align(dtm, template, "bilinear")

area_ha <- as.numeric(
  values(cellSize(template, unit = "m"), mat = FALSE)
) / 1e4

elevation <- as.numeric(values(dtm, mat = FALSE))
elev_mid <- bin_mid(elevation)

sea <- vect(path["sea"])
if (!same.crs(sea, template))
  sea <- project(sea, template)

sea_flag <- as.integer(values(
  rasterize(sea, template, field = 1, background = 0),
  mat = FALSE
))

zone <- fifelse(
  !is.na(sea_flag) & sea_flag == 1L,
  "Seaward",
  "Landward"
)

valid <- is.finite(area_ha) &
  is.finite(elevation) &
  !is.na(elev_mid) &
  between(elevation, elev_lim[1], elev_lim[2]) &
  !is.na(zone)

# ---- fixed 2010 live baseline ----
live0 <- as.integer(values(live[["class_2010"]], mat = FALSE))
dead0 <- as.integer(values(dead[["class_2010"]], mat = FALSE))
species0 <- class_name(live0)

baseline <- valid &
  live0 %in% live_codes &
  !is.na(species0) &
  !(dead0 %in% dead_codes)

base <- data.table(
  pixel = which(baseline),
  species = species0[baseline],
  zone = zone[baseline],
  elevation = elevation[baseline],
  elev_mid = elev_mid[baseline],
  area_ha = area_ha[baseline]
)

base_total <- base[
  species %in% focus,
  .(baseline_total_ha = sum(area_ha)),
  by = .(species, zone)
]

base_range <- base[
  species %in% focus,
  .(
    elev_min = min(elev_mid),
    elev_max = max(elev_mid)
  ),
  by = .(species, zone)
]

# ---- accumulated disturbance; live classification resets state ----
state <- rep(FALSE, length(baseline))
acc_list <- vector("list", length(years))

for (i in seq_along(years)) {
  y <- years[i]
  nm <- paste0("class_", y)
  
  d <- as.integer(values(dead[[nm]], mat = FALSE))
  l <- as.integer(values(live[[nm]], mat = FALSE))
  
  disturbed_now <- baseline & d %in% dead_codes
  live_now <- baseline & l %in% live_codes
  
  overlap <- disturbed_now & live_now
  if (any(overlap))
    warning(sum(overlap), " pixels both live and disturbed in ", y, "; live used.")
  
  state <- state | disturbed_now
  state[live_now] <- FALSE
  idx <- which(state)
  
  if (length(idx)) {
    acc_list[[i]] <- data.table(
      year = y,
      pixel = idx,
      species = species0[idx],
      zone = zone[idx],
      elevation = elevation[idx],
      elev_mid = elev_mid[idx],
      area_ha = area_ha[idx]
    )
  }
}

acc <- rbindlist(acc_list, fill = TRUE)
if (!nrow(acc)) stop("No accumulated disturbance found.")

# ---- heatmap table and figure ----
heat <- acc[
  species %in% focus,
  .(accumulated_disturbed_ha = sum(area_ha)),
  by = .(year, species, zone, elev_mid)
]

heat <- merge(
  CJ(
    year = years,
    species = focus,
    zone = zones,
    elev_mid = mids,
    unique = TRUE
  ),
  heat,
  by = c("year", "species", "zone", "elev_mid"),
  all.x = TRUE,
  sort = FALSE
)

heat <- merge(
  heat,
  base_total,
  by = c("species", "zone"),
  all.x = TRUE,
  sort = FALSE
)

heat <- merge(
  heat,
  base_range,
  by = c("species", "zone"),
  all.x = TRUE,
  sort = FALSE
)

# These fields are retained internally for completing the heatmap
# and setting the proportional colour scale, but are not exported.
heat[, in_baseline := !is.na(baseline_total_ha) &
       between(elev_mid, elev_min, elev_max)]

heat[
  in_baseline == TRUE & is.na(accumulated_disturbed_ha),
  accumulated_disturbed_ha := 0
]

heat[
  in_baseline == FALSE,
  accumulated_disturbed_ha := NA_real_
]

heat[, accumulated_disturbed_pct :=
       100 * accumulated_disturbed_ha / baseline_total_ha]

heat[, `:=`(
  species = factor(species, focus),
  zone = factor(zone, zones)
)]

setorder(heat, species, zone, year, elev_mid)

# Export only manuscript-relevant fields.
heat_out <- copy(heat)[, .(
  year,
  species,
  zone,
  elev_mid = round(elev_mid, 3),
  accumulated_disturbed_ha = round(accumulated_disturbed_ha, 4),
  baseline_total_ha = round(baseline_total_ha, 4),
  elev_min = round(elev_min, 3),
  elev_max = round(elev_max, 3)
)]

fwrite(heat_out, file["heat_csv"])

fill_max <- max(heat$accumulated_disturbed_pct, na.rm = TRUE)
if (!is.finite(fill_max) || fill_max <= 0)
  fill_max <- 1

p_heat <- ggplot(
  heat,
  aes(
    elev_mid,
    factor(year, levels = years),
    fill = accumulated_disturbed_pct
  )
) +
  geom_tile(width = bin_w, height = 0.9) +
  facet_grid(species ~ zone, drop = FALSE) +
  scale_x_continuous(
    limits = elev_lim,
    breaks = seq(elev_lim[1], elev_lim[2], 0.25),
    expand = c(0, 0)
  ) +
  scale_fill_gradientn(
    colours = c("white", "#E6B85C", "#945034", "#5C2E1F"),
    limits = c(0, fill_max),
    trans = "sqrt",
    na.value = "grey90",
    name = "Accumulated disturbed area\n(% of 2010 live area)"
  ) +
  labs(
    x = "Elevation (m AHD)",
    y = "Year"
  ) +
  theme_base() +
  theme(
    legend.position = "none",
    panel.spacing.x = grid::unit(8, "mm")
  )

ggsave(
  file["heat_png"],
  p_heat,
  width = 260,
  height = 200,
  units = "mm",
  dpi = 600
)

# ---- annual mean and SD elevation ----
summarise_elev <- function(d, group) {
  d[, .(
    disturbed_ha = sum(area_ha),
    mean_elev = weighted.mean(elevation, area_ha),
    sd_elev = weighted_sd(elevation, area_ha),
    n_pixels = .N
  ), by = group]
}

mean_class <- summarise_elev(
  acc,
  c("year", "zone", "species")
)

mean_all <- summarise_elev(
  acc,
  c("year", "zone")
)

mean_all[, species := "All mangroves"]

mean_elev <- merge(
  CJ(
    year = years,
    zone = zones,
    species = c("All mangroves", classes),
    unique = TRUE
  ),
  rbindlist(
    list(mean_all, mean_class),
    fill = TRUE
  ),
  by = c("year", "zone", "species"),
  all.x = TRUE,
  sort = FALSE
)

mean_elev[
  is.na(disturbed_ha),
  `:=`(
    disturbed_ha = 0,
    n_pixels = 0L
  )
]

mean_elev[, `:=`(
  zone = factor(zone, zones),
  species = factor(
    species,
    c("All mangroves", classes)
  )
)]

setorder(mean_elev, species, zone, year)

mean_out <- copy(mean_elev)
mean_out[, `:=`(
  disturbed_ha = round(disturbed_ha, 3),
  mean_elev = round(mean_elev, 3),
  sd_elev = round(sd_elev, 3)
)]

fwrite(mean_out, file["mean_csv"])

mean_plot <- function(d, facet = FALSE) {
  p <- ggplot(
    d,
    aes(
      year,
      mean_elev,
      colour = zone,
      group = zone
    )
  ) +
    geom_ribbon(
      aes(
        ymin = mean_elev - sd_elev,
        ymax = mean_elev + sd_elev,
        fill = zone
      ),
      alpha = if (facet) 0.16 else 0.18,
      colour = NA,
      na.rm = TRUE
    ) +
    geom_line(
      linewidth = if (facet) 0.8 else 0.9,
      na.rm = TRUE
    ) +
    geom_point(
      size = if (facet) 1.5 else 1.8,
      na.rm = TRUE
    ) +
    scale_x_continuous(breaks = years) +
    labs(
      x = "Year",
      y = "Mean disturbance elevation (m AHD)",
      colour = "Zone",
      fill = "Zone"
    ) +
    theme_base() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )
  
  if (facet) {
    p <- p +
      facet_wrap(
        ~ species,
        ncol = 2,
        drop = FALSE
      )
  }
  
  p
}

ggsave(
  file["all_png"],
  mean_plot(
    mean_elev[species == "All mangroves"]
  ),
  width = 180,
  height = 95,
  units = "mm",
  dpi = 600
)

ggsave(
  file["cls_png"],
  mean_plot(
    mean_elev[species != "All mangroves"],
    TRUE
  ),
  width = 200,
  height = 155,
  units = "mm",
  dpi = 600
)

message("Outputs saved to: ", normalizePath(out))

