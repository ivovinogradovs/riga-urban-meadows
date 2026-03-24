library(sf)
library(dplyr)
library(osmlanduseR)
library(terra)
library(exactextractr)

# =========================================================
# config
# =========================================================
options(osmdata.timeout = 900)
options(osmdata.server  = "https://overpass.nchc.org.tw/api/interpreter")

# =========================================================
# paths – set base_dir to your local data root
# =========================================================
base_dir  <- "/Users/ivo/Documents/darbam/LDF_riga_zalaji"

riga_path <- file.path(base_dir, "riga_shp.shp", "riga_shp.shp")
ndvi_path <- file.path(base_dir, "Riga_Summer2025_median_NDVI_S2_10m_EPSG3059.tif")

out_clc        <- file.path(base_dir, "riga__osmlanduseR_clc2.gpkg")
out_candidates <- file.path(base_dir, "riga__osmlanduseR_candidates3.gpkg")
out_bf_drop    <- file.path(base_dir, "brownfields_dropped_ndvi.gpkg")

# =========================================================
# 1. Read Riga boundary
# =========================================================
riga <- st_read(riga_path, quiet = TRUE) |> st_make_valid()

# =========================================================
# 2. Download + classify OSM land use
# =========================================================
lu        <- get_osmlanduse("Riga, Latvia", crop_to = "bbox")
osm_lu    <- lu$osmlanduse |> st_make_valid()

data(clc, package = "osmlanduseR")

lu_clc  <- classify_osmlanduse(
  osm_lu,
  osm_tag    = clc$osm_tag,
  class_name = clc$class_name,
  crs        = st_crs(riga)$epsg,
  method     = "smaller"
)
clc_poly <- lu_clc$classified |> st_make_valid()

# =========================================================
# 3. Clip to Riga boundary
# =========================================================
sf_use_s2(FALSE)

riga_flat <- riga |>
  st_zm(drop = TRUE, what = "ZM") |>
  st_make_valid() |>
  st_buffer(0)

clc_riga <- clc_poly |>
  st_transform(st_crs(riga)) |>
  st_zm(drop = TRUE, what = "ZM") |>
  st_make_valid() |>
  st_buffer(0) |>
  st_intersection(riga_flat) |>
  st_make_valid() |>
  st_collection_extract("POLYGON")

sf_use_s2(TRUE)

st_write(clc_riga, out_clc, layer = "clc_landuse_riga", delete_layer = TRUE)

# =========================================================
# 4. Select green / grassland candidate classes
# =========================================================
keep_values <- c(
  "grass",
  "grassland",
  "grassland;wood",
  "meadow",
  "greenfield",
  "brownfield",
  "park"
)

candidates <- clc_riga |> filter(value %in% keep_values)

# =========================================================
# 5. NDVI screening of brownfields
# =========================================================
# Brownfields with summer NDVI mean < ndvi_thr are non-green and excluded.
# Threshold 0.35 is appropriate for Sentinel-2 summer composite; adjust if needed.
ndvi_thr <- 0.35

ndvi <- rast(ndvi_path)

bf  <- candidates |> filter(value == "brownfield") |> st_transform(crs(ndvi))
oth <- candidates |> filter(value != "brownfield") |> st_transform(crs(ndvi))

bf$ndvi_mean   <- exact_extract(ndvi, bf, "mean")
bf$ndvi_median <- exact_extract(ndvi, bf, "median")
bf$ndvi_p90    <- exact_extract(ndvi, bf, function(values, coverage_fraction) {
  v <- values[coverage_fraction > 0 & !is.na(values)]
  if (length(v) == 0) return(NA_real_)
  as.numeric(quantile(v, 0.90, na.rm = TRUE))
})

bf_keep <- bf |> filter(!is.na(ndvi_mean) & ndvi_mean >= ndvi_thr)
bf_drop <- bf |> filter( is.na(ndvi_mean) | ndvi_mean <  ndvi_thr)

st_write(bf_drop, out_bf_drop, layer = "brownfield_dropped", delete_layer = TRUE)

# =========================================================
# 6. Export candidate layer
# =========================================================
candidates <- bind_rows(oth, bf_keep)

st_write(candidates, out_candidates, layer = "green_candidates", delete_layer = TRUE)

cat("\nWritten:", out_candidates, "\n")
cat("Candidates:", nrow(candidates), "\n")
cat("Brownfields dropped:", nrow(bf_drop), "\n")