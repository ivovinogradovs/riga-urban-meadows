library(sf)
library(dplyr)

# =========================================================
# paths
# =========================================================
riga_path     <- "riga_shp.shp"                # Riga administrative border
osm_prev_path <- "osm_ourtput.shp"             # OSM output
extra_path    <- "Papildus_poligoni.shp"       # Additional polygons provided by LDF
meadows_path  <- "Pilsetas_plavas_2026.shp"    # Existing urban meadows
habitats_path <- "biotopi_riga.shp"            # Protectes EU habitats
out_shp       <- "opportunity_sites_LDF.shp"   # Result

# =========================================================
# 1. Read + CRS align
# =========================================================
riga     <- st_read(riga_path,     quiet = TRUE) |> st_make_valid()
osm_prev <- st_read(osm_prev_path, quiet = TRUE) |> st_make_valid()
extra    <- st_read(extra_path,    quiet = TRUE) |> st_make_valid()
meadows  <- st_read(meadows_path,  quiet = TRUE) |> st_make_valid()
habitats <- st_read(habitats_path, quiet = TRUE) |> st_make_valid()

target_crs <- st_crs(riga)

osm_prev <- st_transform(osm_prev, target_crs)
extra    <- st_transform(extra,    target_crs)
meadows  <- st_transform(meadows,  target_crs)
habitats <- st_transform(habitats, target_crs)

# extract polygons only
osm_prev <- osm_prev |> st_collection_extract("POLYGON") |> st_make_valid()
extra    <- extra    |> st_collection_extract("POLYGON") |> st_make_valid()
meadows  <- meadows  |> st_collection_extract("POLYGON") |> st_make_valid()
habitats <- habitats |> st_collection_extract("POLYGON") |> st_make_valid()

# =========================================================
# 2. Merge candidates: LDF_add takes priority over OSM_prev
#    in overlaps regardless of polygon size
# =========================================================
osm_prev <- osm_prev |>
  select(geometry) |>
  mutate(SOURCE = "OSM_prev", src_priority = 1L)

extra <- extra |>
  select(geometry) |>
  mutate(SOURCE = "LDF_add", src_priority = 2L)

sf_use_s2(FALSE)

# clip OSM polygons against LDF union first (LDF wins)
ldf_union <- st_union(extra) |> st_make_valid()

osm_clipped <- osm_prev |>
  st_difference(ldf_union) |>
  st_make_valid() |>
  st_collection_extract("POLYGON")

# merge: LDF intact, OSM clipped
cand_raw <- bind_rows(extra, osm_clipped)
cand_raw$area_m2 <- as.numeric(st_area(cand_raw))

# remove any residual overlaps within each source by area (smaller wins)
cand_raw <- cand_raw |> arrange(area_m2)
cand <- st_difference(cand_raw) |>
  st_make_valid() |>
  st_collection_extract("POLYGON")

# =========================================================
# 3. Size filter + erase existing features
# =========================================================
cand$area_m2 <- as.numeric(st_area(cand))
cand$area_ha <- cand$area_m2 / 10000

cand <- cand |> filter(area_m2 >= 100)

cand <- cand |>
  st_difference(st_union(meadows)) |>
  st_make_valid() |>
  st_difference(st_union(habitats)) |>
  st_make_valid() |>
  st_collection_extract("POLYGON")

cand <- cand[!st_is_empty(cand), ]

# recompute area after erase – catches slivers that passed the first filter
cand$area_m2 <- as.numeric(st_area(cand))
cand$area_ha <- cand$area_m2 / 10000
cand <- cand |> filter(area_m2 >= 100)

sf_use_s2(TRUE)

cand$patch_id <- seq_len(nrow(cand))

# =========================================================
# 4. Spatial predictors
# =========================================================

# --- distance to nearest meadow and habitat ---
nearest_meadow <- st_nearest_feature(cand, meadows)
cand$d_nearest_m <- as.numeric(
  st_distance(st_geometry(cand), st_geometry(meadows)[nearest_meadow], by_element = TRUE)
)

nearest_hab <- st_nearest_feature(cand, habitats)
cand$d_habitat_m <- as.numeric(
  st_distance(st_geometry(cand), st_geometry(habitats)[nearest_hab], by_element = TRUE)
)

# --- meadow + habitat area density within R = 500 m ---
R_m <- 500

meadow_area_ha <- as.numeric(st_area(meadows)) / 10000
nb_meadow <- st_is_within_distance(cand, meadows, dist = R_m)
cand$meadow_ha_R <- vapply(nb_meadow, function(ix) {
  if (length(ix) == 0) 0 else sum(meadow_area_ha[ix], na.rm = TRUE)
}, numeric(1))

hab_area_ha <- as.numeric(st_area(habitats)) / 10000
nb_hab <- st_is_within_distance(cand, habitats, dist = R_m)
cand$habitat_ha_R <- vapply(nb_hab, function(ix) {
  if (length(ix) == 0) 0 else sum(hab_area_ha[ix], na.rm = TRUE)
}, numeric(1))

# --- kernel connectivity within R = 1000 m, decay alpha = 300 m ---
R_conn <- 1000
alpha  <- 300

mead_m2 <- as.numeric(st_area(meadows))
hab_m2  <- as.numeric(st_area(habitats))

nb_m_conn <- st_is_within_distance(cand, meadows,  dist = R_conn)
nb_h_conn <- st_is_within_distance(cand, habitats, dist = R_conn)

conn_m_raw <- vapply(seq_len(nrow(cand)), function(i) {
  ix <- nb_m_conn[[i]]
  if (length(ix) == 0) return(0)
  d <- as.numeric(st_distance(cand[i, ], meadows[ix, ]))
  sum(mead_m2[ix] * exp(-d / alpha), na.rm = TRUE)
}, numeric(1))

conn_h_raw <- vapply(seq_len(nrow(cand)), function(i) {
  ix <- nb_h_conn[[i]]
  if (length(ix) == 0) return(0)
  d <- as.numeric(st_distance(cand[i, ], habitats[ix, ]))
  sum(hab_m2[ix] * exp(-d / alpha), na.rm = TRUE)
}, numeric(1))

# normalize each connectivity component to [0, 1] independently
# so that habitat/meadow polygon size distributions don't implicitly
# determine their relative weight in CONN_TOT
norm01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

cand$CONN_M   <- norm01(conn_m_raw)
cand$CONN_H   <- norm01(conn_h_raw)
cand$CONN_TOT <- cand$CONN_M + cand$CONN_H   

# classify CONN_TOT on quantile-derived breaks from this run
conn_brks <- c(
  -Inf,
  quantile(cand$CONN_TOT, c(0.50, 0.75, 0.90, 0.95), na.rm = TRUE),
  Inf
)
conn_labs <- c("very_low", "low", "medium", "high", "very_high")

cand$CONN_CLASS <- cut(
  cand$CONN_TOT,
  breaks  = conn_brks,
  labels  = conn_labs,
  include.lowest = TRUE
)

# =========================================================
# 5. Saturating sub-scores (shared across all scoring sets)
# =========================================================
A0_ha <- 1.0    # area saturation half-scale (ha)
d0_m  <- 1000   # distance decay scale (m)
M0_ha <- 1.0    # meadow density saturation (ha within R)
H0_ha <- 4.0    # habitat density saturation (ha within R)

cand$area_sat <- 1 - exp(-cand$area_ha      / A0_ha)
cand$dist_sat <- exp(-cand$d_nearest_m      / d0_m)
cand$dens_sat <- 1 - exp(-cand$meadow_ha_R  / M0_ha)
cand$hab_sat  <- 1 - exp(-cand$habitat_ha_R / H0_ha)

# =========================================================
# 6. Four scoring sets
# =========================================================

# --- Set A: current baseline (multiplicative, area gates score) ---
# Premise: small patches are low-priority regardless of connectivity
cand$SCORE_A <- cand$area_sat * (
  0.60 * cand$dist_sat +
    0.30 * cand$dens_sat +
    0.10 * cand$hab_sat
)

# --- Set B: connectivity-first, additive ---
# Premise: dispersal limitation is the primary bottleneck in fragmented urban matrix;
# well-connected small patches (stepping stones) are recoverable
cand$SCORE_B <-
  0.15 * cand$area_sat +
  0.50 * cand$dist_sat +
  0.25 * cand$dens_sat +
  0.10 * cand$hab_sat

# --- Set C: propagule pressure, additive ---
# Premise: being embedded in a meadow-rich neighbourhood matters more than
# proximity to a single source; seed introduction is partly managed
cand$SCORE_C <-
  0.20 * cand$area_sat +
  0.25 * cand$dist_sat +
  0.40 * cand$dens_sat +
  0.15 * cand$hab_sat

# --- Set D: patch viability, additive ---
# Premise: urban grassland persistence is size-limited; large restorable areas
# are prioritised for self-sustaining patches over stepping-stone networks
cand$SCORE_D <-
  0.40 * cand$area_sat +
  0.30 * cand$dist_sat +
  0.20 * cand$dens_sat +
  0.10 * cand$hab_sat

# =========================================================
# 7. Rank each set + robustness flag
# =========================================================
n <- nrow(cand)
top_q <- ceiling(n * 0.25)   # top quartile threshold (rank)

cand$RANK_A <- rank(-cand$SCORE_A, ties.method = "min")
cand$RANK_B <- rank(-cand$SCORE_B, ties.method = "min")
cand$RANK_C <- rank(-cand$SCORE_C, ties.method = "min")
cand$RANK_D <- rank(-cand$SCORE_D, ties.method = "min")

# RANK_AGREE: number of scoring sets placing patch in top quartile (0–4)
# 4 = robust priority under all framings
cand$RANK_AGREE <- (
  as.integer(cand$RANK_A <= top_q) +
    as.integer(cand$RANK_B <= top_q) +
    as.integer(cand$RANK_C <= top_q) +
    as.integer(cand$RANK_D <= top_q)
)

# =========================================================
# 8. Diagnostics
# =========================================================
cat("\n--- Score distributions ---\n")
print(sapply(c("SCORE_A","SCORE_B","SCORE_C","SCORE_D"), function(s)
  quantile(cand[[s]], c(0, .5, .75, .9, .95, .99, 1), na.rm = TRUE)
))

cat("\n--- CONN_TOT quantiles ---\n")
print(quantile(cand$CONN_TOT, c(0, .5, .75, .9, .95, .99), na.rm = TRUE))

cat("\n--- RANK_AGREE distribution ---\n")
print(table(cand$RANK_AGREE))

par(mfrow = c(2, 2))
for (s in c("SCORE_A","SCORE_B","SCORE_C","SCORE_D")) {
  hist(cand[[s]], breaks = 60, main = s, xlab = "Score",
       col = "grey80", border = "grey40")
}
par(mfrow = c(1, 1))

# =========================================================
# 9. Export
# =========================================================
export_sf <- cand |>
  select(
    patch_id, SOURCE,
    area_m2, area_ha,
    d_nearest_m, d_habitat_m,
    meadow_ha_R, habitat_ha_R,
    area_sat, dist_sat, dens_sat, hab_sat,
    CONN_M, CONN_H, CONN_TOT,
    CONN_CLASS,
    SCORE_A, RANK_A,
    SCORE_B, RANK_B,
    SCORE_C, RANK_C,
    SCORE_D, RANK_D,
    RANK_AGREE
  ) |>
  # shapefile field name limit: 10 chars
  rename(
    PATCH_ID  = patch_id,
    AREA_M2   = area_m2,
    AREA_HA   = area_ha,
    D_NEAR_M  = d_nearest_m,
    D_HAB_M   = d_habitat_m,
    MDW500HA  = meadow_ha_R,
    HB500HA   = habitat_ha_R,
    A_SAT     = area_sat,
    D_SAT     = dist_sat,
    DEN_SAT   = dens_sat,
    H_SAT     = hab_sat,
    CONN_CL   = CONN_CLASS    # stored as character to survive shp round-trip
  ) |>
  mutate(CONN_CL = as.character(CONN_CL)) |>
  st_make_valid()

st_write(export_sf, out_shp, delete_layer = TRUE)
cat("\nWritten:", out_shp, "\n")
