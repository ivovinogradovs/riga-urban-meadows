# riga-urban-meadows

Mapping and ranking of urban grassland restoration opportunities in Riga.

---

## Description

The workflow identifies and ranks candidate urban grassland restoration sites in Riga. Candidates are sourced from OpenStreetMap land-use data and expert-provided polygons. Each site is scored on area, proximity to seed sources, and surrounding meadow and habitat context; a kernel-based connectivity index captures how well each site is embedded in the broader green network.

The output is four alternative ranking scenarios (A–D) reflecting different ecological assumptions, plus a `RANK_AGREE` consensus field that surfaces robust sites regardless of which scenario is used.

---

## Data requirements

| File | Source | Notes |
|---|---|---|
| `riga_shp.shp/riga_shp.shp` | Riga administrative boundary | Shapefile inside directory `riga_shp.shp/` |
| `Pilsetas_plavas_2026/Pilsetas_plavas_2026.shp` | LDF – existing urban meadows | Seed source layer |
| `Biotopi_riga/biotopi_riga.shp` | LDF – habitat mapping | Secondary seed source layer |
| `Papildus_poligoni/Papildus_poligoni.shp` | LDF – expert polygons | Manually digitised supplementary candidates (railway margins, coastal grasslands, etc.) not captured by OSM |
| `ndvi_summer.tif` | User-prepared | Sentinel-2 summer median NDVI composite, 10 m, EPSG:3059. See below. |

### NDVI

Prepare a Sentinel-2 L2A summer composite (June–August recommended), NDVI band math `(B08 - B04) / (B08 + B04)`, median reducer, 10 m resolution, EPSG:3059. Save as `ndvi_summer.tif` in your data directory.

---

## Data quality note

The output of `download_data.R` should be inspected in GIS and any clearly erroneous polygons (misclassified private land, sports facilities, cemeteries, etc.) removed before running `rank_opportunity_sites.R`.

---

## Workflow

```
download_data.R
    │
    ├── OSM land use download + classification
    ├── NDVI brownfield screening
    │
    └── osm_candidates.shp
             │
             ▼
rank_opportunity_sites.R
    │
    ├── + Papildus_poligoni  (LDF expert polygons)
    ├── + Pilsetas_plavas_2026  (seed sources)
    ├── + Biotopi_riga  (habitat context)
    │
    ├── Area, proximity, density, connectivity metrics
    ├── Scenarios A–D
    │
    └── opportunity_sites_LDF.shp
```

---

## Ranking scenarios

**A – Area-gated baseline**  
Score = area × connectivity. A patch must be large to score well regardless of connectivity. Reflects a minimum viable patch size assumption; small fragments are deprioritised by design.

**B – Dispersal-limited**  
Proximity to the nearest seed source dominates (w = 0.50). Assumes natural recolonisation is the primary mechanism and distance is the main bottleneck. Surfaces stepping-stone patches that A suppresses.

**C – Propagule pressure**  
Local meadow density within 500 m dominates (w = 0.40). Assumes seed introduction is partly managed, so a single nearby meadow matters less than being embedded in a meadow-rich neighbourhood. Favours patches with multiple surrounding sources and a broader potential species pool.

**D – Patch viability**  
Area dominates additively (w = 0.40). Assumes urban grassland persistence is size-limited – small fragments are lost to mowing regimes, edge effects, or ruderal succession regardless of connectivity. Prioritises large restorable surfaces for self-sustaining populations.

`RANK_AGREE` (0–4) – number of scenarios placing the site in the top quartile. A value of 4 indicates robust ranking across all framings.

---

## How to run

1. Clone the repository
2. Place data files in `data/`
3. Open `R/download_data.R`, set `base_dir` to your data directory, run
4. Review `osm_candidates.shp` in GIS and remove erroneous polygons
5. Open `R/rank_opportunity_sites.R`, set `base_dir`, run
6. Output: `opportunity_sites_LDF.shp`

### R packages

```r
install.packages(c("sf", "dplyr", "terra", "exactextractr"))
# osmlanduseR from GitHub:
remotes::install_github("STBrinkmann/osmlanduseR")
```

---

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)  
**Author:** Ivo Vinogradovs
