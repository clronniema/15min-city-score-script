# 15-Minute City Score

A geospatial analysis tool that computes urban accessibility metrics by measuring how many essential services (healthcare, education, shops, transit, etc.) are reachable within a 15-minute walk from every point in a region.

## Overview

The 15-Minute City Score uses:
- **H3 hexagonal grids** to partition a geographic region
- **OpenStreetMap walking networks** to compute isochrones (reachability zones)
- **Point-of-Interest (POI) data** from OSM and optional official sources
- **Proximity-weighted scoring** to calculate accessibility metrics (0–100 scale)

Result: A GeoJSON file showing accessibility scores for every hex cell in your region.

## Quick Start

### Docker (Production)

```bash
docker compose up --build
```

Docker automatically:
- Downloads the OSM walking network for your region
- Generates H3 hex grids
- Computes 15-minute isochrone polygons
- Scores accessibility by POI proximity
- Outputs results

**Memory requirement**: (Adjust in Dockerfile) 14GB limit / 8GB reservation. The OSM network download and isochrone computation are memory-intensive.

## Configuration

Set environment variables to customize the analysis:

| Variable | Default | Range | Purpose |
|----------|---------|-------|---------|
| `INPUT_FILE` | `/data/input/metrovan_bounds.geojson` | — | Region boundary as GeoJSON polygon |
| `OUTPUT_DIR` | `/data/output` | — | Output directory for results |
| `OFFICIAL_POIS` | (empty) | — | Optional official POIs GeoJSON file |
| `H3_LEVEL` | `9` | 1–15 | H3 hexagon resolution (higher = finer detail) |
| `WALK_SPEED` | `4.5` | — | Walking speed in km/hr |
| `MODE` | `0` | 0–3 | POI data source: 0=OSM only, 1=OSM+official, 2=official only, 3=diagnostic |

### Example with Custom Settings

```bash
docker compose run app -e H3_LEVEL=10 -e WALK_SPEED=5.0
```

## Architecture

The pipeline executes sequentially with checkpoint saving between steps:

### 1. **Isochrone Generation** (`ISO()`)
- Generates H3 hexagonal grid over the input boundary using `tobler.util.h3fy()`
- Downloads the OSM walking network for the region via `osmnx`
- Computes minute-by-minute isochrone polygons (0–15 min) for each hex centroid
- Uses `networkx.ego_graph` to determine reachable street network within time thresholds

### 2. **POI Extraction** (`get_pois()` / `get_osm()`)
- Extracts 8 service categories from OpenStreetMap (healthcare, education, shops, etc.)
- Loads optional official POI datasets from GeoJSON
- Clips all POIs to the boundary polygon

### 3. **Accessibility Scoring** (`make_intersection()`)
- Performs spatial joins between isochrones and POIs
- Applies proximity decay weighting: `1 / (time_minutes ^ 0.08)`
- Generates per-hex city score (0–100) and diagnostic counts

### Output Files

- **`cityscore.geojson`**: Final accessibility scores for each hex cell
- **`diagnostic.geojson`**: Per-cell POI counts and category breakdown

### Checkpoint System

Saves `.checkpoint_*.pkl` files in `OUTPUT_DIR` after each pipeline step. On restart:
- Loads existing checkpoints and skips completed steps
- Clear checkpoints manually to force full recomputation

## Key Dependencies

- **`osmnx==1.7.0`** — Pinned version; API changed significantly in later releases
- **`tobler`** — Generates H3 hexagonal grids as GeoDataFrames
- **`networkx`** — Graph-based isochrone computation
- **`geopandas`** — Geospatial data manipulation
- **`shapely`** — Polygon operations

All geospatial work uses:
- **EPSG:3857** (Web Mercator) for internal computations
- **EPSG:4326** (lat/lon) for input/output

## Workflow Variants

### Diagnostic Mode

Set `MODE=3` to skip isochrone computation and just map POI locations. Fast for:
- Testing POI data quality
- Validating data sources before full run

## Input Data

### Required: Boundary GeoJSON
A single-feature GeoJSON file with your region's boundary (polygon):

### Optional: Official POIs
A GeoJSON file with your own POI data (streets, schools, hospitals, etc.). Set via `OFFICIAL_POIS`.


## Docker Compose Configuration

The `docker-compose.yml` includes:
- Memory limits: 14GB hard limit, 8GB reservation
- Volume mounts for `/data/input/` and `/data/output/`
- Environment variable pass-through

Results appear in `./output/cityscore.geojson`.

## Troubleshooting

### "Invalid checkpoint"
Delete `.checkpoint_*.pkl` files in output directory and restart.


## Original Script (was a QGIS plugin)
https://zenodo.org/records/14231353
