"""
15-Minute City Score Toolkit — Dockerized Version
Computes the 15min City Score over a region using H3 hex grids,
OSM walking isochrones, and proximity-weighted services.

Configuration via environment variables:
    INPUT_FILE    — path to region boundary GeoJSON (default: /data/input/metrovan_bounds.geojson)
    OUTPUT_DIR    — output directory (default: /data/output)
    OFFICIAL_POIS — path to optional official POIs GeoJSON, or empty
    H3_LEVEL      — H3 grid resolution 1–15 (default: 9)
    WALK_SPEED    — walking speed in km/hr (default: 4.5)
    MODE          — 0/1/2/3 (default: 0)
"""

import os
import math
import re
import logging
import threading
import time
import pickle
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
from shapely.geometry import LineString, Point, Polygon
import networkx as nx
import osmnx as ox
import tobler
import h3

# =============================================================================
# LOGGING SETUP
# =============================================================================

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    datefmt='%Y-%m-%d %H:%M:%S',
)
logger = logging.getLogger(__name__)

# Background heartbeat: logs the current step every 60 seconds
_current_step = "initializing"
_heartbeat_stop = threading.Event()


def _heartbeat_loop():
    while not _heartbeat_stop.wait(60):
        logger.info("Heartbeat — still running: %s", _current_step)


def _start_heartbeat():
    _heartbeat_stop.clear()
    t = threading.Thread(target=_heartbeat_loop, daemon=True)
    t.start()
    return t


def _stop_heartbeat():
    _heartbeat_stop.set()


def _set_step(step: str):
    global _current_step
    _current_step = step
    logger.info("Step started: %s", step)

# =============================================================================
# PARAMETERS — from environment variables
# =============================================================================

INPUT_FILE    = os.environ.get('INPUT_FILE', '/data/input/metrovan_bounds.geojson')
OUTPUT_DIR    = os.environ.get('OUTPUT_DIR', '/data/output')
OFFICIAL_POIS = os.environ.get('OFFICIAL_POIS', '') or None
H3_LEVEL      = int(os.environ.get('H3_LEVEL', '9'))
WALK_SPEED    = float(os.environ.get('WALK_SPEED', '4.5'))
MODE          = int(os.environ.get('MODE', '0'))

# =============================================================================


# ---------------------------------------------------------------------------
# Isochrone generation
# ---------------------------------------------------------------------------

def ISO(input_file_path, resolution, travel_speed, Trigger):
    _set_step("ISO — reading input boundary")
    AOI1 = gpd.read_file(input_file_path)
    AOI1 = AOI1.to_crs(4326)

    if resolution is None:
        resolution = 9

    _set_step("ISO — generating H3 hex grid (resolution=%s)" % resolution)
    AOI = tobler.util.h3fy(AOI1, resolution=resolution, clip=False, buffer=False, return_geoms=True)
    AOI.reset_index(inplace=True)
    AOI['Side_length'] = AOI.to_crs(3857).length / 6

    AOI['centroid'] = AOI.centroid
    ctrd = AOI.drop('geometry', axis='columns', inplace=False)
    ctrd['geometry'] = ctrd['centroid']

    north = float(AOI1['geometry'].bounds['maxy'][0])
    south = float(AOI1['geometry'].bounds['miny'][0])
    east  = float(AOI1['geometry'].bounds['maxx'][0])
    west  = float(AOI1['geometry'].bounds['minx'][0])

    # Diagnostic mode: skip isochrone computation
    if Trigger == 2:
        AOI = AOI.to_crs(3857)
        return AOI1, AOI

    if travel_speed is None:
        raise ValueError('travel_speed cannot be empty')

    logger.info('Walking speed: %s km/hr', travel_speed)

    _set_step("ISO — downloading OSM walk network")
    network_type = 'walk'
    G = ox.graph.graph_from_bbox(
        north, south, east, west, 
        truncate_by_edge=False,
        network_type="walk",
        retain_all=True,
        simplify=False
        )
    logger.info("Walk network downloaded: %d nodes, %d edges", len(G.nodes), len(G.edges))

    _set_step("ISO — projecting graph and computing edge travel times")
    CT = ctrd.to_crs(epsg=3857)
    G_proj = ox.projection.project_graph(G, to_crs=3857, to_latlong=False)

    meters_per_minute = travel_speed * 1000 / 60
    for _, _, _, data in G_proj.edges(data=True, keys=True):
        data['time'] = data['length'] / meters_per_minute

    lon_lat = np.array([geom.xy for geom in CT['geometry'] if geom is not None])
    ids1    = np.array([idx for geom, idx in zip(CT['geometry'], CT['hex_id']) if geom is not None])
    lon_lat = lon_lat.reshape(-1, 2)

    _set_step("ISO — finding nearest network nodes for %d hex centroids" % len(lon_lat))
    nearest_nodes, distances = ox.distance.nearest_nodes(
        G_proj, lon_lat[:, 0], lon_lat[:, 1], return_dist=True
    )

    center_node1 = [
        (nearest_node, hex_id)
        for nearest_node, hex_id, distance, side_length
        in zip(nearest_nodes, ids1, distances, CT['Side_length'])
        if distance <= side_length
    ]

    center_nodes_gdf = gpd.GeoDataFrame(
        geometry=[Point(G_proj.nodes[pt]['x'], G_proj.nodes[pt]['y']) for pt, _ in center_node1],
        index=[hex_id for _, hex_id in center_node1],
        columns=['geometry'],
        crs=3857
    ).to_crs(4326)

    intersected_nodes  = AOI.sjoin(center_nodes_gdf)
    intersected_hex_ids = set(intersected_nodes['hex_id'])
    center_node1 = [(node, hid) for node, hid in center_node1 if hid in intersected_hex_ids]

    # Build isochrones minute-by-minute 0..15
    logger.info("Building isochrones for %d center nodes across 16 time steps", len(center_node1))
    isochrone_polys = []
    for trip_time in range(16):
        _set_step("ISO — building isochrones (minute %d/15)" % trip_time)
        isochrone_poly = []
        for node, node_id in center_node1:
            subgraph = nx.ego_graph(G_proj, node, radius=trip_time, distance='time')
            node_points  = [Point(data['x'], data['y']) for _, data in subgraph.nodes(data=True)]
            bounding_poly = gpd.GeoSeries(node_points).unary_union.convex_hull
            bounding_gdf  = gpd.GeoDataFrame(geometry=[bounding_poly])
            bounding_gdf['time_in_min'] = trip_time
            bounding_gdf['grid_id']     = node_id
            isochrone_poly.append(bounding_gdf)
        isochrone_polys.append(isochrone_poly)

    gdf = gpd.GeoDataFrame(
        pd.concat(
            [pd.concat(iso) for iso in isochrone_polys],
            ignore_index=True
        )
    )

    _set_step("ISO — buffering degenerate geometries")
    # Buffer degenerate geometries (lines/points) by 1 min walk distance
    buf = meters_per_minute

    lines  = gdf[gdf.geometry.type == 'LineString'].copy()
    lines['geometry'] = lines.buffer(buf)

    points = gdf[gdf.geometry.type == 'Point'].copy()
    points['geometry'] = points.buffer(buf)

    gdf = gdf[~gdf.geometry.type.isin(['LineString', 'Point'])]
    gdf = gpd.GeoDataFrame(pd.concat([gdf, points, lines], ignore_index=True))

    AOI = AOI.to_crs(3857)
    return AOI1, AOI, gdf


# ---------------------------------------------------------------------------
# OSM POI extraction
# ---------------------------------------------------------------------------

def get_osm(AOI):
    _set_step("get_osm — extracting POIs from OpenStreetMap")
    north = float(AOI['geometry'].bounds['maxy'][0])
    south = float(AOI['geometry'].bounds['miny'][0])
    east  = float(AOI['geometry'].bounds['maxx'][0])
    west  = float(AOI['geometry'].bounds['minx'][0])

    # --- Service categories ---
    Neighborhood_services = {
        'Post_offices':          {'amenity': ['post_office']},
        'Financial':             {'amenity': ['bank', 'atm']},
        'Squares':               {'place': 'square'},
        'Comunity_centre':       {'amenity': ['community_centre', 'social_facility', 'social_centre']},
        'Police':                {'amenity': ['fire_station', 'police']},
        'Place_of_worship':      {'amenity': ['place_of_worship']},
        'Water':                 {'amenity': ['drinking_water', 'water_point', 'watering_place']},
        'Bar':                   {'amenity': ['bar']},
        'Cafes':                 {'amenity': ['cafe', 'ice_cream']},
        'Administration_offices':{'amenity': ['townhall']},
        'Personal_services':     {'amenity': ['cafe', 'ice_cream']},
        'Tobacconists_newsagents':{'shop': ['tobacco', 'kioks', 'newsagent']},
    }

    Healthcare = {
        'Hospitals':             {'amenity': ['hospital']},
        'Pharmacies':            {'amenity': ['pharmacy']},
        'Clinics':               {'amenity': ['clinic']},
        'Local Health Services': {'amenity': ['dentist', 'veterinary', 'doctor']},
        'First aid':             {'emergency': True},
    }

    Neighbourhood_shops = {
        'Grocery':               {'shop': ['grocery', 'supermarket', 'convenience', 'greengrocer', 'butcher', 'dairy', 'bakery']},
        'Retail':                {'shop': ['general', 'variety_store'], 'amenity': ['vending_machine']},
        'Bookshops':             {'shop': ['books'], 'amenity': ['Toy_library']},
        'Local markets':         {'amenity': ['marketplace']},
        'Restaurants':           {'amenity': ['restaurant', 'fast_food', 'food_court']},
        'Supermarkets':          {'shop': ['supermarket']},
        'local non-food shops':  {'shop': ['electronics', 'clothes', 'shoes']},
    }

    Education = {
        'Kindergartens':         {'amenity': ['Kindergarten', 'childcare']},
        'Schools':               {'amenity': ['school']},
        'Universities':          {'amenity': ['university', 'college', 'reseach_institute']},
        'Professional schools':  {'amenity': ['music_school', 'language_school', 'first_aid_school',
                                              'training', 'driving_school', 'dancing_school']},
        'Libraries':             {'amenity': ['library', 'public_bookcase']},
    }

    Sports_shops = {
        'Gym':              {'leisure': ['fitness_centre', 'fitness_station'], 'sport': 'gymnastics'},
        'Sport Facilities': {'leisure': ['sports_centre', 'sports_hall'], 'training': 'sport', 'sport': 'swimming'},
    }

    Cultural = {
        'Cinema':  {'amenity': 'cinema'},
        'Theatre': {'amenity': 'theatre'},
        'Museum':  {'amenity': 'arts_centre', 'tourism': 'museum'},
    }

    Open_Leisure = {
        'Parks':           {'leisure': ['park'], 'amenity': 'bbq'},
        'Kids playgrounds':{'leisure': ['playground']},
        'Dog parks':       {'leisure': ['dog_park']},
        'Gardens':         {'leisure': ['garden']},
    }

    Mobility = {
        'PT_osurface_stop': {'railway': ['tram_stop'], 'highway': 'bus_stop'},
        'Bike parking':     {'amenity': ['bicycle_parking', 'bicycle_rental']},
        'Bike_carsharing':  {'amenity': ['car_sharing', 'taxi']},
        'Metro':            {'railway': 'subway_entrance'},
        'Rail stations':    {'railway': ['station', 'halt']},
    }

    categories = [
        ('Neighborhood_services',  Neighborhood_services),
        ('Healthcare',             Healthcare),
        ('Neighbourhood_shops',    Neighbourhood_shops),
        ('Education',              Education),
        ('Sports_shops',           Sports_shops),
        ('Cultural',               Cultural),
        ('Open_Leisure',           Open_Leisure),
        ('Mobility',               Mobility),
    ]

    def get_category_data(north, south, east, west, category_dict, category_name):
        frames = []
        for name, tags in category_dict.items():
            try:
                shp = ox.features.features_from_bbox(north, south, east, west, tags)
                shp['macro_service'] = name
                shp['category']      = category_name
                frames.append(shp)
            except ox._errors.InsufficientResponseError:
                logger.warning('No OSM data for %s, skipping.', name)
        if not frames:
            return None
        combined = pd.concat(frames, ignore_index=True)
        return combined[['geometry', 'macro_service', 'category']]

    OSM_data = gpd.GeoDataFrame()
    for category_name, category_dict in categories:
        _set_step("get_osm — fetching %s" % category_name)
        logger.info('Fetching OSM category: %s', category_name)
        shape = get_category_data(north, south, east, west, category_dict, category_name)
        if shape is not None:
            OSM_data = pd.concat([OSM_data, shape], ignore_index=True)

    _set_step("get_osm — clipping and reprojecting POIs")
    OSM_data = OSM_data.clip(AOI)
    OSM_data = OSM_data.to_crs(3857)
    logger.info("Total OSM POIs after clipping: %d", len(OSM_data))

    # Convert polygons -> centroids; drop lines
    polys  = OSM_data[OSM_data.geometry.type == 'Polygon'].copy()
    polys['geometry'] = polys.centroid

    mpolys = OSM_data[OSM_data.geometry.type == 'MultiPolygon'].copy()
    mpolys['geometry'] = mpolys.centroid

    OSM_data = OSM_data[~OSM_data.geometry.type.isin(['LineString', 'Polygon', 'MultiPolygon'])]
    return gpd.GeoDataFrame(pd.concat([OSM_data, polys, mpolys], ignore_index=True))


# ---------------------------------------------------------------------------
# POI retrieval (OSM / official / combined)
# ---------------------------------------------------------------------------

def get_pois(AOI, Trigger, official_pois_path=None):
    logger.info("get_pois called with Trigger=%d", Trigger)
    if Trigger == 1:
        return get_osm(AOI)
    elif Trigger == 2:
        osm    = get_osm(AOI)
        offic  = gpd.read_file(official_pois_path).to_crs(3857)
        return gpd.GeoDataFrame(pd.concat([osm, offic], ignore_index=True))
    else:  # Trigger == 3
        offic = gpd.read_file(official_pois_path).to_crs(3857)
        return offic


# ---------------------------------------------------------------------------
# Intersection & scoring
# ---------------------------------------------------------------------------

def make_intersection(AOI1, POIS, Trigger, gdf=None):
    _set_step("make_intersection — building diagnostic layer")
    POIS = POIS.copy()
    POIS['geometry1'] = POIS['geometry']

    # --- Diagnostic layer (counts & percentages per hex) ---
    intersected_data = gpd.sjoin(AOI1, POIS, how='left', predicate='intersects')
    grouped_data = intersected_data.groupby(['hex_id', 'category']).size().reset_index(name='count')
    total_points = grouped_data.groupby('hex_id')['count'].sum().reset_index(name='total_count')
    grouped_data = grouped_data.merge(total_points, on='hex_id')
    grouped_data['percentage'] = grouped_data['count'] / grouped_data['total_count'] * 100

    pivoted_data = grouped_data.pivot_table(
        index='hex_id', columns='category', values=['count', 'percentage'], fill_value=0
    )
    pivoted_data.columns = [f'{col[1]}_{col[0]}' for col in pivoted_data.columns]

    diagnostic = pd.DataFrame(pivoted_data)
    diagnostic_on_grid = pd.merge(AOI1, diagnostic, left_on='hex_id', right_on='hex_id')
    diagnostic_on_grid = diagnostic_on_grid.drop(
        [c for c in ['centroid', 'hex_id', 'Side_length'] if c in diagnostic_on_grid.columns],
        axis='columns'
    )
    diagnostic_on_grid = diagnostic_on_grid.to_crs(epsg=3857)
    diagnostic_on_grid = gpd.GeoDataFrame(diagnostic_on_grid, geometry=diagnostic_on_grid['geometry'])

    if Trigger == 2:
        return diagnostic_on_grid

    # --- 15-min City Score ---
    _set_step("make_intersection — computing 15-min City Score (spatial join)")
    joint_data = gdf.sjoin(POIS)
    joint_data = joint_data.sort_values(by='time_in_min')
    joint_data = joint_data.groupby(['grid_id', 'category']).first().reset_index()

    alpha = 0.08
    joint_data['weight'] = 1 / (joint_data['time_in_min'] ** alpha)
    joint_data.loc[joint_data['time_in_min'] == 0.0, 'weight'] = 1

    weighted_data = joint_data.pivot(index='grid_id', columns='category', values='weight').fillna(0)
    weighted_data = weighted_data.reset_index()
    weighted_data.columns.name = None
    weighted_data = weighted_data.rename(columns=lambda x: x if x == 'grid_id' else f'{x}_weighted')

    category_list = [
        'Neighborhood_services', 'Healthcare', 'Neighbourhood_shops', 'Education',
        'Sports_shops', 'Cultural', 'Open_Leisure', 'Mobility',
    ]

    for cat in category_list:
        wcol = f'{cat}_weighted'
        pcol = f'{cat}_presence'
        if wcol not in weighted_data.columns:
            weighted_data[wcol] = 0
        weighted_data[pcol] = (weighted_data[wcol] > 0).astype(int)

    weighted_cols  = [f'{c}_weighted'  for c in category_list]
    presence_cols  = [f'{c}_presence'  for c in category_list]

    _set_step("make_intersection — aggregating weighted scores")
    weighted_data['initial_cityscore'] = weighted_data[weighted_cols].sum(axis=1)
    weighted_data['Coexistence']       = weighted_data[presence_cols].sum(axis=1)
    weighted_data['cityscore']         = (weighted_data['initial_cityscore'] / 8) * 100

    Cityscore_on_grid = pd.merge(AOI1, weighted_data, left_on='hex_id', right_on='grid_id')
    Cityscore_on_grid = Cityscore_on_grid.drop(
        [c for c in ['centroid', 'grid_id'] if c in Cityscore_on_grid.columns],
        axis='columns'
    )
    Cityscore_on_grid = Cityscore_on_grid.to_crs(epsg=3857)
    Cityscore_on_grid = gpd.GeoDataFrame(Cityscore_on_grid, geometry=Cityscore_on_grid['geometry'])

    return Cityscore_on_grid, diagnostic_on_grid


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def _checkpoint_path(name):
    """Return the path for a named checkpoint file."""
    return os.path.join(OUTPUT_DIR, f'.checkpoint_{name}.pkl')


def _save_checkpoint(name, data):
    """Persist intermediate results to disk."""
    path = _checkpoint_path(name)
    with open(path, 'wb') as f:
        pickle.dump(data, f, protocol=pickle.HIGHEST_PROTOCOL)
    logger.info("Checkpoint saved: %s", path)


def _load_checkpoint(name):
    """Load a checkpoint if it exists, otherwise return None."""
    path = _checkpoint_path(name)
    if os.path.exists(path):
        logger.info("Resuming from checkpoint: %s", path)
        with open(path, 'rb') as f:
            return pickle.load(f)
    return None


def _clear_checkpoints():
    """Remove all checkpoint files after successful completion."""
    import glob as _glob
    pattern = os.path.join(OUTPUT_DIR, '.checkpoint_*.pkl')
    for path in _glob.glob(pattern):
        os.remove(path)
        logger.info("Removed checkpoint: %s", path)


def main():
    start_time = time.time()
    _start_heartbeat()
    logger.info("Starting 15-Minute City Score computation (MODE=%d, H3_LEVEL=%d, WALK_SPEED=%s)",
                MODE, H3_LEVEL, WALK_SPEED)

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    cityscore_path  = os.path.join(OUTPUT_DIR, 'cityscore.geojson')
    diagnostic_path = os.path.join(OUTPUT_DIR, 'diagnostic.geojson')

    if MODE in (0, 1, 2):
        # Step 1: Isochrones
        cached = _load_checkpoint('iso')
        if cached is not None:
            boundaries, grid, isochrones = cached
        else:
            _set_step("main — generating isochrones")
            boundaries, grid, isochrones = ISO(INPUT_FILE, H3_LEVEL, WALK_SPEED, Trigger=1)
            _save_checkpoint('iso', (boundaries, grid, isochrones))

        # Step 2: POIs
        cached = _load_checkpoint('pois')
        if cached is not None:
            pois = cached
        else:
            _set_step("main — fetching POIs")
            poi_trigger = MODE + 1 if MODE < 2 else 3
            pois = get_pois(boundaries, Trigger=poi_trigger, official_pois_path=OFFICIAL_POIS)
            _save_checkpoint('pois', pois)

        # Step 3: Scoring
        cached = _load_checkpoint('scores')
        if cached is not None:
            cityscore, diagnostic = cached
        else:
            _set_step("main — computing city score")
            cityscore, diagnostic = make_intersection(grid, pois, Trigger=1, gdf=isochrones)
            _save_checkpoint('scores', (cityscore, diagnostic))

        _set_step("main — saving results")
        cityscore.to_crs(4326).to_file(cityscore_path, driver='GeoJSON')
        diagnostic.to_crs(4326).to_file(diagnostic_path, driver='GeoJSON')
        logger.info('City Score saved to:  %s', cityscore_path)
        logger.info('Diagnostic saved to:  %s', diagnostic_path)

    elif MODE == 3:
        # Step 1: Hex grid
        cached = _load_checkpoint('iso_diag')
        if cached is not None:
            boundaries, grid = cached
        else:
            _set_step("main — generating hex grid (diagnostic mode)")
            boundaries, grid = ISO(INPUT_FILE, H3_LEVEL, WALK_SPEED, Trigger=2)
            _save_checkpoint('iso_diag', (boundaries, grid))

        # Step 2: POIs
        cached = _load_checkpoint('pois_diag')
        if cached is not None:
            pois = cached
        else:
            _set_step("main — fetching OSM POIs")
            pois = get_pois(boundaries, Trigger=1)
            _save_checkpoint('pois_diag', pois)

        # Step 3: Diagnostic
        cached = _load_checkpoint('diag')
        if cached is not None:
            diagnostic = cached
        else:
            _set_step("main — computing diagnostic")
            diagnostic = make_intersection(grid, pois, Trigger=2, gdf=None)
            _save_checkpoint('diag', diagnostic)

        _set_step("main — saving diagnostic results")
        diagnostic.to_crs(4326).to_file(diagnostic_path, driver='GeoJSON')
        logger.info('Diagnostic saved to:  %s', diagnostic_path)

    else:
        _stop_heartbeat()
        raise ValueError(f'Unknown MODE: {MODE}. Must be 0, 1, 2, or 3.')

    # _clear_checkpoints()
    _stop_heartbeat()
    elapsed = time.time() - start_time
    logger.info("Completed in %.1f minutes (%.0f seconds)", elapsed / 60, elapsed)


if __name__ == '__main__':
    main()
