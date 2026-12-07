"""2010 census boundaries from TIGER/Line 2019, and nearest California counties.

Ported from R/geo.R and scripts/00_geography/prepare_sfba_blocks.R. The county
centroids and the list of Bay Area tracts ship with the package, so preparing the
health rates needs no boundary files. tests/test_geography.py rebuilds both.
"""

from __future__ import annotations

import logging
import shutil
import urllib.request
from functools import cache
from importlib.resources import files
from pathlib import Path

import numpy as np
import pandas as pd
import shapely

from sphere.hia import load_method

logger = logging.getLogger(__name__)

TIGER = "https://www2.census.gov/geo/tiger/TIGER2019"
BOUNDARIES = Path(
    "data/raw/census_boundaries/tiger_line_shapefiles/2019/tl_2019_06_sfbablock10.gpkg"
)
LAYERS = {
    "county": "counties",
    "tract": "tracts",
    "block_group": "block_groups",
    "block": "blocks",
}
ALBERS = 3310  # California Albers, meters


@cache
def county_centroids() -> pd.DataFrame:
    """geoid, name, x_m and y_m of the 58 California counties."""
    return pd.read_csv(
        files("sphere") / "ca_county_centroids.csv", dtype={"geoid": str}
    )


@cache
def bay_area_tracts() -> pd.Series:
    """Whether each 2010 Bay Area tract has land blocks, indexed by geoid."""
    table = pd.read_csv(files("sphere") / "sfba_tracts.csv", dtype={"geoid": str})
    return table.set_index("geoid").has_land


@cache
def county_neighbors() -> pd.DataFrame:
    """Every ordered pair of different counties, nearest first."""
    table = county_centroids()
    xy = table[["x_m", "y_m"]].to_numpy()
    distance = np.hypot(*(xy[:, None] - xy).transpose(2, 0, 1)) / 1000
    pairs = pd.DataFrame(distance, table.geoid, table.geoid.rename("nb_geoid")).stack()
    pairs = pairs.rename("dist_km").reset_index()
    return pairs[pairs.geoid != pairs.nb_geoid].sort_values(["geoid", "dist_km"])


def download(url: str, path: Path) -> Path:
    if not path.exists():
        logger.info("Downloading %s", url)
        path.parent.mkdir(parents=True, exist_ok=True)
        partial = path.with_name(path.name + ".part")
        with (
            urllib.request.urlopen(url, timeout=120) as response,
            partial.open("wb") as stream,
        ):
            shutil.copyfileobj(response, stream)
        partial.replace(path)
    return path


def read_tiger(folder: Path, kind: str, name: str):
    import geopandas as gpd

    table = gpd.read_file(
        download(f"{TIGER}/{kind}/{name}.zip", folder / f"{name}.zip")
    )
    return table.rename(columns=lambda column: column.removesuffix("10"))


def dissolve_counties(tracts):
    """County polygons in California Albers. Tracts nest exactly in counties."""
    return tracts.to_crs(ALBERS).dissolve(tracts.GEOID.str[:5].rename("county"))


def _erase_water(counties, folder: Path):
    """Land outline: counties minus the largest water areas, narrow channels filled.

    Like tigris::erase_water() with its default threshold, followed by the app's
    100 m closing, so creeks don't leave gaps between neighboring areas.
    """
    water = pd.concat(
        read_tiger(folder, "AREAWATER", f"tl_2019_{county}_areawater").to_crs(ALBERS)
        for county in counties.GEOID
    )
    rank = (water.AWATER.rank(method="min") - 1) / (len(water) - 1)
    water = shapely.union_all(water.geometry[rank >= 0.75].make_valid())
    land = shapely.difference(
        shapely.union_all(counties.to_crs(ALBERS).geometry), water
    )
    return land.buffer(100).buffer(-100)


def _clip(table, land):
    """Clip to the land outline, keeping polygons only."""
    table = table[~table.water_only].to_crs(ALBERS)
    table["geometry"] = table.geometry.make_valid()
    pieces = shapely.get_parts(land)
    tree = shapely.STRtree(pieces)
    shapely.prepare(pieces)
    inside = np.zeros(len(table), bool)
    inside[tree.query(table.geometry.to_numpy(), predicate="within")[0]] = True
    edge = table.geometry[~inside].to_numpy()
    clipped = []
    for shape in edge:
        near = pieces[tree.query(shape, predicate="intersects")]
        parts = shapely.get_parts(
            shapely.intersection(
                shape, shapely.clip_by_rect(near, *shape.buffer(1).bounds)
            )
        )
        polygons = [
            p
            for p in shapely.get_parts(parts)
            if p.geom_type == "Polygon" and p.area > 0
        ]
        clipped.append(shapely.union_all(polygons))
    table.loc[~inside, "geometry"] = shapely.make_valid(clipped, method="structure")
    return table[~table.is_empty]


def build_boundaries(path: Path = BOUNDARIES, *, map_layers: bool = True) -> None:
    """Download TIGER/Line once and write exact layers, plus ``*_map`` layers without water."""
    folder = Path(path).parent
    layers = {}
    for layer, kind, name in (
        ("blocks", "TABBLOCK", "tabblock10"),
        ("block_groups", "BG", "bg"),
        ("tracts", "TRACT", "tract"),
    ):
        table = read_tiger(folder, kind, f"tl_2019_06_{name}")
        table = table[table.GEOID.str[:5].isin(load_method()["counties"])]
        table = table[["GEOID", "ALAND", "AWATER", "geometry"]].reset_index(drop=True)
        layers[layer] = table
    tracts = layers["tracts"]
    counties = dissolve_counties(tracts)[["geometry"]]
    sums = tracts[["ALAND", "AWATER"]].groupby(tracts.GEOID.str[:5]).sum()
    layers["counties"] = (
        counties.join(sums).rename_axis("GEOID").reset_index().to_crs(tracts.crs)
    )
    for layer, length in (("block_groups", 12), ("tracts", 11)):
        missing = set(layers["blocks"].GEOID.str[:length]) - set(layers[layer].GEOID)
        if missing:
            raise ValueError(
                f"{len(missing)} {layer} of the blocks are not in the {layer} file"
            )
    for layer, table in layers.items():
        if table.GEOID.duplicated().any():
            raise ValueError(f"Duplicate GEOIDs in {layer}")
        table["county_fips"] = table.GEOID.str[:5]
        table["water_only"] = table.ALAND.eq(0)
        table.to_file(path, layer=layer)
        logger.info("%s: %s areas", layer, f"{len(table):,}")
    if map_layers:
        land = _erase_water(layers["counties"], folder)
        for layer, table in layers.items():
            _clip(table, land).to_crs(4326).to_file(path, layer=f"{layer}_map")
    logger.info("Wrote %s", path)


def read_boundaries(level: str, path: Path = BOUNDARIES, *, map_layer: bool = False):
    import geopandas as gpd

    if not Path(path).exists():
        raise FileNotFoundError(f"{path} not found. Run 'sphere boundaries' once.")
    return gpd.read_file(path, layer=LAYERS[level] + ("_map" if map_layer else ""))
