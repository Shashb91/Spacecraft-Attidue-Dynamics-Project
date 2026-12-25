"""Coastlines of the Earth (Natural Earth data, from the npm package world-atlas)."""

import json
from pathlib import Path

import numpy as np


def rings():
    """One array of [longitude, latitude] in degrees per closed coastline."""
    topo = json.loads((Path(__file__).resolve().parent / "land-110m.json").read_text())
    scale, shift = np.array(topo["transform"]["scale"]), np.array(topo["transform"]["translate"])
    arcs = [np.cumsum(np.array(arc), axis=0) * scale + shift for arc in topo["arcs"]]
    out = []
    for shape in topo["objects"]["land"]["geometries"]:
        polygons = shape["arcs"] if shape["type"] == "MultiPolygon" else [shape["arcs"]]
        for ring in (ring for polygon in polygons for ring in polygon):
            out.append(np.vstack([arcs[i] if i >= 0 else arcs[~i][::-1] for i in ring]))
    return out
