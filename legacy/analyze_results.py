"""Parse Elmer VTU output and compute summary metrics for report."""
from __future__ import annotations

import json
import math
import re
import xml.etree.ElementTree as ET
from collections import defaultdict

MESH_ELEMENTS = "roters1b/mesh.elements"
MESH_NODES = "roters1b/mesh.nodes"
VTU_FILE = "results/roters1b_t0001.vtu"
OUT_JSON = "results_summary.json"

BODY_NAMES = {
    1: "air",
    2: "plunger",
    3: "coil",
    4: "yoke",
}


def parse_float_list(text: str) -> list[float]:
    return [float(x) for x in text.split()]


def parse_int_list(text: str) -> list[int]:
    return [int(x) for x in text.split()]


def parse_mesh_nodes(path: str):
    nodes = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            nid = int(parts[0])
            x = float(parts[2])
            y = float(parts[3])
            z = float(parts[4])
            nodes[nid] = (x, y, z)
    return nodes


def parse_mesh_elements(path: str):
    elems = []
    node_bodies = defaultdict(lambda: defaultdict(int))
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            eid = int(parts[0])
            body = int(parts[1])
            etype = int(parts[2])
            conn = [int(x) for x in parts[3:]]
            elems.append((eid, body, etype, conn))
            for n in conn:
                node_bodies[n][body] += 1

    node_major_body = {}
    for nid, counts in node_bodies.items():
        node_major_body[nid] = max(counts.items(), key=lambda kv: kv[1])[0]

    return elems, node_major_body


def parse_vtu(path: str):
    root = ET.parse(path).getroot()

    # Find DataArray by name.
    arrays = {}
    for da in root.iter("DataArray"):
        name = da.attrib.get("Name", "")
        text = (da.text or "").strip()
        if name:
            arrays[name.lower()] = text
        else:
            # unnamed arrays include points/connectivity/offsets/types
            # classify by component count and likely content
            ncomp = da.attrib.get("NumberOfComponents", "")
            if ncomp == "3" and "points" not in arrays:
                arrays["points"] = text
            elif "connectivity" in da.attrib.get("Name", "").lower():
                arrays["connectivity"] = text

    # Connectivity is named in this VTU.
    if "connectivity" not in arrays:
        for da in root.iter("DataArray"):
            if da.attrib.get("Name", "").lower() == "connectivity":
                arrays["connectivity"] = (da.text or "").strip()

    points = parse_float_list(arrays["points"])
    potential = parse_float_list(arrays.get("potential", ""))
    b = parse_float_list(arrays.get("b", ""))
    connectivity = parse_int_list(arrays.get("connectivity", ""))

    npts = len(points) // 3
    bvec = [(b[3 * i], b[3 * i + 1], b[3 * i + 2]) for i in range(npts)]
    bmag = [math.sqrt(vx * vx + vy * vy + vz * vz) for (vx, vy, vz) in bvec]

    return {
        "npts": npts,
        "potential": potential,
        "bvec": bvec,
        "bmag": bmag,
        "connectivity": connectivity,
    }


def main() -> None:
    nodes = parse_mesh_nodes(MESH_NODES)
    elems, node_major_body = parse_mesh_elements(MESH_ELEMENTS)
    vtu = parse_vtu(VTU_FILE)

    npts = vtu["npts"]
    potential = vtu["potential"]
    bmag = vtu["bmag"]
    bvec = vtu["bvec"]

    if len(potential) != npts or len(bmag) != npts:
        raise RuntimeError("Unexpected VTU array sizes")

    # Node-based stats by major body ownership.
    body_stats = {}
    for bid, bname in BODY_NAMES.items():
        idx = [nid for nid, b in node_major_body.items() if b == bid and nid <= npts]
        if not idx:
            continue
        vals = [bmag[nid - 1] for nid in idx]
        body_stats[bname] = {
            "nodes": len(idx),
            "B_min_T": min(vals),
            "B_mean_T": sum(vals) / len(vals),
            "B_max_T": max(vals),
        }

    # Global extrema
    bmax = max(bmag)
    imax = bmag.index(bmax) + 1
    pmax = max(potential)
    pmin = min(potential)

    # Locate point with max B using mesh nodes for coordinates.
    r, z, _ = nodes.get(imax, (None, None, None))
    bx, by, bz = bvec[imax - 1]

    summary = {
        "mesh": {
            "nodes": len(nodes),
            "elements": len(elems),
        },
        "global": {
            "B_max_T": bmax,
            "B_max_node": imax,
            "B_max_r_m": r,
            "B_max_z_m": z,
            "B_max_components_T": [bx, by, bz],
            "Potential_min": pmin,
            "Potential_max": pmax,
        },
        "by_body": body_stats,
        "model_assumptions": {
            "steel_model": "linear_relative_permeability_1000",
            "coil_current_density_A_per_m2": 3265149.0476190476,
        },
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
