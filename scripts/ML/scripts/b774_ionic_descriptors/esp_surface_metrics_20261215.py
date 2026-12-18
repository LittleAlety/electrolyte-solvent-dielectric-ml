"""Strict cube checks and area-weighted ESP moments on a density isosurface.

Diagnostic implementation only, pending independent review. Six tetrahedra
share the (0,0,0)-(1,1,1) body diagonal in every grid cell. Density and potential
are linear within each tetrahedron. Surface moments are integrated exactly on
each planar triangle; no vertex-count weighting is used.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np

BOHR_ANGSTROM = 0.529177210903
TETRAHEDRA = ((0, 1, 3, 7), (0, 3, 2, 7), (0, 2, 6, 7),
              (0, 6, 4, 7), (0, 4, 5, 7), (0, 5, 1, 7))
OFFSETS = np.array([(i, j, k) for k in range(2) for j in range(2) for i in range(2)])


def load_cube(path):
    """Read a scalar positive-count (bohr-coordinate) Gaussian cube."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii") as stream:
        comments = [stream.readline().rstrip(), stream.readline().rstrip()]
        first = stream.readline().split()
        if len(first) not in (4, 5) or (len(first) == 5 and int(first[4]) != 1):
            raise ValueError("Only scalar cubes are supported")
        natoms = int(first[0])
        if natoms <= 0:
            raise ValueError("Positive atom count required; orbital cubes unsupported")
        origin = np.array([float(x) for x in first[1:4]])
        counts, axes = [], []
        for _ in range(3):
            row = stream.readline().split()
            if len(row) != 4:
                raise ValueError("Invalid cube axis")
            count = int(row[0])
            if count < 2:
                raise ValueError("Positive voxel counts >=2 required; angstrom-count convention unsupported")
            counts.append(count)
            axes.append([float(x) for x in row[1:]])
        atoms = np.array([[float(x) for x in stream.readline().split()] for _ in range(natoms)])
        if atoms.shape != (natoms, 5) or not np.isfinite(atoms).all():
            raise ValueError("Invalid cube atoms")
        text = stream.read().replace("D", "E").replace("d", "e")
    # Token validation prevents np.fromstring from silently accepting trailing junk.
    tokens = text.split()
    try:
        values = np.array([float(x) for x in tokens], dtype=float)
    except ValueError as exc:
        raise ValueError("Invalid cube scalar token") from exc
    axes = np.array(axes)
    if not np.isfinite(origin).all() or not np.isfinite(axes).all() or abs(np.linalg.det(axes)) < 1e-15:
        raise ValueError("Invalid or singular cube frame")
    if len(values) != np.prod(counts) or not np.isfinite(values).all():
        raise ValueError("Cube scalar count or finiteness mismatch")
    if not np.all(atoms[:, 0] == np.floor(atoms[:, 0])) or np.any(atoms[:, 0] < 1):
        raise ValueError("Invalid atomic numbers")
    return {"comments": comments, "origin": origin, "axes": axes, "atoms": atoms,
            "values": values.reshape(counts), "coordinate_unit": "bohr"}


def check_matching_frames(density, potential):
    if density["values"].shape != potential["values"].shape:
        raise ValueError("Density and ESP grid dimensions differ")
    for key in ("origin", "axes", "atoms"):
        if density[key].shape != potential[key].shape or not np.allclose(density[key], potential[key], rtol=0, atol=1e-10):
            raise ValueError(f"Density and ESP {key} differ")


def check_native_geometry(cube, xyz_path, tolerance_angstrom=1e-5):
    from rdkit.Chem import GetPeriodicTable

    rows = Path(xyz_path).read_text(encoding="utf-8").splitlines()
    n = int(rows[0])
    records = [line.split() for line in rows[2:] if line.strip()]
    if len(records) != n or len(cube["atoms"]) != n:
        raise ValueError("Native XYZ atom count mismatch")
    table = GetPeriodicTable()
    numbers = [table.GetAtomicNumber(row[0]) for row in records]
    coordinates = np.array([[float(x) for x in row[1:4]] for row in records])
    if not np.isfinite(coordinates).all() or numbers != list(cube["atoms"][:, 0]):
        raise ValueError("Native XYZ atom identity mismatch")
    delta = float(np.max(np.abs(coordinates - cube["atoms"][:, 2:5]*BOHR_ANGSTROM)))
    if delta > tolerance_angstrom:
        raise ValueError(f"Cube nuclei differ from reviewed native geometry by {delta} angstrom")
    return delta


def surface_moments(density, potential, axes, isovalue=0.001, require_closed=True):
    """Integrate a linear ESP on a marching-tetrahedra density isosurface."""
    rho, v, axes = np.asarray(density), np.asarray(potential), np.asarray(axes)
    if rho.ndim != 3 or rho.shape != v.shape or min(rho.shape) < 2:
        raise ValueError("Matching scalar 3D grids required")
    if axes.shape != (3, 3) or not np.isfinite(axes).all() or abs(np.linalg.det(axes)) < 1e-15:
        raise ValueError("Nonsingular grid axes required")
    if not np.isfinite(rho).all() or not np.isfinite(v).all() or not np.isfinite(isovalue):
        raise ValueError("Finite fields and isovalue required")
    if not float(np.min(rho)) < isovalue < float(np.max(rho)):
        raise ValueError("Isovalue not bracketed")
    boundary = np.concatenate([rho[0].ravel(), rho[-1].ravel(), rho[:, 0].ravel(),
                               rho[:, -1].ravel(), rho[:, :, 0].ravel(), rho[:, :, -1].ravel()])
    if require_closed and np.any(boundary >= isovalue):
        raise ValueError("Density isosurface intersects grid boundary")
    shape = tuple(n-1 for n in rho.shape)
    base = np.stack(np.meshgrid(*(np.arange(n) for n in shape), indexing="ij"), axis=-1).reshape(-1, 3)
    density_vertices, potential_vertices = [], []
    for offset in OFFSETS:
        slices = tuple(slice(int(j), int(j)+n) for j, n in zip(offset, shape))
        density_vertices.append(rho[slices].ravel())
        potential_vertices.append(v[slices].ravel())
    density_vertices, potential_vertices = np.array(density_vertices), np.array(potential_vertices)
    area = moment1 = moment2 = 0.0
    minimum, maximum, triangles = float("inf"), -float("inf"), 0

    def integrate(points, potentials):
        nonlocal area, moment1, moment2, minimum, maximum, triangles
        coordinates = np.array(points).transpose(1, 0, 2) @ axes
        vals = np.array(potentials).T
        areas = 0.5*np.linalg.norm(np.cross(coordinates[:, 1]-coordinates[:, 0],
                                          coordinates[:, 2]-coordinates[:, 0]), axis=1)
        keep = areas > 0
        areas, vals = areas[keep], vals[keep]
        if len(areas) == 0:
            return
        area += float(np.sum(areas))
        moment1 += float(np.sum(areas*np.mean(vals, axis=1)))
        second = (np.sum(vals*vals, axis=1) + vals[:, 0]*vals[:, 1] + vals[:, 0]*vals[:, 2] + vals[:, 1]*vals[:, 2])/6
        moment2 += float(np.sum(areas*second))
        minimum, maximum = min(minimum, float(np.min(vals))), max(maximum, float(np.max(vals)))
        triangles += len(areas)

    for tetra in TETRAHEDRA:
        rv = density_vertices[list(tetra)]
        vv = potential_vertices[list(tetra)]
        codes = np.sum((rv >= isovalue)*np.array([1, 2, 4, 8])[:, None], axis=0)
        for code in range(1, 15):
            selected = codes == code
            if not np.any(selected):
                continue
            ins = [i for i in range(4) if code & (1 << i)]
            outs = [i for i in range(4) if not code & (1 << i)]

            def edge(i, j, rv=rv, vv=vv, selected=selected, tetra=tetra):
                t = (isovalue-rv[i, selected])/(rv[j, selected]-rv[i, selected])
                start, end = OFFSETS[tetra[i]], OFFSETS[tetra[j]]
                position = base[selected] + start + t[:, None]*(end-start)
                value = vv[i, selected] + t*(vv[j, selected]-vv[i, selected])
                return position, value

            if len(ins) in (1, 3):
                singleton, other = (ins[0], outs) if len(ins) == 1 else (outs[0], ins)
                edges = [edge(singleton, j) for j in other]
                integrate([e[0] for e in edges], [e[1] for e in edges])
            else:
                edges = [edge(ins[0], outs[0]), edge(ins[0], outs[1]),
                         edge(ins[1], outs[1]), edge(ins[1], outs[0])]
                for indices in ((0, 1, 2), (0, 2, 3)):
                    integrate([edges[i][0] for i in indices], [edges[i][1] for i in indices])
    if not area > 0:
        raise ValueError("Empty density isosurface")
    mean, second = moment1/area, moment2/area
    variance = second-mean*mean
    if variance < -1e-10*max(1, abs(second)):
        raise ValueError("Invalid integrated variance")
    return {"surface_area_bohr2": area, "surface_area_weighted_mean_V_au": mean,
            "surface_area_weighted_std_V_au": float(np.sqrt(max(0, variance))),
            "V_min_au": minimum, "V_max_au": maximum, "triangles": triangles,
            "isosurface_density_e_per_bohr3": isovalue,
            "method": "piecewise-linear six-tetrahedra; exact triangle moments",
            "status": "DIAGNOSTIC_PENDING_INDEPENDENT_REVIEW"}
