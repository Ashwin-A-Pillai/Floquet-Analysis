"""Geometry and periodic interpolation for already exported full-BZ samples.

The interpolation is an aid to drawing the sampled data. It does not create a
new momentum grid for a BSE or restore momentum dependence from an integral.
Only complete, regular periodic meshes are accepted. No crystal symmetry is
applied to a complex quantity here.
"""
from __future__ import annotations

import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import ConvexHull, Voronoi


class GeometryError(ValueError):
    pass


def _finite(a, name):
    a = np.asarray(a, dtype=float)
    if not np.all(np.isfinite(a)):
        raise GeometryError(f"{name} contains a nonfinite value")
    return a


def _geometry_rows(source, table=None):
    """Read a literal CSV, or a named table from a compact plotting dataset."""
    if table is not None:
        from data_store import load_table
        rows = load_table(source, table)
        if not rows:
            raise FileNotFoundError(f"Missing geometry table {table!r} in {source}")
        return rows
    with Path(source).open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if any(None in r or any(v is None for v in r.values()) for r in rows):
        raise GeometryError(f"Malformed geometry CSV: {source}")
    return rows


def read_lattice(path, table=None):
    """Rows b1,b2,b3, in inverse Angstrom including 2*pi.

    ``table`` names a stored table when ``path`` is a Data directory or an NPZ.
    Omitting it retains the explicit-CSV interface used by external callers.
    """
    rows = _geometry_rows(path, table)
    if not rows or not all({"vector", "x", "y", "z", "unit"} <= set(r) for r in rows):
        raise GeometryError("Lattice table requires vector,x,y,z,unit")
    if len(rows) != 3 or {r["vector"] for r in rows} != {"b1", "b2", "b3"}:
        raise GeometryError("Lattice CSV must contain exactly b1,b2,b3")
    allowed = {"1/angstrom", "angstrom^-1", "A^-1", "1/Angstrom", "Å^-1"}
    if any(r["unit"] not in allowed for r in rows):
        raise GeometryError("Lattice vectors must be Cartesian inverse Angstrom, including 2*pi")
    by = {r["vector"]: r for r in rows}
    b = _finite([[by[f"b{i}"][j] for j in ("x", "y", "z")] for i in (1, 2, 3)], "reciprocal lattice")
    if abs(np.linalg.det(b)) <= 1.e-12 * np.prod(np.linalg.norm(b, axis=1)):
        raise GeometryError("Reciprocal lattice is singular or nearly singular")
    return b


def read_path(path, table=None):
    """Read path vertices from a CSV or named compact-data table."""
    rows = _geometry_rows(path, table)
    if not rows or not all({"Label", "k1", "k2", "k3"} <= set(r) for r in rows):
        raise GeometryError("High-symmetry path table requires Label,k1,k2,k3")
    if len(rows) < 2:
        raise GeometryError("The high-symmetry path needs at least two vertices")
    labels = [r["Label"].strip() for r in rows]
    labels = ["Γ" if v in ("G", "Gamma", "GAMMA", "gamma", r"\Gamma", "Γ") else v for v in labels]
    if any(not label for label in labels):
        raise GeometryError("Every high-symmetry vertex needs a label")
    vertices = _finite([[r[k] for k in ("k1", "k2", "k3")] for r in rows], "path vertices")
    return labels, vertices


def sample_path(labels, vertices, reciprocal, points_per_segment=60):
    """Cumulative Cartesian distance, with one copy of each joining vertex."""
    b = _finite(reciprocal, "reciprocal lattice")
    vertices = _finite(vertices, "path vertices")
    if vertices.shape != (len(labels), 3) or len(labels) < 2 or points_per_segment < 2:
        raise GeometryError("Invalid path dimensions or points-per-segment")
    coordinates, distances, names = [], [], []
    ticks = [0.]
    offset = 0.
    for i, (first, last) in enumerate(zip(vertices[:-1], vertices[1:])):
        length = float(np.linalg.norm((last - first) @ b))
        if length <= 1.e-12:
            raise GeometryError("Consecutive path vertices must be distinct")
        alpha = np.arange(points_per_segment) / points_per_segment
        coordinates.extend(first + alpha[:, None] * (last - first))
        distances.extend(offset + alpha * length)
        names.extend([labels[i]] + [""] * (points_per_segment - 1))
        offset += length
        ticks.append(offset)
    coordinates.append(vertices[-1])
    distances.append(offset)
    names.append(labels[-1])
    return np.asarray(coordinates), np.asarray(distances), np.asarray(ticks), names


def _periodic_axis(values, tolerance):
    # A saved regular grid can have tiny floating errors around 0 or 1.
    v = np.mod(values, 1.)
    v[np.minimum(v, 1.-v) <= tolerance] = 0.
    sorted_v = np.sort(v)
    groups = [[float(sorted_v[0])]]
    for value in sorted_v[1:]:
        if value - np.mean(groups[-1]) <= tolerance:
            groups[-1].append(float(value))
        else:
            groups.append([float(value)])
    centers = np.array([np.mean(g) for g in groups])
    size = len(centers)
    if size > 1:
        gaps = np.diff(np.r_[centers, centers[0] + 1.])
        if np.max(abs(gaps - 1./size)) > tolerance * 4:
            raise GeometryError("Samples are not a regular full periodic mesh; an IBZ/path cannot be filled by interpolation")
    origin = float(centers[0])
    index = np.rint((v-origin)*size).astype(int) % size
    residual = np.mod(v - origin - index/size + .5, 1.) - .5
    if np.max(abs(residual)) > tolerance * 4:
        raise GeometryError("Reduced coordinates do not fit the inferred periodic mesh")
    return size, origin, index


class PeriodicMesh:
    """A validated tensor-product full-BZ mesh, including shifted meshes."""

    def __init__(self, k_red, dimension, tolerance=2.e-6):
        self.k_red = _finite(k_red, "reduced momentum coordinates")
        if self.k_red.ndim != 2 or self.k_red.shape[1] != 3 or not len(self.k_red):
            raise GeometryError("Expected a nonempty (k,3) reduced-coordinate table")
        if dimension not in (2, 3):
            raise GeometryError("Physical dimension must be 2 or 3")
        self.dimension = dimension
        self.tolerance = tolerance
        descriptions = [_periodic_axis(self.k_red[:, i], tolerance) for i in range(3)]
        self.shape = np.array([v[0] for v in descriptions], int)
        self.origin = np.array([v[1] for v in descriptions])
        self.indices = np.stack([v[2] for v in descriptions], axis=1)
        self.axes = np.flatnonzero(self.shape > 1)
        if len(self.axes) != dimension:
            raise GeometryError(f"--dimension {dimension} requires {dimension} sampled periodic directions; found {len(self.axes)}. A single 2D slice cannot interpolate a 3D path")
        if int(np.prod(self.shape)) != len(self.k_red):
            raise GeometryError("The exported points do not fill the full periodic grid; do not interpolate an IBZ as a BZ")
        if len(np.unique(self.indices, axis=0)) != len(self.k_red):
            raise GeometryError("Duplicate periodic k points; keep exactly one representative per full-grid point")

    def interpolate(self, values, query_red):
        values = np.asarray(values)
        if values.shape[0] != len(self.k_red) or not np.all(np.isfinite(values)):
            raise GeometryError("Interpolation values must be finite with one row per k point")
        query = _finite(query_red, "interpolation query")
        if query.ndim != 2 or query.shape[1] != 3:
            raise GeometryError("Expected reduced query coordinates (point,3)")
        for axis in set(range(3)) - set(self.axes):
            delta = np.mod(query[:, axis] - self.origin[axis] + .5, 1.) - .5
            if np.max(abs(delta)) > self.tolerance * 4:
                raise GeometryError("The requested path leaves the sampled 2D reciprocal plane")
        cube = np.empty(tuple(self.shape) + values.shape[1:], dtype=values.dtype)
        cube[tuple(self.indices.T)] = values
        for axis in sorted(set(range(3)) - set(self.axes), reverse=True):
            cube = np.take(cube, 0, axis=axis)
        pad = [(0, 1)] * self.dimension + [(0, 0)] * (values.ndim - 1)
        periodic = np.pad(cube, pad, mode="wrap")
        coords = np.mod(query - self.origin, 1.)[:, self.axes] * self.shape[self.axes]
        axes = tuple(np.arange(self.shape[a] + 1) for a in self.axes)
        result = RegularGridInterpolator(axes, periodic, bounds_error=True)(coords)
        if not np.all(np.isfinite(result)):
            raise GeometryError("Periodic interpolation returned a nonfinite value")
        return result


def _gauss_reduce_2d(basis):
    """Reduce the 2D lattice so a small image stencil gives the true WS cell."""
    reduced = np.asarray(basis, float).copy()
    for _ in range(100):
        if np.dot(reduced[1], reduced[1]) < np.dot(reduced[0], reduced[0]):
            reduced = reduced[[1, 0]]
        mu = int(np.rint(np.dot(reduced[0], reduced[1]) / np.dot(reduced[0], reduced[0])))
        if mu == 0:
            return reduced
        reduced[1] -= mu * reduced[0]
    raise GeometryError("Reciprocal lattice reduction did not converge")


def first_bz_2d(reciprocal, periodic_axes=(0, 1)):
    b = _finite(reciprocal, "reciprocal lattice")
    axes = np.asarray(periodic_axes, int)
    if b.shape != (3, 3) or axes.shape != (2,) or len(set(axes)) != 2:
        raise GeometryError("Expected two reciprocal plane directions")
    u, v = b[axes]
    e1 = u / np.linalg.norm(u)
    e2 = v - np.dot(v, e1) * e1
    if np.linalg.norm(e2) <= 1.e-12 * np.linalg.norm(v):
        raise GeometryError("The reciprocal plane is singular")
    e2 /= np.linalg.norm(e2)
    frame = np.stack((e1, e2), axis=1)
    basis = b[axes] @ frame
    reduced = _gauss_reduce_2d(basis)
    shifts = np.asarray(list(product(range(-2, 3), repeat=2)))
    lattice = shifts @ reduced
    zero = int(np.flatnonzero(np.all(shifts == 0, axis=1))[0])
    vor = Voronoi(lattice)
    indices = vor.regions[vor.point_region[zero]]
    if -1 in indices:
        raise GeometryError("Could not construct a bounded first Brillouin zone")
    polygon = vor.vertices[indices]
    polygon = polygon[np.argsort(np.arctan2(polygon[:, 1], polygon[:, 0]))]
    hull = ConvexHull(polygon)
    if not np.isclose(hull.volume, abs(np.linalg.det(basis)), rtol=1.e-9, atol=1.e-12):
        raise GeometryError("Wigner-Seitz area does not match the reciprocal primitive cell")
    return polygon, frame, reduced


def inside_polygon(points, polygon, tolerance=1.e-9):
    hull = ConvexHull(polygon)
    points = np.asarray(points)
    return np.all(points @ hull.equations[:, :-1].T + hull.equations[:, -1] <= tolerance, axis=1)


def fold_to_bz_2d(k_red, reciprocal, periodic_axes=(0, 1)):
    polygon, frame, reduced = first_bz_2d(reciprocal, periodic_axes)
    coordinates = np.asarray(k_red, float).copy()
    for axis in set(range(3)) - set(periodic_axes):
        coordinates[:, axis] -= np.rint(coordinates[:, axis])
        if np.max(abs(coordinates[:, axis])) > 1.e-7:
            raise GeometryError("A 2D first-BZ overlay cannot include a path outside its reciprocal plane")
    xy = coordinates @ reciprocal @ frame
    frac = xy @ np.linalg.inv(reduced)
    frac -= np.floor(frac)
    shifts = np.asarray(list(product(range(-1, 2), repeat=2)))
    images = (frac[:, None, :] + shifts[None, :, :]) @ reduced
    chosen = np.argmin(np.sum(images**2, axis=2), axis=1)
    folded = images[np.arange(len(images)), chosen]
    if not np.all(inside_polygon(folded, polygon, tolerance=1.e-7)):
        raise GeometryError("Nearest lattice images did not fall inside the first BZ")
    return folded, polygon, frame


def bz_grid(mesh, reciprocal, grid_size=121):
    if mesh.dimension != 2:
        raise GeometryError("A 2D BZ map is available only for --dimension 2")
    if grid_size < 8:
        raise GeometryError("BZ image grid must have at least 8 points per axis")
    nonperiodic = list(set(range(3)) - set(mesh.axes))
    if any(abs(np.mod(mesh.origin[a] + .5, 1.) - .5) > mesh.tolerance * 4 for a in nonperiodic):
        raise GeometryError("The 2D BZ view requires the sampled nonperiodic coordinate to be zero modulo a reciprocal vector")
    polygon, frame, _ = first_bz_2d(reciprocal, mesh.axes)
    low, high = polygon.min(axis=0), polygon.max(axis=0)
    gx = np.linspace(low[0], high[0], grid_size)
    gy = np.linspace(low[1], high[1], grid_size)
    xx, yy = np.meshgrid(gx, gy)
    xy = np.column_stack((xx.ravel(), yy.ravel()))
    mask = inside_polygon(xy, polygon)
    reduced = np.broadcast_to(mesh.origin, (len(xy), 3)).copy()
    reduced[:, mesh.axes] = xy @ np.linalg.inv(np.asarray(reciprocal)[mesh.axes] @ frame)
    return xx, yy, reduced, mask, polygon, frame
