#!/usr/bin/env python3
"""Draw full-BZ maps from the portable bz_maps.npz, without native databases.

Each color patch is the periodic Voronoi cell of an actual mesh node. No smooth
interpolation, point-group copying, or additional quadrature weight is applied.
"""
from __future__ import annotations
import argparse
import csv
import json
import os
import tempfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.patches import Polygon
from scipy.spatial import Voronoi, HalfspaceIntersection, ConvexHull


def geometry(k_reduced, reciprocal):
    lattice = np.asarray(reciprocal)[:2, :2]
    if np.linalg.norm(np.asarray(reciprocal)[:2, 2]) > 1e-8 or np.max(abs(k_reduced[:, 2])) > 1e-7:
        raise ValueError("This map renderer requires a reciprocal plane in Cartesian xy.")
    gs = np.array([i*lattice[0] + j*lattice[1] for i in range(-3, 4) for j in range(-3, 4) if i or j])
    halfspaces = np.column_stack((gs, -np.sum(gs*gs, axis=1)/2))
    corners = HalfspaceIntersection(halfspaces, np.zeros(2)).intersections
    corners = corners[ConvexHull(corners).vertices]
    reduced = k_reduced[:, :2] - np.floor(k_reduced[:, :2] + .5)
    xy = reduced @ lattice
    pts, original = [], []
    for i in range(-2, 3):
        for j in range(-2, 3):
            pts.extend(xy + i*lattice[0] + j*lattice[1])
            original.extend(range(len(xy)))
    pts, original = np.asarray(pts), np.asarray(original)
    vor = Voronoi(pts)
    lo, hi = corners.min(axis=0), corners.max(axis=0)
    polys, indices = [], []
    for p, region_number in enumerate(vor.point_region):
        region = vor.regions[region_number]
        if not region or -1 in region:
            continue
        poly = vor.vertices[region]
        if np.any(poly.max(axis=0) < lo) or np.any(poly.min(axis=0) > hi):
            continue
        polys.append(poly); indices.append(original[p])
    return corners, polys, np.array(indices)


def panel(ax, values, geom, cmap, norm):
    corners, polys, indices = geom
    collection = PolyCollection(polys, array=values[indices], cmap=cmap, norm=norm,
                                edgecolors="face", linewidths=.1, rasterized=True)
    collection.set_clip_path(Polygon(corners, closed=True, transform=ax.transData))
    ax.add_collection(collection)
    closed = np.vstack((corners, corners[0]))
    ax.plot(closed[:, 0], closed[:, 1], color="#222222", lw=.9)
    ax.plot(0, 0, ".", color="#555555", ms=2.5)
    ax.text(.04, .04, r"$\Gamma$", fontsize=8, color="#444444")
    ax.set_xlim(corners[:, 0].min()*1.06, corners[:, 0].max()*1.06)
    ax.set_ylim(corners[:, 1].min()*1.07, corners[:, 1].max()*1.07)
    ax.set_aspect("equal")
    ax.set_xticks([-1, 0, 1]); ax.set_yticks([-1, 0, 1])
    ax.tick_params(labelsize=9, length=2, pad=2)
    ax.spines[["top", "right"]].set_visible(False)
    return collection


def group_caption(data, gi):
    states = data["states"][data["group_mask"][gi]]
    label = ",".join(str(int(s)) for s in states)
    return rf"$\lambda=\{{{label}\}}$" + "\n" + rf"$E_G={data['group_energy_eV'][gi]:.4f}$ eV"


def save(fig, output, name, formats):
    output.mkdir(parents=True, exist_ok=True)
    for suffix in formats:
        path = output / f"{name}.{suffix}"
        fig.savefig(path, dpi=220, bbox_inches="tight", facecolor="white")
        print(path)
    plt.close(fig)


def exciton_atlas(data, output, cis, gis, harmonic, geom, quantity, formats):
    h = int(np.flatnonzero(data["harmonic_orders"] == harmonic)[0])
    chosen = data[quantity][np.ix_(cis, [h], gis, np.arange(len(data["k_reduced"])))][:, 0]
    signed = quantity == "signed_group_fraction"
    values = 100*chosen if signed else 1e10*chosen
    if signed:
        finite = abs(values[np.isfinite(values)])
        limit = max(float(finite.max()) if finite.size else 0., 1e-15)
        norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
        cmap = "RdBu_r"
        title = rf"Signed momentum contributions to $\sum_{{\lambda\in G}}|X_\lambda^{{({harmonic})}}|^2$"
        color_label = rf"$100 f_G^{{({harmonic})}}(\mathbf{{k}})$ (% per mesh node)"
        note = r"Positive and negative contributions sum to 100% in each panel; color scale is common to all panels."
        name = f"X{harmonic}_BZ_signed_{name_tag(data, cis)}"
    else:
        finite = values[np.isfinite(values)]
        norm = Normalize(vmin=0, vmax=max(float(finite.max()) if finite.size else 0., 1e-15))
        cmap = "viridis"
        title = rf"Local norm of the driven $X^{{({harmonic})}}$ projection summands"
        color_label = rf"$L_G^{{({harmonic})}}(\mathbf{{k}})$ ($10^{{-10}}$, dimensionless)"
        note = r"Absolute values on a common scale; local norms do not add to the norm of the coherent BZ sum."
        name = f"X{harmonic}_BZ_local_norm_{name_tag(data, cis)}"
    fig, axs = plt.subplots(len(cis), len(gis), figsize=(max(9.0, 2.9*len(gis)), 2.45*len(cis)+1.75), squeeze=False)
    fig.subplots_adjust(left=.16, right=.98, bottom=(.25 if len(cis)==1 else .14), top=(.83 if len(cis)==1 else .91), hspace=.40, wspace=.13)
    image = None
    for row, ci in enumerate(cis):
        for col, gi in enumerate(gis):
            ax = axs[row, col]
            image = panel(ax, values[row, col], geom, cmap, norm)
            if row == 0:
                ax.set_title(group_caption(data, gi), fontsize=11, pad=9)
            if col == 0:
                ax.text(-.31, .5, f"{data['calcs'][ci]}\n{data['photon_energy_eV'][ci]:.4f} eV",
                        transform=ax.transAxes, rotation=90, va="center", ha="center", fontsize=10, weight="bold")
            if row == len(cis)-1:
                ax.set_xlabel(r"$k_x$ ($\mathrm{\AA}^{-1}$)", fontsize=10)
    fig.suptitle(title, fontsize=14, y=.988)
    fig.text(.025, .52, r"$k_y$ ($\mathrm{\AA}^{-1}$)", rotation=90, va="center", fontsize=11)
    colorax = fig.add_axes([.24, .055, .62, .017])
    bar = fig.colorbar(image, cax=colorax, orientation="horizontal")
    bar.set_label(color_label, fontsize=11); bar.ax.tick_params(labelsize=9)
    save(fig, output, name, formats)


def optical_atlas(data, output, cis, component, geom, phase_floor, formats):
    comp = "xyz".index(component)
    if np.any(np.linalg.norm(data["optical_projector"][cis, comp, :], axis=-1) < 1e-14):
        raise ValueError(f"Component {component!r} is removed by the saved optical projector; no physical map is available for it.")
    full = data["chi_inter_full_k_xyz"][cis, comp]
    retained = data["chi_inter_selected_k_xyz"][cis, comp]
    max_abs = max(float(abs(full).max()), float(abs(retained).max()))
    exponent = int(np.floor(np.log10(max_abs))) if max_abs else 0
    scale = 10.**exponent
    fig, axs = plt.subplots(len(cis), 3, figsize=(9.0, 2.45*len(cis)+1.75), squeeze=False)
    fig.subplots_adjust(left=.16, right=.98, bottom=(.25 if len(cis)==1 else .14), top=(.83 if len(cis)==1 else .91), hspace=.40, wspace=.13)
    magnitude_norm = Normalize(0, max(max_abs/scale, 1e-15))
    phase_norm = Normalize(-np.pi, np.pi)
    for row, ci in enumerate(cis):
        phase = np.angle(full[row])
        phase[abs(full[row]) <= phase_floor * max(abs(full[row]).max(), 1e-300)] = np.nan
        for col, value in enumerate((abs(full[row])/scale, abs(retained[row])/scale, phase)):
            ax = axs[row, col]
            img = panel(ax, value, geom, "twilight" if col == 2 else "viridis", phase_norm if col == 2 else magnitude_norm)
            if row == 0:
                ax.set_title([r"$|\chi^{(2)}_{\rm inter,full}(\mathbf{k})|$", r"$|\chi^{(2)}_{\rm inter,sel}(\mathbf{k})|$",
                              r"$\arg\chi^{(2)}_{\rm inter,full}(\mathbf{k})$"][col], fontsize=12, pad=12)
            if col == 0:
                ax.text(-.31, .5, f"{data['calcs'][ci]}\n{data['photon_energy_eV'][ci]:.4f} eV", transform=ax.transAxes,
                        rotation=90, va="center", ha="center", fontsize=10, weight="bold")
            if row == len(cis)-1:
                ax.set_xlabel(r"$k_x$ ($\mathrm{\AA}^{-1}$)", fontsize=10)
            if col == 0:
                magnitude_image = img
            if col == 2:
                phase_image = img
    fig.suptitle(r"Complex interband SHG summands across the full Brillouin zone", fontsize=14, y=.988)
    fig.text(.025, .52, r"$k_y$ ($\mathrm{\AA}^{-1}$)", rotation=90, va="center", fontsize=11)
    cb1 = fig.colorbar(magnitude_image, cax=fig.add_axes([.16, .064, .48, .016]), orientation="horizontal")
    cb1.set_label(rf"Magnitude ($10^{{{exponent}}}$ cm/statV per mesh node)", fontsize=9)
    cb1.ax.tick_params(labelsize=8)
    cb2 = fig.colorbar(phase_image, cax=fig.add_axes([.74, .064, .22, .016]), orientation="horizontal")
    cb2.set_ticks([-np.pi, 0, np.pi], labels=[r"$-\pi$", "0", r"$\pi$"])
    cb2.set_label("Phase (rad)", fontsize=9); cb2.ax.tick_params(labelsize=8)
    save(fig, output, f"interband_BZ_{component}_{name_tag(data, cis)}", formats)



FREQUENCY_KEYS = frozenset((
    "calcs", "photon_energy_eV", "source_generation", "optical_projector",
    "X", "x_by_k", "local_group_norm", "signed_group_norm",
    "signed_group_fraction", "group_norm_squared", "chi_inter_full_k_xyz",
    "chi_inter_group_k_xyz", "chi_inter_selected_k_xyz", "chi_inter_full_xyz",
    "chi_inter_group_xyz", "chi_inter_selected_xyz", "chi_native_xyz",
))
STATIC_KEYS = frozenset(("schema", "states", "exciton_energies_eV", "group_ids",
    "group_mask", "group_energy_eV", "harmonic_orders", "k_reduced", "k_weights",
    "reciprocal_Ainv", "bse_frame_id", "metadata_json"))


def name_tag(data, cis):
    labels = [str(data["calcs"][i]) for i in cis]
    if len(labels) == 1:
        return labels[0]
    if labels == ["FLQ_011", "FLQ_018", "FLQ_032", "FLQ_039"]:
        return "all_peaks"
    return "selected_calcs"


def select_indices(available, requested, kind):
    lookup = {str(v): i for i, v in enumerate(available)}
    if len(lookup) != len(available):
        raise ValueError(f"Duplicate {kind} identifiers in archive")
    if requested is None:
        return list(range(len(available)))
    if len(requested) != len(set(requested)):
        raise ValueError(f"Duplicate {kind} selection: {requested}")
    missing = set(requested) - lookup.keys()
    if missing:
        raise ValueError(f"Missing {kind}: {sorted(missing)}; available: {list(lookup)}")
    return [lookup[v] for v in requested]


def validate_archive(data):
    if str(data.get("schema")) != "SHG-momentum-1":
        raise ValueError("Expected SHG-momentum-1 archive")
    expected = FREQUENCY_KEYS | STATIC_KEYS
    if set(data) != expected:
        raise ValueError(f"Unexpected schema fields: {sorted(set(data)-expected)}; missing: {sorted(expected-set(data))}")
    n = len(data["calcs"])
    if not n or any(data[k].shape[0] != n for k in FREQUENCY_KEYS):
        raise ValueError("Frequency-axis mismatch")
    if any(Path(str(c)).name != str(c) or str(c) in (".", "..") for c in data["calcs"]):
        raise ValueError("Unsafe calculation label")


def write_calculation_data(data, ci, output):
    """Keep only the requested frequency, all harmonics and all retained groups."""
    calc = str(data["calcs"][ci])
    out = output / "Data"
    out.mkdir(parents=True, exist_ok=True)
    subset = {key: (value[ci:ci+1] if key in FREQUENCY_KEYS else value)
              for key, value in data.items()}
    metadata = json.loads(str(data["metadata_json"]))
    checks = [row for row in metadata["checks"] if row["calc"] == calc]
    if len(checks) != 1:
        raise ValueError(f"Missing or duplicate integration check for {calc}")
    metadata["calcs"] = [calc]
    metadata["checks"] = checks
    subset["metadata_json"] = np.array(json.dumps(metadata, ensure_ascii=True))
    # Do not replace the data file until compression succeeds.
    with tempfile.NamedTemporaryFile(dir=out, prefix=".bz_maps_", suffix=".npz", delete=False) as temp:
        tmp = Path(temp.name)
    try:
        np.savez_compressed(tmp, **subset)
        os.replace(tmp, out / "bz_maps.npz")
    finally:
        tmp.unlink(missing_ok=True)
    with (out / "integration_checks.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(checks[0]))
        writer.writeheader(); writer.writerows(checks)
    (out / "provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(out / "bz_maps.npz")


def draw(data, output, cis, gis, geom, args):
    for quantity in args.plots:
        if quantity == "interband":
            optical_atlas(data, output, cis, args.component, geom, args.phase_floor, args.formats)
        else:
            exciton_atlas(data, output, cis, gis, args.harmonic, geom,
                          "signed_group_fraction" if quantity == "signed" else "local_group_norm", args.formats)


def main():
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=base / "Data/bz_maps.npz")
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--output", type=Path, help="Single image directory for explicitly selected calculations (atlas)")
    output.add_argument("--output-root", type=Path, help="Write each calculation to its own Data/ and Img/ folders")
    parser.add_argument("--calcs", nargs="+", default=None, help="Omit to process all saved calculations in output-root mode")
    parser.add_argument("--groups", default="G0001,G0002,G0004")
    parser.add_argument("--harmonic", type=int, default=2)
    parser.add_argument("--component", choices=list("xyz"), default="y")
    parser.add_argument("--phase-floor", type=float, default=1e-3,
                        help="Hide phase where magnitude is <= this fraction of its own panel maximum")
    parser.add_argument("--plots", nargs="+", choices=["signed", "local", "interband"], default=["signed", "local", "interband"])
    parser.add_argument("--formats", nargs="+", choices=["png", "pdf"], default=["png", "pdf"])
    args = parser.parse_args()
    if not 0 <= args.phase_floor < 1:
        parser.error("--phase-floor must be between zero (inclusive) and one (exclusive)")
    if args.output is not None and args.calcs is None:
        parser.error("--output requires explicit --calcs; use --output-root to write every frequency separately")
    with np.load(args.data, allow_pickle=False) as raw:
        data = {key: raw[key] for key in raw.files}
    validate_archive(data)
    cis = select_indices(data["calcs"], args.calcs, "calculation")
    gis = select_indices(data["group_ids"], [g.strip() for g in args.groups.split(",")], "group")
    if any(q != "interband" for q in args.plots) and args.harmonic not in data["harmonic_orders"]:
        parser.error(f"Harmonic {args.harmonic} not stored")
    geom = geometry(data["k_reduced"], data["reciprocal_Ainv"])
    if args.output is not None:
        draw(data, args.output, cis, gis, geom, args)
    else:
        root = args.output_root or base / "Output"
        print(f"Plotting {len(cis)} calculations into {root}")
        for ci in cis:
            calc_dir = root / str(data["calcs"][ci])
            write_calculation_data(data, ci, calc_dir)
            draw(data, calc_dir / "Img", [ci], gis, geom, args)


if __name__ == "__main__":
    main()
