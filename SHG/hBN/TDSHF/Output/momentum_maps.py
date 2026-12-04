#!/usr/bin/env python3
"""Plot stored momentum observables from a compact NPZ or a CSV directory.

The 2D view shows the complete first Brillouin zone. The path view works for
both 2D and fully sampled 3D systems. Complex values are interpolated before
forming magnitude and phase (default) or real and imaginary parts. Light mode
keeps interpolated grids in memory; full mode also exports plotting CSVs.
Both modes recompute the interpolation; full-mode grid CSVs are inspection
exports, not reusable interpolation caches.
No k weight, symmetry expansion, native fit or BSE solve is applied here.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
from pathlib import Path
import re
import tempfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.patches import Polygon

from complex_plot import complex_values, parts as complex_parts
from data_store import load_table, table_names

from momentum_geometry import (GeometryError, PeriodicMesh, bz_grid,
                               fold_to_bz_2d, inside_polygon, read_lattice,
                               read_path, sample_path)


QUANTITIES = {
    "exciton_summand": ("Exciton coherence summand", "complex"),
    "exciton_projector_weight": ("Exciton group projector weight", "positive"),
    "exciton_signed_norm": ("Signed allocation of the group coherence norm", "signed"),
    "interband_group": ("Exciton group interband emission integrand", "complex"),
    "interband_full": ("Full saved-transition interband integrand", "complex"),
    "interband_projection": ("Projection contribution to group interband response", "complex"),
    "interband_projection_group": ("Projection contribution to group interband response", "complex"),
    "optical_channel": ("Complex interband bra-sideband contribution", "complex"),
    "optical_pair": ("Complex interband sideband-pair contribution", "complex"),
    "density_pair_norm": ("Density sideband-pair norm", "positive"),
    "density_pair_signed": ("Signed density sideband-pair allocation", "signed"),
    "fks_weight": ("Floquet–Kohn–Sham coefficient weight", "positive"),
}


def _csv_list(text):
    return [v.strip() for v in text.split(",") if v.strip()] if text else []


def _number(value, name):
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid numeric {name}: {value!r}") from exc
    if not math.isfinite(result):
        raise ValueError(f"Nonfinite {name}")
    return result


def _integer(value, name):
    f = _number(value, name)
    if f != int(f):
        raise ValueError(f"Noninteger {name}: {value}")
    return int(f)


def _safe(value):
    return re.sub(r"[^a-zA-Z0-9_.-]+", "_", str(value))


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
    if any(None in r or any(v is None for v in r.values()) for r in rows):
        raise ValueError(f"Malformed CSV: {path}")
    return rows


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix="." + path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    print("Data:", path)


def read_rows(args):
    names = [f"momentum_{args.calc}_{args.component}",
             f"channels_k_{args.calc}_{args.component}"]
    available = set(table_names(args.data))
    names = [name for name in names if name in available]
    if not names:
        raise FileNotFoundError(f"No momentum_{args.calc}_{args.component} or channels_k_{args.calc}_{args.component} table in {args.data}. Integrated spectra do not contain the missing momentum dependence.")
    required = {"calc", "photon_energy_eV", "component", "quantity", "item", "harmonic",
                "k_index", "k1", "k2", "k3", "k_weight", "value_real", "value_imag",
                "value_abs", "units", "basis_frame_id", "definition"}
    output = []
    for name in names:
        rows = load_table(args.data, name, mode=getattr(args, "verb", "light"))
        if not rows:
            continue
        if not required <= set(rows[0]):
            raise ValueError(f"{name}: missing columns {sorted(required-set(rows[0]))}")
        for row in rows:
            if row["calc"] != args.calc or row["component"] != args.component:
                raise ValueError(f"Calculation/component mismatch in {name}")
            _number(row["photon_energy_eV"], "photon energy")
            _integer(row["harmonic"], "harmonic")
            if _integer(row["k_index"], "k_index") < 1:
                raise ValueError("k_index must be one based")
            for name in ("k1", "k2", "k3", "k_weight", "value_real", "value_imag", "value_abs"):
                _number(row[name], name)
            if float(row["k_weight"]) <= 0:
                raise ValueError("k weights must be positive")
            value = complex(float(row["value_real"]), float(row["value_imag"]))
            if not np.isclose(float(row["value_abs"]), abs(value), rtol=2.e-8, atol=1.e-30):
                raise ValueError("Saved value_abs disagrees with the complex CSV value")
        output.extend(rows)
    if not output:
        raise ValueError("Momentum CSVs have no rows")
    energies = [float(r["photon_energy_eV"]) for r in output]
    if np.ptp(energies) > 1.e-8:
        raise ValueError("Momentum sources disagree on the driving photon energy")
    return output


def _pairs(text):
    if not text:
        return None
    # 0:2,-1:1 and 0,2;-1,1 are accepted without guessing pair direction.
    chunks = text.split(";") if ";" in text else text.split(",")
    result = set()
    for chunk in chunks:
        fields = chunk.split(":" if ":" in chunk else ",")
        if len(fields) != 2:
            raise ValueError("--pairs uses ordered native ket:bra pairs, e.g. 0:2,-1:1,1:-1")
        result.add(tuple(int(v.strip()) for v in fields))
    return result


def select_items(rows, quantity, args):
    chosen = [r for r in rows if r["quantity"] == quantity and
              (quantity == "fks_weight" or _integer(r["harmonic"], "harmonic") == args.harmonic)]
    groups, states, items = set(_csv_list(args.groups)), set(_csv_list(args.states)), set(_csv_list(args.items))
    eta = set(map(int, _csv_list(args.etas)))
    pairs = _pairs(args.pairs)
    if groups and quantity in {"exciton_projector_weight", "exciton_signed_norm", "interband_group", "interband_projection", "interband_projection_group"}:
        chosen = [r for r in chosen if r["item"] in groups]
    if groups and quantity == "exciton_summand":
        if not all(r.get("group_id") for r in chosen):
            raise ValueError("Filtering individual exciton summands by group needs the exported group_id column; use --states or re-export")
        chosen = [r for r in chosen if r["group_id"] in groups]
    if states and quantity == "exciton_summand":
        chosen = [r for r in chosen if r["item"].removeprefix("lambda_") in states]
    if items:
        chosen = [r for r in chosen if r["item"] in items]
    if eta and quantity in {"optical_channel", "fks_weight"}:
        chosen = [r for r in chosen if int(r.get("eta_canonical") or r["item"].removeprefix("eta_")) in eta]
    if pairs and quantity in {"density_pair_norm", "density_pair_signed", "optical_pair"}:
        chosen = [r for r in chosen if (_integer(r["eta_ket_native"], "eta_ket_native"),
                                       _integer(r["eta_bra_native"], "eta_bra_native")) in pairs]
    if not chosen:
        raise ValueError(f"No {quantity} rows match the requested harmonic/items")
    by_item = {}
    for row in chosen:
        by_item.setdefault(row["item"], []).append(row)
    def order(item):
        values = by_item[item]
        e = values[0].get("energy_eV", "")
        return (float(e) if e else float("inf"), item)
    names = sorted(by_item, key=order)
    if args.top is not None and not (groups or states or items or eta or pairs):
        # Rank by magnitude of the complete map, not the first arbitrary k row.
        names = sorted(names, key=lambda item: -sum(float(r["value_abs"]) for r in by_item[item]))[:args.top]
        names.sort(key=order)
    output = []
    for item in names:
        item_rows = sorted(by_item[item], key=lambda r: _integer(r["k_index"], "k_index"))
        indices = [_integer(r["k_index"], "k_index") for r in item_rows]
        if len(set(indices)) != len(indices):
            raise ValueError(f"Duplicate k rows for {quantity}/{item}; select one source")
        if indices != list(range(1, len(indices)+1)):
            raise ValueError(f"{quantity}/{item} does not contain a contiguous complete k-index table")
        for key in ("units", "basis_frame_id", "definition", "harmonic"):
            if len({r[key] for r in item_rows}) != 1:
                raise ValueError(f"Mixed {key} in {quantity}/{item}")
        k = np.array([[float(r[key]) for key in ("k1", "k2", "k3")] for r in item_rows])
        values = np.array([complex(float(r["value_real"]), float(r["value_imag"])) for r in item_rows])
        record = dict(item=item, rows=item_rows, k=k, values=values, first=item_rows[0])
        record["label"] = item_label(record)
        output.append(record)
    if len({r["first"]["units"] for r in output}) != 1:
        raise ValueError("Items with different units cannot share a colour scale")
    reference = output[0]
    for record in output[1:]:
        if record["k"].shape != reference["k"].shape or not np.allclose(record["k"], reference["k"], atol=2.e-6, rtol=0.):
            raise ValueError("Selected items do not use the same full-BZ k grid")
        if record["first"]["basis_frame_id"] != reference["first"]["basis_frame_id"]:
            raise ValueError("Selected maps have different basis frame IDs")
    return output


def item_label(record):
    row = record["first"]
    quantity, item = row["quantity"], row["item"]
    if quantity in {"density_pair_norm", "density_pair_signed", "optical_pair"}:
        ket, bra = int(row["eta_ket_native"]), int(row["eta_bra_native"])
        return rf"Native $(\eta_{{\rm ket}},\eta_{{\rm bra}})=({ket},{bra})$"
    if quantity in {"optical_channel", "fks_weight"}:
        eta = int(row.get("eta_canonical") or item.removeprefix("eta_"))
        return rf"Canonical $\eta={eta}$"
    if row.get("label"):
        return row["label"]
    members = row.get("member_states", "")
    if item.startswith("lambda_"):
        members = item.removeprefix("lambda_")
    label = f"λ = {members}" if members else item
    if row.get("energy_eV"):
        label += f"; E = {float(row['energy_eV']):.4f} eV"
    return label


def choose_parts(quantity, part="auto", cmode="Polar"):
    """Pair complex panels; scalar observables keep their original real meaning."""
    kind = QUANTITIES.get(quantity, (quantity, "complex"))[1]
    if part == "auto":
        return complex_parts(cmode) if kind == "complex" else ("real",)
    if kind != "complex" and part in {"imag", "phase"}:
        raise ValueError(f"{quantity} is a real scalar; use --part real or abs")
    return (part,)


def transform(values, part, phase_floor=1e-12):
    return complex_values(values, part, phase_floor=phase_floor)


def colour_scale(values, quantity, part, args):
    if part == "phase":
        # A cyclic map makes the equivalent -pi/+pi endpoints continuous.
        # All-zero amplitudes give an entirely masked phase panel, not phase 0.
        return "twilight", Normalize(vmin=-np.pi, vmax=np.pi)
    data = np.asarray(values, float)
    finite = data[np.isfinite(data)]
    if not len(finite):
        raise ValueError("The plot has no finite values")
    kind = QUANTITIES.get(quantity, (quantity, "complex"))[1]
    signed = part != "abs" and kind in {"complex", "signed"}
    if signed:
        bound = float(np.max(abs(finite)))
        bound = bound if bound > 0 else 1.
        low = args.vmin if args.vmin is not None else -bound
        high = args.vmax if args.vmax is not None else bound
        if not low < 0 < high:
            raise ValueError("Signed colour limits must bracket zero")
        return "RdBu_r", TwoSlopeNorm(vmin=low, vcenter=0., vmax=high)
    low = args.vmin if args.vmin is not None else min(0., float(np.min(finite)))
    high = args.vmax if args.vmax is not None else float(np.max(finite))
    if high == low:
        high = low + (abs(low) if low else 1.)
    if not low < high:
        raise ValueError("Colour vmin must be smaller than vmax")
    return "viridis", Normalize(vmin=low, vmax=high)


def quantity_text(quantity, harmonic, part):
    symbols = {
        "exciton_summand": rf"$x_\lambda^{{({harmonic})}}(\mathbf{{k}})$",
        "exciton_projector_weight": rf"$D_G^{{({harmonic})}}(\mathbf{{k}})$",
        "exciton_signed_norm": rf"$S_G^{{({harmonic})}}(\mathbf{{k}})$",
        "interband_group": r"$\chi^{(2)}_{G,\mathrm{inter}}(\mathbf{k})$ integrand",
        "interband_full": r"$\chi^{(2)}_{\mathrm{full,inter}}(\mathbf{k})$ integrand",
        "optical_channel": r"$a_\eta(\mathbf{k})$",
        "optical_pair": r"$a_{\eta_{\rm ket},\eta_{\rm bra}}(\mathbf{k})$",
        "density_pair_norm": r"$\|\rho^{(n)}_{\eta_{\rm ket},\eta_{\rm bra}}(\mathbf{k})\|_F^2$",
        "density_pair_signed": "Signed density-pair allocation",
        "fks_weight": r"$\sum_{a,b}|\Lambda_{ab\eta}(\mathbf{k})|^2$",
    }
    label = symbols.get(quantity, quantity.replace("_", " "))
    kind = QUANTITIES.get(quantity, (quantity, "complex"))[1]
    if kind == "complex":
        label = {"abs": "Magnitude of ", "real": "Real part of ", "imag": "Imaginary part of ", "phase": "Phase of "}[part] + label
    elif part == "abs" and kind == "signed":
        label = "Magnitude of " + label
    elif part == "imag":
        label = "Imaginary part of " + label
    return label


def footer(quantity):
    return {
        "exciton_summand": "Sum complex summands before taking |X|²; |x(k)| is not a probability.",
        "exciton_projector_weight": "Weighted full-BZ projector density; sum over saved k points gives the group coherence norm.",
        "exciton_signed_norm": "Signed coherent allocation; sum over saved k points gives the group coherence norm.",
        "interband_group": "Complex emission integrand; sum over saved k points before taking a magnitude.",
        "interband_full": "All saved interband transitions; this is not the total Berry-phase susceptibility.",
        "optical_channel": "Fixed saved Floquet gauge; sum complex channels before taking a magnitude.",
        "optical_pair": "Ordered native ket/bra sectors; sum complex pair contributions before taking a magnitude.",
        "density_pair_norm": "Ordered native ket/bra sectors; finite-window density diagnostic, not an optical fraction.",
        "density_pair_signed": "Signed density allocation in the saved gauge; not an optical photon percentage.",
        "fks_weight": "Coefficient-weight diagnostic in the saved Floquet gauge; not an exciton population.",
    }.get(quantity, "Values are used with their exported normalization.")


def _derived_row(args, quantity, item, harmonic, part, point, value, plotted, extra):
    return dict(calc=args.calc, photon_energy_eV=args.photon_energy_eV, component=args.component,
                quantity=quantity, item=item, harmonic=harmonic, part=part,
                k1=point[0], k2=point[1], k3=point[2],
                value_real=value.real, value_imag=value.imag, value_abs=abs(value),
                plotted_value=float(plotted), display_units="rad" if part == "phase" else extra["units"],
                interpolation="periodic_multilinear_complex_before_display", **extra)


def _panel_name(parts):
    return "polar" if tuple(parts) == ("abs", "phase") else "cartesian" if tuple(parts) == ("real", "imag") else parts[0]


def _display_parts(part):
    return (part,) if isinstance(part, str) else tuple(part)


def _colorbar(fig, image, axes, quantity, part, units, args):
    bar = fig.colorbar(image, ax=axes, shrink=.83,
                       label=quantity_text(quantity, args.harmonic, part) +
                       f" [{'rad' if part == 'phase' else units}]")
    if part == "phase":
        bar.set_ticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi],
                      labels=[r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])
    return bar


def _annotate_bz(ax, samples, closed, polygon, frame, lattice, mesh, path, args):
    ax.plot(closed[:, 0], closed[:, 1], color="0.15", lw=1.1)
    if not args.hide_samples:
        ax.scatter(samples[:, 0], samples[:, 1], s=4, color="black", alpha=.30, linewidths=0)
    if path is None:
        return
    labels, vertices = path
    xy = vertices @ lattice @ frame
    if not np.all(inside_polygon(xy, polygon)):
        xy, _, _ = fold_to_bz_2d(vertices, lattice, mesh.axes)
    else:
        ax.plot(xy[:, 0], xy[:, 1], color="white", ls=":", lw=.9, alpha=.85)
    visited = set()
    for name, point in zip(labels, xy):
        key = (name, *np.round(point, 8))
        if key not in visited:
            visited.add(key)
            ax.annotate(name, point, xytext=(4, 4), textcoords="offset points", fontsize=9,
                        bbox=dict(boxstyle="round,pad=.12", fc="white", ec="none", alpha=.72))


def plot_bz(records, mesh, lattice, quantity, part, path, args):
    """One figure per quantity, with adjacent complex panels for each item."""
    parts = _display_parts(part)
    xx, yy, reduced, mask, polygon, frame = bz_grid(mesh, lattice, args.grid)
    grid_values = [mesh.interpolate(r["values"], reduced[mask]) for r in records]
    shown = {part: [transform(v, part, args.phase_floor) for v in grid_values] for part in parts}
    scales = {part: colour_scale(shown[part], quantity, part, args) for part in parts}
    count = len(records) * len(parts)
    # Keep a magnitude/phase or Re/Im pair together, even with --columns 1.
    columns = min(max(1, args.columns // len(parts)) * len(parts), count)
    lines = math.ceil(count / columns)
    fig, axes = plt.subplots(lines, columns, figsize=(4.7 * columns + .6, 4.25 * lines + 1.1),
                             squeeze=False, layout="constrained")
    closed = np.vstack((polygon, polygon[0]))
    samples, _, _ = fold_to_bz_2d(mesh.k_red, lattice, mesh.axes)
    titles = {"abs": "Magnitude", "phase": "Phase", "real": "Real part", "imag": "Imaginary part"}
    axes_for_part = {part: [] for part in parts}
    images = {}
    for i, record in enumerate(records):
        for j, part in enumerate(parts):
            ax = axes.flat[i * len(parts) + j]
            axes_for_part[part].append(ax)
            pixels = np.full(xx.size, np.nan)
            pixels[mask] = shown[part][i]
            cmap, norm = scales[part]
            image = ax.pcolormesh(xx, yy, np.ma.masked_invalid(pixels.reshape(xx.shape)),
                                 shading="auto", cmap=cmap, norm=norm, rasterized=True)
            image.set_clip_path(Polygon(polygon, closed=True, transform=ax.transData))
            images[part] = image
            _annotate_bz(ax, samples, closed, polygon, frame, lattice, mesh, path, args)
            ax.set_aspect("equal")
            ax.set(xlabel=r"$k_1$ in reciprocal plane (Å$^{-1}$)",
                   ylabel=r"$k_2$ in reciprocal plane (Å$^{-1}$)",
                   title=record["label"] + ("\n" + titles[part] if len(parts) > 1 else ""))
    for ax in list(axes.flat)[count:]:
        ax.set_visible(False)
    units = records[0]["first"]["units"]
    for part in parts:
        _colorbar(fig, images[part], axes_for_part[part], quantity, part, units, args)
    prefix = QUANTITIES.get(quantity, (quantity, ""))[0]
    harmonic_label = "" if quantity == "fks_weight" else f"; n = {args.harmonic}"
    fig.suptitle(f"{prefix} — full first BZ\n{args.calc}; ħω₀ = {args.photon_energy_eV:.6f} eV{harmonic_label}\n{footer(quantity)}", fontsize=11)
    harmonic_token = "" if quantity == "fks_weight" else f"_n{args.harmonic}"
    stem = f"bz_{_safe(quantity)}_{args.calc}{harmonic_token}_{args.component}_{_panel_name(parts)}"
    filename = args.img / f"{stem}.{args.format}"
    fig.savefig(filename, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    if args.verb == "full":
        fields = ["calc", "photon_energy_eV", "component", "quantity", "item", "harmonic", "part", "grid_index",
                  "x_inv_ang", "y_inv_ang", "k1", "k2", "k3", "value_real", "value_imag", "value_abs", "plotted_value",
                  "units", "display_units", "interpolation"]
        indices = np.flatnonzero(mask)
        def data_rows():
            for i, (record, values) in enumerate(zip(records, grid_values)):
                harmonic = int(record["first"]["harmonic"])
                for part in parts:
                    for j, value, displayed in zip(indices, values, shown[part][i]):
                        yield _derived_row(args, quantity, record["item"], harmonic, part, reduced[j], value, displayed,
                                           dict(grid_index=int(j), x_inv_ang=xx.ravel()[j], y_inv_ang=yy.ravel()[j], units=units))
        write_csv(args.export_data / f"{stem}_grid.csv", fields, data_rows())
    print("Image:", filename)


def _edges(points):
    points = np.asarray(points)
    if len(points) < 2:
        return np.array([points[0]-.5, points[0]+.5])
    return np.r_[points[0]-.5*(points[1]-points[0]), .5*(points[1:]+points[:-1]), points[-1]+.5*(points[-1]-points[-2])]


def plot_path(records, mesh, lattice, quantity, part, path, args):
    """One path heat-map figure, pairing complex components without new files."""
    parts = _display_parts(part)
    labels, vertices = path
    points, distance, ticks, names = sample_path(labels, vertices, lattice, args.path_points)
    values = np.array([mesh.interpolate(r["values"], points) for r in records])
    shown = {part: np.array([transform(v, part, args.phase_floor) for v in values]) for part in parts}
    height = max(3.4, .47 * len(records) + 2.3)
    fig, axes = plt.subplots(len(parts), 1, figsize=(9.5, height * len(parts)),
                             squeeze=False, layout="constrained")
    units = records[0]["first"]["units"]
    for ax, part in zip(axes.flat, parts):
        cmap, norm = colour_scale(shown[part], quantity, part, args)
        image = ax.pcolormesh(_edges(distance), np.arange(len(records) + 1) - .5,
                             np.ma.masked_invalid(shown[part]), shading="flat", cmap=cmap,
                             norm=norm, rasterized=True)
        ax.set_yticks(np.arange(len(records)), [r["label"] for r in records])
        ax.set_xticks(ticks, labels)
        ax.set_xlim(distance[0], distance[-1])
        ax.set_ylim(-.5, len(records) - .5)
        for tick in ticks:
            ax.axvline(tick, color="white", lw=.7, ls=":", alpha=.75)
        ax.set_xlabel(r"High-symmetry path; cumulative distance (Å$^{-1}$)")
        ax.set_ylabel("Exciton / group / channel")
        _colorbar(fig, image, ax, quantity, part, units, args)
    prefix = QUANTITIES.get(quantity, (quantity, ""))[0]
    harmonic_label = "" if quantity == "fks_weight" else f"; n = {args.harmonic}"
    fig.suptitle(f"{prefix}\n{args.calc}; ħω₀ = {args.photon_energy_eV:.6f} eV{harmonic_label}")
    fig.supxlabel(footer(quantity), fontsize=9)
    harmonic_token = "" if quantity == "fks_weight" else f"_n{args.harmonic}"
    stem = f"kpath_{_safe(quantity)}_{args.calc}{harmonic_token}_{args.component}_{_panel_name(parts)}"
    filename = args.img / f"{stem}.{args.format}"
    fig.savefig(filename, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    if args.verb == "full":
        fields = ["calc", "photon_energy_eV", "component", "quantity", "item", "harmonic", "part", "path_index",
                  "distance_inv_ang", "hs_label", "k1", "k2", "k3", "value_real", "value_imag", "value_abs", "plotted_value",
                  "units", "display_units", "interpolation"]
        def data_rows():
            for j, (record, curve) in enumerate(zip(records, values)):
                harmonic = int(record["first"]["harmonic"])
                for part in parts:
                    for i, (point, value) in enumerate(zip(points, curve)):
                        yield _derived_row(args, quantity, record["item"], harmonic, part, point, value, shown[part][j, i],
                                           dict(path_index=i, distance_inv_ang=distance[i], hs_label=names[i], units=units))
        write_csv(args.export_data / f"{stem}_path.csv", fields, data_rows())
    print("Image:", filename)


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", "--DATA", type=Path, default=Path(__file__).resolve().parent / "Data",
                   help="Stored-data directory or explicit compact NPZ archive")
    p.add_argument("--export-data", type=Path,
                   help="Full-mode interpolated CSV directory; default output/Data")
    p.add_argument("--img", type=Path, help="Image directory; default output/Img")
    p.add_argument("--output", type=Path, help="Parent of this calculation's Data/ and Img/")
    p.add_argument("--output-root", type=Path,
                   help="Root for <calc>/Data and <calc>/Img; defaults to OUTPUT_ROOT or HBN/Output when exported")
    p.add_argument("--calc", "--CALC", default="FLQ_018")
    p.add_argument("--component", "--COMPONENT", choices="xyz", default="y")
    p.add_argument("--IBZ", "--ibz", type=Path, help="Path CSV Label,k1,k2,k3; default Data/kpath.csv")
    p.add_argument("--dimension", type=int, choices=(2, 3), required=True,
                   help="Physical system dimension; not inferred from a possibly incomplete mesh")
    p.add_argument("--view", choices=("bz", "path", "both"), default="bz")
    p.add_argument("--quantity", default="exciton_projector_weight", help="Comma-separated quantities or all")
    p.add_argument("--harmonic", type=int, default=2, help="Canonical density harmonic; ignored for bare fks_weight")
    p.add_argument("--groups", help="Comma-separated complete exciton group IDs")
    p.add_argument("--states", help="Comma-separated state IDs for exciton_summand")
    p.add_argument("--items", help="Exact comma-separated item labels")
    p.add_argument("--etas", help="Canonical orbital/bra-channel eta labels, e.g. 0,-1,-2")
    p.add_argument("--pairs", help="Ordered native ket:bra pairs, e.g. 0:2,-1:1,1:-1")
    p.add_argument("--top", type=int, help="Show this many strongest items if no explicit selection is given")
    p.add_argument("--cmode", "--complex-mode", type=str.capitalize, choices=("Polar", "Cartesian"),
                   default=os.environ.get("COMPLEX_MODE", "Polar"),
                   help="Default paired display of complex quantities")
    p.add_argument("--verb", "--verbosity", type=str.lower, choices=("light", "full"),
                   default=os.environ.get("VERBOSITY", os.environ.get("verbosity", "light")),
                   help="light keeps interpolated grids in memory; full exports their CSVs")
    p.add_argument("--phase-floor", type=float, default=1e-12,
                   help="Mask phase where |z| <= this fraction of each interpolated item's maximum")
    p.add_argument("--part", choices=("auto", "abs", "real", "imag", "phase"), default="auto",
                   help="auto pairs complex panels using --cmode; select one component explicitly if desired")
    p.add_argument("--grid", type=int, default=121)
    p.add_argument("--path-points", type=int, default=60, help="Interpolation samples per path segment")
    p.add_argument("--columns", type=int, default=3, help="Maximum 2D-map panels in one row")
    p.add_argument("--hide-samples", action="store_true")
    p.add_argument("--vmin", type=float, help="Colour lower limit for non-phase panels")
    p.add_argument("--vmax", type=float, help="Colour upper limit for non-phase panels")
    p.add_argument("--format", choices=("png", "pdf", "svg"), default="png")
    p.add_argument("--dpi", type=int, default=200)
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    if Path(args.calc).name != args.calc or args.calc in {".", ".."}:
        raise ValueError("--calc must be a calculation name, not a path")
    if args.top is not None and args.top < 1:
        raise ValueError("--top must be positive")
    if args.columns < 1 or args.path_points < 2 or args.dpi < 40:
        raise ValueError("Invalid panel count, path sampling or DPI")
    if not np.isfinite(args.phase_floor) or args.phase_floor < 0:
        raise ValueError("--phase-floor must be a finite nonnegative relative threshold")
    if args.dimension == 3 and args.view == "bz":
        raise ValueError("A 2D hexagonal BZ image is not a 3D plot; use --dimension 3 --view path")
    args.data = args.data.expanduser().resolve()
    source_directory = args.data.parent if args.data.is_file() else args.data
    root = (args.output_root or os.environ.get("OUTPUT_ROOT") or
            (Path(os.environ["HBN"]) / "Output" if os.environ.get("HBN") else None))
    default_output = (Path(root) / args.calc if root else
                      source_directory.parent if source_directory.name == "Data" and source_directory.parent.name == args.calc else
                      source_directory.parent / "Output" / args.calc)
    output = (args.output or default_output).expanduser().resolve()
    args.export_data = (args.export_data or output / "Data").expanduser().resolve()
    args.img = (args.img or output / "Img").expanduser().resolve()
    if source_directory == args.img or args.export_data == args.img:
        raise ValueError("Data and Img must be distinct directories")
    if args.verb == "full" and args.export_data == source_directory:
        raise ValueError("Full-mode derived CSVs need a separate output/Data directory")
    args.img.mkdir(parents=True, exist_ok=True)
    rows = read_rows(args)
    args.photon_energy_eV = float(rows[0]["photon_energy_eV"])
    lattice = read_lattice(args.data, table=f"lattice_{args.calc}")
    if args.IBZ is not None:
        path = read_path(args.IBZ.expanduser())
    else:
        path = read_path(args.data, table="kpath") if "kpath" in table_names(args.data) else None
    if args.view in {"path", "both"} and path is None:
        raise FileNotFoundError("A path heatmap needs --IBZ path.csv or Data/kpath.csv")
    if path is not None and args.IBZ is not None and args.verb == "full":
        labels, vertices = path
        write_csv(args.export_data / "kpath.csv", ["Label", "k1", "k2", "k3"],
                  (dict(Label=l, k1=v[0], k2=v[1], k3=v[2]) for l, v in zip(labels, vertices)))
    available = {r["quantity"] for r in rows}
    quantities = sorted(available) if args.quantity == "all" else _csv_list(args.quantity)
    missing = set(quantities) - available
    if missing:
        raise ValueError(f"Requested quantities are absent from the exported CSVs: {sorted(missing)}; available: {sorted(available)}")
    if not quantities:
        raise ValueError("Select at least one quantity")
    from plot_cache import TableSource
    # Preserve the supplied momentum/geometry data beside each calculation's images.
    # Dense interpolated CSVs remain an explicit full-mode output below.
    TableSource(args.data, output, mode="light")
    for quantity in quantities:
        records = select_items(rows, quantity, args)
        mesh = PeriodicMesh(records[0]["k"], args.dimension)
        if path is not None:
            # Validate the path plane even when only its vertex labels are drawn.
            mesh.interpolate(np.ones(len(mesh.k_red)), path[1])
        part = choose_parts(quantity, args.part, args.cmode)
        if args.view in {"bz", "both"} and args.dimension == 2:
            plot_bz(records, mesh, lattice, quantity, part, path, args)
        if args.view in {"path", "both"}:
            plot_path(records, mesh, lattice, quantity, part, path, args)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError) as error:
        raise SystemExit(f"ERROR: {error}")
