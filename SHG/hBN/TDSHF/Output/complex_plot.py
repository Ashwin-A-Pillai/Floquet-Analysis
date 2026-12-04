"""Display saved complex quantities without changing their normalization or phase origin.

Polar places a magnitude spectrum beside a circular phase-versus-energy view:
theta = arg(z), radius = driving photon energy or exciton-energy cutoff.
Phase is undefined at zero; values at or below ``phase_floor * max_finite_abs``
for that curve are omitted from the radial panel. The default floor is 1e-12.
Components must be summed as complex numbers before calling these helpers.
Cartesian is the usual real/imaginary pair. The independent phase-array helper
remains available for cyclic-colour momentum maps.
"""
import numpy as np


def make_complex_axes(cmode="Polar", figsize=None, axes=None):
    """Create side-by-side magnitude/phase axes or a real/imaginary pair.

    The frequency/cutoff axis remains visible in the magnitude panel. In the
    radial panel it is the radius. Both panels use identical per-series
    colours and styles, with one shared legend outside the plotting area.
    """
    import matplotlib.pyplot as plt
    mode = "Polar" if parts(cmode) == ("abs", "phase") else "Cartesian"
    if axes is not None:
        if len(axes) != 2 or axes[0].figure is not axes[1].figure:
            raise ValueError("Complex plots need two axes in the same figure")
        if getattr(axes[0], "name", "") == "polar" or (
                (getattr(axes[1], "name", "") == "polar") != (mode == "Polar")):
            raise ValueError("Create axes with make_complex_axes for the requested complex mode")
        fig = axes[0].figure
    elif mode == "Polar":
        if figsize is None:
            figsize = (12, 5.2)
        elif figsize[0] < 1.65 * figsize[1]:
            figsize = (max(12, figsize[0]), 5.2)
        fig = plt.figure(figsize=figsize, layout="constrained")
        grid = fig.add_gridspec(1, 2, width_ratios=(1.15, 1.0), wspace=.15)
        axes = np.asarray([fig.add_subplot(grid[0, 0]),
                           fig.add_subplot(grid[0, 1], projection="polar")], dtype=object)
    else:
        figsize = figsize or (8, 7)
        fig, axes = plt.subplots(2, 1, sharex=True, figsize=figsize, layout="constrained")
    fig._flq_complex_mode = mode
    fig._flq_complex_axes = tuple(axes)
    fig._flq_base_height = fig.get_figheight()
    return fig, axes


def finalize_complex_figure(fig):
    """Place one deduplicated legend below both complex-response panels.

    Existing resonance proxy legends are collected too. Matrix/heatmap
    figures only carrying the complex-mode filename tag are left alone.
    Calling this repeatedly, including from ``common.finish``, is safe.
    """
    from matplotlib.legend import Legend
    axes = getattr(fig, "_flq_complex_axes", ())
    if not axes:
        return
    handles_by_label = {}
    for ax in axes:
        handles, labels = ax.get_legend_handles_labels()
        for handle, label in zip(handles, labels):
            if label and not label.startswith("_"):
                handles_by_label.setdefault(label, handle)
        for legend in tuple(child for child in ax.get_children() if isinstance(child, Legend)):
            handles = getattr(legend, "legend_handles", getattr(legend, "legendHandles", ()))
            for handle, text in zip(handles, legend.get_texts()):
                label = text.get_text()
                if label and not label.startswith("_"):
                    handles_by_label.setdefault(label, handle)
            legend.remove()
    for handle in getattr(fig, "_flq_resonance_handles", ()):
        label = handle.get_label()
        if label and not label.startswith("_"):
            handles_by_label.setdefault(label, handle)
    # Preserve proxy handles after the first pass removes their panel legend.
    for label, handle in getattr(fig, "_flq_legend_handles", {}).items():
        handles_by_label.setdefault(label, handle)
    fig._flq_legend_handles = handles_by_label
    old = getattr(fig, "_flq_shared_legend", None)
    if old is not None:
        old.remove()
    if not handles_by_label:
        return
    labels = list(handles_by_label)
    longest = max(len(label) for label in labels)
    columns = min(len(labels), 3 if longest <= 40 and fig.get_figwidth() >= 10 else 2)
    rows = int(np.ceil(len(labels) / columns))
    # Reserve physical room for a large legend without shrinking the panels.
    base_height = getattr(fig, "_flq_base_height", fig.get_figheight())
    fig.set_figheight(base_height + .20 * max(rows - 2, 0))
    fig._flq_shared_legend = fig.legend(
        list(handles_by_label.values()), labels, loc="outside lower center",
        ncols=columns, fontsize=8, frameon=False, handlelength=2.8,
        columnspacing=1.8, labelspacing=.55, borderaxespad=.7)


def _matched_style(ax, label, style):
    """Give a named response the same colour on both panels, including gaps."""
    import matplotlib.pyplot as plt
    style = dict(style)
    fig = ax.figure
    if not hasattr(fig, "_flq_series_colors"):
        fig._flq_series_colors = {}
    colors = fig._flq_series_colors
    if style.get("color") is None:
        if label not in colors:
            cycle = plt.rcParams["axes.prop_cycle"].by_key()["color"]
            colors[label] = cycle[len(colors) % len(cycle)]
        style["color"] = colors[label]
    else:
        colors.setdefault(label, style["color"])
    return style


def parts(cmode="Polar"):
    """Return the two displayed components for the requested representation."""
    mode = str(cmode).casefold()
    if mode == "polar":
        return "abs", "phase"
    if mode == "cartesian":
        return "real", "imag"
    raise ValueError("Complex mode must be Polar or Cartesian")


def complex_values(z, part, phase_floor=1e-12):
    """Return a display array; never mutate the supplied complex values."""
    if not np.isfinite(phase_floor) or phase_floor < 0:
        raise ValueError("phase_floor must be a finite nonnegative relative threshold")
    z = np.asarray(z, dtype=complex)
    finite = np.isfinite(z)
    if part == "real":
        return np.where(finite, z.real, np.nan)
    if part == "imag":
        return np.where(finite, z.imag, np.nan)
    magnitude = np.abs(z)
    if part == "abs":
        return np.where(finite, magnitude, np.nan)
    if part != "phase":
        raise ValueError(f"Unknown complex display component: {part}")
    scale = np.max(magnitude[finite], initial=0.0)
    defined = finite & (magnitude > 0) & (magnitude > phase_floor * scale)
    return np.where(defined, np.angle(z), np.nan)


def rows_complex(rows, prefix):
    """Read Re/Im columns as the authoritative representation of a quantity."""
    def value(row, suffix):
        raw = row.get(prefix + "_" + suffix)
        return float(raw) if raw not in (None, "") else np.nan
    z = np.empty(len(rows), dtype=complex)
    z.real = [value(row, "real") for row in rows]
    z.imag = [value(row, "imag") for row in rows]
    return z


def break_phase_lines(x, phase):
    """Insert separators at branch cuts, preserving both measured endpoints."""
    x = np.asarray(x, dtype=float)
    phase = np.asarray(phase, dtype=float)
    if x.ndim != 1 or phase.shape != x.shape:
        raise ValueError("Phase lines require matching one-dimensional coordinates")
    jump = np.isfinite(phase[:-1]) & np.isfinite(phase[1:]) & (np.abs(np.diff(phase)) > np.pi)
    where = np.flatnonzero(jump) + 1
    return np.insert(x, where, np.nan), np.insert(phase, where, np.nan)


def radial_coordinates(z, coordinate, phase_floor=1e-12):
    """Return phase angles and energy/cutoff radii for a complex curve.

    Unwrapping is performed separately on each contiguous finite run, solely
    for connecting points on a circular axis. Modulo 2*pi, every displayed
    angle equals the stored complex argument. Missing/undefined samples stay
    NaN gaps; they are never bridged or given an invented phase.
    """
    z = np.asarray(z, dtype=complex)
    if z.ndim != 1:
        raise ValueError("A radial trajectory requires a one-dimensional complex curve")
    coordinate = np.asarray(coordinate, dtype=float)
    if coordinate.shape != z.shape:
        raise ValueError("Radial energies must match the complex samples")
    if np.any(np.isfinite(coordinate) & (coordinate < 0)):
        raise ValueError("A phase-energy radial plot requires nonnegative energy coordinates")
    theta = complex_values(z, "phase", phase_floor)
    valid = np.isfinite(theta) & np.isfinite(coordinate)
    theta = np.where(valid, theta, np.nan)
    radius = np.where(valid, coordinate, np.nan)
    indexes = np.flatnonzero(valid)
    for run in np.split(indexes, np.flatnonzero(np.diff(indexes) != 1) + 1):
        if run.size:
            theta[run] = np.unwrap(theta[run])
    return theta, radius, valid


def phase_energy_guide(theta, radius, max_angle_step=np.pi / 48):
    """Subdivide drawing guides in angle/energy, retaining source sample indices.

    A straight chord between distant polar angles would pass through smaller
    radii and imply photon energies below both endpoints. This subdivision
    draws a smooth guide in phase-energy coordinates. It supplies no new
    physical samples; markers remain at the original measured coordinates.
    """
    theta = np.asarray(theta, dtype=float)
    radius = np.asarray(radius, dtype=float)
    angles, energies, sample_indices = [], [], []
    for i, (angle, energy) in enumerate(zip(theta, radius)):
        if (i and np.isfinite(angle) and np.isfinite(energy)
                and np.isfinite(theta[i - 1]) and np.isfinite(radius[i - 1])):
            steps = max(1, int(np.ceil(abs(angle - theta[i - 1]) / max_angle_step)))
            angles.extend(np.linspace(theta[i - 1], angle, steps + 1)[1:])
            energies.extend(np.linspace(radius[i - 1], energy, steps + 1)[1:])
        else:
            angles.append(angle)
            energies.append(energy)
        sample_indices.append(len(angles) - 1)
    return np.asarray(angles), np.asarray(energies), sample_indices


def _radial_series(ax, coordinate, values, label, coordinate_key, scatter,
                   phase_floor, style):
    """Draw a radial curve while retaining its frequency/cutoff samples."""
    coordinate = np.asarray(coordinate, dtype=float)
    values = np.asarray(values, dtype=complex).copy()
    values[~np.isfinite(coordinate)] = complex(np.nan, np.nan)
    theta, radius, valid = radial_coordinates(values, coordinate, phase_floor)
    if not np.any(valid):
        return False
    if not hasattr(ax, "_flq_radial_series"):
        ax._flq_radial_series = []
        ax._flq_coordinate_key = coordinate_key
        ax._flq_coordinate_bounds = [np.inf, -np.inf]
    if ax._flq_coordinate_key != coordinate_key:
        raise ValueError("A radial panel cannot mix different sample coordinates")
    bounds = ax._flq_coordinate_bounds
    bounds[0] = min(bounds[0], float(np.min(coordinate[valid])))
    bounds[1] = max(bounds[1], float(np.max(coordinate[valid])))
    style = dict(style)
    line = points = None
    if scatter:
        points = ax.scatter(theta[valid], radius[valid], label=label, **style)
    else:
        if "lw" not in style and "linewidth" not in style:
            style["lw"] = 1.1
        guide_theta, guide_radius = theta, radius
        if str(style.get("ls", style.get("linestyle", "-"))).lower() not in ("none", "", " "):
            guide_theta, guide_radius, marker_indices = phase_energy_guide(theta, radius)
            if style.get("marker") not in (None, "", "None", "none"):
                style.setdefault("markevery", marker_indices)
        line, = ax.plot(guide_theta, guide_radius, label=label, **style)
    ax._flq_radial_series.append(dict(label=label, coordinate=coordinate.copy(),
                                      values=values.copy(), theta=theta.copy(),
                                      radius=radius.copy(), valid=valid.copy(),
                                      line=line, points=points))
    return True


def plot_series(ax, rows, prefix, part, label, x="photon_energy_eV",
                scatter=False, phase_floor=1e-12, **style):
    """Plot one complex curve in a selected representation on an existing axis."""
    if not rows:
        return False
    ordered = sorted(rows, key=lambda row: float(row[x]))
    xx = np.asarray([float(row[x]) for row in ordered])
    values = rows_complex(ordered, prefix)
    style = _matched_style(ax, label, style)
    if not scatter and len(ordered) <= 4:
        style.setdefault("marker", "o")
        if "ls" not in style and "linestyle" not in style:
            style["linestyle"] = "none"
    if getattr(ax, "name", "") == "polar":
        if part != "phase":
            raise ValueError("A radial complex panel uses the phase component selector")
        return _radial_series(ax, xx, values, label, x, scatter, phase_floor, style)
    yy = complex_values(values, part, phase_floor)
    yy = np.where(np.isfinite(xx), yy, np.nan)
    if not np.any(np.isfinite(yy)):
        return False
    if scatter:
        ax.scatter(xx, yy, label=label, **style)
    else:
        if part == "phase":
            xx, yy = break_phase_lines(xx, yy)
        ax.plot(xx, yy, label=label, **style)
    return True


def label_complex_axis(ax, part, symbol, units, xlabel="Driving photon energy (eV)"):
    """Label ordinary components or a circular phase-versus-energy panel."""
    expressions = {
        "real": rf"\operatorname{{Re}}\,{symbol}",
        "imag": rf"\operatorname{{Im}}\,{symbol}",
        "abs": rf"\left|{symbol}\right|",
        "phase": rf"\arg\!\left({symbol}\right)",
    }
    if getattr(ax, "name", "") == "polar":
        ax.set_theta_zero_location("E")
        ax.set_theta_direction(1)
        ax.set_thetagrids(np.arange(0, 360, 45),
                         ["0", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$",
                          r"$\pi$", r"$-3\pi/4$", r"$-\pi/2$", r"$-\pi/4$"])
        ax.set_ylim(bottom=0)
        ax.set_title("Angle: $" + expressions["phase"] + "$ (rad)", fontsize=10, pad=18)
        ax.set_xlabel("Radius: " + xlabel, labelpad=16, fontsize=10)
        ax.set_rlabel_position(22.5)
        ax.grid(alpha=.25)
        if not hasattr(ax, "_flq_coordinate_bounds"):
            ax.text(.5, .5, "No defined phase", transform=ax.transAxes,
                    ha="center", va="center", fontsize=9)
        return
    ax.set(xlabel=xlabel, ylabel="$" + expressions[part] + "$ (" + ("rad" if part == "phase" else units) + ")")
    if part == "phase":
        ax.set_ylim(-1.08 * np.pi, 1.08 * np.pi)
        ax.set_yticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi],
                      [r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])
    ax.grid(alpha=.2)
    if not hasattr(ax.figure, "_flq_complex_axes") and ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8)
