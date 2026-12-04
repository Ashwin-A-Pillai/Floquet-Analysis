#!/usr/bin/env python3
"""Total SHG, saved-transition interband and available intraband contributions."""
from common import *
from complex_plot import (parts, plot_series, label_complex_axis, make_complex_axes,
                          finalize_complex_figure)


CANDIDATE_STATUS = 'candidate_discrete_overlap_operator_not_native_certified'


def export(a):
    rows = saved_table(a, 'spectrum')
    check_frame(rows)
    return [dict(r, source_file=source(a.csv_dir / 'spectrum.csv', a)) for r in rows]


def _complex(row, prefix):
    return complex(num(row.get(prefix + '_real')), num(row.get(prefix + '_imag')))


def _indexed(rows, description):
    result = {}
    for row in rows:
        calc = row.get('calc')
        if not calc or calc in result:
            raise ValueError(f'{description} requires one row per calculation; invalid/duplicate calc {calc!r}')
        result[calc] = row
    return result


def merge_candidate_intraband(rows, candidates):
    """Attach the saved Stage D estimate without promoting it to a native operator.

    Legacy candidate tables omit units, component and BSE-frame identifiers.
    They can be paired only when their calc, photon energy and duplicate
    *complex* total/interband references match the decomposition. The component
    also comes from the requested table suffix. Optional recorded metadata must
    agree. This reference match associates a saved readout; it does not certify
    the candidate operator or supply the missing independent frame metadata.
    No input row or stored archive is modified.
    """
    merged = [dict(row) for row in rows]
    if not candidates:
        return merged
    base = _indexed(merged, 'Decomposition')
    candidate_index = _indexed(candidates, 'Candidate intraband')
    extra = set(candidate_index) - set(base)
    if extra:
        raise ValueError('Candidate intraband has calculations absent from decomposition: ' + ', '.join(sorted(extra)))
    check_frame(rows)
    check_frame(candidates)
    for calc, candidate in candidate_index.items():
        row = base[calc]
        energy, reference_energy = num(candidate.get('photon_energy_eV')), num(row.get('photon_energy_eV'))
        if not (np.isfinite(energy) and np.isfinite(reference_energy) and
                np.isclose(energy, reference_energy, rtol=1e-9, atol=1e-10)):
            raise ValueError(f'{calc}: candidate intraband photon energy differs from decomposition')
        for key in ('component', 'chi_units', 'basis_frame_id', 'source_generation'):
            if candidate.get(key) and row.get(key) and candidate[key] != row[key]:
                raise ValueError(f'{calc}: candidate intraband {key} differs from decomposition')
        if candidate.get('thickness_factor') and row.get('thickness_factor'):
            if not np.isclose(num(candidate['thickness_factor']), num(row['thickness_factor']), rtol=1e-9, atol=0):
                raise ValueError(f'{calc}: candidate intraband thickness normalization differs from decomposition')
        for candidate_prefix, base_prefix in [('chi_total', 'chi_floquet_total'),
                                               ('chi_inter_full', 'chi_inter_full')]:
            value, reference = _complex(candidate, candidate_prefix), _complex(row, base_prefix)
            if not (np.isfinite(value) and np.isfinite(reference) and
                    np.isclose(value, reference, rtol=1e-9, atol=0)):
                raise ValueError(f'{calc}: candidate intraband {candidate_prefix} complex reference differs from decomposition')
        value = _complex(candidate, 'chi_intra_candidate')
        real_finite, imag_finite = np.isfinite(value.real), np.isfinite(value.imag)
        if real_finite != imag_finite or np.isinf(value.real) or np.isinf(value.imag):
            raise ValueError(f'{calc}: candidate intraband needs both finite complex components, or both absent')
        if np.isfinite(value) and candidate.get('status') != CANDIDATE_STATUS:
            raise ValueError(f'{calc}: unrecognized finite intraband candidate status {candidate.get("status")!r}')
        old = _complex(row, 'chi_intra_candidate')
        if np.isfinite(old) and not np.isclose(old, value, rtol=1e-9, atol=0):
            raise ValueError(f'{calc}: decomposition and separate candidate table contain different intraband values')
        row.update(complex_cols('chi_intra_candidate', value))
        row['chi_intra_candidate_status'] = candidate.get('status', 'unavailable')
        row['candidate_reference_check'] = 'matching_calc_energy_total_and_full_interband'
        row['candidate_basis_check'] = ('matching_recorded_frame' if candidate.get('basis_frame_id') and row.get('basis_frame_id')
                                        else 'frame_not_recorded_in_both_tables')
        row['candidate_units_check'] = ('matching_recorded_units' if candidate.get('chi_units') and row.get('chi_units')
                                        else 'reference_values_match_units_not_independently_recorded')
    return merged


def _unassigned_rows(rows, intra_prefix=None):
    """Compute a remainder as a complex difference, never call it intraband."""
    result = []
    for row in rows:
        value = _complex(row, 'chi_floquet_total') - _complex(row, 'chi_inter_full')
        if intra_prefix is not None:
            value -= _complex(row, intra_prefix)
        result.append(dict(row, **complex_cols('chi_unassigned', value)))
    return result


def plot(rows, axes=None, show_unresolved=False, cmode='Polar', phase_floor=1e-12):
    fig, axes = make_complex_axes(cmode=cmode, axes=axes)
    available = [(prefix, label, style, color, remainder)
                 for prefix, label, style, color, remainder in [
                     ('chi_intra_direct', 'Intraband (direct operator)', '-.', 'tab:red', 'direct intra'),
                     ('chi_intra_bilinear', 'Intraband (leading bilinear approximation)', ':', 'tab:orange', 'bilinear intra'),
                     ('chi_intra_candidate', 'Intraband (Stage D candidate)', '-.', 'tab:orange', 'candidate intra')]
                 if any(np.isfinite(_complex(row, prefix)) for row in rows)]
    for ax, part in zip(axes, parts(cmode)):
        plot_series(ax, rows, 'chi_floquet_total', part, 'Total FLQ', scatter=True,
                    phase_floor=phase_floor, s=16, color='tab:blue', zorder=3)
        plot_series(ax, rows, 'chi_inter_full', part, 'Interband (all saved transitions)',
                    phase_floor=phase_floor, ls='--', color='tab:green')
        for prefix, label, style, color, _ in available:
            plot_series(ax, rows, prefix, part, label, phase_floor=phase_floor, ls=style, color=color)
        if show_unresolved:
            if available:
                for index, (prefix, _, _, _, remainder) in enumerate(available):
                    plot_series(ax, _unassigned_rows(rows, prefix), 'chi_unassigned', part,
                                f'Unassigned after inter + {remainder}', phase_floor=phase_floor,
                                ls=[':', '--', '-.'][index], color='.45')
            else:
                plot_series(ax, _unassigned_rows(rows), 'chi_unassigned', part,
                            'Total − full interband (unassigned)', phase_floor=phase_floor, ls=':', color='.45')
        if not available and ax is axes[0]:
            ax.text(.02, .02, 'No finite intraband data in the stored tables',
                    transform=ax.transAxes, fontsize=8, color='.35',
                    bbox=dict(facecolor='white', alpha=.8, edgecolor='none'))
        label_complex_axis(ax, part, r'\chi^{(2)}', one_units(rows))
    finalize_complex_figure(fig)
    return fig, axes


def main(argv=None):
    a = args_init(parser(__doc__).parse_args(argv))
    rows = write_or_read(a, 'decomposition', export)

    def no_candidates(_):
        raise MissingInput('No saved Stage D candidate spectrum')

    try:
        candidates = write_or_read(a, 'candidate_spectrum', no_candidates)
    except MissingInput:
        candidates = []
    rows = merge_candidate_intraband(rows, candidates)
    count = sum(np.isfinite(_complex(row, 'chi_intra_candidate')) for row in rows)
    if count:
        print(f'Intraband: {count} saved Stage D candidate samples paired by calculation, energy and complex references; operator remains candidate.')
    fig, _ = plot(rows, show_unresolved=a.show_unresolved, cmode=a.cmode, phase_floor=a.phase_floor)
    finish(a, fig, f'decomposition_{a.component}')


if __name__ == '__main__':
    run(main)
