#!/usr/bin/env python3
"""Replot saved candidate intraband, independent-exciton, and kernel-source data."""
from common import *
from complex_plot import parts,rows_complex,plot_series,label_complex_axis,make_complex_axes,finalize_complex_figure


def susceptibility_units(rows,fallback=None):
    """Require stored or explicitly supplied units; never convert numerical data."""
    if any(r.get('chi_units') for r in rows):
        units=one_units(rows)
        if fallback is not None and fallback!=units:
            raise ValueError(f'Susceptibility unit mismatch: saved {units!r}, requested/inferred {fallback!r}; no conversion is performed')
        return units
    if fallback is None:
        raise MissingInput('Candidate susceptibility units are absent; supply --chi-units or a stored chi2_complex table with chi_units')
    return fallback


def plot_kernel(rows):
    fig,ax=plt.subplots(figsize=(8,4.8))
    fields=[('kernel_candidate_norm_au',r'$\kappa(\omega_0)$: projected source','-'),
            ('same_manifold_source_norm_au',r'$\kappa_{\mathrm{CC/VV}}$: same-manifold potential','--'),
            ('cross_manifold_source_norm_au',r'$\kappa_{\mathrm{CV/VC}}$: cross-manifold potential',':'),
            ('full_transition_source_norm_au',r'$\kappa_{\mathrm{full}}$: full transition space','-.')]
    for key,label,style in fields:
        e,value=arrays(rows,'photon_energy_eV',key)
        if np.any(value[np.isfinite(value)]<0):raise ValueError('Kernel-source norms must be nonnegative')
        if np.any(value>0):ax.plot(e,np.where(value>0,value,np.nan),ls=style,marker='.' if len(e)==1 else None,label=label)
    if not ax.lines:raise MissingInput('No positive saved candidate kernel-source norms')
    ax.set(yscale='log',title='Nonlinear source from the electron–hole kernel (candidate)')
    label_axis(ax,r'Kernel-source norm $\kappa(\omega_0)$ (Ha)')
    return fig,ax


def model_rows(rows):
    selected=[r for r in rows if r.get('status')=='candidate_TDA_model_using_unverified_overlap_M']
    if not selected:raise MissingInput('No saved candidate independent-exciton model with the expected status')
    return selected


def plot_model(rows,cmode='Polar',phase_floor=1e-12,chi_units=None):
    rows=model_rows(rows);units=susceptibility_units(rows,chi_units)
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,7))
    for ax,part in zip(axes,parts(cmode)):
        for key,style,label,color in [('raw_order2',':','Independent exciton, derivative order 2','tab:orange'),
                                      ('raw_order4','--','Independent exciton, derivative order 4','tab:green')]:
            subset=[r for r in rows if r['stencil']==key]
            plot_series(ax,subset,'chi_model',part,label,phase_floor=phase_floor,ls=style,color=color)
        reference=[r for r in rows if r['stencil']=='raw_order4']
        if not reference:reference=[r for r in rows if r['stencil']=='raw_order2']
        plot_series(ax,reference,'chi_total',part,'Total FLQ',scatter=True,phase_floor=phase_floor,s=13,color='tab:blue')
        label_complex_axis(ax,part,r'\chi^{(2)}',units)
    axes[0].set_title('Candidate independent-exciton model (uncertified M)')
    finalize_complex_figure(fig)
    return fig,axes


def plot_discrepancy(rows,cmode='Polar',phase_floor=1e-12,chi_units=None):
    rows=model_rows(rows);units=susceptibility_units(rows,chi_units)
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,7))
    for ax,part in zip(axes,parts(cmode)):
        for key,style,label in [('raw_order2',':','Derivative order 2'),('raw_order4','--','Derivative order 4')]:
            subset=[r for r in rows if r['stencil']==key]
            plot_series(ax,subset,'model_discrepancy',part,label,phase_floor=phase_floor,ls=style)
        label_complex_axis(ax,part,r'\Delta\chi^{(2)}',units)
    axes[0].set_title('Candidate independent-model discrepancy (all model omissions)')
    finalize_complex_figure(fig)
    return fig,axes


def plot_intra(rows,cmode='Polar',phase_floor=1e-12,chi_units=None):
    units=susceptibility_units(rows,chi_units)
    # Coherent reconstruction: transform the sum, never add magnitudes or phases.
    reconstruction=rows_complex(rows,'chi_inter_full')+rows_complex(rows,'chi_intra_candidate')
    combined=[dict(row,**complex_cols('chi_reconstructed',value)) for row,value in zip(rows,reconstruction)]
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,7))
    for ax,part in zip(axes,parts(cmode)):
        plot_series(ax,combined,'chi_total',part,'Total FLQ',scatter=True,phase_floor=phase_floor,s=14,color='tab:blue')
        for prefix,style,label,color in [('chi_inter_full','--','Full saved-transition interband','tab:green'),
                                         ('chi_intra_candidate',':','Candidate intraband','tab:orange'),
                                         ('chi_reconstructed','-.','Inter + candidate intra','tab:red')]:
            plot_series(ax,combined,prefix,part,label,phase_floor=phase_floor,ls=style,color=color)
        label_complex_axis(ax,part,r'\chi^{(2)}',units)
    axes[0].set_title('Candidate bilinear intraband reconstruction')
    finalize_complex_figure(fig)
    return fig,axes


def plot_cumulative(rows,calc,cmode='Polar',phase_floor=1e-12,chi_units=None):
    rows=[row for row in rows if row['calc']==calc]
    if not rows:raise MissingInput(f'No saved cumulative candidate intraband rows for {calc}')
    units=susceptibility_units(rows,chi_units)
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,7))
    for ax,part in zip(axes,parts(cmode)):
        plot_series(ax,rows,'chi',part,'Coherent candidate cumulative intraband',x='cutoff_eV',phase_floor=phase_floor,ls='-.',marker='.')
        label_complex_axis(ax,part,r'\chi_{\rm intra}^{(2)}(E_{\rm cut})',units,xlabel='Complete multiplet energy cutoff (eV)')
    axes[0].set_title(f'{calc}: ℏω₀={num(rows[0]["photon_energy_eV"]):.6f} eV; candidate, both pathway indices retained',fontsize=10)
    finalize_complex_figure(fig)
    return fig,axes


def load_saved(a,stem):
    def unavailable(_):
        raise MissingInput(f'No stored {stem}_{a.component} table in the selected data source')
    return write_or_read(a,stem,unavailable)


def main(argv=None):
    p=parser(__doc__)
    p.add_argument('--kind',choices=['all','spectra','cumulative'],default='all')
    p.add_argument('--chi-units',help='Actual units for legacy candidate tables without units; otherwise inferred from stored chi2_complex. No numerical conversion.')
    a=args_init(p.parse_args(argv));count=0
    units=a.chi_units
    try:units=susceptibility_units(load_saved(a,'chi2_complex'),units)
    except MissingInput:pass
    settings=dict(cmode=a.cmode,phase_floor=a.phase_floor,chi_units=units)
    tasks=[]
    if a.kind in ('all','spectra'):
        tasks=[('kernel_candidate',plot_kernel,'kernel_kappa',{}),
               ('independent_model_candidate',plot_model,'independent_model_candidate',settings),
               ('independent_model_candidate',plot_discrepancy,'model_discrepancy_candidate',settings),
               ('candidate_spectrum',plot_intra,'intra_candidate',settings)]
    if a.kind in ('all','cumulative'):
        tasks.append(('candidate_cumulative',plot_cumulative,f'intra_cumulative_candidate_{a.calc}',dict(settings,calc=a.calc)))
    for table,plotter,stem,kwargs in tasks:
        try:
            rows=load_saved(a,table);fig,_=plotter(rows,**kwargs);finish(a,fig,f'{stem}_{a.component}');count+=1
        except MissingInput as error:print('SKIP:',error)
    if count==0:raise MissingInput('No saved candidate data available for these plots')


if __name__=='__main__':run(main)
