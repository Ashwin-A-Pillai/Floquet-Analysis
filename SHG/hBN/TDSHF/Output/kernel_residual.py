#!/usr/bin/env python3
"""Read saved independent-exciton susceptibility and native nonlinear-source norms."""
from common import *
from complex_plot import parts,plot_series,label_complex_axis,make_complex_axes,finalize_complex_figure

def export(a):
    p=a.model_csv or a.csv_dir/'model.csv'; model=component_rows(read_csv(p),a); spec=saved_table(a,'spectrum');check_frame(spec)
    lookup={r['calc']:r for r in spec}; seen=set(); out=[]
    for r in model:
        calc=r['calc']; t=lookup.get(calc)
        if calc in seen or t is None or abs(num(r['photon_energy_eV'])-num(t['photon_energy_eV']))>1e-6 or r['chi_units']!=t['chi_units']: raise ValueError(f'Model/spectrum identity mismatch: {calc}')
        seen.add(calc); z=complex(num(r.get('chi_independent_exciton_real')),num(r.get('chi_independent_exciton_imag'))); total=complex(num(t['chi_floquet_total_real']),num(t['chi_floquet_total_imag']))
        diff=total-z
        if np.isfinite(z):
            stored=complex(num(r.get('model_discrepancy_real')),num(r.get('model_discrepancy_imag')))
            if not np.isclose(diff,stored,rtol=1e-8,atol=1e-24):raise ValueError(f'Inconsistent model difference: {calc}')
        k=num(r.get('kernel_residual_norm_au'))
        if np.isfinite(k) and (k<0 or not r.get('kernel_status','').startswith(('available','verified'))):raise ValueError(f'Uncertified kernel value: {calc}')
        out.append(dict(r,**complex_cols('chi_floquet_total',total),source_file=source(p,a)))
    return out

def plot_kernel(rows,ax=None):
    if ax is None:fig,ax=plt.subplots(figsize=(7,4.5))
    else:fig=ax.figure
    if not line(ax,rows,'kernel_residual_norm_au','Projected nonlinear source norm',ls='-.'):raise MissingInput('No certified native nonlinear-kernel samples')
    label_axis(ax,r'$\kappa(\omega_0)$ (Hartree)');return fig,ax

def plot_model(rows,axes=None,cmode='Polar',phase_floor=1e-12):
    if not any(np.isfinite(num(r.get('chi_independent_exciton_real'))) for r in rows):raise MissingInput('No saved independent-exciton model')
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,7),axes=axes)
    for ax,part in zip(axes,parts(cmode)):
        plot_series(ax,rows,'chi_floquet_total',part,'Total FLQ',scatter=True,phase_floor=phase_floor,s=15,color='tab:blue')
        plot_series(ax,rows,'chi_independent_exciton',part,'Independent-exciton model',phase_floor=phase_floor,ls='--',color='tab:orange')
        plot_series(ax,rows,'model_discrepancy',part,'Total − model (not kernel norm)',phase_floor=phase_floor,ls='-.',color='tab:green')
        label_complex_axis(ax,part,r'\chi^{(2)}',one_units(rows))
    finalize_complex_figure(fig)
    return fig,axes

def main():
    a=args_init(parser(__doc__).parse_args());rows=write_or_read(a,'model_kernel',export); count=0
    for f,stem,kwargs in [(plot_kernel,'kernel_residual',{}),(plot_model,'independent_model',dict(cmode=a.cmode,phase_floor=a.phase_floor))]:
        try:fig,_=f(rows,**kwargs);finish(a,fig,stem+'_'+a.component);count+=1
        except MissingInput as e: print('SKIP:',e)
    if count==0:raise MissingInput('Model/kernel CSV exported with availability statuses; no finite data to plot')
if __name__=='__main__':run(main)
