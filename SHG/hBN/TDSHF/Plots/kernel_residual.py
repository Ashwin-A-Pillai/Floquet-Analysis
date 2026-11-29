#!/usr/bin/env python3
"""Read saved independent-exciton susceptibility and native nonlinear-source norms."""
from common import *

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
    label_axis(ax,r'$\|R_{\mathrm{NL}}^{(2)}\|$ (Hartree)');return fig,ax

def plot_model(rows,axes=None):
    if not any(np.isfinite(num(r.get('chi_independent_exciton_real'))) for r in rows):raise MissingInput('No saved independent-exciton model')
    if axes is None:fig,axes=plt.subplots(2,1,sharex=True,figsize=(7,6.5))
    else:fig=axes[0].figure
    for ax,part in zip(axes,['real','imag']):
        x,y=arrays(rows,'photon_energy_eV','chi_floquet_total_'+part);ax.scatter(x,y,s=15,label='Total FLQ')
        line(ax,rows,'chi_independent_exciton_'+part,'Independent-exciton model',ls='--');line(ax,rows,'model_discrepancy_'+part,'Total − model (not kernel norm)',ls='-.');label_axis(ax,part+' χ² ('+one_units(rows)+')')
    return fig,axes

def main():
    a=args_init(parser(__doc__).parse_args());rows=write_or_read(a,'model_kernel',export); count=0
    for f,stem in [(plot_kernel,'kernel_residual'),(plot_model,'independent_model')]:
        try:fig,_=f(rows);finish(a,fig,stem+'_'+a.component);count+=1
        except MissingInput as e: print('SKIP:',e)
    if count==0:raise MissingInput('Model/kernel CSV exported with availability statuses; no finite data to plot')
if __name__=='__main__':run(main)
