#!/usr/bin/env python3
"""Total, full saved-transition interband and independently available intraband."""
from common import *

def export(a):
    rows=saved_table(a,'spectrum');check_frame(rows);return [dict(r,source_file=source(a.csv_dir/'spectrum.csv',a)) for r in rows]

def plot(rows,axes=None,show_unresolved=False):
    if axes is None:fig,axes=plt.subplots(2,1,sharex=True,figsize=(8,6.5))
    else:fig=axes[0].figure
    any_intra=any(np.isfinite(num(r.get('chi_intra_direct_real'))) or np.isfinite(num(r.get('chi_intra_bilinear_real'))) for r in rows)
    for ax,part in zip(axes,['real','imag']):
        x,y=arrays(rows,'photon_energy_eV','chi_floquet_total_'+part);ax.scatter(x,y,s=16,label='Total FLQ',color='tab:blue',zorder=3)
        line(ax,rows,'chi_inter_full_'+part,'Interband (all saved transitions)',ls='--',color='tab:green')
        line(ax,rows,'chi_intra_direct_'+part,'Intraband (direct operator)',ls='-.',color='tab:red')
        line(ax,rows,'chi_intra_bilinear_'+part,'Intraband (leading bilinear approximation)',ls=':',color='tab:orange')
        if show_unresolved:line(ax,rows,'chi_unresolved_full_'+part,'Total − full interband (unassigned)',ls='-.',color='.45')
        if not any_intra: ax.text(.02,.02,'Intraband: operator not supplied',transform=ax.transAxes,fontsize=8,color='.35',bbox=dict(facecolor='white',alpha=.8,edgecolor='none'))
        label_axis(ax,('Re' if part=='real' else 'Im')+r' $\chi^{(2)}$ ('+one_units(rows)+')')
    return fig,axes

def main():
    a=args_init(parser(__doc__).parse_args());rows=write_or_read(a,'decomposition',export);fig,_=plot(rows,show_unresolved=a.show_unresolved);finish(a,fig,f'decomposition_{a.component}')
if __name__=='__main__':run(main)
