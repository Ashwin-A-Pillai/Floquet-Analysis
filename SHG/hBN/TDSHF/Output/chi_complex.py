#!/usr/bin/env python3
"""Plot complex SHG in Polar or Cartesian form on the saved RT/Floquet grids."""
from common import *
from shg_data import read_shg,check_cached_shg
from resonance import load_overlay,overlay,strength_overlay
from complex_plot import parts,plot_series,label_complex_axis,make_complex_axes,finalize_complex_figure

def plot(rows,axes=None,resonances=(),cmode='Polar',phase_floor=1e-12):
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,8),axes=axes)
    methods=list(dict.fromkeys(r.get('method','TD-HSEX') for r in rows))
    for i,(ax,part) in enumerate(zip(axes,parts(cmode))):
        for method in methods:
            color='tab:orange' if method=='IPA' else 'tab:blue'
            for src,lab in [('real_time','RT'),('floquet','FLQ')]:
                rr=[r for r in rows if r['source']==src and r.get('method','TD-HSEX')==method]
                style=dict(s=15,marker='x' if method=='IPA' else 'o',zorder=3) if src=='floquet' else dict(lw=1.4,ls='-')
                plot_series(ax,rr,'chi_total',part,f'{method}-{lab}',scatter=src=='floquet',phase_floor=phase_floor,color=color,**style)
        label_complex_axis(ax,part,r'\chi^{(2)}',one_units(rows))
        if ax.name!='polar':
            # Resonance energies mark the spectrum's energy axis, not angles.
            overlay(ax,resonances,legend=i==0)
    finalize_complex_figure(fig)
    return fig,axes

def main():
    a=args_init(parser(__doc__).parse_args()); rows=write_or_read(a,'chi2_complex',read_shg)
    check_cached_shg(rows,a)
    fig,_=plot(rows,resonances=load_overlay(a),cmode=a.cmode,phase_floor=a.phase_floor); finish(a,fig,f'chi2_complex_{a.component}')
if __name__=='__main__': run(main)
