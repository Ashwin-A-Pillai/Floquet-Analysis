#!/usr/bin/env python3
"""Export and plot real/imaginary SHG (native RT and Floquet grids)."""
from common import *
from shg_data import read_shg,plot_part,check_cached_shg
from resonance import load_overlay,overlay,strength_overlay

def plot(rows,axes=None,resonances=()):
    if axes is None: fig,axes=plt.subplots(2,1,sharex=True,figsize=(7,7))
    else: fig=axes[0].figure
    for i,(ax,key) in enumerate(zip(axes,['chi_total_real','chi_total_imag'])):
        plot_part(ax,rows,key); overlay(ax,resonances,legend=i==0)
    return fig,axes

def main():
    a=args_init(parser(__doc__).parse_args()); rows=write_or_read(a,'chi2_complex',read_shg)
    check_cached_shg(rows,a)
    fig,_=plot(rows,resonances=load_overlay(a)); finish(a,fig,f'chi2_complex_{a.component}')
if __name__=='__main__': run(main)
