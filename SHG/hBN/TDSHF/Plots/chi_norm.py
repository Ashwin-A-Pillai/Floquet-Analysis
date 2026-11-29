#!/usr/bin/env python3
"""Export and plot |chi^(2)|, not its square."""
from common import *
from shg_data import read_shg,plot_part,check_cached_shg
from resonance import load_overlay,overlay,strength_overlay

def plot(rows,ax=None,resonances=()):
    if ax is None: fig,ax=plt.subplots(figsize=(7,4.5))
    else: fig=ax.figure
    plot_part(ax,rows,'chi_total_abs'); overlay(ax,resonances,legend=True); strength_overlay(ax,resonances); return fig,ax

def main():
    a=args_init(parser(__doc__).parse_args()); rows=write_or_read(a,'chi2_norm',read_shg)
    check_cached_shg(rows,a)
    fig,_=plot(rows,resonances=load_overlay(a)); finish(a,fig,f'chi2_norm_{a.component}')
if __name__=='__main__': run(main)
