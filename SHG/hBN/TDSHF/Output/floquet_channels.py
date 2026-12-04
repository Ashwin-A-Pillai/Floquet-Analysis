#!/usr/bin/env python3
"""Export saved optical channel allocations; optionally read bare orbital weights separately."""
from common import *

def optical(a):
    p=a.csv_dir/'channels.csv';r=saved_table(a,'channels')
    return [dict(t,source_file=source(p,a)) for t in r]

def orbital(a):
    """Simple BZ-weighted sum |Lambda|^2 over ALL saved modes and basis bands.

    This is an orbital diagnostic, not a density, exciton population, or SHG allocation.
    """
    rows=[]
    for p in sorted(a.branch_dir.glob('FLQ_*/PyFLQ/fourier.npz')):
        q=load_npz(p.parent/'quasienergies.npz'); f=load_npz(p)
        if str(q['generation'])!=str(f['generation']):raise ValueError(f'Cache generation mismatch: {p}')
        if not json.loads(str(q['metadata_json'])).get('passed'):raise ValueError(f'Unvalidated cache: {p}')
        L=f['Lambda']; eta=np.asarray(f['harmonics'],int); idx=np.asarray(q['bz_to_ibz'],int)
        if L.ndim!=4 or L.shape[2]!=len(eta) or np.any(idx<0) or np.any(idx>=L.shape[0]) or len(idx)==0:raise ValueError(f'Invalid Lambda layout: {p}')
        values=(abs(L)**2).sum(axis=(1,3)); w=values[idx].mean(axis=0); total=float(w.sum())
        if not np.isfinite(total) or total<=0:raise ValueError(f'Invalid sideband norm: {p}')
        e=float(q['omega_au'])*HA_TO_EV
        for h,v in zip(eta,w): rows.append(dict(calc=p.parent.parent.name,photon_energy_eV=e,eta=-int(h),eta_native=int(h),orbital_weight=v,orbital_fraction=v/total,convention='canonical exp(-i eta omega tau); native compact gauge',source_generation=str(q['generation']),source_file=source(p,a)))
    if not rows: raise MissingInput('No saved Fourier orbital caches')
    return rows

def plot(rows,key,ax=None):
    if ax is None:fig,ax=plt.subplots(figsize=(7,4.5))
    else:fig=ax.figure
    for i,eta in enumerate((-2,-1,0)):
        line(ax,[r for r in rows if int(r['eta'])==eta],key,rf'$\eta={eta}$',ls=[':','-.','--'][i])
    if key=='norm_fraction':
        rr=list({r['calc']:r for r in rows}.values());line(ax,rr,'outside_three_sector_norm_fraction','All other η (combined)',ls='-.',color='.4')
    else:
        by={}
        for r in rows:
            if int(r['eta']) not in (-2,-1,0):
                b=by.setdefault(r['calc'],dict(photon_energy_eV=r['photon_energy_eV'],other=0.));b['other']+=num(r[key])
        line(ax,list(by.values()),'other','All other η (combined)',ls='-.',color='.4')
    label_axis(ax,'Optical channel norm fraction' if key=='norm_fraction' else r'Orbital $|\Lambda|^2$ fraction');return fig,ax

def main():
    a=args_init(parser(__doc__).parse_args());ok=False
    try:
        r=write_or_read(a,'optical_channels',optical);fig,_=plot(r,'norm_fraction');finish(a,fig,f'optical_channels_{a.component}');ok=True
    except MissingInput as e: print('SKIP optical channel plot:',e)
    if a.orbital:
        try:
            r=write_or_read(a,'orbital_channels',orbital);fig,_=plot(r,'orbital_fraction');finish(a,fig,f'orbital_channels_{a.component}');ok=True
        except MissingInput as e: print('SKIP orbital weight plot:',e)
    if not ok: raise MissingInput('No available channel data')
if __name__=='__main__':run(main)
