#!/usr/bin/env python3
"""Plot saved Floquet quasienergies against unmodified KS bands on a supplied k path."""
from common import *


def interpolate(q,values,points):
    from scipy.interpolate import RegularGridInterpolator
    k=np.asarray(q['kpoints_full_red'],float); shape=np.asarray(q['grid_shape'],int)
    axes=np.asarray(q['varying_axes'],int); ref=k[0]
    ix=np.rint((k-ref)*shape).astype(int)%shape
    if len(k)!=np.prod(shape) or len(np.unique(ix,axis=0))!=len(k): raise ValueError('Incomplete or duplicate full k mesh')
    if np.max(abs((k-ref)*shape-np.rint((k-ref)*shape)))>1e-4: raise ValueError('Nonuniform k mesh')
    values=np.asarray(values); cube=np.empty(tuple(shape)+values.shape[1:],dtype=values.dtype); cube[tuple(ix.T)]=values
    for i in sorted(set(range(3))-set(axes),reverse=True): cube=np.take(cube,0,axis=i)
    for i in set(range(3))-set(axes):
        if np.max(abs((points[:,i]-ref[i]+.5)%1-.5))>1e-6: raise ValueError('Path leaves the sampled plane')
    padded=np.pad(cube,[(0,1)]*len(axes)+[(0,0)]*(values.ndim-1),mode='wrap')
    query=np.mod(points-ref,1)[:,axes]*shape[axes]
    return RegularGridInterpolator(tuple(np.arange(shape[i]+1) for i in axes),padded,bounds_error=True)(query)


def export(a):
    root=a.branch_dir/a.calc/'PyFLQ'; saved=root/'plots/bands_path.npz'
    if not a.ibz:
        # The original FLQPlot cache records the precise path and displayed energies.
        b=load_npz(saved); points=b['points_red']; dist=b['distance_inv_ang']; ticks=b['tick_positions']; labels=b['tick_labels']; ks=b['ks_energies_eV']; f=b['energies_eV']; active=b['active_bands']; kb=b['ks_bands']; zero=float(b['energy_reference_eV']); align=float(b['global_phase_reference_offset_eV']); gauge=str(b['gauge']); modulus=float(b.get('minimum_multiplier_modulus',np.nan)); omega=float(load_npz(root/'quasienergies.npz')['omega_au'])*HA_TO_EV
        src=source(saved,a); generation='not_recorded_in_original_bands_path'; offset=align
        print('Using precomputed band path; its generation is not recorded. Supply --ibz for generation-checked cache interpolation.')
    else:
        q=load_npz(root/'quasienergies.npz'); gauge=a.band_gauge
        if str(q.get('schema',''))!='FLQ-four-scripts-1.0' or not json.loads(str(q['metadata_json'])).get('passed'): raise ValueError('Unvalidated or unsupported quasienergy cache')
        generation=str(q['generation']); src=source(root/'quasienergies.npz',a)
        raw=read_csv(a.ibz); labels=[r['Label'].replace('GAMMA','Γ') for r in raw]; labels=['Γ' if s=='G' else s for s in labels]; vertices=np.array([[float(r[k]) for k in ('k1','k2','k3')] for r in raw]);
        if len(vertices)<2 or a.path_points<2: raise ValueError('Need >=2 path vertices and points per segment')
        B=q['reciprocal_no2pi_bohr']*2*np.pi/BOHR_TO_ANG; pieces=[]; dd=[]; ticks=[0.]; d=0.
        for v,w in zip(vertices[:-1],vertices[1:]):
            L=np.linalg.norm((w-v)@B)
            if L<=0: raise ValueError('Repeated adjacent path vertex')
            pieces.append(np.linspace(v,w,a.path_points,endpoint=False)); dd.extend(d+np.arange(a.path_points)*L/a.path_points); d+=L; ticks.append(d)
        points=np.vstack([*pieces,vertices[-1:]]); dist=np.r_[dd,d]; ticks=np.array(ticks)
        active=np.asarray(q['active_bands'],int); mapping=np.asarray(q['mode_for_band'],int); ks0=np.asarray(q['ks_energies_eV'],float); bz=np.asarray(q['bz_to_ibz'],int)
        if mapping.shape!=(len(ks0),len(active)) or np.any(np.sort(mapping,axis=1)!=np.arange(len(active))): raise ValueError('Invalid saved mode assignment')
        lo=a.ks_band_min if a.ks_band_min is not None else int(q['basis_bands'][0]); hi=a.ks_band_max if a.ks_band_max is not None else int(q['basis_bands'][-1]); kb=np.arange(lo,hi+1)
        if lo<1 or hi>ks0.shape[1] or hi<lo: raise ValueError('Invalid KS band window')
        ks=interpolate(q,ks0[bz][:,kb-1],points); assoc=interpolate(q,ks0[bz][:,active-1],points)
        period=float(q['period_au']); omega=float(q['omega_au'])*HA_TO_EV; principal=np.take_along_axis(q['epsilon_principal_au'].real,mapping,axis=1)
        residual=(principal*HA_TO_EV-ks0[:,active-1]+omega/2)%omega-omega/2
        offset=float(np.median(residual)); align=offset if a.floquet_align=='global' and gauge=='ks-connected' else 0.
        if gauge=='compact':
            fq=load_npz(root/'fourier.npz')
            if str(fq['generation'])!=generation: raise ValueError('Fourier and quasienergy generations differ')
            eps=np.take_along_axis(fq['epsilon_compact_au'].real,mapping,axis=1); f=interpolate(q,(eps*HA_TO_EV)[bz],points); modulus=np.nan
            print('WARNING: compact integer gauge interpolation can introduce artificial crossings.')
        else:
            z=interpolate(q,np.exp(-1j*principal*period)[bz],points); modulus=float(np.min(abs(z)))
            if modulus<0.1: raise ValueError('Floquet phase interpolation nearly vanishes; refine the mesh')
            e=-np.angle(z)/period*HA_TO_EV
            f=e if gauge=='principal' else e+np.rint((assoc+align-e)/omega)*omega-align
        zero=float(q['ks_vbm_eV']) if a.energy_zero_eV is None else a.energy_zero_eV
    rows=[]
    for i,(k,d) in enumerate(zip(points,dist)):
        label=next((str(l) for t,l in zip(ticks,labels) if np.isclose(d,t,atol=1e-10,rtol=0)), '')
        base=dict(calc=a.calc,path_index=i,k1=k[0],k2=k[1],k3=k[2],distance_inv_ang=d,path_label=label,photon_energy_eV=omega,energy_zero_eV=zero,band_gauge=gauge,global_alignment_eV=align,reference_offset_median_eV=offset,minimum_multiplier_modulus=modulus,source_file=src,source_generation=generation)
        for j,b in enumerate(kb): rows.append(dict(base,kind='KS',band=int(b),replica=0,energy_eV=ks[i,j],energy_relative_eV=ks[i,j]-zero))
        for j,b in enumerate(active):
            for m in range(-a.replicas,a.replicas+1): rows.append(dict(base,kind='Floquet',band=int(b),replica=m,energy_eV=f[i,j]+m*omega,energy_relative_eV=f[i,j]+m*omega-zero))
    return rows


def plot(rows,ax=None):
    if ax is None: fig,ax=plt.subplots(figsize=(8,5.5))
    else: fig=ax.figure
    for kind in ['KS','Floquet']:
        first=True
        for band,m in sorted({(int(r['band']),int(r['replica'])) for r in rows if r['kind']==kind}):
            rr=[r for r in rows if r['kind']==kind and int(r['band'])==band and int(r['replica'])==m]
            x,y=arrays(rr,'distance_inv_ang','energy_relative_eV')
            if kind=='KS': ax.plot(x,y,color='tab:red',lw=1.2,label=kind if first else None)
            else: ax.plot(x,y,ls='--',lw=1.15 if m==0 else .9,color='tab:blue',alpha=.95 if m==0 else .60,label='Floquet' if first else None)
            first=False
    ticks=sorted({(float(r['distance_inv_ang']),r['path_label']) for r in rows if r['path_label']})
    if ticks:
        ax.set_xticks([x for x,_ in ticks],[s for _,s in ticks]); [ax.axvline(x,color='.7',lw=.6) for x,_ in ticks]
    r=rows[0]; ax.set(xlabel='k path',ylabel=f'Energy relative to {float(r["energy_zero_eV"]):.6g} eV (eV)',title=f'{r["calc"]}: ℏω = {float(r["photon_energy_eV"]):.6f} eV ({r["band_gauge"]})'); ax.legend(); return fig,ax


def main():
    a=args_init(parser(__doc__).parse_args())
    if a.replicas<0: raise ValueError('Negative replica count')
    path=a.data/f'bands_{a.calc}.csv';
    rows=write_or_read_path(a,path,export)
    # Cached band coordinates/replicas are authoritative until --refresh.
    if any(r.get('calc')!=a.calc for r in rows): raise ValueError('Cached band calculation mismatch')
    fig,_=plot(rows);finish(a,fig,f'bands_{a.calc}')
if __name__=='__main__':run(main)
