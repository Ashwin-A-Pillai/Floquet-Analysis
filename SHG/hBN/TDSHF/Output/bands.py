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


PHASE_THRESHOLD = 0.1  # retain the original conditioning guard


def phase_path(q, principal, mapping, ks0, active, bz, points, assoc, period, omega, align, gauge,
               method='auto', policy='mask'):
    """Interpolate unit-circle multipliers, optionally demodulated by the KS reference.

    Energies on original mesh nodes are unchanged modulo hbar*omega. The
    KS-relative interpolant is a diagnostic approximation between mesh nodes;
    it does not track eigenvectors or resolve an avoided crossing.
    """
    if method not in ('auto','absolute','ks-relative') or policy not in ('mask','error'):
        raise ValueError('Unknown phase interpolation method or policy')
    if method == 'ks-relative' and gauge != 'ks-connected':
        raise ValueError('KS-relative interpolation requires the ks-connected gauge')
    if not (np.isfinite(period) and period>0 and np.isfinite(omega) and omega>0):
        raise ValueError('Invalid Floquet period or photon energy')
    if not np.isfinite(principal).all() or not np.isfinite(ks0).all():
        raise ValueError('Nonfinite quasienergy or KS source')
    def absolute():
        return interpolate(q,np.exp(-1j*principal*period)[bz],points)
    def relative():
        reference=(ks0[:,active-1]+align)/HA_TO_EV
        return interpolate(q,np.exp(-1j*(principal-reference)*period)[bz],points)
    z_absolute=absolute()
    m_absolute=np.abs(z_absolute)
    if not np.isfinite(m_absolute).all(): raise ValueError('Nonfinite absolute interpolant')
    selected='absolute'
    z=z_absolute
    m_relative=None
    if method=='ks-relative' or (method=='auto' and gauge=='ks-connected' and np.any(m_absolute<PHASE_THRESHOLD)):
        zr=relative(); m_relative=np.abs(zr)
        if not np.isfinite(m_relative).all(): raise ValueError('Nonfinite KS-relative interpolant')
        # A single scheme for the whole path (never switch at individual points).
        # In auto mode prefer a reference-relative curve only if fewer points
        # are ill conditioned, or if equal coverage has better worst modulus.
        na=int(np.count_nonzero(m_absolute<PHASE_THRESHOLD))
        nr=int(np.count_nonzero(m_relative<PHASE_THRESHOLD))
        if method=='ks-relative' or nr<na or (nr==na and m_relative.min()>m_absolute.min()):
            z=zr; selected='ks-relative'
    modulus=np.abs(z); valid=modulus>=PHASE_THRESHOLD
    if policy=='error' and not np.all(valid):
        raise ValueError(f'Floquet phase interpolation nearly vanishes: min |z|={modulus.min():.6g}; refine the mesh')
    e=-np.angle(z)/period*HA_TO_EV
    if selected=='ks-relative':
        # reference on the path is E_KS+align. Subtract the same global offset
        # as the original ks-connected plotting convention.
        f=assoc+e
    elif gauge=='principal':
        f=e
    else:
        f=e+np.rint((assoc+align-e)/omega)*omega-align
    f=np.where(valid,f,np.nan)
    # Compare both schemes on path samples coinciding with the original mesh.
    # Integer Floquet-zone equivalence is checked without assuming a continuous
    # assignment between neighbouring modes.
    k=np.asarray(q['kpoints_full_red'],float); shape=np.asarray(q['grid_shape'],int)
    on_grid=np.all(abs((points-k[0])*shape-np.rint((points-k[0])*shape))<1e-7,axis=1)
    if np.any(on_grid):
        nodes=interpolate(q,(principal*HA_TO_EV)[bz],points[on_grid])
        displayed=f[on_grid]+(align if gauge=='ks-connected' else 0.)
        delta=(displayed-nodes+omega/2)%omega-omega/2
        if not np.isfinite(delta).all() or np.max(abs(delta))>1e-6:
            raise ValueError('Interpolated on-grid quasienergies violate Floquet-zone equivalence')
        node_error=float(np.max(abs(delta)))
    else: node_error=np.nan
    diagnostics=dict(method=selected,modulus=modulus,valid=valid,
        absolute_min=float(m_absolute.min()),relative_min=(float(m_relative.min()) if m_relative is not None else np.nan),
        on_grid_count=int(on_grid.sum()),on_grid_error_eV=node_error)
    return f,diagnostics


def export(a):
    root=a.branch_dir/a.calc/'PyFLQ'; saved=root/'plots/bands_path.npz'
    phase=None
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
        if bz.shape!=(len(q['kpoints_full_red']),) or np.any(bz<0) or np.any(bz>=len(ks0)): raise ValueError('Invalid BZ-to-IBZ mapping')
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
            f,phase=phase_path(q,principal,mapping,ks0,active,bz,points,assoc,period,omega,align,gauge,
                method=getattr(a,'phase_method','auto'),policy=getattr(a,'phase_policy','mask'))
            modulus=float(phase['modulus'].min())
            bad=int(np.count_nonzero(~phase['valid']))
            print(f"{a.calc}: {phase['method']} phase interpolation; absolute min={phase['absolute_min']:.6g}; "
                  f"selected min={modulus:.6g}; masked {bad}/{phase['valid'].size} mode/path samples")
            if bad: print('WARNING: gaps indicate ill-conditioned phase interpolation; not physical band gaps.')
        zero=float(q['ks_vbm_eV']) if a.energy_zero_eV is None else a.energy_zero_eV
    rows=[]
    for i,(k,d) in enumerate(zip(points,dist)):
        label=next((str(l) for t,l in zip(ticks,labels) if np.isclose(d,t,atol=1e-10,rtol=0)), '')
        base=dict(calc=a.calc,path_index=i,k1=k[0],k2=k[1],k3=k[2],distance_inv_ang=d,path_label=label,photon_energy_eV=omega,energy_zero_eV=zero,band_gauge=gauge,global_alignment_eV=align,reference_offset_median_eV=offset,minimum_multiplier_modulus=modulus,source_file=src,source_generation=generation)
        if phase is not None:
            base.update(phase_interpolation_method=phase['method'],phase_threshold=PHASE_THRESHOLD,
                absolute_minimum_multiplier_modulus=phase['absolute_min'],
                relative_minimum_multiplier_modulus=phase['relative_min'],
                on_grid_count=phase['on_grid_count'],on_grid_error_eV=phase['on_grid_error_eV'])
        for j,b in enumerate(kb):
            quality=dict(multiplier_modulus='',phase_status='not_applicable') if phase is not None else {}
            rows.append(dict(base,**quality,kind='KS',band=int(b),replica=0,energy_eV=ks[i,j],energy_relative_eV=ks[i,j]-zero))
        for j,b in enumerate(active):
            quality=(dict(multiplier_modulus=phase['modulus'][i,j],phase_status='valid_interpolant' if phase['valid'][i,j] else 'masked_low_modulus') if phase is not None else {})
            for m in range(-a.replicas,a.replicas+1): rows.append(dict(base,**quality,kind='Floquet',band=int(b),replica=m,energy_eV=f[i,j]+m*omega,energy_relative_eV=f[i,j]+m*omega-zero))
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
            else:
                ax.plot(x,y,ls='--',lw=1.15 if m==0 else .9,color='tab:blue',alpha=.95 if m==0 else .60,label='Floquet' if first else None)
                # Matplotlib breaks a curve at NaN. Preserve isolated valid nodes.
                finite=np.isfinite(y)
                isolated=finite & ~np.r_[False,finite[:-1]] & ~np.r_[finite[1:],False]
                if isolated.any(): ax.plot(x[isolated],y[isolated],'.',color='tab:blue',ms=3)
            first=False
    ticks=sorted({(float(r['distance_inv_ang']),r['path_label']) for r in rows if r['path_label']})
    if ticks:
        ax.set_xticks([x for x,_ in ticks],[s for _,s in ticks]); [ax.axvline(x,color='.7',lw=.6) for x,_ in ticks]
    r=rows[0]; title=f'{r["calc"]}: ℏω = {float(r["photon_energy_eV"]):.6f} eV ({r["band_gauge"]})'
    method=r.get('phase_interpolation_method')
    masked=sum(t.get('phase_status')=='masked_low_modulus' for t in rows if t['kind']=='Floquet' and int(t['replica'])==0)
    if method: title+=f'\n{method} phase interpolation'
    if masked: title+=f' — {masked} masked mode/path samples (not physical gaps)'
    ax.set(xlabel='k path',ylabel=f'Energy relative to {float(r["energy_zero_eV"]):.6g} eV (eV)',title=title); ax.legend(); return fig,ax


def main():
    p=parser(__doc__)
    p.add_argument('--phase-method',choices=['auto','absolute','ks-relative'],default='auto')
    p.add_argument('--phase-policy',choices=['mask','error'],default='mask')
    a=args_init(p.parse_args())
    if a.replicas<0: raise ValueError('Negative replica count')
    path=a.data/f'bands_{a.calc}.csv';
    rows=write_or_read_path(a,path,export)
    # Cached band coordinates/replicas are authoritative until --refresh.
    if any(r.get('calc')!=a.calc for r in rows): raise ValueError('Cached band calculation mismatch')
    fig,_=plot(rows);finish(a,fig,f'bands_{a.calc}')
if __name__=='__main__':run(main)
