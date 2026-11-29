#!/usr/bin/env python3
"""Plot saved F-KS coefficients d_{kni}(eta), without refitting propagated orbitals."""
from common import *
from matplotlib.colors import LogNorm


def caches(a):
    root=a.branch_dir/a.calc/'PyFLQ'; q=load_npz(root/'quasienergies.npz'); f=load_npz(root/'fourier.npz')
    if str(q.get('schema',''))!='FLQ-four-scripts-1.0' or not json.loads(str(q['metadata_json'])).get('passed'): raise ValueError('Unvalidated quasienergy cache')
    if str(q['generation'])!=str(f['generation']): raise ValueError('Inconsistent Fourier/quasienergy cache generations')
    L=np.asarray(f['Lambda'],complex); active=np.asarray(q['active_bands'],int); basis=np.asarray(q['basis_bands'],int); h=np.asarray(f['harmonics'],int); mapping=np.asarray(q['mode_for_band'],int); k=np.asarray(q['kpoints_red'],float)
    if L.shape!=(len(k),len(active),len(h),len(basis)) or mapping.shape!=(len(k),len(active)) or np.any(np.sort(mapping,axis=1)!=np.arange(len(active))) or not np.isfinite(L).all() or len(set(h))!=len(h): raise ValueError('Invalid F-KS cache layout')
    return q,f,L,active,basis,h,mapping,k,root

def export(a):
    q,f,L,active,basis,h,mapping,k,root=caches(a)
    i=a.kpt-1; band=int(active[-1]) if a.initial_band is None else a.initial_band
    if not 0<=i<len(k) or band not in active: raise ValueError(f'kpt must be 1..{len(k)}, initial band in {active.tolist()}')
    mode=int(mapping[i,np.flatnonzero(active==band)[0]]); e=float(q['omega_au'])*HA_TO_EV; rows=[]
    for j,eta in enumerate(h):
        for b,x in zip(basis,L[i,mode,j]):
            rows.append(dict(calc=a.calc,kpt=a.kpt,k1=k[i,0],k2=k[i,1],k3=k[i,2],initial_band=band,mode=mode+1,basis_band=int(b),eta=-int(eta),eta_native=int(eta),photon_energy_eV=e,**complex_cols('Lambda',x),Lambda_abs2=abs(x)**2,convention='canonical exp(-i eta omega tau), native compact branch',source_generation=str(q['generation']),source_file=source(root/'fourier.npz',a)))
    return rows

def plot(rows,ax=None):
    if ax is None:fig,ax=plt.subplots(figsize=(8,4.8))
    else:fig=ax.figure
    eta=sorted({int(r['eta']) for r in rows}); bands=sorted({int(r['basis_band']) for r in rows}); lookup={(int(r['basis_band']),int(r['eta'])):num(r['Lambda_abs']) for r in rows}
    if len(lookup)!=len(rows) or len(lookup)!=len(eta)*len(bands): raise ValueError('Incomplete local F-KS grid')
    z=np.array([[lookup[b,h] for h in eta] for b in bands]); vmax=float(z.max())
    if vmax<=0:raise ValueError('Empty F-KS mode')
    floor=max(vmax*1e-12,1e-300); im=ax.imshow(np.ma.masked_less_equal(z,0),origin='lower',aspect='auto',norm=LogNorm(vmin=floor,vmax=vmax),cmap='viridis')
    ax.set_xticks(range(len(eta)),eta);ax.set_yticks(range(len(bands)),bands)
    r=rows[0]; ax.set(xlabel=r'Canonical Floquet sideband $\eta$',ylabel='KS basis band',title=f'{r["calc"]} | k={r["kpt"]}, initial band={r["initial_band"]}, mode={r["mode"]}')
    fig.colorbar(im,ax=ax,label=r'$|d_{kni}(\eta)|$ (amplitude)');return fig,ax

def bz_export(a):
    q,f,L,active,basis,h,mapping,k,root=caches(a); match=np.flatnonzero(-h==a.eta)
    if len(match)!=1:raise MissingInput(f'η={a.eta} not in saved sidebands {(-h).tolist()}')
    # No implicit use of local initial-band default for BZ: complete band/mode sums by default.
    v=L[:,:,int(match[0]),:]; resolved=a.initial_band is not None or a.basis_band is not None
    if resolved and not a.assume_band_covariance: raise ValueError('Resolved BZ projection needs sewing matrices; pass --assume-band-covariance only for a labelled diagnostic, or omit band selections')
    if a.initial_band is not None:
        if a.initial_band not in active:raise ValueError('Initial band not propagated')
        v=v[np.arange(len(k)),mapping[:,np.flatnonzero(active==a.initial_band)[0]],:][:,None,:]
    if a.basis_band is not None:
        if a.basis_band not in basis:raise ValueError('Basis band absent')
        v=v[:,:,np.flatnonzero(basis==a.basis_band)]
    idx=np.asarray(q['bz_to_ibz'],int);red=np.asarray(q['kpoints_full_red'],float);B=np.asarray(q['reciprocal_no2pi_bohr'],float)*2*np.pi/BOHR_TO_ANG
    if len(idx)!=len(red) or len(idx)==0 or np.any(idx<0) or np.any(idx>=len(k)):raise ValueError('Invalid BZ mapping')
    # Fold full mesh points to the Wigner-Seitz BZ. Verify the cell measure and containment.
    from itertools import product
    from scipy.spatial import Voronoi,ConvexHull
    axes=np.asarray(q['varying_axes'],int); dim=len(axes); b=B[axes]
    if dim not in (1,2,3):raise ValueError('Invalid dimensionality')
    u=b[0]/np.linalg.norm(b[0])
    if dim==1: frame=u[:,None]
    elif dim==2:
        n=np.cross(b[0],b[1]);n/=np.linalg.norm(n);frame=np.stack([u,np.cross(n,u)],axis=1)
    else: frame=np.eye(3)
    cell=b@frame; r0=(red+.5)%1-.5; cart0=r0@B
    if np.max(abs(cart0-cart0@frame@frame.T))>1e-6:raise ValueError('Mesh lies outside active reciprocal subspace')
    if dim==1:
        span=1; hull=None
    else:
        hull=None
        for span in range(1,5):
            shift=np.array(list(product(range(-span,span+1),repeat=dim))); vor=Voronoi(shift@cell)
            origin=np.flatnonzero(np.all(shift==0,axis=1))[0]; reg=vor.regions[vor.point_region[origin]]
            if not reg or -1 in reg:continue
            candidate=ConvexHull(vor.vertices[reg])
            if np.isclose(candidate.volume,abs(np.linalg.det(cell)),rtol=1e-7): hull=candidate;break
        if hull is None:raise ValueError('Cannot certify first BZ area/volume')
    # Use minimum-norm periodic representative; verify it is inside the certified cell.
    best=cart0.copy(); rbest=r0.copy(); bestnorm=np.sum(best**2,axis=1)
    for shiftvec in product(range(-max(2,span+1),max(2,span+1)+1),repeat=dim):
        delta=np.zeros(3);delta[axes]=shiftvec; cand=cart0+delta@B; norm=np.sum(cand**2,axis=1); replace=norm<bestnorm-1e-13
        best[replace]=cand[replace];rbest[replace]=r0[replace]+delta;bestnorm[replace]=norm[replace]
    plane=best@frame
    if hull is not None and np.max(plane@hull.equations[:,:dim].T+hull.equations[:,dim])>1e-7:raise ValueError('Folding did not reach first BZ; unsupported extreme skew cell')
    weight=(abs(v)**2).sum(axis=(1,2))[idx]
    return [dict(calc=a.calc,eta=a.eta,k1=r[0],k2=r[1],k3=r[2],kx=c[0],ky=c[1],kz=c[2],plot_x=p[0],plot_y=p[1] if len(p)>1 else 0.,dimension=dim,ibz_index=int(j)+1,weight=float(w),amplitude_norm=float(np.sqrt(w)),selection='band_resolved_covariance_assumed' if resolved else 'complete_saved_mode_and_band_sum',initial_band=a.initial_band or '',basis_band=a.basis_band or '',coordinate_convention='first BZ Wigner-Seitz; no scalar interpolation',source_generation=str(q['generation']),source_file=source(root/'fourier.npz',a)) for r,c,p,j,w in zip(rbest,best,plane,idx,weight)]

def plot_bz(rows,ax=None):
    dim=int(rows[0]['dimension']); v=np.array([num(r['weight']) for r in rows]); label='Σ|Λ|², compact gauge'
    if dim==3:
        if ax is None:fig=plt.figure(figsize=(7,5));ax=fig.add_subplot(111,projection='3d')
        else:fig=ax.figure
        s=ax.scatter(*[[num(r[k]) for r in rows] for k in ('kx','ky','kz')],c=v,s=18);ax.set(xlabel='kx (Å⁻¹)',ylabel='ky (Å⁻¹)',zlabel='kz (Å⁻¹)')
    else:
        if ax is None:fig,ax=plt.subplots(figsize=(7,5))
        else:fig=ax.figure
        s=ax.scatter([num(r['plot_x']) for r in rows],[num(r['plot_y']) for r in rows],c=v,s=24);ax.set(xlabel='Reciprocal plane coordinate 1 (Å⁻¹)',ylabel='Coordinate 2 (Å⁻¹)');ax.set_aspect('equal',adjustable='datalim')
    ax.set_title(f'{rows[0]["calc"]}, η={rows[0]["eta"]}: sampled first BZ');fig.colorbar(s,ax=ax,label=label);return fig,ax

def main():
    a=args_init(parser(__doc__).parse_args());stem=f'FKS_{a.calc}_k{a.kpt}_n{a.initial_band if a.initial_band is not None else "highest"}'
    p=a.data/(stem+'.csv')
    rows=write_or_read_path(a,p,export)
    fig,_=plot(rows);finish(a,fig,stem)
    if a.fks_bz:
        stem=f'FKS_BZ_{a.calc}_eta{a.eta}_n{a.initial_band or "all"}_i{a.basis_band or "all"}';p=a.data/(stem+'.csv')
        rows=write_or_read_path(a,p,bz_export)
        fig,_=plot_bz(rows);finish(a,fig,stem)
if __name__=='__main__':run(main)
