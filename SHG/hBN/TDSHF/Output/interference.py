#!/usr/bin/env python3
"""Coherent exciton and optical momentum interference from saved SHG tables.

No new electronic-structure calculation. Matrix = Re[chi_G chi_G'*]; all
retained multiplets included. A missing BZ snapshot leaves momentum metrics NaN,
never fabricated from an integrated susceptibility. Readable CSVs are optional.
"""
from __future__ import annotations
import argparse
import csv
import json
import os
import re
import tempfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from data_store import load_table


def require(ok, message):
    if not ok:
        raise ValueError(message)


def cvalue(row, prefix):
    return complex(float(row[prefix+'_real']), float(row[prefix+'_imag']))


def close(a, b, label, rtol=1e-8, atol=1e-24):
    a, b = np.asarray(a), np.asarray(b)
    require(a.shape == b.shape and np.allclose(a, b, rtol=rtol, atol=atol), f'{label}: saved values do not match')


def ratio(numerator, denominator):
    n, d = np.broadcast_arrays(numerator, denominator)
    return np.divide(n, d, out=np.full(n.shape, np.nan, dtype=float), where=d > 0)


def coherence(x, axis=-1):
    """Scalar coherent/local norm ratio (for complex optical summands)."""
    return ratio(abs(x.sum(axis=axis)), abs(x).sum(axis=axis))


def matrix(chi):
    """Last axis indexes groups. Off-diagonal terms counted twice in sum."""
    return np.real(chi[..., :, None] * chi[..., None, :].conj())


def read_optical(data, component):
    rows = [r for r in load_table(data, 'exciton_spectra_'+component)
            if r['level'] == 'group' and r['component'] == component]
    require(bool(rows), 'No group-resolved optical amplitudes in selected data')
    frame = {r['basis_frame_id'] for r in rows}
    units = {r['chi_units'] for r in rows}
    require(len(frame)==len(units)==1 and '' not in frame and '' not in units,
            'Expected one explicit BSE frame and susceptibility unit')
    by = {}
    labels, members, energies = {}, {}, {}
    for r in rows:
        g, c = r['group_id'], r['calc']
        m = tuple(sorted(map(int, r['group_members'].split(';'))))
        energy = float(r['group_energy_eV'])
        require(m and len(m)==len(set(m)), f'Invalid multiplet membership: {g}')
        if g in members:
            require(members[g]==m and abs(energies[g]-energy)<1e-6, f'Multiplet changed: {g}')
        members[g]=m; energies[g]=energy; labels[g]=r.get('group_label',g)
        require(g not in by.setdefault(c,{}), f'Duplicate group {g} at {c}')
        by[c][g]=r
    gids = sorted(members, key=lambda g:(energies[g],g))
    # Group sum must be compared to the saved selected interband response.
    drows = load_table(data, 'decomposition_'+component)
    decomp = {r['calc']:r for r in drows if r['component']==component}
    require(len(decomp)==len(drows) and set(by)==set(decomp), 'Optical/decomposition frequency coverage mismatch')
    calcs=sorted(by, key=lambda c:float(decomp[c]['photon_energy_eV']))
    e=np.array([float(decomp[c]['photon_energy_eV']) for c in calcs])
    require(np.all(np.isfinite(e)) and np.all(np.diff(e)>0),'Non-increasing photon-energy grid')
    chi=np.empty((len(calcs),len(gids)), complex)
    total=np.empty(len(calcs), complex); full=total.copy(); sel=total.copy()
    gen=[]
    for i,c in enumerate(calcs):
        d=decomp[c]; rr=by[c]
        require(set(rr)==set(gids), f'Incomplete group coverage: {c}')
        require(d['basis_frame_id'] in frame and d['chi_units'] in units, f'Frame/units mismatch: {c}')
        require(all(abs(float(r['photon_energy_eV'])-e[i])<1e-6 for r in rr.values()), f'Energy mismatch: {c}')
        chi[i]=[cvalue(rr[g],'chi_inter') for g in gids]
        sel[i]=cvalue(d,'chi_inter_selected'); full[i]=cvalue(d,'chi_inter_full')
        total[i]=cvalue(d,'chi_floquet_total'); gen.append(d['source_generation'])
    require(np.isfinite(chi).all() and np.isfinite(total).all() and np.isfinite(full).all(), 'Nonfinite optical amplitudes')
    close(chi.sum(axis=1),sel,'Group/selected interband closure')
    I=matrix(chi); diagonal=np.sum(abs(chi)**2,axis=1)
    close(I.sum(axis=(1,2)),abs(sel)**2,'Interference double sum',rtol=1e-8,atol=1e-30)
    return dict(calcs=np.array(calcs),photon_energy_eV=e, group_ids=np.array(gids),
                group_labels=np.array([labels[g] for g in gids]),
                group_members=np.array([';'.join(map(str,members[g])) for g in gids]),
                group_energy_eV=np.array([energies[g] for g in gids]),
                basis_frame_id=np.array(frame.pop()),chi_units=np.array(units.pop()),
                source_generation=np.array(gen),chi_group=chi,chi_selected=sel,
                chi_full=full,chi_total=total,interference_matrix=I, incoherent_group_sum=diagonal,
                normalized_matrix=ratio(I,diagonal[:,None,None]),
                group_optical_coherence=coherence(chi))


def archives(path):
    p=Path(path).expanduser()
    if p.is_file(): return [p]
    for f in (p/'bz_maps.npz',p/'Data/bz_maps.npz'):
        if f.is_file():return [f]
    files=sorted(p.glob('FLQ_*/Data/bz_maps.npz'))
    require(bool(files), f'No BZ archives at {p}')
    return files


def attach_momentum(out, path, component, wanted):
    """Join by calculation, energy, BSE frame, generation, membership and chi."""
    calcs=list(map(str,out['calcs'])); gids=list(map(str,out['group_ids']))
    n=len(calcs); ng=len(gids); comp='xyz'.index(component)
    shape=(n,2,ng)
    out.update(harmonic_orders=np.array([1,2]),momentum_available=np.zeros(n,bool),
               integrated_X_norm=np.full(shape,np.nan),local_X_norm_sum=np.full(shape,np.nan),
               X_coherence=np.full(shape,np.nan),signed_constructive_pct=np.full(shape,np.nan),
               signed_destructive_pct=np.full(shape,np.nan),
               group_k_optical_coherence=np.full((n,ng),np.nan),
               full_k_optical_coherence=np.full(n,np.nan),selected_k_optical_coherence=np.full(n,np.nan))
    checks=[]; sources=[]; ref_geometry=None; idx={c:i for i,c in enumerate(calcs)}
    for p in archives(path):
        with np.load(p,allow_pickle=False) as z:
            require(str(z['schema'])=='SHG-momentum-1',f'Unexpected BZ schema: {p}')
            zzcalcs=list(map(str,z['calcs'])); require(len(set(zzcalcs))==len(zzcalcs),'Duplicate BZ labels')
            selected=[(j,c) for j,c in enumerate(zzcalcs) if c in wanted]
            if not selected:continue
            require(str(z['bse_frame_id'])==str(out['basis_frame_id']),'BZ/optical frame mismatch')
            zg=list(map(str,z['group_ids'])); require(set(zg)==set(gids) and len(zg)==ng,'BZ/optical group mismatch')
            gi=[zg.index(g) for g in gids]; mask=z['group_mask'][gi]; states=z['states']
            require(np.all(mask.sum(axis=0)==1), 'Groups must partition all retained states')
            for g,m in zip(gids,mask):
                i=gids.index(g); require(tuple(sorted(map(int,states[m])))==tuple(map(int,out['group_members'][i].split(';'))), f'BZ membership mismatch: {g}')
            close(z['group_energy_eV'][gi],out['group_energy_eV'],'BZ group energies',atol=1e-6)
            orders=list(map(int,z['harmonic_orders'])); require(all(h in orders for h in [1,2]),'Missing harmonic 1 or 2')
            hi=[orders.index(h) for h in [1,2]]
            geom=(z['k_reduced'],z['k_weights'],z['reciprocal_Ainv'])
            if ref_geometry is None:ref_geometry=geom
            else:
                for a,b in zip(geom,ref_geometry):close(a,b,'BZ grid consistency',atol=1e-10)
            require(abs(geom[1].sum()-1)<1e-8,'BZ quadrature weights are not normalized')
            meta=json.loads(str(z['metadata_json']))
            require(meta.get('harmonics')=='rho(t0+tau)=sum_n rho[n] exp(-i n omega tau)', 'Unexpected harmonic convention')
            sources.append(str(p))
            # Load compressed fields only once per archive.
            x_all=z['x_by_k']; X_all=z['X']; cgk=z['chi_inter_group_k_xyz']; cfk=z['chi_inter_full_k_xyz']; csk=z['chi_inter_selected_k_xyz']
            saved_cg=z['chi_inter_group_xyz']; saved_cf=z['chi_inter_full_xyz']; saved_cs=z['chi_inter_selected_xyz']; saved_tot=z['chi_native_xyz']; proj=z['optical_projector']; generations=z['source_generation']; ez=z['photon_energy_eV']
            for j,c in selected:
                require(c in idx,f'BZ calculation {c} missing from optical scan')
                i=idx[c]; require(not out['momentum_available'][i],f'Duplicate BZ snapshot: {c}')
                require(abs(float(ez[j])-out['photon_energy_eV'][i])<1e-6, f'BZ energy mismatch: {c}')
                require(str(generations[j])==out['source_generation'][i],f'BZ source generation mismatch: {c}')
                require(np.linalg.norm(proj[j,comp])>1e-14, f'Optical component removed by projector: {component}')
                x=x_all[j,hi]; X=X_all[j,hi]; require(np.isfinite(x).all() and np.isfinite(X).all(),'Nonfinite momentum coherences')
                close(x.sum(axis=-1),X,f'{c} momentum sum of X',atol=1e-18)
                zk=cgk[j,comp,gi]; fk=cfk[j,comp]; sk=csk[j,comp]
                require(np.isfinite(zk).all() and np.isfinite(fk).all() and np.isfinite(sk).all(), 'Nonfinite optical BZ summands')
                close(zk.sum(axis=-1),saved_cg[j,comp,gi],f'{c} group momentum optical sum')
                close(saved_cg[j,comp,gi],out['chi_group'][i],f'{c} BZ group optical sum vs table')
                close(fk.sum(),saved_cf[j,comp],f'{c} full optical momentum sum')
                close(saved_cf[j,comp],out['chi_full'][i],f'{c} BZ full optical sum vs table')
                close(zk.sum(axis=0),sk,f'{c} selected k sum')
                close(sk.sum(),saved_cs[j,comp],f'{c} selected optical momentum sum')
                close(saved_cs[j,comp],out['chi_selected'][i],f'{c} BZ selected sum vs table')
                close(saved_tot[j,comp],out['chi_total'][i],f'{c} BZ total vs table')
                out['group_k_optical_coherence'][i]=coherence(zk)
                out['full_k_optical_coherence'][i]=coherence(fk)
                out['selected_k_optical_coherence'][i]=coherence(sk)
                for g,m in enumerate(mask):
                    vec=x[:,m,:]; amp=X[:,m]
                    norm=np.linalg.norm(amp,axis=1); local=np.linalg.norm(vec,axis=1).sum(axis=1)
                    out['integrated_X_norm'][i,:,g]=norm
                    out['local_X_norm_sum'][i,:,g]=local
                    out['X_coherence'][i,:,g]=ratio(norm,local)
                    signed=np.real(np.sum(amp[:,:,None].conj()*vec,axis=1))
                    # Undefined at zero coherent norm; never clip large signed values.
                    out['signed_constructive_pct'][i,:,g]=100*ratio(np.maximum(signed,0).sum(axis=1),norm**2)
                    out['signed_destructive_pct'][i,:,g]=100*ratio(np.minimum(signed,0).sum(axis=1),norm**2)
                out['momentum_available'][i]=True
                err=float(np.linalg.norm(x.sum(axis=-1)-X)/max(np.linalg.norm(X),1e-300))
                checks.append((c,err))
    for field in ('X_coherence','group_k_optical_coherence','full_k_optical_coherence','selected_k_optical_coherence','group_optical_coherence'):
        a=out[field]; finite=a[np.isfinite(a)]
        require(np.all((finite>=0)&(finite<=1+1e-8)),f'Triangle-inequality check failed: {field}')
    out['bz_sources']=np.array(sources,dtype=str)
    out['momentum_sum_relative_error']=np.full(n,np.nan)
    for c,err in checks:out['momentum_sum_relative_error'][idx[c]]=err
    require(np.any(out['momentum_available']), 'No requested BZ snapshots were found')
    print(f'Matched momentum snapshots: {int(out["momentum_available"].sum())}/{n} stored frequencies')
    return out


def add_pair(out,pair,phase_floor):
    gids=list(out['group_ids']); require(len(pair)==2 and pair[0]!=pair[1] and set(pair)<=set(gids),'Choose two different saved group IDs')
    a,b=[out['chi_group'][:,gids.index(g)] for g in pair]
    d=abs(a)**2+abs(b)**2; cross=2*np.real(a*b.conj()); scale=max(float(abs(a).max()),float(abs(b).max()),1e-300)
    phase=np.where((abs(a)>phase_floor*scale)&(abs(b)>phase_floor*scale),np.angle(a*b.conj()),np.nan)
    out.update(pair_ids=np.array(pair),pair_amplitude_sum=a+b,pair_incoherent_sum=d,
               pair_cross_term=cross,pair_interference=ratio(cross,d),pair_relative_phase_rad=phase)
    close(abs(a+b)**2,d+cross,'Pair intensity identity',atol=1e-30)


def add_model(out,data,component):
    rows=[r for r in load_table(data,'independent_model_candidate_'+component) if r['stencil']=='raw_order4']
    if not rows:return
    by={r['calc']:r for r in rows}; require(len(by)==len(rows),'Duplicate fourth-order candidate model rows')
    vals=np.full(len(out['calcs']),np.nan+1j*np.nan)
    for i,c in enumerate(out['calcs']):
        if c not in by:continue
        r=by[c];require(r['status']=='candidate_TDA_model_using_unverified_overlap_M',f'Unexpected model status: {c}')
        require(abs(float(r['photon_energy_eV'])-out['photon_energy_eV'][i])<1e-6,f'Model energy mismatch: {c}')
        close(cvalue(r,'chi_total'),out['chi_total'][i],f'{c} candidate-model total reference')
        vals[i]=cvalue(r,'chi_model')
    out['chi_independent_model_candidate_order4']=vals


def save_fig(fig,out,stem,formats):
    for fmt in formats:
        p=out/(stem+'.'+fmt);fig.savefig(p,dpi=210,bbox_inches='tight');print('Image:',p)
    plt.close(fig)


def save_data(out,data,component,verb):
    out.mkdir(parents=True,exist_ok=True)
    dest=out/f'interference_{component}.npz'
    fd,tmp=tempfile.mkstemp(dir=out,suffix='.npz');os.close(fd)
    try:
        np.savez_compressed(tmp,**data);os.replace(tmp,dest)
    finally:Path(tmp).unlink(missing_ok=True)
    print('Data:',dest)
    if verb!='full':return
    calcs=data['calcs']; es=data['photon_energy_eV']; gids=data['group_ids']; masks=data['momentum_available']
    def write(name,fields,rows):
        with (out/(name+'_'+component+'.csv')).open('w',newline='') as f:
            w=csv.writer(f);w.writerow(fields);w.writerows(rows)
    write('interference_matrix',['calc','photon_energy_eV','G','Gprime','I','I_over_incoherent_sum','I_units'],
          ((c,e,g,gp,data['interference_matrix'][i,j,k],data['normalized_matrix'][i,j,k],f'({data["chi_units"]})^2') for i,(c,e) in enumerate(zip(calcs,es)) for j,g in enumerate(gids) for k,gp in enumerate(gids)))
    write('exciton_momentum_coherence',['calc','photon_energy_eV','group','harmonic','integrated_norm','sum_local_norm','C','constructive_pct','destructive_pct'],
          ((c,e,g,h,data['integrated_X_norm'][i,l,j],data['local_X_norm_sum'][i,l,j],data['X_coherence'][i,l,j],data['signed_constructive_pct'][i,l,j],data['signed_destructive_pct'][i,l,j]) for i,(c,e) in enumerate(zip(calcs,es)) if masks[i] for l,h in enumerate(data['harmonic_orders']) for j,g in enumerate(gids)))
    write('optical_momentum_coherence',['calc','photon_energy_eV','scope','C'],
          ((c,e,g,v) for i,(c,e) in enumerate(zip(calcs,es)) for g,v in zip([*gids,'full_k','selected_k','between_groups'],[*data['group_k_optical_coherence'][i],data['full_k_optical_coherence'][i],data['selected_k_optical_coherence'][i],data['group_optical_coherence'][i]])))
    write('pair_interference',['calc','photon_energy_eV','pair','cross_term','incoherent_sum','normalized_interference','relative_phase_rad'],
          ((c,e,':'.join(data['pair_ids']),data['pair_cross_term'][i],data['pair_incoherent_sum'][i],data['pair_interference'][i],data['pair_relative_phase_rad'][i]) for i,(c,e) in enumerate(zip(calcs,es))))


def subset_indices(out, indices):
    # All fields with first axis = frequency are explicitly listed to avoid
    # accidentally slicing the group catalogue if nfreq == ngroups.
    freq={'calcs','photon_energy_eV','source_generation','chi_group','chi_selected','chi_full','chi_total','interference_matrix','incoherent_group_sum','normalized_matrix','group_optical_coherence','momentum_available','integrated_X_norm','local_X_norm_sum','X_coherence','signed_constructive_pct','signed_destructive_pct','group_k_optical_coherence','full_k_optical_coherence','selected_k_optical_coherence','momentum_sum_relative_error','pair_amplitude_sum','pair_incoherent_sum','pair_cross_term','pair_interference','pair_relative_phase_rad','chi_independent_model_candidate_order4'}
    return {k:np.take(v, indices, axis=0) if k in freq else v for k,v in out.items()}

def subset(out,i):
    return subset_indices(out, [i])


def plot_matrix(out,i,img,component,formats):
    m=100*out['normalized_matrix'][i]; labels=[r'$\{'+s.replace(';',',')+r'\}$' for s in out['group_members']]
    fig,ax=plt.subplots(figsize=(8.1,7.1),layout='constrained')
    im=ax.imshow(m,cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-100,vcenter=0,vmax=100),interpolation='nearest')
    ax.set_xticks(range(len(labels)),labels,rotation=55,ha='right',fontsize=9);ax.set_yticks(range(len(labels)),labels,fontsize=9)
    ax.set(xlabel=r'Exciton multiplet members $G\prime$',ylabel='Exciton multiplet members $G$')
    # Draw fine dotted boundaries between cells, not through their annotations.
    edges=np.arange(len(labels)+1)-.5
    ax.set_xticks(edges,minor=True); ax.set_yticks(edges,minor=True)
    ax.grid(False,which='major'); ax.set_axisbelow(False)
    ax.grid(True,which='minor',axis='both',linestyle=':',color='0.35',linewidth=.55,alpha=.7)
    ax.tick_params(which='minor',bottom=False,left=False)
    for j in range(len(labels)):
        for k in range(len(labels)):
            if np.isfinite(m[j,k]) and abs(m[j,k])>=.5:
                ax.text(k,j,f'{m[j,k]:.1f}',ha='center',va='center',fontsize=6.5,color='white' if abs(m[j,k])>55 else 'black')
    fig.colorbar(im,ax=ax,label=r'$100\,\mathcal{I}_{GG\prime}/\sum_H|\chi_H|^2$ (%)',shrink=.85)
    c=out['calcs'][i]; e=out['photon_energy_eV'][i]; d=out['incoherent_group_sum'][i]; coh=out['group_optical_coherence'][i]
    signed=(abs(out['chi_selected'][i])**2-d)/d*100 if d else np.nan
    ax.set_title(f'{c}: {e:.6f} eV\nRetained interband interference; off-diagonal sum = {signed:+.1f}%\nAcross-multiplet amplitude coherence = {coh:.3f}',fontsize=11)
    save_fig(fig,img,f'exciton_interference_matrix_{c}_{component}',formats)


def decorate(ax,window=None):
    ax.grid(alpha=.2);ax.set_xlabel('Driving photon energy (eV)')
    if window:ax.set_xlim(window)


def plot_sweep(out,img,groups,window,component,formats,selected=False):
    e=out['photon_energy_eV'];gids=list(out['group_ids']); gs=[gids.index(g) for g in groups]
    # A selected sweep displays only those samples, not a duplicate zoom.
    # NaNs explicitly break curves where momentum coverage is missing.
    limits=[None] if selected else [None,window]
    ncol=len(limits); width=7.7 if selected else 11
    scope='selected frequencies' if selected else 'full scan'
    fig,axs=plt.subplots(2,ncol,figsize=(width,7),layout='constrained',sharey=True,squeeze=False)
    for h in range(2):
        for j,lim in enumerate(limits):
            ax=axs[h,j]
            for g in gs:ax.plot(e,out['X_coherence'][:,h,g],marker='.',ms=4,label=out['group_labels'][g])
            ax.set_ylim(-.02,1.02);decorate(ax,lim);ax.set_title(f'Harmonic n={h+1} — '+(scope if j==0 else 'resonance crossover'))
            if j==0:ax.set_ylabel(r'$\mathcal{C}_G^{(%d)}$'%(h+1))
    axs[0,0].legend(fontsize=8);fig.suptitle('Momentum coherence of driven exciton projections')
    save_fig(fig,img,f'exciton_momentum_coherence_{component}',formats)
    fig,axs=plt.subplots(2,ncol,figsize=(width,7),layout='constrained',squeeze=False)
    a,b=out['pair_ids']; pairlabel=f'{a}–{b}'
    for j,lim in enumerate(limits):
        ax=axs[0,j];ax.plot(e,abs(out['chi_total']),'.-',label='Total FLQ');ax.plot(e,abs(out['pair_amplitude_sum']),'o--',ms=3,label=f'Coherent {pairlabel} sum');ax.plot(e,np.sqrt(out['pair_incoherent_sum']),'.:',ms=4,label='Pair incoherent reference')
        if 'chi_independent_model_candidate_order4' in out:ax.plot(e,abs(out['chi_independent_model_candidate_order4']),marker='.',ls='-.',ms=4,label='Independent-exciton candidate')
        ax.set_ylabel(r'$|\chi^{(2)}|$ ('+str(out['chi_units'])+')');decorate(ax,lim)
        ax=axs[1,j];ax.plot(e,100*out['pair_interference'],'.-',color='tab:purple',label=f'{pairlabel}');ax.axhline(0,color='.4',lw=.8);ax.set_ylim(-105,105);ax.set_ylabel('Pair interference (%)');decorate(ax,lim)
    axs[0,0].legend(fontsize=8);fig.suptitle('Inter-multiplet optical interference and total SHG'+(' — selected frequencies' if selected else ''))
    save_fig(fig,img,f'exciton_pair_interference_{component}',formats)
    fig,axs=plt.subplots(1,ncol,figsize=(width,4.3),layout='constrained',sharey=True,squeeze=False)
    axs=axs[0]
    for ax,lim in zip(axs,limits):
        for key,label,style in [('full_k_optical_coherence','Full interband across k','-'),('selected_k_optical_coherence','Retained interband across k','--'),('group_optical_coherence','Between retained multiplets','-.')]:
            ax.plot(e,out[key],style,marker='.',ms=4,label=label)
        for g in gs:ax.plot(e,out['group_k_optical_coherence'][:,g],':',marker='.',ms=3,label=out['group_labels'][g]+' across k')
        ax.set_ylim(-.02,1.02);decorate(ax,lim)
    axs[0].set_ylabel(r'$|\sum z|/\sum|z|$');axs[0].legend(fontsize=7.5);fig.suptitle('Optical cancellation diagnostics (interband only)'+(' — selected frequencies' if selected else ''))
    save_fig(fig,img,f'optical_momentum_coherence_{component}',formats)


def parse_selection(tokens):
    """Accept comma-separated, whitespace-separated, or separate FLQ labels."""
    names=[v for token in tokens for v in re.split(r'[,\s]+',token.strip()) if v]
    require(bool(names),'Empty calculation selection')
    require(all(re.fullmatch(r'FLQ_[0-9]{3}',c) for c in names),
            'Use explicit FLQ_### identifiers (no literal ellipsis or ranges)')
    require(len(names)==len(set(names)),'Duplicate calculation selection')
    return names


def select_frequencies(out,names):
    """Return selected frequency rows in increasing energy order."""
    available=list(map(str,out['calcs']))
    missing=set(names)-set(available)
    require(not missing,f'Calculations absent from optical data: {sorted(missing)}')
    wanted=set(names)
    return subset_indices(out,[i for i,c in enumerate(available) if c in wanted])


def resolve_inputs(a):
    base=Path(__file__).resolve().parent
    if a.output_root is None:
        a.output_root=Path(os.environ.get('OUTPUT_ROOT') or
            (Path(os.environ['HBN'])/'Output' if os.environ.get('HBN') else base/'Output'))
    a.output_root=a.output_root.expanduser().resolve()
    if a.data is None:
        if os.environ.get('DATA'):
            a.data=Path(os.environ['DATA'])
        else:
            for d in (base/'Data',base/'FLQ_018/Data',a.output_root/'FLQ_018/Data'):
                if (d/'plot_data.npz').is_file():a.data=d/'plot_data.npz';break
                if (d/f'chi2_complex_{a.component}.csv').is_file():a.data=d;break
    if a.bz_data is None:
        if os.environ.get('BZ_DATA'):
            a.bz_data=Path(os.environ['BZ_DATA'])
        else:
            for f in (base/'Data/bz_maps.npz',base/'hBN_BZ_maps/Data/bz_maps.npz'):
                if f.is_file():a.bz_data=f;break
            if a.bz_data is None:
                for root in (base,a.output_root):
                    if any(root.glob('FLQ_*/Data/bz_maps.npz')):a.bz_data=root;break
    require(a.data is not None,'Set DATA or --data to the stored plot_data.npz or its directory')
    require(a.bz_data is not None,'Set BZ_DATA or --bz-data to the master NPZ or split-archive root')
    a.data=a.data.expanduser().resolve();a.bz_data=a.bz_data.expanduser().resolve()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('calculations',nargs='*',help='FLQ labels, separately or as a quoted comma-separated list')
    p.add_argument('--calcs',nargs='+',help='Select only these FLQ labels, comma-separated or separate')
    p.add_argument('--data',type=Path,help='plot_data.npz or its directory; defaults to DATA or stored data beside scripts')
    p.add_argument('--bz-data',type=Path,help='master bz_maps.npz, or directory of FLQ_*/Data archives; defaults to BZ_DATA or saved BZ data')
    p.add_argument('--output-root',type=Path)
    p.add_argument('--kind',choices=['matrix','sweep','all'],help='Default: matrix for one frequency; all for an explicit multi-frequency list')
    p.add_argument('--calc',help='Single FLQ identifier')
    p.add_argument('--component',choices=list('xyz'),default=os.environ.get('COMPONENT','y'));p.add_argument('--groups',default=os.environ.get('GROUPS_TO_PLOT','G0001,G0002,G0004'))
    p.add_argument('--pair',default=os.environ.get('INTERFERENCE_PAIR','G0001,G0002'));p.add_argument('--energy-window',nargs=2,type=float,default=[2.85,3.65])
    p.add_argument('--phase-floor',type=float,default=1e-12);p.add_argument('--verb',type=str.lower,choices=['light','full'],default=os.environ.get('VERBOSITY',os.environ.get('verbosity','light')))
    p.add_argument('--formats',nargs='+',choices=['png','pdf','svg'],default=['png'])
    a=p.parse_args(); require(0<=a.phase_floor<1,'Invalid phase floor');require(a.energy_window[0]<a.energy_window[1],'Invalid zoom window')
    require(sum(bool(v) for v in (a.calculations,a.calcs,a.calc))<=1,'Use only one of positional calculation list, --calcs, or --calc')
    raw=a.calculations or a.calcs or ([a.calc] if a.calc else [])
    explicit=bool(raw); names=parse_selection(raw) if explicit else None
    if a.kind is None:a.kind='all' if explicit and len(names)>1 else 'matrix'
    resolve_inputs(a)
    out=read_optical(a.data,a.component);groups=[g.strip() for g in a.groups.split(',') if g.strip()]
    require(set(groups)<=set(out['group_ids']) and len(set(groups))==len(groups) and bool(groups),'Unknown, empty or duplicate plot groups')
    if names is None and a.kind=='matrix':names=parse_selection([os.environ.get('calc',os.environ.get('CALC','FLQ_018'))])
    if names is not None:out=select_frequencies(out,names)
    calcs=list(map(str,out['calcs'])); wanted=set(calcs)
    print('Selected calculations: '+', '.join(calcs))
    attach_momentum(out,a.bz_data,a.component,wanted)
    missing=[c for c,ok in zip(calcs,out['momentum_available']) if not ok]
    if missing and (explicit or a.kind=='matrix'):
        raise ValueError('Missing requested BZ snapshots: '+', '.join(missing))
    if missing:print('Unavailable BZ samples (NaN): '+', '.join(missing))
    add_pair(out,[g.strip() for g in a.pair.split(',')],a.phase_floor);add_model(out,a.data,a.component)
    out['component']=np.array(a.component);out['schema']=np.array('SHG-interference-1');out['metadata_json']=np.array(json.dumps(dict(matrix='Re(chi_G conj(chi_Gprime)); all retained groups; off-diagonal elements appear twice in double sum',X_coherence='norm(sum_k x_G)/sum_k norm(x_G); zero denominator -> NaN',optical_coherence='abs(sum z)/sum abs(z); full and selected interband only; no extra k weights',source=str(a.data),phase_floor=a.phase_floor,model='candidate integrated model, not group resolved',missing='NaN for unavailable BZ snapshot or zero denominator',selection=calcs,selection_mode='explicit' if explicit else 'default')))
    if a.kind in ['matrix','all']:
        # For a full scan without a list, keep the historical single default matrix.
        targets=calcs if names is not None else [os.environ.get('calc',os.environ.get('CALC','FLQ_018'))]
        require(set(targets)<=wanted,'Default matrix calculation is absent from the scan')
        for c in targets:
            i=calcs.index(c); require(out['momentum_available'][i],f'Missing BZ snapshot {c}')
            folder=a.output_root/c;img=folder/'Img';img.mkdir(parents=True,exist_ok=True)
            save_data(folder/'Data',subset(out,i),a.component,a.verb);plot_matrix(out,i,img,a.component,a.formats)
    if a.kind in ['sweep','all']:
        folder=a.output_root/'Interference';img=folder/'Img';img.mkdir(parents=True,exist_ok=True)
        save_data(folder/'Data',out,a.component,a.verb);plot_sweep(out,img,groups,a.energy_window,a.component,a.formats,selected=explicit)


if __name__=='__main__':main()
