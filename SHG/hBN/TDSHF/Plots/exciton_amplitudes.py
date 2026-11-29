#!/usr/bin/env python3
"""Export the saved complex X_lambda[n] and multiplet norms; do not project new states."""
from common import *
from resonance import decorate,group_label

def export(a):
    p=a.csv_dir/'amplitudes.csv'
    if p.is_file():
        rows=saved_table(a,'amplitudes'); check_frame(rows); return [dict(r,source_file=source(p,a)) for r in rows]
    native=native_files(a); exc=a.branch_dir/'ExcFLQ'; old=sorted((exc/'coherences').glob('FLQ_*_exciton.npz')) if not native else []
    if not native and not old: raise MissingInput('No saved exciton amplitudes or projection cache')
    catalogue=exc/'groups.json'; bpath=exc/'bse_complex.npz'
    if native:
        manifest=a.results_dir/'exciton_catalogue.json'
        if manifest.is_file():
            j=json.loads(manifest.read_text()); cat=j if isinstance(j,list) else j.get('groups',[])
        else: cat=[]
        if not cat and catalogue.is_file(): cat=json.loads(catalogue.read_text())
    else: cat=json.loads(catalogue.read_text()) if catalogue.is_file() else []
    if not cat: raise MissingInput('Group catalogue is required to label states')
    group={int(s):g['group_id'] for g in cat for s in g['states']}
    b=load_npz(bpath) if old else None; rows=[]
    for path in native or old:
        z=load_npz(path)
        if native:
            calc=path.stem; orders=z['canonical_orders']; X=z['X']; energies=z['energies_eV']; e=float(z['photon_energy_eV']); t0=float(z['t0_au']); frame=str(z['bse_frame_id']); conv=str(z['fourier_convention'])
        else:
            calc=path.stem.removesuffix('_exciton'); orders=-z['orders']; X=z['exciton_coherence']; e=float(z['drive_energy_eV']);t0=float(z['fourier_origin_au']);frame=str(z['frame_id']);conv='rho(t0+tau)=sum_n rho[n]*exp(-i*n*omega*tau); sign reversed from native +exp orders'
            if frame!=str(b['frame_id']): raise ValueError('Old projection/BSE frame mismatch')
            lookup=dict(zip(b['states'],b['energies_eV'])); energies=[lookup[s] for s in z['states']]
        if X.shape!=(len(orders),len(z['states'])): raise ValueError(f'Invalid X shape in {path}')
        for i,n in enumerate(orders):
            for s,E,x in zip(z['states'],energies,X[i]):
                rows.append(dict(calc=calc,photon_energy_eV=e,output_energy_eV=2*e,component=a.component,state=int(s),group_id=group[int(s)],exciton_energy_eV=float(E),harmonic=int(n),**complex_cols('X',x),X_abs2=abs(x)**2,X_units='dimensionless_transition_coherence',fourier_origin_au=t0,basis_frame_id=frame,convention=conv,source_file=source(path,a)))
    check_frame(rows); return rows

def group_rows(rows):
    groups={}
    for r in rows: groups.setdefault((r['calc'],int(r['harmonic']),r['group_id']),[]).append(r)
    membership={}; out=[]
    for (calc,n,g),rr in groups.items():
        states={r['state'] for r in rr}
        if len(states)!=len(rr): raise ValueError('Duplicate exciton state')
        if g in membership and membership[g]!=states: raise ValueError('Group membership changes across frequency/harmonic')
        membership[g]=states; q=sum(num(r['X_abs2']) for r in rr); r=rr[0]
        out.append(dict(calc=calc,photon_energy_eV=r['photon_energy_eV'],component=r['component'],group_id=g,harmonic=n,group_energy_eV=np.mean([num(r['exciton_energy_eV']) for r in rr]),states=';'.join(sorted(states,key=int)),group_label=r.get('group_label',group_label(g,np.mean([num(t['exciton_energy_eV']) for t in rr]),sorted(states,key=int))),Q=q,sqrt_Q=np.sqrt(q),basis_frame_id=r['basis_frame_id'],fourier_origin_au=r['fourier_origin_au']))
    return out

def plot(rows,a,n):
    fig,ax=plt.subplots(figsize=(7,4.6)); rr=[r for r in rows if int(r['harmonic'])==n]
    for i,g in enumerate(groups_to_show(rr,a,'sqrt_Q')):
        subset=[r for r in rr if r['group_id']==g]; line(ax,subset,'sqrt_Q',subset[0].get('group_label',g),ls=[':','-.','--'][i%3])
    label_axis(ax,rf'$\sqrt{{\sum_{{\lambda\in G}}|X_\lambda^{{({n})}}|^2}}$'); return fig,ax

def main():
    a=args_init(parser(__doc__).parse_args()); r=write_or_read(a,'exciton_amplitudes',lambda a:decorate(export(a),a)); p=data_path(a,'exciton_group_norms')
    g=write_or_read_path(a,p,lambda a:group_rows(r),depends=(data_path(a,'exciton_amplitudes'),))
    for n in (1,2):
        if any(int(r['harmonic'])==n for r in g):
            fig,_=plot(g,a,n);finish(a,fig,f'X{n}_{a.component}')
    if a.states:
        states=[int(x.strip()) for x in a.states.split(',') if x.strip()]
        if not set(states)<=set(int(t['state']) for t in r): raise ValueError('Requested state absent from saved projection')
        for n in (1,2):
            fig,ax=plt.subplots(figsize=(7,4.5))
            for state in states: line(ax,[t for t in r if int(t['state'])==state and int(t['harmonic'])==n],'X_abs',f'State {state}')
            label_axis(ax,rf'$|X_\lambda^{{({n})}}|$');finish(a,fig,f'X{n}_states_{a.component}')
if __name__=='__main__':run(main)
