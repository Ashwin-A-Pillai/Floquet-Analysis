#!/usr/bin/env python3
"""Read the saved P(2 omega) harmonics, keeping physical units and phase origin."""
from common import *
from complex_plot import parts,plot_series,label_complex_axis,make_complex_axes,finalize_complex_figure

def export(a):
    axis='xyz'.index(a.component); rows=[]; got=set()
    def add(e,z,name,p,calc='',origin='field_initial_time',origin_au=''):
        if not np.isfinite(z): raise ValueError(f'Nonfinite saved polarization: {p}')
        rows.append(dict(source=name,calc=calc,photon_energy_eV=e,output_energy_eV=2*e,component=a.component,P_units='e/bohr^2',phase_reference=origin,phase_origin_au=origin_au,**complex_cols('P2',z),source_file=source(p,a)))
    agg=a.branch_dir/'PyFLQ/HG_order_2.npz'
    if agg.is_file():
        h=load_npz(agg)
        if int(h['harmonic_order'])!=2: raise ValueError('Wrong aggregate harmonic order')
        if 'rt_raw_harmonics' in h:
            E=h['rt_energy_eV']; R=h['rt_raw_harmonics']
            if R.ndim!=3 or R.shape[1:]!=(len(E),3) or R.shape[0]<3: raise ValueError('Unexpected RT raw harmonic layout')
            for e,z in zip(E,R[2,:,axis]): add(float(e),z,'real_time',agg)
    for p in local_hg_files(a):
        h=load_npz(p); check_hg(h,p); calc=p.parent.parent.name
        if 'raw_harmonics' not in h: continue
        R=h['raw_harmonics']; e=float(h['energy_eV'])
        if R.ndim!=2 or R.shape[1]!=3 or R.shape[0]<3: raise ValueError(f'Unexpected local raw harmonic layout: {p}')
        add(e,R[2,axis],'floquet',p,calc,origin_au=float(h['field_initial_time_au']) if 'field_initial_time_au' in h else ''); got.add(calc)
    for p in native_files(a):
        z=load_npz(p); calc=p.stem; e=float(z['photon_energy_eV'])
        if 'native_field_phase_factor' not in z: continue
        phase=complex(z['native_field_phase_factor']); meta=json.loads(str(z['metadata_json'])); origin=meta.get('optical',{}).get('origin_au','')
        if not np.isclose(abs(phase),1,rtol=1e-9,atol=1e-12): raise ValueError(f'Invalid saved phase: {p}')
        if calc not in got and 'P_native_xyz_local' in z: add(e,z['P_native_xyz_local'][axis]*phase,'floquet',p,calc,origin_au=origin)
        elif calc in got and 'P_native_xyz_local' in z:
            v=[r for r in rows if r['source']=='floquet' and r['calc']==calc][0]
            q=a.branch_dir/calc/'PyFLQ/HG_order_2.npz'
            with np.load(q,allow_pickle=False) as hh:
                if str(hh['generation'])!=str(z['source_generation']): raise ValueError(f'Native projection/HG generation mismatch: {calc}')
            if not np.isclose(complex(v['P2_real'],v['P2_imag']),z['P_native_xyz_local'][axis]*phase,rtol=1e-8,atol=1e-24): raise ValueError(f'Native saved P/HG P mismatch: {calc}')
        for k,name in [('P_inter_selected_xyz_local','selected_interband'),('P_unresolved_xyz_local','unresolved_after_selected')]:
            if k in z: add(e,z[k][axis]*phase,name,p,calc,origin_au=origin)
    if not rows: raise MissingInput('No saved P harmonics; chi alone does not specify P(2 omega)')
    return rows

def plot(rows,cmode='Polar',phase_floor=1e-12):
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,8))
    for ax,part in zip(axes,parts(cmode)):
        for name,label in [('real_time','RT'),('floquet','Floquet Berry')]:
            rr=[r for r in rows if r['source']==name]
            style=dict(s=14,color='tab:orange') if name=='floquet' else dict(ls='-',color='tab:blue')
            plot_series(ax,rr,'P2',part,label,scatter=name=='floquet',phase_floor=phase_floor,**style)
        label_complex_axis(ax,part,r'P(2\omega_0)',one_units(rows,key='P_units'))
    finalize_complex_figure(fig)
    return fig,axes

def main():
    a=args_init(parser(__doc__).parse_args()); rows=write_or_read(a,'P2omega',export)
    fig,_=plot(rows,cmode=a.cmode,phase_floor=a.phase_floor); finish(a,fig,f'P2omega_{a.component}')
if __name__=='__main__': run(main)
