#!/usr/bin/env python3
"""Export saved exciton-resolved complex chi, coherent group sums and energy cutoffs."""
from common import *
from resonance import decorate
from complex_plot import parts,plot_series,label_complex_axis,make_complex_axes,finalize_complex_figure

def export(a):
    p=a.csv_dir/'excitons.csv'
    if p.is_file():
        try:
            rows=saved_table(a,'excitons');check_frame(rows);return [dict(r,source_file=source(p,a)) for r in rows]
        except MissingInput: pass  # Native group NPZ may contain a different output component. 
    # Old native archives contain group chi for all three output components.
    rows=[]; i='xyz'.index(a.component)
    for p in native_files(a):
        z=load_npz(p)
        if 'chi_inter_group_xyz' not in z: continue
        for gid,E,x in zip(z['group_ids'],z['group_energy_eV'],z['chi_inter_group_xyz'][i]):
            rows.append(dict(calc=p.stem,photon_energy_eV=float(z['photon_energy_eV']),output_energy_eV=2*float(z['photon_energy_eV']),component=a.component,chi_units='cm/statV',level='group',exciton_id=str(gid),group_id=str(gid),exciton_energy_eV=float(E),**complex_cols('chi_inter',x),basis_frame_id=str(z['bse_frame_id']),source_file=source(p,a)))
    if not rows: raise MissingInput('No saved exciton optical amplitudes')
    check_frame(rows);return rows

def selected_totals(rows,a):
    gg=[r for r in rows if r['level']=='group']; by={}
    for r in gg:by.setdefault(r['calc'],[]).append(r)
    try: lookup={r['calc']:r for r in (([] if a.refresh else cached_rows(data_path(a,'decomposition'))) or saved_table(a,'spectrum'))}
    except MissingInput:lookup={}
    out=[]
    for calc,rr in by.items():
        v=sum(complex(num(r['chi_inter_real']),num(r['chi_inter_imag'])) for r in rr);r=rr[0]
        base=dict(calc=calc,photon_energy_eV=r['photon_energy_eV'],chi_units=r['chi_units'],component=r['component'],**complex_cols('chi_inter_selected',v))
        if calc in lookup:
            t=lookup[calc]; expected=complex(num(t['chi_inter_selected_real']),num(t['chi_inter_selected_imag']))
            if t['chi_units']!=r['chi_units'] or abs(num(t['photon_energy_eV'])-num(r['photon_energy_eV']))>1e-6 or t.get('basis_frame_id')!=r.get('basis_frame_id') or not np.isclose(v,expected,rtol=1e-8,atol=1e-24):raise ValueError(f'Exciton/spectrum closure mismatch: {calc}')
            for k in ('chi_floquet_total','chi_inter_full','chi_omitted_inter','chi_unresolved_full'):
                base.update({k+'_'+suffix:t.get(k+'_'+suffix,'') for suffix in ('real','imag','abs')})
        out.append(base)
    return out

def plot(rows,a,axes=None,totals=(),cmode=None,phase_floor=None):
    cmode=cmode or getattr(a,'cmode','Polar')
    phase_floor=getattr(a,'phase_floor',1e-12) if phase_floor is None else phase_floor
    if a.states:
        subset=[r for r in rows if r['level']=='state']; chosen=[str(int(s.strip())) for s in a.states.split(',')]; key_id='state'
        if not set(chosen)<=set(r['state'] for r in subset):raise ValueError('Requested state not in saved optical decomposition')
    else:
        subset=[r for r in rows if r['level']=='group'];chosen=groups_to_show(subset,a,'chi_inter_abs');key_id='group_id'
    if not subset:raise MissingInput('No saved optical rows for requested resolution')
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,7),axes=axes)
    bycalc={}
    for r in subset:bycalc.setdefault(r['calc'],[]).append(r)
    sums=[]; rest=[]
    for calc,rr in bycalc.items():
        def chi(r): return complex(num(r['chi_inter_real']),num(r['chi_inter_imag']))
        base=dict(calc=calc,photon_energy_eV=rr[0]['photon_energy_eV'])
        if len({r[key_id] for r in rr})!=len(rr):raise ValueError(f'Duplicate optical rows: {calc}')
        sums.append(dict(base,**complex_cols('chi_inter',sum(chi(r) for r in rr))));rest.append(dict(base,**complex_cols('chi_inter',sum(chi(r) for r in rr if r[key_id] not in chosen))))
    for ax,part in zip(axes,parts(cmode)):
        for i,g in enumerate(chosen):
            rr=[r for r in subset if r[key_id]==g];label=rr[0].get('group_label',g) if key_id=='group_id' else f'λ={g} ({num(rr[0]["exciton_energy_eV"]):.3f} eV)'
            plot_series(ax,rr,'chi_inter',part,label,phase_floor=phase_floor,ls=[':','-.','--'][i%3])
        if set(chosen)!=set(r[key_id] for r in subset):plot_series(ax,rest,'chi_inter',part,'Other retained '+('states' if a.states else 'multiplets'),phase_floor=phase_floor,ls=':',color='.5')
        plot_series(ax,sums,'chi_inter',part,'Coherent retained-exciton sum',phase_floor=phase_floor,color='black',lw=1.6,ls='-.')
        if totals:
            plot_series(ax,totals,'chi_floquet_total',part,'Total FLQ (reference)',scatter=True,phase_floor=phase_floor,s=10,color='tab:blue',alpha=.75)
        label_complex_axis(ax,part,r'\chi_{\rm inter}^{(2)}',one_units(subset))
    finalize_complex_figure(fig)
    return fig,axes

def derive_cumulative(rows):
    """Use complete state membership to derive missing cumulative interband CSV."""
    by={}
    for r in rows:by.setdefault(r['calc'],[]).append(r)
    out=[]
    for calc,rr in by.items():
        groups=[r for r in rr if r['level']=='group']; states=[r for r in rr if r['level']=='state']
        if not groups or not states:raise MissingInput('Cumulative fallback requires saved group and state energies')
        E={}; membership={}
        for r in states:
            g=r['group_id'];sid=int(r['state']); members=membership.setdefault(g,set())
            if sid in members:raise ValueError('Duplicate state in cumulative fallback')
            members.add(sid); E[g]=max(E.get(g,-np.inf),num(r['exciton_energy_eV']))
        if len(groups)!=len(E) or {r['group_id'] for r in groups}!=set(E):raise ValueError('Group/state catalogue mismatch')
        for r in groups:
            if r.get('group_members') and set(map(int,r['group_members'].split(';')))!=membership[r['group_id']]:raise ValueError('Incomplete multiplet')
        def value(r):return complex(num(r['chi_inter_real']),num(r['chi_inter_imag']))
        total=sum(map(value,groups));running=0j;n=0
        for r in sorted(groups,key=lambda r:(E[r['group_id']],r['group_id'])):
            g=r['group_id'];running+=value(r);n+=len(membership[g])
            out.append(dict(calc=calc,photon_energy_eV=r['photon_energy_eV'],component=r['component'],chi_units=r['chi_units'],energy_cutoff_eV=E[g],group_mean_energy_eV=r.get('group_energy_eV',r['exciton_energy_eV']),group_id=g,states_included=n,**complex_cols('chi_inter_cumulative',running),**complex_cols('selected_interband_remainder',total-running),status='complete_groups_derived_from_saved_state_group_rows'))
    return out

def plot_cumulative(rows,axes=None,cmode='Polar',phase_floor=1e-12):
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,7),axes=axes)
    for ax,part in zip(axes,parts(cmode)):
        plot_series(ax,rows,'chi_inter_cumulative',part,'Coherent cumulative interband',x='energy_cutoff_eV',phase_floor=phase_floor,marker='o',ls='-.')
        label_complex_axis(ax,part,r'\chi_{\rm inter}^{(2)}(E_{\rm cut})',one_units(rows),xlabel='Complete-group energy cutoff (eV)')
    axes[0].set_title(rows[0]['calc'])
    finalize_complex_figure(fig)
    return fig,axes

def main():
    a=args_init(parser(__doc__).parse_args()); rows=write_or_read(a,'exciton_spectra',lambda a:decorate(export(a),a)); tp=data_path(a,'exciton_totals')
    try: totals=write_or_read_path(a,tp,lambda a:selected_totals(rows,a),depends=(data_path(a,'exciton_spectra'),))
    except MissingInput as e: print('SKIP totals:',e);totals=[]
    fig,_=plot(rows,a,totals=totals);finish(a,fig,f'exciton_spectra_{a.component}')
    p=data_path(a,'exciton_cumulative')
    try:
        values=write_or_read_path(a,p,lambda a:(derive_cumulative(rows) if any(r['level']=='state' for r in rows) or not (a.csv_dir/'cumulative.csv').is_file() else saved_table(a,'cumulative')),depends=(data_path(a,'exciton_spectra'),))
    except MissingInput as e: print('SKIP cumulative:',e);values=[]
    if values:
        r=[r for r in values if r['calc']==a.calc]
        if r:
            fig,_=plot_cumulative(r,cmode=a.cmode,phase_floor=a.phase_floor);finish(a,fig,f'exciton_cumulative_{a.calc}_{a.component}')
if __name__=='__main__':run(main)
