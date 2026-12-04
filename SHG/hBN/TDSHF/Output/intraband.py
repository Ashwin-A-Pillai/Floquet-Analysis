#!/usr/bin/env python3
"""Cumulative leading bilinear intraband response from saved complex pair pathways."""
from common import *
from resonance import group_label
from complex_plot import parts,complex_values,plot_series,label_complex_axis,make_complex_axes,finalize_complex_figure


def pair_z(r):return complex(num(r['chi_intra_pair_real']),num(r['chi_intra_pair_imag']))
def cumulative(pairs,states,spectrum):
    # Require a complete ordered state-pair matrix and complete group cutoffs at each frequency.
    by={}; state_by={};spec_by={r['calc']:r for r in spectrum}
    for r in pairs:by.setdefault(r['calc'],[]).append(r)
    for r in states:
        if r['level']=='state':state_by.setdefault(r['calc'],[]).append(r)
    out=[]
    for calc,rr in by.items():
        st=state_by.get(calc,[]); t=spec_by.get(calc)
        if not st or t is None:raise ValueError(f'Missing matching state catalogue/spectrum: {calc}')
        E={int(r['state']):num(r['exciton_energy_eV']) for r in st};G={int(r['state']):r['group_id'] for r in st}
        if len(E)!=len(st):raise ValueError('Duplicate state rows')
        pairs0={}
        for r in rr:
            s,d=int(r['source_state']),int(r['target_state']);key=(s,d)
            if s not in E or d not in E or key in pairs0:raise ValueError(f'Invalid/duplicate pathway {calc}: {key}')
            if r['source_group']!=G[s] or r['target_group']!=G[d] or abs(num(r['source_energy_eV'])-E[s])>1e-6 or abs(num(r['target_energy_eV'])-E[d])>1e-6 or r['chi_units']!=t['chi_units'] or abs(num(r['photon_energy_eV'])-num(t['photon_energy_eV']))>1e-6:raise ValueError('Pathway identity mismatch')
            z=pair_z(r)
            if not np.isfinite(z):raise ValueError('Nonfinite pair')
            pairs0[key]=z
        if len(pairs0)!=len(E)**2:raise ValueError(f'Incomplete {calc} pair matrix; no cumulative curve from a subset')
        total=sum(pairs0.values());expected=complex(num(t.get('chi_intra_bilinear_real')),num(t.get('chi_intra_bilinear_imag')))
        if not np.isfinite(expected) or not np.isclose(total,expected,rtol=1e-8,atol=1e-24):raise ValueError(f'Pair sum does not close against saved bilinear intraband: {calc}')
        gids=sorted(set(G.values()),key=lambda g:(max(E[s] for s in E if G[s]==g),g)); retained=set()
        for g in gids:
            members=[s for s in E if G[s]==g];retained.update(members);v=sum(pairs0[s,d] for s in retained for d in retained)
            cutoff=max(E[s] for s in retained)
            out.append(dict(calc=calc,photon_energy_eV=t['photon_energy_eV'],component=t['component'],chi_units=t['chi_units'],group_id=g,group_members=';'.join(map(str,sorted(members))),energy_cutoff_eV=cutoff,states_included=len(retained),**complex_cols('chi_intra_cumulative',v),**complex_cols('remaining_bilinear',total-v),status='leading_bilinear_complete_group_square_subspace'))
    return out

def plot(rows,axes=None,cmode='Polar',phase_floor=1e-12):
    fig,axes=make_complex_axes(cmode=cmode,figsize=(8,7),axes=axes)
    for ax,part in zip(axes,parts(cmode)):
        plot_series(ax,rows,'chi_intra_cumulative',part,'Coherent cumulative intraband',x='energy_cutoff_eV',phase_floor=phase_floor,ls='-.',marker='o')
        label_complex_axis(ax,part,r'\chi_{\rm intra}^{(2)}(E_{\rm cut})',one_units(rows),xlabel='Complete-multiplet cutoff (eV)')
    axes[0].set_title(rows[0]['calc']+' | leading bilinear approximation')
    finalize_complex_figure(fig)
    return fig,axes

def plot_pairs(rows,cmode='Polar',phase_floor=1e-12):
    if not rows:raise MissingInput('No saved complex intraband pathways')
    ids=sorted({int(r['source_state']) for r in rows}); index={s:i for i,s in enumerate(ids)}; z=np.full((len(ids),len(ids)),np.nan+1j*np.nan,complex);seen=set()
    if {int(r['target_state']) for r in rows}!=set(ids) or len({r['calc'] for r in rows})!=1:raise ValueError('Pathway plot requires one complete square matrix at one calculation')
    for r in rows:
        key=int(r['target_state']),int(r['source_state'])
        if key in seen:raise ValueError('Duplicate intraband pathway in matrix plot')
        seen.add(key);z[index[key[0]],index[key[1]]]=pair_z(r)
    if len(seen)!=len(ids)**2 or not np.all(np.isfinite(z)):raise ValueError('Incomplete or nonfinite intraband pathway matrix')
    fig,axes=plt.subplots(1,2,figsize=(10,4.5));lim=max(float(np.max(abs(z.real))),float(np.max(abs(z.imag))),1e-300)
    fig._flq_complex_mode=cmode
    for ax,part in zip(axes,parts(cmode)):
        v=complex_values(z,part,phase_floor)
        style=dict(cmap='twilight',vmin=-np.pi,vmax=np.pi) if part=='phase' else dict(cmap='viridis',vmin=0) if part=='abs' else dict(cmap='RdBu_r',vmin=-lim,vmax=lim)
        im=ax.imshow(np.ma.masked_invalid(v),origin='lower',**style);ax.set(xlabel='Source (ket) exciton',ylabel='Target (bra) exciton',title={'real':'Real part','imag':'Imaginary part','abs':'Magnitude','phase':'Phase'}[part])
        if len(ids)<=25:ax.set_xticks(range(len(ids)),ids,rotation=90);ax.set_yticks(range(len(ids)),ids)
        bar=fig.colorbar(im,ax=ax,label='rad' if part=='phase' else one_units(rows))
        if part=='phase':bar.set_ticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[r'$-\pi$',r'$-\pi/2$','0',r'$\pi/2$',r'$\pi$'])
    fig.suptitle(rows[0]['calc']+' | bilinear pathway matrix (complex, not probabilities)');return fig,axes

def main():
    a=args_init(parser(__doc__).parse_args());cp=data_path(a,'intra_cumulative');pp=data_path(a,'intra_pathways')
    def extract_pairs(a):
        src=a.pathways_csv or a.csv_dir/'pathways.csv'
        raw=read_csv(src); pairs=[dict(r,source_file=source(src,a)) for r in raw if r.get('component')==a.component]
        if not pairs:
            spec=saved_table(a,'spectrum')
            write_csv(data_path(a,'intra_availability'),[dict(calc=r['calc'],photon_energy_eV=r['photon_energy_eV'],component=a.component,status='unavailable_no_complex_bilinear_pathways',bilinear_status=r.get('chi_intra_bilinear_status','unknown')) for r in spec])
            raise MissingInput('No saved complex intraband pathways; cumulative intra not calculable')
        # Validate the full pair matrix before exporting. No guessed zero terms.
        cumulative(pairs,saved_table(a,'excitons'),saved_table(a,'spectrum'))
        return pairs
    def derive(a):
        pairs=write_or_read_path(a,pp,extract_pairs)
        # Prefer matching exported state/spectrum data for a cache-only-derived cutoff.
        states=([] if a.refresh else cached_rows(data_path(a,'exciton_spectra'))) or saved_table(a,'excitons')
        spec=([] if a.refresh else cached_rows(data_path(a,'decomposition'))) or saved_table(a,'spectrum')
        return cumulative(pairs,states,spec)
    rr=[r for r in write_or_read_path(a,cp,derive) if r['calc']==a.calc]
    if not rr:raise MissingInput(f'No intraband pathways for {a.calc}')
    fig,_=plot(rr,cmode=a.cmode,phase_floor=a.phase_floor);finish(a,fig,f'intra_cumulative_{a.calc}_{a.component}')
    if a.pathways:
        rows=[r for r in write_or_read_path(a,pp,extract_pairs) if r['calc']==a.calc]
        if not rows:raise MissingInput(f'No intraband pathway matrix for {a.calc}')
        fig,_=plot_pairs(rows,cmode=a.cmode,phase_floor=a.phase_floor);finish(a,fig,f'intra_pathways_{a.calc}_{a.component}')
if __name__=='__main__':run(main)
