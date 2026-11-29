"""Label static BSE multiplets and overlay resonance positions, not assignments."""
from common import *

def catalogue(a):
    paths=[]
    if a.results_dir: paths.append(a.results_dir/'exciton_catalogue.json')
    paths.append(a.branch_dir/'ExcFLQ/groups.json')
    for p in paths:
        if not p.is_file(): continue
        j=json.loads(p.read_text()); groups=j if isinstance(j,list) else j['groups']
        if isinstance(j,dict) and j.get('bse_frame_id'):
            s=a.csv_dir/'excitons.csv'
            if s.is_file():
                frames={r['basis_frame_id'] for r in read_csv(s) if r.get('basis_frame_id') and r.get('component')==a.component}
                if frames and frames!={j['bse_frame_id']}: raise ValueError('Catalogue and optical CSV frame mismatch')
        return groups,source(p,a),j.get('catalogue_polarization',{}) if isinstance(j,dict) else {}
    raise MissingInput('No saved exciton catalogue')

def group_label(g,E,states):
    s=','.join(str(x) for x in states) if not isinstance(states,str) else states.replace(';',',')
    if len(s)>24: s=s[:21]+'…'
    return f'λ={s} ({float(E):.3f} eV)' if s else f'{g} ({float(E):.3f} eV)'

def decorate(rows,a):
    # Build membership from the actual state-resolved rows, independently of catalogue availability.
    by={}; energies={}
    for r in rows:
        if r.get('state') not in ('',None):
            by.setdefault(r['group_id'],set()).add(int(r['state']));energies.setdefault(r['group_id'],{})[int(r['state'])]=num(r['exciton_energy_eV'])
    try: cat,_,_=catalogue(a); lookup={g['group_id']:g for g in cat}
    except MissingInput: lookup={}
    for r in rows:
        g=lookup.get(r['group_id'],{}); members=sorted(by.get(r['group_id'],set(g.get('states',[]))))
        if g and members and set(members)!=set(g['states']): raise ValueError(f'Incomplete or inconsistent multiplet {r["group_id"]}')
        E=g.get('energy_eV',float(np.mean(list(energies[r['group_id']].values()))) if r['group_id'] in energies else r.get('exciton_energy_eV',r.get('group_energy_eV')))
        r['group_members']=';'.join(map(str,members));r['group_label']=group_label(r['group_id'],E,members)
        r['group_energy_eV']=E
        r['relative_linear_strength']=g.get('relative_sum',''); r['dark_candidate']=g.get('dark_candidate','')
    return rows

def resonance_rows(a):
    cat,src,pol=catalogue(a); out=[]
    for g in sorted(cat,key=lambda x:x['energy_eV']):
        members=g['states']; E=float(g['energy_eV'])
        for n in (1,2):
            out.append(dict(group_id=g['group_id'],states=';'.join(map(str,members)),degeneracy=len(members),group_label=group_label(g['group_id'],E,members),exciton_energy_eV=E,splitting_eV=g.get('splitting_eV',''),resonance_order=n,photon_energy_eV=E/n,relative_linear_strength=g.get('relative_sum',''),dark_candidate=g.get('dark_candidate',''),strength_polarization=json.dumps(pol,sort_keys=True),source_file=src))
    return out

def load_overlay(a):
    if a.no_resonances or a.resonance_count==0: return []
    p=data_path(a,'exciton_resonances')
    try:
        rows=write_or_read_path(a,p,resonance_rows)
    except MissingInput as e: print('SKIP exciton-energy overlay:',e); return []
    ids=list(dict.fromkeys(r['group_id'] for r in rows)); wanted=(a.resonance_groups or a.groups)
    selected=[g.strip() for g in wanted.split(',')] if wanted else ids[:a.resonance_count]
    if not set(selected)<=set(ids): raise ValueError('Unknown resonance group')
    return [r for r in rows if r['group_id'] in selected and r['resonance_order'] in a.resonance_orders.split(',')]

def overlay(ax,rows,*,legend=False):
    if not rows:return
    from matplotlib.lines import Line2D
    lo,hi=ax.get_xlim(); ids=list(dict.fromkeys(r['group_id'] for r in rows)); handles=[]
    for i,g in enumerate(ids):
        rr=[r for r in rows if r['group_id']==g]; color=plt.cm.tab10((i+4)%10)
        for r in rr:
            x=num(r['photon_energy_eV']); n=int(r['resonance_order'])
            if lo<=x<=hi: ax.axvline(x,color=color,ls=':' if n==1 else '-.',lw=1.1,alpha=.55,zorder=0)
        if any(lo<=num(r['photon_energy_eV'])<=hi for r in rr): handles.append(Line2D([],[],color=color,lw=1.4,label=rr[0]['group_label']))
    if legend and handles:
        old=ax.get_legend()
        if old: ax.add_artist(old)
        handles += [Line2D([],[],color='.5',ls=':',label=r'$E_\lambda$ (incoming)'),Line2D([],[],color='.5',ls='-.',label=r'$E_\lambda/2$ (output)')]
        ax.legend(handles=handles,loc='upper right',fontsize=7,title='BSE resonance energies',title_fontsize=8)

def strength_overlay(ax,rows):
    # The same *linear* oscillator strength is plotted at E and E/2 solely as a resonance marker.
    if not rows:return
    lo,hi=ax.get_xlim(); rr=[r for r in rows if lo<=num(r['photon_energy_eV'])<=hi and np.isfinite(num(r['relative_linear_strength']))]
    if not rr:return
    twin=ax.twinx(); twin.set_ylim(0,1.12*max(1,max(num(r['relative_linear_strength']) for r in rr)))
    for n,marker in [(1,'^'),(2,'v')]:
        q=[r for r in rr if int(r['resonance_order'])==n]
        if not q:continue
        x=[num(r['photon_energy_eV']) for r in q];y=[num(r['relative_linear_strength']) for r in q]
        twin.vlines(x,0,y,color='.4',linestyle=':' if n==1 else '-.',alpha=.35)
        twin.scatter(x,y,marker=marker,s=24,color='.35',alpha=.8,label='Linear strength at '+(r'$E_\lambda$' if n==1 else r'$E_\lambda/2$'))
    twin.set_ylabel('Relative linear oscillator strength')
    # The resonance legend already identifies Eλ (dotted) and Eλ/2 (dash-dot).
    # Avoid a third overlapping legend; the triangles are explained in the README.


def main():
    a=args_init(parser(__doc__).parse_args())
    rows=write_or_read(a,'exciton_resonances',resonance_rows)
    print(f'{len(rows)} saved resonance markers; used by chi_complex.py and chi_norm.py.')

if __name__=='__main__':run(main)
