"""Read the existing aggregate SHG spectrum; no new Fourier transform."""
from common import *

def read_one(a):
    p=a.branch_dir/'PyFLQ/HG_order_2.npz'
    if not p.is_file():
        rows=saved_table(a,'reference_spectrum')
        return [dict(r,output_energy_eV=2*num(r['photon_energy_eV']),source_file=source(a.csv_dir/'reference_spectrum.csv',a)) for r in rows]
    z=load_npz(p); axis='xyz'.index(a.component)
    if int(z['harmonic_order'])!=2: raise ValueError('Wrong harmonic order in aggregate HG file')
    rows=[]
    catalog=json.loads(str(z['tensor_catalog_json'])) if 'tensor_catalog_json' in z else {}
    direction=catalog.get('field_unit_xyz',None)
    for tag,name in [('rt','real_time'),('fl','floquet')]:
        if tag+'_chi' not in z: continue
        E=np.asarray(z[tag+'_energy_eV'],float); X=np.asarray(z[tag+'_chi'],complex)
        if E.ndim!=1 or X.shape!=(len(E),3) or not np.all(np.isfinite(X)) or not np.all(np.isfinite(E)) or len(np.unique(E))!=len(E): raise ValueError(f'Invalid {tag} spectrum')
        for e,x in zip(E,X[:,axis]):
            rows.append(dict(source=name,photon_energy_eV=float(e),output_energy_eV=2*float(e),component=a.component,chi_units=str(z['units']),**complex_cols('chi_total',x),thickness_factor=float(z.get('thickness_factor',1)),field_unit_xyz=json.dumps(direction),source_file=source(p,a)))
    if not rows: raise MissingInput(f'No saved spectra in {p}')
    return rows

def read_shg(a):
    import copy
    if a.ipa_root and a.primary_label=='IPA': raise ValueError('Use a distinct primary label')
    rows=[dict(r,method=a.primary_label) for r in read_one(a)]
    if a.ipa_root:
        b=copy.copy(a); root=a.ipa_root.expanduser().resolve()
        b.branch_dir=root if any((root/n).is_dir() for n in ('PyFLQ','SHG_CSV_full')) else resolve_branch(root,a.ipa_branch)
        b.csv_dir=(a.ipa_csv_dir or b.branch_dir/'SHG_CSV_full/csv').resolve();b.results_dir=None
        if b.branch_dir==a.branch_dir: raise ValueError('IPA and primary branch are identical')
        extra=[dict(r,method='IPA') for r in read_one(b)]
        # No interpolation, no conversion between unrelated susceptibility units.
        one_units(rows+extra)
        for group in (rows,extra):
            if {r['source'] for r in group}!={'real_time','floquet'}: raise MissingInput('Both RT and Floquet spectra are required for four-series comparison')
        norm1={num(r.get('thickness_factor')) for r in rows if np.isfinite(num(r.get('thickness_factor')))};norm2={num(r.get('thickness_factor')) for r in extra if np.isfinite(num(r.get('thickness_factor')))}
        if norm1 and norm2 and not np.isclose(next(iter(norm1)),next(iter(norm2)),rtol=1e-8,atol=0): print('WARNING: IPA and primary thickness factors differ; using saved values, verify normalization before quantitative comparison.',file=sys.stderr)
        d1=next((json.loads(r['field_unit_xyz']) for r in rows if r.get('field_unit_xyz') and r['field_unit_xyz']!='null'),None);d2=next((json.loads(r['field_unit_xyz']) for r in extra if r.get('field_unit_xyz') and r['field_unit_xyz']!='null'),None)
        if d1 is not None and d2 is not None and not np.allclose(d1,d2,atol=1e-8,rtol=0): raise ValueError('IPA and primary field directions differ; cannot compare as the same field contraction')
        rows+=extra
    return rows

def plot_part(ax,rows,key):
    methods=list(dict.fromkeys(r.get('method','TD-HSEX') for r in rows))
    for method in methods:
        color='tab:orange' if method=='IPA' else 'tab:blue'
        for src,lab in [('real_time','RT'),('floquet','FLQ')]:
            data=[r for r in rows if r['source']==src and r.get('method','TD-HSEX')==method]
            if not data:continue
            x,y=arrays(data,'photon_energy_eV',key)
            if src=='floquet':ax.scatter(x,y,s=15,color=color,marker='x' if method=='IPA' else 'o',label=f'{method}-{lab}',zorder=3)
            else:ax.plot(x,y,color=color,lw=1.4,label=f'{method}-{lab}')
    label_axis(ax,{'chi_total_real':r'$\mathrm{Re}\,\chi^{(2)}$', 'chi_total_imag':r'$\mathrm{Im}\,\chi^{(2)}$', 'chi_total_abs':r'$|\chi^{(2)}|$'}[key]+' ('+one_units(rows)+')')
    ax.legend(loc='upper left',fontsize=8)


def check_cached_shg(rows,a):
    if any(r.get('component')!=a.component for r in rows):
        raise ValueError('Cached SHG component mismatch')
    if a.ipa_root is not None:
        expected={(m,s) for m in (a.primary_label,'IPA') for s in ('real_time','floquet')}
        if not expected <= {(r.get('method'),r['source']) for r in rows}:
            raise ValueError('Cached SHG lacks the requested four series. Re-extract with --refresh and the IPA inputs.')
