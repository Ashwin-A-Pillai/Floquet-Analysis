"""Shared flags and plotting utilities for the published, portable data."""
from pathlib import Path
import argparse, csv, sys, json, os, tempfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from plot_cache import TableSource

_DATA_SOURCES = {}

def complex_mode(value):
    choices = {'polar': 'Polar', 'cartesian': 'Cartesian'}
    try: return choices[str(value).lower()]
    except KeyError: raise argparse.ArgumentTypeError('Choose Polar or Cartesian')

def verbosity_mode(value):
    value = str(value).lower()
    if value not in {'light', 'full'}:
        raise argparse.ArgumentTypeError('Choose light or full')
    return value

HA_TO_EV = 27.211386245988
BOHR_TO_ANG = 0.529177210903
AU_TIME_TO_FS = 0.024188843265857

class MissingInput(Exception):
    pass

def parser(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument('--workdir','--WORKDIR',type=Path,default=Path('.'),help='Material root or branch')
    p.add_argument('--branch','--BRANCH',help='Branch name relative to workdir, or absolute path')
    p.add_argument('--branch-dir','--BRANCH_DIR',type=Path,help='Explicit existing driven branch')
    p.add_argument('--output','--OUT',type=Path,help='Directory for this calculation, containing Data/ and Img/')
    p.add_argument('--output-root',type=Path,help='Parent of calculation folders; defaults to OUTPUT_ROOT, HBN/Output, or Output beside the source Data directory')
    p.add_argument('--data','--DATA',type=Path,default=Path(__file__).resolve().parent/'Data',help='Stored-data directory or explicit .npz archive; default the supplied Data/ directory')
    p.add_argument('--cmode','--complex-mode',type=complex_mode,default=os.environ.get('COMPLEX_MODE','Polar'),help='Polar: magnitude beside circular argument plot with energy as radius (default); Cartesian: real and imaginary')
    p.add_argument('--verb','--verbosity',type=verbosity_mode,default=os.environ.get('VERBOSITY',os.environ.get('verbosity','light')),help='light: one compact Data archive and in-memory derivation; full: also reusable CSV tables in output/Data')
    p.add_argument('--phase-floor',type=float,default=1e-12,help='Mask phase at magnitudes <= this fraction of each curve maximum (default 1e-12)')
    p.add_argument('--refresh',action='store_true',help='Rebuild the optional full CSV cache from the stored source')
    p.add_argument('--from-saved-results',dest='native_export',action='store_true',help='Explicitly export missing tables from original saved results supplied with --workdir/--results-dir')
    p.add_argument('--component','--COMPONENT',choices='xyz',default='y')
    p.add_argument('--csv-dir',type=Path,help='Existing full-analysis CSV directory')
    p.add_argument('--results-dir',type=Path,help='Existing native_results or RTExcSHG directory')
    p.add_argument('--calc','--CALC',default='FLQ_018')
    p.add_argument('--ibz','--IBZ',type=Path,help='High-symmetry path CSV: Label,k1,k2,k3')
    p.add_argument('--replicas',type=int,default=2)
    p.add_argument('--path-points',type=int,default=30)
    p.add_argument('--ks-band-min',type=int); p.add_argument('--ks-band-max',type=int)
    p.add_argument('--energy-zero-eV',type=float)
    p.add_argument('--band-gauge',choices=['ks-connected','principal','compact'],default='ks-connected')
    p.add_argument('--floquet-align',choices=['global','none'],default='global')
    p.add_argument('--top','--TOP',type=int,default=6)
    p.add_argument('--groups',help='Comma-separated saved group IDs')
    p.add_argument('--states',help='Comma-separated 1-based exciton state IDs')
    p.add_argument('--resonance-groups',help='Comma-separated group IDs for energy overlays')
    p.add_argument('--resonance-count',type=int,default=4,help='Number of lowest multiplets for total spectrum overlay')
    p.add_argument('--resonance-orders',choices=['1','2','1,2'],default='1,2')
    p.add_argument('--no-resonances',action='store_true')
    p.add_argument('--ipa-root','--IPA_ROOT',type=Path,help='Optional IPA material root or driven branch')
    p.add_argument('--ipa-branch',default='FS_IPA')
    p.add_argument('--ipa-csv-dir',type=Path)
    p.add_argument('--primary-label',default='TD-HSEX')
    p.add_argument('--kpt','--KPT',type=int,default=1,help='1-based stored IBZ k point for F-KS projection')
    p.add_argument('--initial-band','--INITIAL_BAND',type=int,help='Associated propagated KS band; default highest active band')
    p.add_argument('--eta','--ETA',type=int,default=-2,help='Canonical exp(-i eta omega tau) sideband for BZ projection')
    p.add_argument('--basis-band','--BASIS_BAND',type=int,help='Optional 1-based KS band for resolved BZ projection')
    p.add_argument('--assume-band-covariance',action='store_true',help='Permit band/mode-resolved full-BZ expansion without sewing matrices (diagnostic)')
    p.add_argument('--fks-bz',action='store_true',help='Also plot F-KS sideband weight on the saved k mesh')
    p.add_argument('--orbital',action='store_true',help='Also plot bare orbital channel weights (distinct from optical channels)')
    p.add_argument('--show-unresolved',action='store_true',help='Show the unassigned total minus full-interband difference')
    p.add_argument('--pathways',action='store_true',help='Also display complex intraband pathway matrix for --calc')
    p.add_argument('--pathways-csv',type=Path,help='Existing validated pathways.csv; same frame as current excitons')
    p.add_argument('--model-csv',type=Path,help='Existing validated model.csv; same frame/frequency/units')
    p.add_argument('--plot-only',action='store_true',help='Compatibility flag: stored-data-only reading is already the default')
    p.add_argument('--format','--FORMAT',choices=['png','pdf','svg'],default='png')
    return p

def resolve_branch(root, branch=None):
    root=Path(root).expanduser().resolve()
    if branch is not None: return (root/branch).resolve()
    if any((root/n).is_dir() for n in ('PyFLQ','ExcFLQ','SHG_CSV_full')): return root
    if (root/'.flq_branch').is_file(): return (root/(root/'.flq_branch').read_text().splitlines()[0].strip()).resolve()
    found=[root/n for n in ('FS_TDSHF','FS_IPA') if (root/n).is_dir()]
    if len(found)==1: return found[0]
    if len(found)>1: raise ValueError('Both FS_TDSHF and FS_IPA exist; select --branch explicitly')
    return root/'FS_TDSHF'

def args_init(a):
    a.workdir=a.workdir.expanduser().resolve()
    if a.branch_dir:
        a.branch_dir=a.branch_dir.expanduser().resolve()
    elif a.native_export:
        a.branch_dir=resolve_branch(a.workdir,a.branch)
    else:
        a.branch_dir=(a.workdir/(a.branch or 'FS_TDSHF')).resolve()
    if a.native_export and a.plot_only: raise ValueError('--from-saved-results and --plot-only are mutually exclusive')
    a.cmode=complex_mode(a.cmode); a.verb=verbosity_mode(a.verb)
    if not np.isfinite(a.phase_floor) or a.phase_floor<0: raise ValueError('--phase-floor must be finite and nonnegative')
    a.input_data=a.data.expanduser().resolve()
    source_dir=a.input_data if a.input_data.suffix.lower()!='.npz' else a.input_data.parent
    root=(a.output_root or os.environ.get('OUTPUT_ROOT') or
          (Path(os.environ['HBN'])/'Output' if os.environ.get('HBN') else None))
    default_output=(Path(root)/a.calc if root else
                    source_dir.parent if source_dir.name=='Data' and source_dir.parent.name==a.calc else
                    source_dir.parent/'Output'/a.calc)
    a.output=(a.output or default_output).expanduser().resolve()
    a.csv_dir=(a.csv_dir or a.branch_dir/'SHG_CSV_full/csv').expanduser().resolve()
    if a.results_dir is None and a.native_export:
        for d in [a.branch_dir/'SHG_CSV_full/native_results',a.branch_dir/'RTExcSHG_peaks_TPA',a.branch_dir/'RTExcSHG_peaks',a.branch_dir/'RTExcSHG']:
            if (d/'per_frequency').is_dir():
                a.results_dir=d; break
    if a.results_dir is not None: a.results_dir=a.results_dir.expanduser().resolve()
    if a.top < 1 or a.resonance_count < 0: raise ValueError('Invalid group count')
    if a.replicas<0 or a.kpt<1: raise ValueError('Invalid replica count or k index')
    if Path(a.calc).name != a.calc or a.calc in ('.','..'): raise ValueError('--calc must be a directory name')
    # Joining a table name to an NPZ path is a logical address, never a write.
    # Distinct archives in one directory must retain distinct table namespaces.
    a.data=a.input_data; a.img=a.output/'Img'
    if a.data.resolve()==a.img.resolve(): raise ValueError('Data and Img must be distinct directories')
    a.cache_regenerated=set()
    # Prevent accidental writes into the native data/cache directories.
    for d in (a.data,a.img):
        for protected in (a.branch_dir/'PyFLQ', a.branch_dir/'ExcFLQ', a.csv_dir, a.results_dir, a.branch_dir/a.calc/'PyFLQ'):
            if protected is not None and (d.resolve()==protected.resolve() or protected.resolve() in d.resolve().parents):
                raise ValueError(f'Output must not be inside a source cache: {d}')
    if a.native_export:
        if a.input_data.suffix.lower()=='.npz': raise ValueError('Export saved results to a directory, then use pack_data.py')
        if (a.data/'plot_data.npz').is_file(): raise ValueError('Export new source CSVs to a separate directory, then repack')
        a.data.mkdir(parents=True,exist_ok=True)
        _DATA_SOURCES.pop(a.data,None)
    else:
        a.plot_only=True
        try: a.table_source=TableSource(a.input_data,a.output,mode=a.verb,refresh=a.refresh)
        except FileNotFoundError as exc: raise MissingInput(str(exc)) from exc
        _DATA_SOURCES[a.data]=a.table_source
    a.img.mkdir(parents=True,exist_ok=True)
    return a

def load_npz(p):
    if not p.is_file(): raise MissingInput(f'Missing {p}')
    with np.load(p,allow_pickle=False) as z: return {k:z[k] for k in z.files}

def read_csv(p):
    p=Path(p)
    stored=_DATA_SOURCES.get(p.parent.resolve())
    if stored is not None:
        rows=stored.read(p.name)
        if not rows: raise MissingInput(f'Table {p.name} is not present in {stored.source}')
        return rows
    if not p.is_file(): raise MissingInput(f'Missing {p}')
    with p.open(newline='',encoding='utf-8') as f: return list(csv.DictReader(f))

def component_rows(rows,a):
    rows=[r for r in rows if r.get('component')==a.component]
    if not rows: raise MissingInput(f'No saved rows for component {a.component}')
    return rows

def saved_table(a,name):
    return component_rows(read_csv(a.csv_dir/f'{name}.csv'),a)

def source(p,a):
    p=Path(p)
    for base,label in [(a.branch_dir,''),(a.csv_dir,'csv/'),(a.results_dir,'native_results/')]:
        if base is not None:
            try: return label+str(p.relative_to(base))
            except ValueError: pass
    return p.name

def data_path(a,stem): return a.data/f'{stem}_{a.component}.csv'

def write_csv(p,rows,fields=None):
    if not rows: raise MissingInput(f'No rows to export: {p.name}')
    if fields is None: fields=list(dict.fromkeys(k for r in rows for k in r))
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    # Do not replace a previously usable cache until a complete export is written.
    fd,tmp=tempfile.mkstemp(dir=p.parent,prefix='.'+p.name+'.',suffix='.tmp')
    try:
        with os.fdopen(fd,'w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)
        os.replace(tmp,p)
    finally:
        if os.path.exists(tmp): os.unlink(tmp)
    print(f'Data: {p} ({len(rows)} rows)')

def cached_rows(p):
    # An absent, zero-byte or header-only CSV needs extraction. A malformed
    # nonempty cache should fail rather than silently falling back to another run.
    p=Path(p)
    if p.parent.resolve() not in _DATA_SOURCES and not p.is_file(): return []
    try: rows=read_csv(p)
    except MissingInput: return []
    if any(None in r or any(v is None for v in r.values()) for r in rows):
        raise ValueError(f'Malformed cached CSV: {p}')
    return rows

def write_or_read_path(a,p,reader,*,depends=()):
    if not a.native_export:
        rows=a.table_source.read(Path(p).name)
        if not rows:
            raise MissingInput(f'No saved table {Path(p).name} in {a.input_data}. This quantity requires its own stored data.')
        if any(r.get('component',a.component)!=a.component for r in rows):
            raise ValueError(f'Stored component mismatch: {p}')
        print(f'Data: {a.table_source.location(Path(p).name)} ({len(rows)} rows; {a.verb})')
        return rows
    force=(a.refresh or any(Path(x) in a.cache_regenerated for x in depends)) and p not in a.cache_regenerated
    rows=[] if force and not a.plot_only else cached_rows(p)
    if rows:
        if any(r.get('component',a.component)!=a.component for r in rows):
            raise ValueError(f'Cached component mismatch: {p}')
        print(f'Stored table: {p.name} ({len(rows)} rows; {a.verb})')
        return rows
    if a.plot_only: raise MissingInput(f'No saved table {p.name} in {a.input_data}. This quantity requires its own stored data.')
    rows=reader(a)
    write_csv(p,rows)
    a.cache_regenerated.add(p)
    return read_csv(p)

def write_or_read(a,stem,reader,*,depends=()):
    return write_or_read_path(a,data_path(a,stem),reader,depends=depends)

def num(x):
    return float(x) if x not in ('',None) else float('nan')

def complex_cols(prefix,z):
    z=complex(z); return {prefix+'_real':z.real,prefix+'_imag':z.imag,prefix+'_abs':abs(z)}

def arrays(rows,x,y):
    r=sorted(rows,key=lambda r:num(r[x])); return np.array([num(t[x]) for t in r]),np.array([num(t.get(y)) for t in r])

def line(ax,rows,y,label,x='photon_energy_eV',**style):
    xx,yy=arrays(rows,x,y)
    if not np.any(np.isfinite(yy)): return False
    # Do not bridge a missing value or pretend isolated samples form a dense spectrum.
    if len(xx)<=4:
        style.setdefault('marker','o')
        if 'ls' not in style and 'linestyle' not in style: style['linestyle']='none'
    ax.plot(xx,yy,label=label,**style); return True

def finish(a,fig,stem):
    from complex_plot import finalize_complex_figure
    finalize_complex_figure(fig)
    if fig.get_layout_engine() is None:
        fig.tight_layout()
    mode=getattr(fig,'_flq_complex_mode',None)
    suffix='_'+complex_mode(mode).lower() if mode else ''
    p=a.img/f'{stem}{suffix}.{a.format}'
    fig.savefig(p,dpi=240,bbox_inches='tight'); plt.close(fig); print('Image:',p)

def label_axis(ax,y):
    ax.set(xlabel='Driving photon energy (eV)',ylabel=y); ax.grid(alpha=.2)
    if ax.get_legend_handles_labels()[0]: ax.legend(fontsize=8)

def one_units(rows,key='chi_units'):
    u={r[key] for r in rows if r.get(key)}
    if len(u)!=1: raise ValueError(f'Expected one {key}, got {u}')
    return u.pop()

def native_files(a):
    if a.results_dir is None: return []
    return sorted((a.results_dir/'per_frequency').glob('FLQ_*.npz'))

def local_hg_files(a): return sorted(a.branch_dir.glob('FLQ_*/PyFLQ/HG_order_2.npz'))

def check_hg(h,path):
    if int(h['harmonic_order'])!=2: raise ValueError(f'Not SHG: {path}')
    q=path.parent/'quasienergies.npz'
    if q.is_file():
        with np.load(q,allow_pickle=False) as z:
            if str(z['generation'])!=str(h['generation']): raise ValueError(f'Stale HG generation: {path}')
            if abs(float(h['energy_eV'])-float(z['omega_au'])*HA_TO_EV)>1e-6: raise ValueError(f'HG energy mismatch: {path}')

def check_frame(rows):
    frames={r.get('basis_frame_id') for r in rows if r.get('basis_frame_id')}
    if len(frames)>1: raise ValueError('Multiple BSE frames in one sweep; select one consistent source')

def groups_to_show(rows,a,metric):
    scores={}
    for r in rows:
        g=r['group_id']; v=num(r.get(metric))
        if np.isfinite(v): scores[g]=max(scores.get(g,-np.inf),abs(v))
    if a.groups:
        out=[g.strip() for g in a.groups.split(',') if g.strip()]
        if not set(out)<=set(scores): raise ValueError(f'Unknown/unavailable groups: {set(out)-set(scores)}')
        return out
    return sorted(scores,key=lambda g:(-scores[g],g))[:a.top]

def run(main):
    try: main()
    except MissingInput as exc: print(f'SKIP: {exc}',file=sys.stderr); raise SystemExit(3)
