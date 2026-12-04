#!/usr/bin/env python3
"""Extend the portable plot archive using existing saved band/FKS snapshots only.

Each table is independent. Failed/missing inputs are reported and never replaced
with another calculation's data. Publish the successfully checked tables even
if some snapshots are unavailable. No propagation, fitting or BSE is performed.
"""
from __future__ import annotations
import argparse
import json
import os
import shutil
import tempfile
import zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import numpy as np
import bands
import fks_projection
from common import write_csv, resolve_branch, MissingInput
from data_store import table_names, load_table, pack_tables
from interference import parse_selection, require


def verify_rows(rows, calc, generation, energy):
    require(bool(rows), f'Empty snapshot: {calc}')
    require(all(r['calc']==calc for r in rows), f'Calculation mismatch: {calc}')
    require(all(r['source_generation']==generation for r in rows),
            f'Generation mismatch with the saved optical response: {calc}')
    require(all(abs(float(r['photon_energy_eV'])-energy)<1e-6 for r in rows),
            f'Photon energy mismatch with the saved optical response: {calc}')


def band_diagnostics(rows):
    rr=[r for r in rows if r['kind']=='Floquet' and int(r['replica'])==0]
    require(bool(rr),'No Floquet bands in snapshot')
    r=rr[0]
    invalid=[x for x in rr if not np.isfinite(float(x['energy_eV']))]
    require(all(x.get('phase_status')=='masked_low_modulus' for x in invalid),
            'Unexplained nonfinite quasienergy')
    def number(k):
        v=float(r.get(k,'nan')); return v if np.isfinite(v) else None
    return dict(phase_method=r.get('phase_interpolation_method','legacy'),
                minimum_modulus=number('minimum_multiplier_modulus'),
                absolute_minimum_modulus=number('absolute_minimum_multiplier_modulus'),
                relative_minimum_modulus=number('relative_minimum_multiplier_modulus'),
                on_grid_error_eV=number('on_grid_error_eV'),
                on_grid_count=int(r.get('on_grid_count',0)),
                masked_mode_path_samples=len(invalid),mode_path_samples=len(rr))


def atomic_copy(src,dst):
    dst.parent.mkdir(parents=True,exist_ok=True)
    fd,t=tempfile.mkstemp(dir=dst.parent,prefix='.'+dst.stem+'_',suffix=dst.suffix)
    os.close(fd)
    try: shutil.copyfile(src,t); os.replace(t,dst)
    finally: Path(t).unlink(missing_ok=True)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=Path(os.environ.get('DATA',Path(__file__).resolve().parent/'Data/plot_data.npz')))
    p.add_argument('--workdir',required=True,type=Path)
    p.add_argument('--branch',default='FS_TDSHF')
    p.add_argument('--IBZ','--ibz',dest='ibz',required=True,type=Path)
    p.add_argument('--output',required=True,type=Path,help='New NPZ, distinct from original data')
    p.add_argument('--calcs',nargs='+',required=True,help='FLQ identifiers or all (complete optical scan)')
    p.add_argument('--component',choices=list('xyz'),default='y')
    p.add_argument('--kpt',type=int,default=1)
    p.add_argument('--initial-band',type=int)
    p.add_argument('--path-points',type=int,default=30)
    p.add_argument('--replicas',type=int,default=2)
    p.add_argument('--ks-band-min',type=int)
    p.add_argument('--ks-band-max',type=int)
    p.add_argument('--phase-method',choices=['auto','absolute','ks-relative'],default='auto',
        help='auto preserves the absolute-phase interpolant when well-conditioned; otherwise tests a KS-relative interpolant for the entire path')
    p.add_argument('--phase-policy',choices=['mask','error'],default='mask',
        help='mask points below the original modulus threshold; error rejects that band table but not other snapshots')
    p.add_argument('--strict',action='store_true',help='Exit nonzero after saving if any table is unavailable, rejected, or masked')
    a=p.parse_args(argv)
    require(a.output.suffix.lower()=='.npz','Output must be an NPZ')
    source=a.data.expanduser().resolve();dest=a.output.expanduser().resolve()
    require(source.exists(),'Missing optical plotting data')
    require(dest != source and (not source.is_dir() or dest != source/'plot_data.npz'), 'Do not overwrite the original archive')
    require(a.ibz.is_file(),'Missing high-symmetry path CSV')
    require(a.kpt>=1 and a.path_points>=2 and a.replicas>=0,'Invalid snapshot options')
    tables=table_names(source);require(bool(tables),'No stored tables')
    refs=[r for r in load_table(source,'decomposition_'+a.component) if r['component']==a.component]
    by={r['calc']:r for r in refs}
    require(bool(by) and len(by)==len(refs),'Missing or duplicate optical decomposition data')
    names=sorted(by,key=lambda c:float(by[c]['photon_energy_eV'])) if a.calcs==['all'] else parse_selection(a.calcs)
    require(set(names)<=set(by),f'Unknown calculations: {sorted(set(names)-set(by))}')
    branch=resolve_branch(a.workdir,a.branch)
    report=[]; added=[]
    with TemporaryDirectory(prefix='shg_snapshots_') as td:
        tmp=Path(td); stage=tmp/'tables';stage.mkdir()
        # Preserve all original logical tables, including candidate statuses.
        for name in tables:
            write_csv(stage/(name+'.csv'),load_table(source,name))
        for c in names:
            r=by[c]; generation=r['source_generation']; energy=float(r['photon_energy_eV'])
            tag=f'FKS_{c}_k{a.kpt}_n{a.initial_band if a.initial_band is not None else "highest"}'
            for name,producer,required in [(f'bands_{c}',bands.export,['quasienergies.npz']),
                                           (tag,fks_projection.export,['quasienergies.npz','fourier.npz'])]:
                entry=dict(calc=c,table=name,photon_energy_eV=energy,source_generation=generation)
                is_band=name.startswith('bands_')
                if name in tables:
                    # Existing data are not regenerated. Check compatibility and
                    # never silently relabel mismatched stored snapshots.
                    rows=load_table(source,name)
                    try:
                        verify_rows(rows,c,generation,energy)
                        entry.update(band_diagnostics(rows) if is_band else {})
                    except (ValueError,KeyError,TypeError) as exc:
                        # A mismatched original is a data-integrity error, not a
                        # failed new export: do not publish an inconsistent archive.
                        raise ValueError(f'Original stored snapshot {name} is inconsistent: {exc}') from exc
                    entry['status']='already_stored'; print('Already stored:',name)
                    report.append(entry); continue
                absent=[f for f in required if not (branch/c/'PyFLQ'/f).is_file()]
                if absent:
                    entry.update(status='missing_input',reason=f'Missing saved inputs {absent}')
                    report.append(entry); print(f'SKIP {name}: {entry["reason"]}');continue
                ns=SimpleNamespace(branch_dir=branch,calc=c,ibz=a.ibz,replicas=a.replicas,
                    path_points=a.path_points,band_gauge='ks-connected',floquet_align='global',
                    phase_method=a.phase_method,phase_policy=a.phase_policy,
                    ks_band_min=a.ks_band_min,ks_band_max=a.ks_band_max,energy_zero_eV=None,
                    kpt=a.kpt,initial_band=a.initial_band,csv_dir=None,results_dir=None)
                try:
                    rows=producer(ns)
                    verify_rows(rows,c,generation,energy)
                    if is_band: entry.update(band_diagnostics(rows))
                except (MissingInput,ValueError,KeyError,TypeError,OSError,EOFError,zipfile.BadZipFile) as exc:
                    entry.update(status='rejected',reason=f'{type(exc).__name__}: {exc}')
                    report.append(entry); print(f'SKIP {name}: {entry["reason"]}');continue
                write_csv(stage/(name+'.csv'),rows)
                entry['status']='exported_with_gaps' if entry.get('masked_mode_path_samples',0) else 'exported'
                report.append(entry);added.append((c,name))
        candidate=tmp/'plot_data.npz'
        pack_tables(stage,candidate)
        for name in tables:
            require(load_table(source,name)==load_table(candidate,name), f'Original table changed: {name}')
        for c,name in added:
            verify_rows(load_table(candidate,name),c,by[c]['source_generation'],float(by[c]['photon_energy_eV']))
        atomic_copy(candidate,dest)
        counts={status:sum(r['status']==status for r in report) for status in
                ('already_stored','exported','exported_with_gaps','missing_input','rejected')}
        incomplete=[r for r in report if r['status'] in ('missing_input','rejected') or r.get('masked_mode_path_samples',0)]
        status=dict(status='complete' if not incomplete else 'partial',source=str(source),output=str(dest),
            phase_method=a.phase_method,phase_policy=a.phase_policy,phase_threshold=bands.PHASE_THRESHOLD,
            requested_calculations=names,original_tables_preserved=len(tables),counts=counts,tables=report)
        info=tmp/'report.json';info.write_text(json.dumps(status,indent=2,allow_nan=False)+'\n')
        report_path=dest.with_suffix('.snapshot_report.json');atomic_copy(info,report_path)
    print(f'Added {len(added)} missing tables: {dest}')
    print('Snapshot counts:',json.dumps(counts));print('Report:',report_path)
    if incomplete:
        print('WARNING: some snapshots are unavailable or have masked points. See report; all other valid data were saved.')
        if a.strict: raise SystemExit(2)


if __name__=='__main__':main()
