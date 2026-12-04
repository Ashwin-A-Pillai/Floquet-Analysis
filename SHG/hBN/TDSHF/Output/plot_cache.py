"""Keep a portable data snapshot beside plots, with an optional CSV cache."""
from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import numpy as np

from data_store import (fingerprint, load_table, table_names, archive_manifest,
                        pack_tables, ARCHIVE_NAME, SCHEMA_VERSION, RECIPE_VERSION)


def _hash(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def _atomic_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix='.' + path.name + '.', suffix='.tmp')
    try:
        with os.fdopen(fd, 'w', encoding='utf-8', newline='') as handle:
            handle.write(text)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def _write_csv(path, rows, fields=None):
    import io
    buffer = io.StringIO(newline='')
    if fields is None:
        fields = list(rows[0]) if rows else []
    writer = csv.DictWriter(buffer, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)
    _atomic_text(path, buffer.getvalue())


def _copy_archive(source, destination):
    """Atomically copy an archive without rewriting an identical snapshot."""
    if destination.is_file() and _hash(source) == _hash(destination):
        return False
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(dir=destination.parent, prefix='.plot_data_', suffix='.npz')
    try:
        with os.fdopen(fd, 'wb') as target, source.open('rb') as original:
            shutil.copyfileobj(original, target)
        os.replace(temporary, destination)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    return True


def _stamp_snapshot(path, source_fingerprint):
    """Record source identity inside the archive, avoiding another small file."""
    with np.load(path, allow_pickle=False) as archive:
        arrays = {name: archive[name] for name in archive.files}
    manifest = json.loads(str(arrays['__manifest__']))
    manifest['snapshot_source_fingerprint'] = source_fingerprint
    arrays['__manifest__'] = np.asarray(json.dumps(manifest, ensure_ascii=False, sort_keys=True), dtype=str)
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix='.plot_data_', suffix='.npz')
    try:
        with os.fdopen(fd, 'wb') as target:
            np.savez_compressed(target, **arrays)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


class TableSource:
    """A source directory/NPZ and a content-validated, optional full CSV cache.

    Light mode keeps one compact source snapshot in output/Data. Full mode also
    stores canonical CSV tables, not plotting transforms, so changing groups or
    complex representation cannot stale it.
    A changed source, recipe version, deleted CSV or edited cache rebuilds it.
    """

    def __init__(self, source, output, *, mode='light', refresh=False):
        self.source = Path(source).expanduser().resolve()
        self.output = Path(output).expanduser().resolve()
        self.mode = mode
        if mode not in {'light', 'full'}:
            raise ValueError('--verb must be light or full')
        if not self.source.exists():
            raise FileNotFoundError(f'No stored plotting data: {self.source}')
        self.names = table_names(self.source)
        if not self.names:
            raise FileNotFoundError(f'No plot_data.npz or CSV tables in {self.source}')
        self.cache = (self.output / 'Data').resolve()
        self.snapshot = self.cache / ARCHIVE_NAME
        source_dir = (self.source if self.source.is_dir() else self.source.parent).resolve()
        if mode == 'full':
            if self.cache == source_dir:
                raise ValueError('The full CSV cache must be separate from --data; choose --output Output/<calc>')
        if self.cache != source_dir:
            self._prune_obsolete_csvs()
        self._prepare_snapshot(refresh, source_dir)
        if mode == 'full':
            self._prepare_full(refresh)

    def _prune_obsolete_csvs(self):
        """Avoid stale CSV fallback after either a light or full source change."""
        path = self.cache / 'cache_manifest.json'
        if not path.is_file():
            return
        try:
            previous = json.loads(path.read_text(encoding='utf-8'))
        except (OSError, ValueError):
            return
        if not isinstance(previous, dict) or not isinstance(previous.get('tables'), dict):
            return
        entries = previous['tables']
        obsolete = []
        for name in set(entries) - set(self.names):
            if (not name or Path(name).name != name or name in {'.', '..'} or
                    not isinstance(entries[name], dict)):
                continue
            file = self.cache / (name + '.csv')
            if file.is_file() and _hash(file) != entries[name].get('sha256'):
                raise ValueError(f'An edited obsolete cache table needs moving before refresh: {file}')
            obsolete.append((name, file))
        # Validate every obsolete file before changing any snapshot or CSV.
        for name, file in obsolete:
            if file.is_file():
                file.unlink()
            del entries[name]
        if obsolete:
            _atomic_text(path, json.dumps(previous, indent=2, sort_keys=True) + '\n')

    def _prepare_snapshot(self, refresh, source_dir):
        if self.cache == source_dir:
            # Input already occupies the requested Data directory. Reuse it;
            # adding/repacking files there would change the authoritative source.
            self.read_source = self.source
            print(f'Data: {self.source} (existing stored data reused)')
            return
        source_archive = (self.source if self.source.is_file() and self.source.suffix.lower() == '.npz'
                          else self.source / ARCHIVE_NAME)
        self.cache.mkdir(parents=True, exist_ok=True)
        if source_archive.is_file() and set(archive_manifest(source_archive)['tables']) == set(self.names):
            changed = _copy_archive(source_archive, self.snapshot)
            self.read_source = self.snapshot
            print(f'Data: {self.snapshot} (compact archive {"copied" if changed else "reused"})')
            return
        identity = fingerprint(self.source)
        if self.snapshot.is_file() and not refresh:
            try:
                saved = archive_manifest(self.snapshot)
                if (saved.get('snapshot_source_fingerprint') == identity and
                        set(saved['tables']) == set(self.names)):
                    self.read_source = self.snapshot
                    print(f'Data: {self.snapshot} (compact archive reused)')
                    return
            except (ValueError, OSError):
                pass
        if not source_archive.is_file():
            pack_tables(self.source, self.snapshot)
        else:
            # Preserve archive precedence while including extra CSV-only tables.
            # Intermediate CSVs exist only while constructing this snapshot.
            with tempfile.TemporaryDirectory(prefix='plot_snapshot_') as temporary:
                staging = Path(temporary)
                stored_schema = archive_manifest(source_archive)['tables']
                for name in self.names:
                    rows = load_table(self.source, name)
                    if name in stored_schema:
                        fields = stored_schema[name]['fields']
                    else:
                        with (self.source / (name + '.csv')).open(newline='', encoding='utf-8-sig') as stream:
                            fields = csv.DictReader(stream).fieldnames
                    _write_csv(staging / (name + '.csv'), rows, fields)
                pack_tables(staging, self.snapshot)
        _stamp_snapshot(self.snapshot, identity)
        self.read_source = self.snapshot
        print(f'Data: {self.snapshot} (compact archive prepared)')

    def _prepare_full(self, refresh):
        identity = {'source_fingerprint': fingerprint(self.source),
                    'schema_version': SCHEMA_VERSION, 'recipe_version': RECIPE_VERSION}
        path = self.cache / 'cache_manifest.json'
        previous = {}
        if path.is_file():
            try:
                previous = json.loads(path.read_text(encoding='utf-8'))
            except (OSError, ValueError):
                pass
        if not isinstance(previous, dict):
            previous = {}
        valid = not refresh and all(previous.get(k) == v for k, v in identity.items())
        entries = previous.get('tables', {})
        if not isinstance(entries, dict) or any(not isinstance(v, dict) for v in entries.values()):
            entries = {}
        valid = valid and set(entries) == set(self.names)
        if valid:
            for name in self.names:
                file = self.cache / (name + '.csv')
                if not file.is_file() or _hash(file) != entries[name].get('sha256'):
                    valid = False
                    break
        if valid:
            print(f'Full CSV cache: {self.cache} (reused)')
            return
        self.cache.mkdir(parents=True, exist_ok=True)
        entries = {}
        stored_schema = archive_manifest(self.snapshot)['tables']
        for name in self.names:
            rows = load_table(self.source, name, mode='full')
            file = self.cache / (name + '.csv')
            _write_csv(file, rows, stored_schema[name]['fields'])
            entries[name] = {'rows': len(rows), 'sha256': _hash(file)}
        manifest = {**identity, 'source': str(self.source), 'tables': entries,
                    'contents': 'Canonical physical tables; complex display transforms are not cached.'}
        _atomic_text(path, json.dumps(manifest, indent=2, sort_keys=True) + '\n')
        print(f'Full CSV cache: {self.cache} ({len(entries)} tables rebuilt)')

    def read(self, name):
        name = Path(name).stem
        if name not in self.names:
            return []
        if self.mode == 'light':
            return load_table(self.read_source, name, mode='light')
        with (self.cache / (name + '.csv')).open(newline='', encoding='utf-8') as handle:
            return list(csv.DictReader(handle))

    def location(self, name):
        name = Path(name).stem
        if self.mode == 'full':
            return str(self.cache / (name + '.csv'))
        source = self.read_source
        archive = source if source.is_file() else source / ARCHIVE_NAME
        if archive.is_file() and name in archive_manifest(archive)['tables']:
            return f'{archive} :: {name}'
        return str(source / (name + '.csv'))
