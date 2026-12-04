#!/usr/bin/env python3
"""Portable, versioned storage for the saved plotting tables.

Primitive CSV fields are dictionary encoded as Unicode arrays and integer codes.
This preserves decimal strings, units, identifiers and provenance exactly, without
object arrays or pickle.  Four redundant numerical tables can instead be rebuilt
from saved amplitudes/pathways.  A recipe is used only after its numerical result
has been checked against every original row during packing.  No simulation or
access to the provenance paths is performed here.

Public API: ``pack_tables``, ``load_table``, ``table_names``, ``fingerprint``.
The caller implements the ``full`` CSV cache; ``light`` loads never write files.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile
from typing import Callable

import numpy as np


FORMAT = "floquet_plot_data"
SCHEMA_VERSION = 1
RECIPE_VERSION = 1
ARCHIVE_NAME = "plot_data.npz"
_READERS: dict[tuple, "_Reader"] = {}
_HASHES: dict[tuple, str] = {}


class DataStoreError(ValueError):
    """Malformed, incompatible or internally inconsistent saved data."""


def _name(value: str | Path) -> str:
    name = str(value)
    if name.endswith(".csv"):
        name = name[:-4]
    if not name or name in {".", ".."} or "/" in name or "\\" in name:
        raise DataStoreError(f"Expected a table basename, received {value!r}")
    return name


def _signature(path: Path) -> tuple:
    stat = path.stat()
    return (str(path.resolve()), stat.st_dev, stat.st_ino, stat.st_size,
            stat.st_mtime_ns, stat.st_ctime_ns)


def _file_hash(path: Path) -> str:
    signature = _signature(path)
    if signature not in _HASHES:
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        _HASHES[signature] = digest.hexdigest()
    return _HASHES[signature]


def _archive_path(data: str | Path) -> Path | None:
    path = Path(data)
    if path.is_file() and path.suffix.lower() == ".npz":
        return path
    if path.is_dir() and (path / ARCHIVE_NAME).is_file():
        return path / ARCHIVE_NAME
    return None


def fingerprint(data: str | Path) -> str:
    """Content identity for cache invalidation, memoized by file stat per process.

    In a mixed directory the archive takes precedence for its tables.  CSV files
    remain part of the identity, so adding or updating a fallback table also
    invalidates the caller's full-data cache.
    """
    path = Path(data)
    files = ([path] if path.is_file() else
             sorted(path.glob("*.csv")) + ([path / ARCHIVE_NAME]
             if (path / ARCHIVE_NAME).is_file() else []))
    digest = hashlib.sha256(f"{FORMAT}:{SCHEMA_VERSION}:{RECIPE_VERSION}".encode())
    for item in sorted(files):
        digest.update(item.name.encode("utf-8"))
        digest.update(b"\0")
        digest.update(_file_hash(item).encode("ascii"))
    return digest.hexdigest()


def _csv_table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = list(reader.fieldnames or [])
        if len(fields) != len(set(fields)) or any(not f for f in fields):
            raise DataStoreError(f"Invalid or duplicate CSV columns: {path.name}")
        rows = list(reader)
    if any(None in row or any(v is None for v in row.values()) for row in rows):
        raise DataStoreError(f"CSV row width does not match its header: {path.name}")
    return fields, rows


def _value(row: dict, prefix: str) -> complex:
    return complex(float(row[prefix + "_real"]), float(row[prefix + "_imag"]))


def _parts(prefix: str, value: complex) -> dict[str, str]:
    return {prefix + "_real": format(value.real, ".17g"),
            prefix + "_imag": format(value.imag, ".17g"),
            prefix + "_abs": format(abs(value), ".17g")}


def _complex_fields(*prefixes: str) -> list[str]:
    return [prefix + "_" + part for prefix in prefixes
            for part in ("real", "imag", "abs")]


def _unique(rows: list[dict], key: Callable) -> dict:
    out = {}
    for row in rows:
        identity = key(row)
        if identity in out:
            raise DataStoreError(f"Duplicate source identity in derived table: {identity}")
        out[identity] = row
    return out


def _group_catalogue(rows: list[dict]) -> dict:
    """Complete state membership and group optical values for each calculation."""
    result = {}
    for row in rows:
        calc = row["calc"]
        item = result.setdefault(calc, {"groups": {}, "states": {}, "members": {}})
        if row["level"] == "group":
            gid = row["group_id"]
            if gid in item["groups"]:
                raise DataStoreError(f"Duplicate group {calc}/{gid}")
            item["groups"][gid] = row
        elif row["level"] == "state":
            sid, gid = int(row["state"]), row["group_id"]
            if sid in item["states"]:
                raise DataStoreError(f"Duplicate state {calc}/{sid}")
            item["states"][sid] = row
            item["members"].setdefault(gid, set()).add(sid)
    for calc, item in result.items():
        if set(item["groups"]) != set(item["members"]):
            raise DataStoreError(f"Incomplete state/group catalogue for {calc}")
        for gid, row in item["groups"].items():
            members = item["members"][gid]
            if row.get("group_members") and set(map(int, row["group_members"].split(";"))) != members:
                raise DataStoreError(f"Incomplete multiplet {calc}/{gid}")
        item["cutoffs"] = {gid: max(float(item["states"][sid]["exciton_energy_eV"])
                                   for sid in members)
                           for gid, members in item["members"].items()}
    return result


def _derive(recipe: dict, skeleton: list[dict], loader: Callable) -> list[dict]:
    name, deps = recipe["name"], recipe["dependencies"]
    numeric = {}
    if name == "group_norms":
        groups = {}
        for row in loader(deps["amplitudes"]):
            key = (row["calc"], row["harmonic"], row["group_id"])
            groups.setdefault(key, []).append(row)
        for key, rows in groups.items():
            _unique(rows, lambda r: r["state"])
            frames = {r.get("basis_frame_id", "") for r in rows}
            if len(frames) != 1:
                raise DataStoreError("A multiplet mixes incompatible basis frames")
            q = sum(float(r["X_abs2"]) for r in rows)
            numeric[key] = {"Q": format(q, ".17g"),
                            "sqrt_Q": format(math.sqrt(q), ".17g")}
        row_key = lambda r: (r["calc"], r["harmonic"], r["group_id"])
    elif name == "exciton_totals":
        groups = {}
        for row in loader(deps["spectra"]):
            if row["level"] == "group":
                groups.setdefault(row["calc"], []).append(row)
        totals = _unique(loader(deps["decomposition"]), lambda r: r["calc"])
        for calc, rows in groups.items():
            _unique(rows, lambda r: r["group_id"])
            total = totals[calc]
            for row in rows:
                for field in ("basis_frame_id", "component", "chi_units"):
                    if field in row and field in total and row[field] != total[field]:
                        raise DataStoreError(f"{field} mismatch for {calc}")
                if abs(float(row["photon_energy_eV"]) - float(total["photon_energy_eV"])) > 1e-10:
                    raise DataStoreError(f"Photon-energy mismatch for {calc}")
            parts = _parts("chi_inter_selected", sum((_value(r, "chi_inter") for r in rows), 0j))
            for prefix in ("chi_floquet_total", "chi_inter_full", "chi_omitted_inter", "chi_unresolved_full"):
                for part in ("real", "imag", "abs"):
                    field = prefix + "_" + part
                    parts[field] = total[field]
            numeric[calc] = parts
        row_key = lambda r: r["calc"]
    elif name == "exciton_cumulative":
        catalogue = _group_catalogue(loader(deps["spectra"]))
        for calc, item in catalogue.items():
            groups = item["groups"]
            total = sum((_value(r, "chi_inter") for r in groups.values()), 0j)
            running = 0j
            count = 0
            for gid in sorted(groups, key=lambda g: (item["cutoffs"][g], g)):
                running += _value(groups[gid], "chi_inter")
                count += len(item["members"][gid])
                numeric[(calc, gid)] = {
                    **_parts("chi_inter_cumulative", running),
                    **_parts("selected_interband_remainder", total - running),
                    "_count": count, "_cutoff": item["cutoffs"][gid]}
        for row in skeleton:
            values = numeric[(row["calc"], row["group_id"])]
            if int(row["states_included"]) != values["_count"] or not math.isclose(
                    float(row["energy_cutoff_eV"]), values["_cutoff"], rel_tol=0, abs_tol=1e-10):
                raise DataStoreError("Cumulative cutoff does not include complete saved groups")
        row_key = lambda r: (r["calc"], r["group_id"])
    elif name == "candidate_cumulative":
        catalogue = _group_catalogue(loader(deps["spectra"]))
        by_calc = {}
        for row in loader(deps["pathways"]):
            by_calc.setdefault(row["calc"], []).append(row)
        pathways = {calc: _unique(rows, lambda r: (int(r["bra_state"]), int(r["ket_state"])))
                    for calc, rows in by_calc.items()}
        for row in skeleton:
            calc, gid = row["calc"], row["group_id"]
            item, cutoff = catalogue[calc], float(row["cutoff_eV"])
            selected = {sid for g, members in item["members"].items()
                        if item["cutoffs"][g] <= cutoff + 1e-12 for sid in members}
            if int(row["state_count"]) != len(selected):
                raise DataStoreError("Candidate cumulative state membership differs")
            paths = pathways[calc]
            if any((bra, ket) not in paths for bra in selected for ket in selected):
                raise DataStoreError("Missing complex intraband pathway")
            total = sum((_value(path, "chi") for (bra, ket), path in paths.items()
                         if bra in selected and ket in selected), 0j)
            numeric[(calc, gid)] = _parts("chi", total)
        row_key = lambda r: (r["calc"], r["group_id"])
    else:
        raise DataStoreError(f"Unknown derived-table recipe: {name!r}")
    return [{**row, **{field: numeric[row_key(row)][field] for field in recipe["columns"]}}
            for row in skeleton]


def _recipe(name: str, tables: dict) -> dict | None:
    choices = (
        ("exciton_group_norms_", "group_norms", {"amplitudes": "exciton_amplitudes_"}, ["Q", "sqrt_Q"]),
        ("exciton_totals_", "exciton_totals", {"spectra": "exciton_spectra_", "decomposition": "decomposition_"},
         _complex_fields("chi_inter_selected", "chi_floquet_total", "chi_inter_full", "chi_omitted_inter", "chi_unresolved_full")),
        ("exciton_cumulative_", "exciton_cumulative", {"spectra": "exciton_spectra_"},
         _complex_fields("chi_inter_cumulative", "selected_interband_remainder")),
        ("candidate_cumulative_", "candidate_cumulative", {"spectra": "exciton_spectra_", "pathways": "candidate_pathways_"},
         _complex_fields("chi")),
    )
    for prefix, recipe_name, dependencies, columns in choices:
        if name.startswith(prefix):
            suffix = name[len(prefix):]
            deps = {key: value + suffix for key, value in dependencies.items()}
            if all(dep in tables for dep in deps.values()) and set(columns) <= set(tables[name][0]):
                return {"name": recipe_name, "version": RECIPE_VERSION,
                        "dependencies": deps, "columns": columns}
    return None


def _validate_recipe(original: list[dict], computed: list[dict], columns: list[str]) -> dict:
    if len(original) != len(computed):
        raise DataStoreError("Derived table row count changed")
    max_error = 0.0
    for field in columns:
        expected = np.array([float(r[field]) for r in original])
        actual = np.array([float(r[field]) for r in computed])
        finite = np.isfinite(expected)
        scale = float(np.max(np.abs(expected[finite]))) if np.any(finite) else 0.0
        atol = 64 * np.finfo(np.float64).eps * scale
        if not np.allclose(expected, actual, rtol=2e-12, atol=atol, equal_nan=True):
            raise DataStoreError(f"Saved {field} does not agree with the proposed recipe")
        if np.any(finite):
            max_error = max(max_error, float(np.max(np.abs(expected[finite] - actual[finite]))))
    return {"relative_tolerance": 2e-12, "absolute_tolerance": "64*float64_eps*column_max_abs",
            "maximum_absolute_roundoff": max_error}


def pack_tables(data: str | Path, output: str | Path, *, derive: bool = True) -> dict:
    """Pack CSVs non-destructively; unknown tables are preserved column for column.

    A table whose derivation cannot be verified is stored in full.  The returned
    manifest records the fallback reason.  Original CSV files are never changed.
    """
    data, output = Path(data), Path(output)
    paths = sorted(data.glob("*.csv"))
    if not paths:
        raise DataStoreError(f"No CSV input tables found in {data}")
    if output.suffix.lower() != ".npz":
        raise DataStoreError("The output archive must have an .npz extension")
    tables = {_name(path.stem): _csv_table(path) for path in paths}
    arrays = {}
    manifest = {"format": FORMAT, "schema_version": SCHEMA_VERSION,
                "recipe_version": RECIPE_VERSION, "encoding": "unicode_dictionary",
                "source_bytes": sum(path.stat().st_size for path in paths),
                "tables": {}}
    digests = {}
    for index, path in enumerate(paths):
        name = _name(path.stem)
        fields, original = tables[name]
        digest = _file_hash(path)
        entry = {"fields": fields, "rows": len(original), "source_file": path.name,
                 "source_sha256": digest, "source_bytes": path.stat().st_size}
        manifest["tables"][name] = entry
        if digest in digests and tables[digests[digest]] == tables[name]:
            entry.update(storage="alias", target=digests[digest])
            continue
        digests[digest] = name
        recipe = _recipe(name, tables) if derive else None
        rows, stored_fields = original, fields
        if recipe:
            try:
                skeleton = [{k: v for k, v in row.items() if k not in recipe["columns"]} for row in original]
                computed = _derive(recipe, skeleton, lambda dep: tables[dep][1])
                recipe["validation"] = _validate_recipe(original, computed, recipe["columns"])
                rows, stored_fields = skeleton, [f for f in fields if f not in recipe["columns"]]
                entry.update(storage="derived", recipe=recipe)
            except (DataStoreError, KeyError, ValueError, TypeError, OverflowError) as error:
                entry["derivation_fallback"] = str(error)
        entry.setdefault("storage", "columns")
        entry["columns"] = {}
        for j, field in enumerate(stored_fields):
            values = [row[field] for row in rows]
            dictionary = {}
            codes = []
            for value in values:
                if value not in dictionary:
                    dictionary[value] = len(dictionary)
                codes.append(dictionary[value])
            key = f"t{index:04d}_c{j:03d}"
            arrays[key + "_values"] = np.asarray(list(dictionary), dtype=str)
            column = {"values": key + "_values"}
            if len(dictionary) > 1:
                dtype = np.uint8 if len(dictionary) <= 256 else np.uint16 if len(dictionary) <= 65536 else np.uint32
                arrays[key + "_codes"] = np.asarray(codes, dtype=dtype)
                column["codes"] = key + "_codes"
            entry["columns"][field] = column
    arrays["__manifest__"] = np.asarray(json.dumps(manifest, ensure_ascii=False, sort_keys=True), dtype=str)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=output.parent, prefix=".plot_data_", suffix=".npz", delete=False) as handle:
            temporary = Path(handle.name)
            np.savez_compressed(handle, **arrays)
        # Validate all recipes and dictionary references before publishing it.
        reader = _Reader(temporary)
        for name in manifest["tables"]:
            reader.load(name)
        os.replace(temporary, output)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
    return manifest


class _Reader:
    def __init__(self, path: Path):
        try:
            with np.load(path, allow_pickle=False) as archive:
                raw = archive["__manifest__"]
                if raw.ndim != 0 or raw.dtype.kind != "U":
                    raise DataStoreError("The NPZ manifest must be one Unicode scalar")
                self.manifest = json.loads(str(raw))
                if not isinstance(self.manifest, dict) or self.manifest.get("format") != FORMAT:
                    raise DataStoreError("Not a Floquet plotting-data archive")
                if self.manifest.get("schema_version") != SCHEMA_VERSION:
                    raise DataStoreError(f"Unsupported plotting-data schema: {self.manifest.get('schema_version')!r}")
                if self.manifest.get("recipe_version") != RECIPE_VERSION:
                    raise DataStoreError("Unsupported derived-table recipe version")
                if self.manifest.get("encoding") != "unicode_dictionary":
                    raise DataStoreError("Unsupported archive column encoding")
                if not isinstance(self.manifest.get("tables"), dict):
                    raise DataStoreError("The archive table catalogue is missing")
                self.arrays = {key: archive[key] for key in archive.files if key != "__manifest__"}
        except DataStoreError:
            raise
        except (ValueError, KeyError, TypeError, OSError, json.JSONDecodeError) as error:
            raise DataStoreError(f"Cannot read plotting-data archive {path.name}: {error}") from error
        self.cache = {}
        self.active = set()
        for name in self.manifest["tables"]:
            _name(name)

    def load(self, name: str) -> list[dict[str, str]]:
        if name in self.cache:
            return self.cache[name]
        entry = self.manifest["tables"].get(name)
        if entry is None:
            return []
        if name in self.active:
            raise DataStoreError(f"Circular archive dependency involving {name}")
        self.active.add(name)
        try:
            fields, nrow = entry["fields"], entry["rows"]
            if not isinstance(fields, list) or any(not isinstance(f, str) or not f for f in fields) or len(set(fields)) != len(fields):
                raise DataStoreError(f"Invalid columns for {name}")
            if type(nrow) is not int or nrow < 0:
                raise DataStoreError(f"Invalid row count for {name}")
            storage = entry["storage"]
            if storage == "alias":
                target = _name(entry["target"])
                if target not in self.manifest["tables"]:
                    raise DataStoreError(f"Unknown alias target {target}")
                rows = self.load(target)
                if self.manifest["tables"][target]["fields"] != fields:
                    raise DataStoreError(f"Alias schema mismatch for {name}")
            elif storage in {"columns", "derived"}:
                decoded = {}
                for field, column in entry["columns"].items():
                    values = self.arrays[column["values"]]
                    if field not in fields or values.ndim != 1 or values.dtype.kind != "U":
                        raise DataStoreError(f"Invalid dictionary column {name}/{field}")
                    if "codes" in column:
                        codes = self.arrays[column["codes"]]
                        if codes.ndim != 1 or codes.size != nrow or codes.dtype.kind not in "iu" or (codes.size and (np.min(codes) < 0 or np.max(codes) >= len(values))):
                            raise DataStoreError(f"Invalid dictionary indexes {name}/{field}")
                        decoded[field] = values[codes].tolist()
                    else:
                        if (nrow and len(values) != 1) or (not nrow and len(values) != 0):
                            raise DataStoreError(f"Invalid constant column {name}/{field}")
                        decoded[field] = ([str(values[0])] * nrow) if nrow else []
                rows = [{field: column[i] for field, column in decoded.items()} for i in range(nrow)]
                if storage == "derived":
                    recipe = entry["recipe"]
                    if recipe["version"] != RECIPE_VERSION or not isinstance(recipe["dependencies"], dict):
                        raise DataStoreError(f"Invalid recipe for {name}")
                    if any(dep not in self.manifest["tables"] for dep in recipe["dependencies"].values()):
                        raise DataStoreError(f"Missing recipe dependency for {name}")
                    rows = _derive(recipe, rows, self.load)
                if set(decoded) | (set(entry["recipe"]["columns"]) if storage == "derived" else set()) != set(fields):
                    raise DataStoreError(f"Stored columns do not match the schema for {name}")
            else:
                raise DataStoreError(f"Unknown table storage kind: {storage!r}")
            if len(rows) != nrow or any(set(row) != set(fields) for row in rows):
                raise DataStoreError(f"Row/schema mismatch for {name}")
            rows = [{field: row[field] for field in fields} for row in rows]
            self.cache[name] = rows
            return rows
        except DataStoreError:
            raise
        except (ValueError, KeyError, TypeError, IndexError, OverflowError) as error:
            raise DataStoreError(f"Invalid saved table {name}: {error}") from error
        finally:
            self.active.remove(name)


def _reader(path: Path) -> _Reader:
    signature = _signature(path)
    if signature not in _READERS:
        # A re-packed archive should not keep its old full table cache alive.
        for key in list(_READERS):
            if key[0] == signature[0]:
                del _READERS[key]
        _READERS[signature] = _Reader(path)
    return _READERS[signature]


def table_names(data: str | Path) -> list[str]:
    """List available table stems; no table CSVs are generated."""
    path = Path(data)
    archive = _archive_path(path)
    names = set(_reader(archive).manifest["tables"]) if archive else set()
    if path.is_dir():
        names.update(p.stem for p in path.glob("*.csv"))
    return sorted(names)


def load_table(data: str | Path, table_name: str | Path, *, mode: str = "light") -> list[dict[str, str]]:
    """Return an independent list of CSV-compatible string rows, or [] if absent.

    ``data`` accepts a CSV directory or an explicit NPZ path.  A directory's
    ``plot_data.npz`` has precedence, with fallback to CSV for additional tables.
    Both modes read the same data; the plotting caller manages any full CSV cache.
    """
    if mode.lower() not in {"light", "full"}:
        raise DataStoreError("Data verbosity must be 'light' or 'full'")
    name, path = _name(table_name), Path(data)
    archive = _archive_path(path)
    if archive:
        reader = _reader(archive)
        if name in reader.manifest["tables"]:
            return [dict(row) for row in reader.load(name)]
    csv_path = path / (name + ".csv")
    return _csv_table(csv_path)[1] if csv_path.is_file() else []


def archive_manifest(data: str | Path) -> dict:
    """Return a JSON-safe copy of an archive's schema and source provenance."""
    archive = _archive_path(data)
    if archive is None:
        raise DataStoreError(f"No {ARCHIVE_NAME} archive found in {data}")
    return json.loads(json.dumps(_reader(archive).manifest))
