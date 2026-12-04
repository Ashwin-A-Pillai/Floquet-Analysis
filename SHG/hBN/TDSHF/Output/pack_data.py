#!/usr/bin/env python3
"""Combine existing plotting CSVs into one portable compressed NPZ archive."""
import argparse
import json
from pathlib import Path

from data_store import ARCHIVE_NAME, DataStoreError, pack_tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "Data",
                        help="Directory containing the existing CSV tables")
    parser.add_argument("--output", type=Path,
                        help=f"Compressed archive (default: DATA/{ARCHIVE_NAME})")
    parser.add_argument("--manifest", type=Path,
                        help="Optional readable JSON copy of the embedded manifest")
    parser.add_argument("--keep-derived", action="store_true",
                        help="Store all numerical columns instead of rebuilding verified redundant tables")
    args = parser.parse_args()
    output = args.output or args.data / ARCHIVE_NAME
    try:
        manifest = pack_tables(args.data, output, derive=not args.keep_derived)
    except (DataStoreError, OSError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    if args.manifest:
        args.manifest.parent.mkdir(parents=True, exist_ok=True)
        args.manifest.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    count = len(manifest["tables"])
    derived = sum(t["storage"] == "derived" for t in manifest["tables"].values())
    aliases = sum(t["storage"] == "alias" for t in manifest["tables"].values())
    original = manifest["source_bytes"]
    compressed = output.stat().st_size
    print(f"Packed {count} tables: {output}")
    print(f"{original:,} CSV bytes -> {compressed:,} NPZ bytes ({100 * compressed / original:.1f}% of input)")
    print(f"Recomputed tables: {derived}; exact duplicate aliases: {aliases}")
    for name, table in manifest["tables"].items():
        if "derivation_fallback" in table:
            print(f"Stored in full: {name}: {table['derivation_fallback']}")
    print("The input CSV files were preserved.")


if __name__ == "__main__":
    main()
