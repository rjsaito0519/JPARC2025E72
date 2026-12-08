#!/usr/bin/env python3
"""Read-only private ROOT attempt inventory. Never deletes files or starts jobs."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.lib.decode_inventory import inventory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=int)
    parser.add_argument("--lane", choices=("hodo", "bcin", "bcout", "d5"))
    parser.add_argument("--limit", type=int, default=100, help="max attempts whose file sizes are inspected")
    parser.add_argument("--keep", action="append", default=[], help="retain an explicit attempt path or name")
    parser.add_argument("--reference-root", action="append", type=Path, help="override metadata directory roots; repeat as needed")
    parser.add_argument("--max-files", type=int, default=20000)
    parser.add_argument("--max-text-bytes", type=int, default=8*1024*1024)
    parser.add_argument("--dry-run", action="store_true", help="inventory is always read-only")
    args = parser.parse_args()
    try:
        report = inventory(run=args.run, lane=args.lane, limit=args.limit, keep=args.keep,
                           reference_roots=args.reference_root, max_files=args.max_files,
                           max_text_bytes=args.max_text_bytes)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
