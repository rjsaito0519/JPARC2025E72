#!/usr/bin/env python3
"""Read-only per-run inventory of QA PDFs, references, and retention holds."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.lib import config
from common.lib.qa_reference_inventory import build_inventory


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=int, required=True)
    parser.add_argument("--output-plan", type=Path,
                        help="optional JSON emitted by the calibration output planner")
    parser.add_argument("--max-files", type=int, default=50000)
    args = parser.parse_args()
    try:
        report = build_inventory(args.run, output_dir=config.OUTPUT_DIR,
                                 scratch_dir=config.SCRATCH_DIR,
                                 output_plan=args.output_plan, max_files=args.max_files)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
