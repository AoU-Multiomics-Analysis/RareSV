#!/usr/bin/env python3
"""Write Cromwell inputs that point to a run manifest in Cloud Storage."""

import argparse
import json
import re
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-manifest", required=True, help="gs:// URI of the run manifest TSV")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not re.fullmatch(r"gs://[^/\s]+/[^\t\r\n]+", args.run_manifest):
        parser.error("--run-manifest must be a gs:// URI for the run manifest TSV.")
    inputs = {"sv_skato.run_manifest": args.run_manifest}
    args.output.write_text(json.dumps(inputs, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
