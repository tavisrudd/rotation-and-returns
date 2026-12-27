#!/usr/bin/env python3
"""Compare the evidence manifest with the files.

  check_evidence.py          check
  check_evidence.py --write  regenerate the manifest
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
FILES = sorted(p for d in (HERE, PAPER/'figures/data') for p in d.iterdir()
               if p.suffix in {'.py', '.c', '.txt', '.csv', '.dat', '.md'} or p.name in ('Makefile', 'varying-ratio-paths.json'))

manifest = json.dumps({str(p.relative_to(PAPER)): {'sha256': hashlib.sha256(p.read_bytes()).hexdigest(),
                                                   'bytes': p.stat().st_size} for p in FILES}, indent=1) + '\n'
if sys.argv[1:] == ['--write']:
    (HERE/'evidence.json').write_text(manifest)
assert (HERE/'evidence.json').read_text() == manifest, 'evidence.json is out of date'
print('PASS evidence manifest')
