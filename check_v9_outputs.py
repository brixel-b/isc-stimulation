"""Check that the protected v9 outputs are intact (6 Dec 2026).
Usage (from the repository root):  python check_v9_outputs.py
Compares every file listed in MANIFEST_v9_outputs.sha256 with its SHA-256 checksum and reports missing or changed files.
To restore outputs: unpack v9_outputs_2026-12-06.tar.gz in the repository root (it recreates the same paths), then run this check.
To restore the code: git checkout v9-postproc-2026-12-06 (or v9-best for the model as designated on 3 Dec); then
cd dfnhm/examples && python run_v9_best.py verify."""
import hashlib, os, sys
root = os.path.dirname(os.path.abspath(__file__)); bad = 0; n = 0
for line in open(os.path.join(root, 'MANIFEST_v9_outputs.sha256')):
    h, p = line.rstrip('\n').split('  ', 1); n += 1; f = os.path.join(root, p)
    if not os.path.exists(f): print('MISSING', p); bad += 1; continue
    if hashlib.sha256(open(f, 'rb').read()).hexdigest() != h: print('CHANGED', p); bad += 1
print(f'{n} files checked, {bad} problems'); sys.exit(1 if bad else 0)
