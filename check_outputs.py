"""Check all protected outputs (every MANIFEST_*.sha256 in the repository root). Usage: python check_outputs.py"""
import glob, hashlib, os, sys
root = os.path.dirname(os.path.abspath(__file__)); bad = n = 0
for man in sorted(glob.glob(os.path.join(root, 'MANIFEST_*.sha256'))):
    nb = 0
    for line in open(man):
        h, p = line.rstrip('\n').split('  ', 1); n += 1; f = os.path.join(root, p)
        if not os.path.exists(f): print('MISSING', p); nb += 1; continue
        if hashlib.sha256(open(f, 'rb').read()).hexdigest() != h: print('CHANGED', p); nb += 1
    print(f'{os.path.basename(man)}: {sum(1 for _ in open(man))} files, {nb} problems'); bad += nb
print(f'total {n} files, {bad} problems'); sys.exit(1 if bad else 0)
