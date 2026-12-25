"""Safely unpack a results archive from the Hetzner server (e.g. e1_20261225.tgz) into dfnhm/examples/out/.

Checks before anything is written: optional SHA-256 against the value printed on the server (sha256sum), every member is a regular file
or directory, no absolute paths, no '..', no links; the top-level folder must not exist yet in out/ (results are never overwritten).
Extraction goes into a new empty temporary folder next to out/ and is then moved into place. Writes MANIFEST_<folder>_<date>.sha256 at
the repository root (the same format as the other manifests). Nothing is executed or unpickled from the archive.

usage (from dfnhm/examples/field_analysis/windows):
    python3 -I extract_results.py <archive.tgz> [--sha256 <hex from the server>] [--dry-run]
Then, for ensemble E1: python3 ensemble_e1_summary.py ../../out/scen_e1_v24   (see REPRODUCE_E1.md at the repository root)
"""
import argparse, hashlib, os, shutil, sys, tarfile, tempfile, datetime
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUT = os.path.join(EX, "out")
A = argparse.ArgumentParser(); A.add_argument("archive"); A.add_argument("--sha256", default=""); A.add_argument("--dry-run", action="store_true"); a = A.parse_args()
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
digest = sha(a.archive); print("archive", a.archive, os.path.getsize(a.archive), "bytes, sha256", digest)
if a.sha256 and a.sha256.lower() != digest: sys.exit("SHA-256 differs from the server value: the copy is incomplete or altered; copy it again")
try:
    with tarfile.open(a.archive, "r:*") as t: M = t.getmembers()
except (tarfile.TarError, EOFError) as e: sys.exit(f"archive unreadable ({e}): probably truncated; compare its size and SHA-256 with the server")
bad = [m.name for m in M if m.name.startswith(("/", "\\")) or ".." in m.name.replace("\\", "/").split("/") or not (m.isfile() or m.isdir())]
if bad: sys.exit(f"unsafe members, nothing extracted: {bad[:5]}")
tops = sorted({m.name.replace("\\", "/").split("/")[0] for m in M})
if len(tops) != 1: sys.exit(f"expected one top-level folder, found {tops}")
top = tops[0]; dest = os.path.join(OUT, top)
if os.path.exists(dest): sys.exit(f"{dest} exists already; results are never overwritten (rename or remove it yourself first)")
nfile = sum(m.isfile() for m in M); print(f"{len(M)} members, {nfile} files, {sum(m.size for m in M) / 1e6:.1f} MB, top folder {top}")
if a.dry_run: print("dry run: nothing written"); sys.exit(0)
tmp = tempfile.mkdtemp(prefix="extract_", dir=OUT)
try:
    with tarfile.open(a.archive, "r:*") as t: t.extractall(tmp, filter="data")
    shutil.move(os.path.join(tmp, top), dest)
finally: shutil.rmtree(tmp, ignore_errors=True)
files = sorted(os.path.join(dp, f) for dp, _, fs in os.walk(dest) for f in fs)
mf = os.path.join(ROOT, f"MANIFEST_{top}_{datetime.date.today():%Y%m%d}.sha256")
if os.path.exists(mf): sys.exit(f"extracted to {dest}, but {mf} exists; manifest not written")
with open(mf, "x") as h:
    for f in files: h.write(f"{sha(f)}  {os.path.relpath(f, ROOT).replace(os.sep, '/')}\n")
    h.write(f"{digest}  {os.path.basename(a.archive)} (archive as received)\n")
print(f"extracted {len(files)} files to {dest}; manifest {mf}")
print("On Linux you can also freeze them: chattr +i " + os.path.relpath(dest, ROOT) + "/*/*  (needs root)")
