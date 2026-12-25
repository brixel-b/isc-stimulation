"""Verify every MANIFEST_*.sha256 at the repository root (25 Dec 2026). Paths are resolved from the root and the usual output folders;
PDFs (removed 25 Dec, in git history at 66d94a0c), uploads and archives are reported separately. usage (from the repository root):
python3 -I tools/verify_manifests.py"""
import os, glob, hashlib, re, collections
R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); BASES = ["", "dfnhm/examples", "dfnhm/examples/out", "dfnhm/examples/field_analysis/windows", "dfnhm/examples/out/p2n", "dfnhm/examples/out/edge_check_v1"]
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
res = collections.defaultdict(list); n = 0
for m in sorted(glob.glob(os.path.join(R, "MANIFEST_*.sha256"))):
    for line in open(m):
        line = line.strip()
        if not line or line.startswith("#"): continue
        mm = re.match(r"([0-9a-f]{64})\s+\*?(.+)$", line)
        if not mm: continue
        h, p = mm.groups(); n += 1
        if p.endswith(".pdf"): res["pdf_removed"].append((m, p)); continue
        if p.startswith("UPLOAD:") or "archive" in p or p.endswith(".tgz") or p.endswith(".zip"): res["external"].append((m, p)); continue
        cands = [p] if os.path.isabs(p) else [os.path.join(R, b, p) for b in BASES]
        hit = [c for c in cands if os.path.isfile(c)]
        if not hit:
            # search by basename + hash
            found = None
            for c in glob.glob(os.path.join(R, "**", os.path.basename(p)), recursive=True):
                if ".git/" in c: continue
                if sha(c) == h: found = c; break
            res["ok_moved" if found else "missing"].append((m, p)); continue
        if any(sha(c) == h for c in hit): res["ok"].append((m, p))
        else: res["mismatch"].append((m, p))
print("entries", n, {k: len(v) for k, v in res.items()})
for k in ("missing", "mismatch"):
    print("==", k)
    for m, p in res[k]: print(" ", os.path.basename(m), p)
