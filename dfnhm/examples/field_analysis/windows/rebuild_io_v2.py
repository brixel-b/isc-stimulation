"""rebuild_io_v2 (2 Jan 2027) = rebuild_io_v1 + module-level provenance(inputs, cal) for scripts that do not use Context
(scen_v30_seq). Context.record unchanged.
rebuild_io_v1 (2 Jan 2027; audit_c1_v1 findings B1, A1, item 6): inputs and provenance for every v16u10 (C1 rebuild) script.

    import rebuild_io_v1 as RIO
    A = argparse.ArgumentParser(); RIO.add_args(A); a = A.parse_args(); ctx = RIO.Context(a)
    ctx.cal            # dict(M14_SHIFT, H, LINE) from --cal-file (required; no default, so C0 can never be used silently)
    ctx.states         # folder with v16u8/r<seed>.json and seg_<seed>.npz (required)
    ctx.networks       # all networks of --fieldlike, in order; ctx.fieldlike[seed] -> bool; asserted against the states folder
    ctx.out            # new output folder (must not exist; refuses frozen or existing folders)
    ctx.check_model(fw)  # asserts the model in this process was built with ctx.cal (catches module constants fixed at first import)
    ctx.record(extra)  # provenance dict for the output: cal, input files and SHA-256, git commit and dirty flag, environment whitelist,
                       # library versions (numpy, scipy, pandas, networkx, BLAS), dfnhm.qc.settings()
One calibration per process: check_model() raises if a second calibration is asked for in the same process.
"""
import hashlib, json, os, platform, subprocess, sys
from pathlib import Path

WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; OUT = EX / "out"
ENV_PREFIXES = ("P2N_", "IV_", "OVR_", "SITE", "K9_", "M14_", "V15_", "DZ_", "DT_", "DFN_", "CAL_FILE", "LINK_FILE", "BC", "GEN",
                "SEALED_IMP", "TIME_SCHEME", "FEAT_GRID", "ENV_OVERRIDE", "R_NEAR", "GTOL", "OMP_", "OPENBLAS_", "MKL_", "PYTHONHASHSEED")
_CAL_IN_PROCESS = None


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def _path(p):
    q = Path(p); q = q if q.is_absolute() else (OUT / q); return q.resolve()


def add_args(A, need_fieldlike=True):
    A.add_argument("--cal-file", required=True, help="JSON with M14_SHIFT, H, LINE (e.g. out/p2n_pp_v16u9_s2/.../2a_choice.json)")
    A.add_argument("--states", required=True, help="folder holding v16u8/r<seed>.json and seg_<seed>.npz (absolute, or relative to out/)")
    if need_fieldlike: A.add_argument("--fieldlike", required=True, help="fieldlike_v2 output JSON for these states")
    A.add_argument("--out", required=True, help="new output folder (absolute, or relative to out/); must not exist")


class Context:
    def __init__(self, a, model="v16u8"):
        self.cal_file = _path(a.cal_file); c = json.loads(self.cal_file.read_text(encoding="utf-8"))
        self.cal = dict(M14_SHIFT=float(c["M14_SHIFT"]), H=float(c["H"]), LINE=int(c["LINE"]))
        self.states = _path(a.states); self.model = model; self.sdir = self.states / model
        assert self.sdir.is_dir(), self.sdir
        seeds = sorted(int(p.stem[1:]) for p in self.sdir.glob("r*.json"))
        for sd in seeds:                                             # the states must have been built at this calibration
            rc = json.loads((self.sdir / f"r{sd}.json").read_text(encoding="utf-8")).get("cal", {})
            got = dict(M14_SHIFT=float(rc.get("M14_SHIFT", "nan")), H=float(rc.get("H", "nan")), LINE=int(rc.get("LINE", -1)))
            assert got == self.cal, f"states r{sd}.json were built at {got}, not at --cal-file {self.cal}"
        self.inputs = [self.cal_file]
        if getattr(a, "fieldlike", None):
            self.fieldlike_file = _path(a.fieldlike); F = json.loads(self.fieldlike_file.read_text(encoding="utf-8"))
            assert F["cal"] == self.cal, f"fieldlike {F['cal']} != cal {self.cal}"
            assert Path(F["states"]).resolve() == self.states, f"fieldlike states {F['states']} != {self.states}"
            self.fieldlike = {int(k): bool(v["field_like"]) for k, v in F["per_network"].items()}
            self.networks = [int(k) for k in F["per_network"]]
            assert sorted(self.networks) == seeds, f"fieldlike networks {self.networks} != states {seeds}"
            self.inputs.append(self.fieldlike_file)
        else:
            self.fieldlike = None; self.networks = seeds
        self.out = _path(a.out)
        assert not self.out.exists(), f"{self.out} exists: results are never overwritten"
        assert OUT in self.out.parents or OUT == self.out.parent, self.out
        self.out.mkdir(parents=True)

    def check_model(self, fw):
        """assert the Forward model in this process uses ctx.cal (calibration is read once per process, at import)"""
        global _CAL_IN_PROCESS
        m = dict(M14_SHIFT=float(fw.cal["M14_SHIFT"]), H=float(fw.cal["H"]), LINE=int(fw.cal["LINE"]))
        assert m == self.cal, f"model in this process uses {m}, not {self.cal}"
        if _CAL_IN_PROCESS is None: _CAL_IN_PROCESS = m
        assert _CAL_IN_PROCESS == m, "two calibrations in one process"
        cf = os.environ.get("CAL_FILE")
        if cf and Path(cf).exists():
            j = json.loads(Path(cf).read_text(encoding="utf-8")); assert dict(M14_SHIFT=float(j["M14_SHIFT"]), H=float(j["H"]), LINE=int(j["LINE"])) == self.cal

    def record(self, extra_inputs=(), **extra):
        import numpy as np, scipy
        libs = dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform())
        for mod in ("pandas", "networkx"):
            try: libs[mod] = __import__(mod).__version__
            except Exception as e: libs[mod] = f"not available ({type(e).__name__})"
        try:
            cfg = np.show_config(mode="dicts"); libs["blas"] = cfg.get("Build Dependencies", {}).get("blas", {}).get("name")
        except Exception as e: libs["blas"] = f"unknown ({type(e).__name__})"
        try:
            head = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, timeout=30).stdout.strip()
            dirty = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain", "--untracked-files=no"], capture_output=True, text=True, timeout=60).stdout
            dirty = [l for l in dirty.splitlines() if not l.endswith(".pyc")]
        except Exception as e: head, dirty = f"unknown ({type(e).__name__})", ["unknown"]
        try:
            sys.path.insert(0, str(EX.parent)); from dfnhm.qc import settings; qcs = settings()
        except Exception as e: qcs = f"unavailable ({type(e).__name__})"
        ins = [Path(p) for p in list(self.inputs) + list(extra_inputs)]
        return dict(cal=self.cal, cal_file=str(self.cal_file), states=str(self.states), networks=self.networks, fieldlike=self.fieldlike,
                    inputs={str(p): sha256(p) for p in ins}, git_commit=head, git_dirty=dirty,
                    env={k: v for k, v in sorted(os.environ.items()) if k.startswith(ENV_PREFIXES)}, libs=libs, qc_settings=qcs,
                    argv=sys.argv, **extra)


def provenance(inputs, cal, **extra):
    """the provenance dict of Context.record for any list of input files and a calibration dict"""
    class _C: pass
    c = _C(); c.inputs = list(inputs); c.cal = cal; c.cal_file = extra.pop("cal_file", None); c.states = extra.pop("states", None)
    c.networks = extra.pop("networks", None); c.fieldlike = None
    return Context.record(c, **extra)
