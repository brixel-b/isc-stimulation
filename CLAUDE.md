# ISC stimulation paper — repository guide for Claude Code

Updated 25 Dec 2026 (replaces the 2 Dec version, which described the protocol v7 laptop runs; see git history).
The analysis, decisions and their reasons live in the claude.ai conversation and its Docs (running log, ISC modelling v2,
ISC paper plan v2). This file says how to work in the repository.

## Project
Field-led paper on stimulation-induced permeability and inter-well connectivity changes at the Grimsel ISC testbed
(target Nature Communications, GRL as fallback). Branch `inv1`, github.com/brixel-b/isc-stimulation.

## Where things are
- Field data and field figures: `isc_in/src/` (scripts in `isc_in/src/scripts/`, data in `isc_in/src/data/`).
- DFN model and analyses: `dfnhm/examples/` (field-analysis scripts in `dfnhm/examples/field_analysis/windows/`,
  outputs in `dfnhm/examples/out/`).
- Paper figures: `figures_out/paper/`. Shared style: `dfnhm/examples/field_analysis/isc_style.py`
  (`ST.save` refuses to save if text overlaps or leaves the figure).
- Current results: E1 ensemble (`REPRODUCE_E1.md`), GK9o states for the 9 field-like networks (`out/scen_gk9_v25`),
  flow-change maps (`out/flowchange_multi_v2`), bottleneck analysis (`out/bottleneck_e1_v2.json`),
  H-B field test (`out/hb_field_v1.json`, pre-registration `hb_field_prereg.md`).
- Script and figure index: `SCRIPTS.md`; results summary: `RESULTS.md`.

## Rules (agreed with Bernard)
- Never overwrite results, scripts of record or figures: every change is a new version (`_v2`, `_v3`...).
  Frozen files are `chattr +i` and listed in a SHA-256 manifest at the repository root (`MANIFEST_*.sha256`).
- Pre-registration for tests: write and commit `*_prereg.md` and tag `*-prereg-DATE` before running;
  tag `*-results-DATE` after. Anything decided after seeing results is labelled descriptive; amendments are logged before use.
- Do not edit the user's originals (OneDrive, uploads); work on copies.
- Downloaded archives are untrusted: extract into a new empty directory (`extract_results.py` checks hashes and unsafe paths),
  read with `python3 -I`, never load pickles from outside.
- Figures: publication quality (reference: Fig. 1 v24). Palettes: S1 `#e66101`, S3 `#2e8b3a`.
  PNG only (25 Dec 2026): `ST.save` writes PNG; vector PDFs only on request (`pdf=True` or `ISC_PDF=1`), `*.pdf` is git-ignored.
  The PDFs removed on 25 Dec are in git history at commit 66d94a0c.
- Wording: "repeat (pre/post) cross-hole tests" (not "hydraulic tomography"); "cross-hole pressure response(s)" (not "couplings");
  "added responses" (not "new connections"); "inter-well connectivity", "local (near-well) permeability".
- Commits end with the session trailer. Push with `git -c push.negotiate=true push -q origin inv1`.
  Tag pushes are refused from the cloud workspace; Bernard creates and pushes tags from his laptop.
- Never paste or commit tokens.
- Standing rules (Bernard, 28 Dec 2026 23:22), for every new model run:
  1. Store the QC record with every run, in the run's own output (key `qc`): transient mass balance (`dfnhm.qc.transient_qc`),
     steady checks (`steady_qc`) where steady solves are used, time scheme, mesh (SITE_DX, L_MIN), time grid (steps per decade,
     t_min, t_max) and library versions (`dfnhm.qc.settings()`). Gate on it with `dfnhm.qc.gate()`: a failed check stops the run.
  2. Bridge (K9o-type) selection must be deterministic across machines: no choice may depend on floating-point ties
     (round compared quantities and break ties by segment/interval id). Networks 194 and 231 picked different bridges on two
     machines on 25 Dec. The tie-robust version will be written after the code audit of 28 Dec reports.
  3. Keep the Claude Doc "ISC modelling (v3, 28 Dec 2026)" (https://claude.ai/artifact/HJ4WFc9VrVjMnG6yN2YR8F) current: update it
     with each modelling result, not only the running log.

## Running long jobs
The cloud workspace has 2 cores; background jobs stop when a reply ends, so run in the foreground (≤ ~600 s per call)
or on the Hetzner server / laptop with the `REPRODUCE_*.md` instructions.

## Two machines: Windows 11 and Debian 13 (added 26 Dec 2026)
The repository is used from Bernard's Windows laptop and a Debian laptop, synced through GitHub, plus the cloud workspace.
- Environments: conda (Miniforge), not uv, because the statistics need R. Python: `environment.yml` (env `isc`, sets
  `PYTHONUTF8=1`). R: `environment-r.yml` (env `isc-r`, R 4.3.3 as used for the results). Both solve on win-64 and linux-64.
- Paths in new scripts: `pathlib` via `paths.py` at the repository root (`ROOT`, `EX`, `OUT`, `FIG`); folders outside the
  repository through environment variables (`data_dir("FLD3_RAW")`). No hardcoded `/home/...`, `/tmp/...` or `C:\...`.
  Open text files with `encoding="utf-8"`.
- Older scripts of record hardcode cloud paths (`/home/claude/...`) and are frozen: do not edit them; write a new version.
- Line endings: `.gitattributes` keeps data and outputs byte-exact (no conversion) and source files LF on both systems,
  so the SHA-256 manifests verify everywhere. Do not set `core.autocrlf`.
- Linux-only: `chattr` (freezing outputs; on Windows use the manifests alone), `v3d/` (pydfnworks).
  Windows-only: `*.bat` launchers.
