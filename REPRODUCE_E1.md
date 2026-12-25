# Ensemble E1 and the 25 Dec follow-up analyses: run, transfer, unpack, process

Everything below is in git (branch `inv1`). Procedures were fixed before running (`*_prereg.md`, tags `*-prereg-20261225`).
Paths are relative to `dfnhm/examples/field_analysis/windows` unless stated.

## 1. Run E1 on the server (Hetzner, Ubuntu 24.04)
ON THE SERVER:
```
apt update -qq && apt install -y -qq git tmux
curl -LsSf https://astral.sh/uv/install.sh | sh && source ~/.local/bin/env
uv venv -p 3.13 ~/venv_p2n && source ~/venv_p2n/bin/activate
uv pip install numpy==2.5.3 scipy==1.18.1 pandas==3.0.5 matplotlib==3.11.2
git clone -q --depth 1 -b inv1 https://github.com/brixel-b/isc-stimulation ~/isc_p2n
tmux new -s e1
cd ~/isc_p2n/dfnhm/examples/field_analysis/windows
OMP_NUM_THREADS=1 python3 scen_v24.py v16u8 --np $(nproc) --seeds $(seq -s, 51 250) --out ~/isc_p2n/dfnhm/examples/out/scen_e1_v24 2>&1 | grep --line-buffered -E "done|FAIL|Traceback" | tee ~/e1.log
```
Progress: `grep -cE "done|FAIL" ~/e1.log` (200 = finished). Then:
```
cd ~/isc_p2n/dfnhm/examples/out && tar czf ~/e1_20261225.tgz scen_e1_v24 && ls -l ~/e1_20261225.tgz && sha256sum ~/e1_20261225.tgz
```

## 2. Copy to the laptop
ON YOUR LAPTOP (PowerShell): `scp root@<server-ip>:~/e1_20261225.tgz .` and check the size and hash match the server
(`(Get-Item e1_20261225.tgz).Length; Get-FileHash e1_20261225.tgz`). A cut-off copy is the usual failure (25 Dec: the first copy was 32 MB of 164 MB).

## 3. Unpack safely
```
python3 -I extract_results.py <path>/e1_20261225.tgz --sha256 <hash from the server>
```
Checks the hash, refuses absolute/`..`/link members and existing destinations, extracts into `dfnhm/examples/out/scen_e1_v24`, writes a
manifest at the repository root. (25 Dec archive: SHA-256 a6b8a891…df48, 200 json + 112 npz; already unpacked and frozen in the workspace.)

## 4. Process (descriptive summaries and figures)
| Step | Command | Output |
|---|---|---|
| E1 summary (share field-like, pooled changes) | `python3 ensemble_e1_summary.py ../../out/scen_e1_v24` (from `dfnhm/examples`: `python3 field_analysis/windows/ensemble_e1_summary.py out/scen_e1_v24`) | `out/scen_e1_v24/summary_e1.json` |
| Step-wise states of the 8 field-like networks | `K9_BUDGET=5 SCEN=<list in seq_e1_scen.txt> python3 scen_v20.py v16u8 --np 1 --seeds <seed> --out ../../out/scen_seq_e1_v20` | `out/scen_seq_e1_v20/` |
| Pooled steps | `python3 seq_e1_summary_v1.py` | `out/seq_e1_summary_v1.json` |
| Step figure | `python3 fig_seq_e1_dates_v7.py` | `figures_out/paper/fig_seq_e1_dates_v7` |
| Parallel routes, 125 networks | `python3 -I routes_v1.py` | `out/routes_v1.json` |
| Scatter of all networks | `python3 fig_ensemble_scatter_v1.py` | `fig_ensemble_scatter_v1` |
| Structure/backbone | `python3 structure_v1.py --np 2`, then `python3 fig_structure_v2.py` | `out/structure_v1.json`, `fig_structure_v2` |
| Bridge ablation | `K9_BUDGET=5 SCEN=<abl_e1_scen.txt> python3 scen_v20.py … --out ../../out/abl_e1_v20`, then `python3 abl_e1_summary_v1.py`, `python3 abl_types_v2.py` | `out/abl_e1_summary_v1.json`, `out/abl_types_v2.json` |
| Local S1 gains + bridges | `K9_BUDGET=5 SCEN=G,K9o,GK9o python3 scen_v25.py v16u8 --np 1 --seeds <seed> --out ../../out/scen_gk9_v25`, then `python3 gk9_summary_v1.py` | `out/gk9_summary_v1.json` |
| DFN comparison, papers figure | `python3 fig_dfn27_vs_e1_v2.py`; `python3 fig_papers27_v1.py <hs_x root>` (needs the raw injection logs) | figures |
| Seismic fronts | `python3 -I dfnhm/examples/field_analysis/windows/seis_front_v1.py <hs_x root>` (from the repository root) | `out/seis_front_v1.json` |

Notes: scripts refuse to overwrite existing outputs (new names for new versions). `scen_sig_v3.py` may stop in its final print when a
signature is undefined (s4 = None); its JSON is written before that and is complete. Bridge selection in K9o is sensitive to
floating-point ties: 2 of 8 networks chose a different bridge on the workspace than on the server (running log, 25 Dec).
The segment-aperture `seg_*.npz` files (≈ 440 MB) are in git since 25 Dec (commits b750c124 to f94356e0; manifests
`MANIFEST_seg_fieldlike_20261225.sha256`, `MANIFEST_seg_e1_rest_20261225.sha256`). See also `REPRODUCE_fieldlike.md`.
