# Phase 2a recalibration on pre′ (v16u9), STAGE 2 with the audit fixes: run on the server, copy back, unpack

Supersedes REPRODUCE_p2n_pp.md (which ran p2n_run_v2.py). Amendment 2 (`p2n_pp_amend2.md`): the server first recomputes the 96 stage-1
cells and stops if they differ from the cloud values (gate.json); every cell checks mass balance on all 9 scored sources.

Registration: `p2n_pp_prereg.md` + `p2n_pp_amend1.md` + `p2n_pp_amend2.md` + `p2n_pp_amend3.md` (tag `p2npp-s2-prereg-20270101`). Script: `p2n_run_v4.py`.
1,120 cells of about 60 s each on one core (the 96 gate cells come first): about 2.5 h on 8 cores. Resumable: rerunning the same command skips finished cells.

## 1. ON THE SERVER (Hetzner, Ubuntu 24.04), in a tmux session
```
apt update -qq && apt install -y -qq git tmux
curl -LsSf https://astral.sh/uv/install.sh | sh && source ~/.local/bin/env
uv venv -p 3.13 ~/venv_p2n && source ~/venv_p2n/bin/activate
uv pip install numpy==2.5.3 scipy==1.18.1 pandas==3.0.5 matplotlib==3.11.2
git clone -q -b inv1 https://github.com/brixel-b/isc-stimulation ~/isc_pp && cd ~/isc_pp && git checkout -q p2npp-s2-prereg-20270101 && git log --oneline -1
tmux new -s pp
source ~/venv_p2n/bin/activate && cd ~/isc_pp/dfnhm/examples/field_analysis/windows
env | grep -E "^(OVR_|M14_|SITE|BRIDGE_FILE|T_INJ2P4)" ; OMP_NUM_THREADS=1 python3 -I -B p2n_run_v4.py --np $(nproc) 2>&1 | tee ~/pp.log
```
The first command must print nothing (no model switches set in the shell; the script refuses to start otherwise).
After the 96 gate cells the log shows `gate passed`; `cross-machine gate FAILED` means stop and send me gate.json.
(If `~/venv_p2n` already exists from E1, skip the first four lines and only `source ~/venv_p2n/bin/activate`.)
Progress, from another shell: `ls ~/isc_pp/dfnhm/examples/out/p2n_pp_v16u9_s2/2a | wc -l` (1120 = grid done; up to 4 × 112 more if the edge rule extends it).
Finished when `~/pp.log` ends with `choice {...}`. Any `QC FAILED` line: stop and send me the log.

Then:
```
cd ~/isc_pp/dfnhm/examples/out && tar czf ~/p2n_pp_v16u9_s2.tgz p2n_pp_v16u9_s2 && ls -l ~/p2n_pp_v16u9_s2.tgz && sha256sum ~/p2n_pp_v16u9_s2.tgz
```

## 2. ON YOUR LAPTOP (PowerShell)
```
scp root@<server-ip>:~/p2n_pp_v16u9_s2.tgz C:\Users\berna\isc_runs\
(Get-Item C:\Users\berna\isc_runs\p2n_pp_v16u9_s2.tgz).Length; Get-FileHash C:\Users\berna\isc_runs\p2n_pp_v16u9_s2.tgz
```
Size and hash must match the server. Then attach the .tgz to the chat, with the server's SHA-256.

## 3. Unpack (cloud workspace, by Claude)
`python3 -I extract_results.py <archive> --sha256 <server hash>` (from `dfnhm/examples/field_analysis/windows`): hash check, refuses
absolute/`..`/link members and an existing destination, places `out/p2n_pp_v16u9_s2`, writes the manifest. The results are JSON only.
