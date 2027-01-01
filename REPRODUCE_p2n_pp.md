# Phase 2a recalibration on pre′ (v16u9): run on the server, copy back, unpack

Registration: `dfnhm/examples/field_analysis/windows/p2n_pp_prereg.md` (tag `p2npp-prereg-20270101`). Script: `p2n_run_v2.py`.
1,120 cells of about 50 s each on one core: about 2 h on 8 cores. Resumable: rerunning the same command skips finished cells.

## 1. ON THE SERVER (Hetzner, Ubuntu 24.04), in a tmux session
```
apt update -qq && apt install -y -qq git tmux
curl -LsSf https://astral.sh/uv/install.sh | sh && source ~/.local/bin/env
uv venv -p 3.13 ~/venv_p2n && source ~/venv_p2n/bin/activate
uv pip install numpy==2.5.3 scipy==1.18.1 pandas==3.0.5 matplotlib==3.11.2
git clone -q -b inv1 https://github.com/brixel-b/isc-stimulation ~/isc_pp && cd ~/isc_pp && git checkout -q p2npp-prereg-20270101 && git log --oneline -1
tmux new -s pp
source ~/venv_p2n/bin/activate && cd ~/isc_pp/dfnhm/examples/field_analysis/windows
OMP_NUM_THREADS=1 python3 -I -B p2n_run_v2.py --np $(nproc) 2>&1 | tee ~/pp.log
```
(If `~/venv_p2n` already exists from E1, skip the first four lines and only `source ~/venv_p2n/bin/activate`.)
Progress, from another shell: `ls ~/isc_pp/dfnhm/examples/out/p2n_pp_v16u9/2a | wc -l` (1120 = grid done; up to 4 × 112 more if the edge rule extends it).
Finished when `~/pp.log` ends with `choice {...}`. Any `QC FAILED` line: stop and send me the log.

Then:
```
cd ~/isc_pp/dfnhm/examples/out && tar czf ~/p2n_pp_v16u9.tgz p2n_pp_v16u9 && ls -l ~/p2n_pp_v16u9.tgz && sha256sum ~/p2n_pp_v16u9.tgz
```

## 2. ON YOUR LAPTOP (PowerShell)
```
scp root@<server-ip>:~/p2n_pp_v16u9.tgz C:\Users\berna\isc_runs\
(Get-Item C:\Users\berna\isc_runs\p2n_pp_v16u9.tgz).Length; Get-FileHash C:\Users\berna\isc_runs\p2n_pp_v16u9.tgz
```
Size and hash must match the server. Then attach the .tgz to the chat, with the server's SHA-256.

## 3. Unpack (cloud workspace, by Claude)
`python3 -I extract_results.py <archive> --sha256 <server hash>` (from `dfnhm/examples/field_analysis/windows`): hash check, refuses
absolute/`..`/link members and an existing destination, places `out/p2n_pp_v16u9`, writes the manifest. The results are JSON only.
