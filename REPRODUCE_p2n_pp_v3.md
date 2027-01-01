# Phase 2a recalibration on pre′ (v16u9), STAGE 2 finished under amendment 4: run on the server, copy back, unpack

Supersedes REPRODUCE_p2n_pp_v2.md for the rest of stage 2. `p2n_run_v4.py` stopped because 21 point-source cells failed the mass-balance
QC; amendment 4 (`p2n_pp_amend4.md`) excludes their combinations from the choice and checks them descriptively afterwards.
Script: `p2n_run_v5.py`, run in the same server folder, so the 1,099 cells already written by v4 are reused and only the 21 failed cells
are recomputed (to record their QC), then the choice, then the descriptive check of the excluded combinations (about 14 × 2 cells).
About 10–15 min on 8 cores, more if the edge rule extends the grid.

## 1. ON YOUR LAPTOP (PowerShell): tag the amendment
```
cd C:\Users\berna\isc_runs\isc-stimulation-xp
git pull -q origin inv1
git tag p2npp-amend4-prereg-20270102 <commit given by Claude>
git push -q origin p2npp-amend4-prereg-20270102
```

## 2. ON THE SERVER, in the tmux session `pp` (`tmux attach -t pp`, or `tmux new -s pp`)
```
source ~/venv_p2n/bin/activate && cd ~/isc_pp
git fetch -q --tags origin && git checkout -q p2npp-amend4-prereg-20270102 && git log --oneline -1
cd dfnhm/examples/field_analysis/windows
env | grep -E "^(OVR_|M14_|SITE|BRIDGE_FILE|T_INJ2P4)" ; OMP_NUM_THREADS=1 python3 -I -B p2n_run_v5.py --np $(nproc) 2>&1 | tee ~/pp5.log
```
The `env` line must print nothing. The log shows `gate passed` (the 96 gate cells are already there), then 21 `QC FAILED ... sources
[...]` lines, then `choice {...}`, then `excluded (descriptive): any would rank above the choice: True/False`. Finished when that last
line appears. Any other error: stop and send me the log.

Then:
```
cd ~/isc_pp/dfnhm/examples/out && tar czf ~/p2n_pp_v16u9_s2.tgz p2n_pp_v16u9_s2 && ls -l ~/p2n_pp_v16u9_s2.tgz && sha256sum ~/p2n_pp_v16u9_s2.tgz
```

## 3. ON YOUR LAPTOP (PowerShell)
```
scp root@<server-ip>:~/p2n_pp_v16u9_s2.tgz C:\Users\berna\isc_runs\
(Get-Item C:\Users\berna\isc_runs\p2n_pp_v16u9_s2.tgz).Length; Get-FileHash C:\Users\berna\isc_runs\p2n_pp_v16u9_s2.tgz
```
Size and hash must match the server. Then attach the .tgz to the chat, with the server's SHA-256.

## 4. Unpack (cloud workspace, by Claude)
`python3 -I extract_results.py <archive> --sha256 <server hash>` (from `dfnhm/examples/field_analysis/windows`), as in v2.
