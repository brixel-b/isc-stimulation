# Robustness test across calibrations (robust_cal): run on the server after stage 2

Registration: `dfnhm/examples/field_analysis/windows/robust_cal_prereg.md` (tag `robustcal-prereg-20270101`).
Run it on the same server, in the same clone (`~/isc_pp`), after stage 2 has finished and its tarball has been made.
About 27 network builds (3 calibrations × 9 networks), 10–20 min each: about 45 min on 8 cores.

## ON THE SERVER, in tmux
```
tmux new -s rc
source ~/venv_p2n/bin/activate
cd ~/isc_pp && git fetch -q --tags && git checkout -q robustcal-prereg-20270101 && git log --oneline -1
cd ~/isc_pp/dfnhm/examples/field_analysis/windows
python3 -I -B robust_cal_select_v1.py | tee ~/rc_cals.txt
export LINK_FILE=$HOME/isc_pp/dfnhm/examples/out/link_inj2p4_v1.json K9_BUDGET=5 OMP_NUM_THREADS=1
for c in $(cat ~/rc_cals.txt); do python3 -I -B scen_v30.py v16u8 --cal $c --np $(nproc) 2>&1 | grep -vE "RuntimeWarning|rp = float" | tee -a ~/rc.log; done
python3 -I -B robust_cal_summary_v1.py 2>&1 | tee ~/rc_summary.txt
```
`git checkout` keeps the stage-2 outputs (they are untracked files). `robust_cal_select_v1.py` prints 2 or 3 calibrations (e.g. `3.0,20,1`);
the loop runs one after another. The summary ends with `"verdict"` and `"valid"`.
Detach: `Ctrl+B`, then `D`. Progress: `ls ~/isc_pp/dfnhm/examples/out/robust_cal_v1/*/v16u8/r*.json | wc -l` (27 = done, or 18).

Then pack:
```
cd ~/isc_pp/dfnhm/examples/out && tar czf ~/robust_cal_v1.tgz robust_cal_v1 && ls -l ~/robust_cal_v1.tgz && sha256sum ~/robust_cal_v1.tgz
```

## ON YOUR LAPTOP (PowerShell)
```
scp root@<server-ip>:~/robust_cal_v1.tgz C:\Users\berna\isc_runs\
Get-FileHash C:\Users\berna\isc_runs\robust_cal_v1.tgz
```
Attach it here with the server's SHA-256 (together with the stage-2 tarball if not sent yet).
