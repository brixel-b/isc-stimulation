@echo off
REM Pre-registered segment-floor test (option a, 4 Dec 2026): v9 held-out ensemble with a 1 mm floor.
REM Run from the Anaconda Prompt with your usual environment active (numpy, scipy, pandas).
cd /d %~dp0
set DFN_LMIN=0.001
python -c "import sys; sys.path.insert(0, '..'); import dfnhm.flow as f; print('segment floor (m):', f.L_MIN)" || exit /b 1
python run_v9_best.py simulate --tag _v9_lmin1mm --np 8
echo DONE
