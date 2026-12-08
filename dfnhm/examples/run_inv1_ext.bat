@echo off
REM INV1 field, R1 extension (pre-registered rule, Docs log 8 Dec): realisations 43, 45-49.
REM Start only after run_all_inv1_field.bat has printed ALL PARTS FINISHED. Split networks are skipped automatically.
set SEEDS=43,45,46,47,48,49
for %%P in (main1 main2 dd indep) do (
  python run_inv1_field.py --part %%P --np 6 --seeds %SEEDS% || exit /b 1
)
echo EXTENSION FINISHED
