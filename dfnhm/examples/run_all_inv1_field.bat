@echo off
REM INV1 field run, all parts in order (pre-registered, Docs log rev 364-367). Stops at the first failure.
python run_inv1_field.py --check || exit /b 1
for %%P in (main1 main2 dd indep priorC floor) do (
  python run_inv1_field.py --part %%P --np 6 || exit /b 1
)
python analyse_inv1_field.py
echo ALL PARTS FINISHED
