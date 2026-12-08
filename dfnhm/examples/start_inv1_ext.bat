@echo off
REM Double-click launcher for the INV1 R1 extension (8 Dec 2026). Activates conda env isc13, checks the environment and that the
REM noise-floor check has finished, then runs run_inv1_ext.bat. Console output is also written to run_inv1_ext_console_<time>.log.
cd /d "%~dp0"
title INV1 extension
set ACT=
for %%D in ("%USERPROFILE%\miniforge3" "%USERPROFILE%\miniconda3" "%USERPROFILE%\anaconda3" "%LOCALAPPDATA%\miniconda3" "%LOCALAPPDATA%\anaconda3" "C:\ProgramData\miniconda3" "C:\ProgramData\anaconda3" "%LOCALAPPDATA%\miniforge3" "C:\ProgramData\miniforge3" "%USERPROFILE%\mambaforge") do (
  if not defined ACT if exist "%%~D\envs\isc13\python.exe" if exist "%%~D\Scripts\activate.bat" set "ACT=%%~D\Scripts\activate.bat"
)
if not defined ACT (echo Could not find conda. Start run_inv1_ext.bat from an Anaconda Prompt instead. & pause & exit /b 1)
call "%ACT%" isc13 || (echo conda env isc13 not found & pause & exit /b 1)
python -c "import sys, numpy; v=(sys.version.split()[0], numpy.__version__); print('env', v); sys.exit(0 if v==('3.13.18','2.5.3') else 1)" || (echo WRONG ENVIRONMENT, not started & pause & exit /b 1)
findstr /C:"ALL DONE part floor" run_inv1_field.log >nul || (echo The noise-floor check has not finished yet; not started. & pause & exit /b 1)
for /f "tokens=1-3 delims=:., " %%a in ("%time: =0%") do set T=%%a%%b%%c
echo started %date% %time% > run_inv1_ext_console_%T%.log
call run_inv1_ext.bat >> run_inv1_ext_console_%T%.log 2>&1
echo finished %date% %time% >> run_inv1_ext_console_%T%.log
echo Extension finished. See run_inv1_ext_console_%T%.log
pause
