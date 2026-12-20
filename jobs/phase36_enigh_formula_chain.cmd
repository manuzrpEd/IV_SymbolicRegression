@echo off
rem Phase 36 (ENIGH), POST HOC: the one procedure on the two-regressor Engel curves, with the saved searches of Phase 28.
rem Waits for the bootstrap job, so that at most three workers run. Resumable: units on record are skipped.
rem Started by jobs\resume_all.ps1 (jobs\phase36_enigh_formula.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase36\enigh\logs
if not exist %L% mkdir %L%
:wait
if not exist jobs\phase36_pcf_boot_done.txt (
  if exist jobs\phase36_pcf_boot_failed.txt goto go
  ping -n 31 127.0.0.1 > nul
  goto wait
)
:go
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase36_enigh_formula.py --part run --workers 1 >> %L%\run.log 2>&1
if errorlevel 1 (
  if %N% lss 3 goto loop
  echo gave up after %N% attempts %date% %time% > jobs\phase36_enigh_formula_failed.txt
  exit /b 1
)
%PY% experiments\phase36_enigh_formula.py --part report > %L%\report.log 2>&1
echo done %date% %time% > jobs\phase36_enigh_formula_done.txt
