@echo off
rem Phase 36 (ENIGH), POST HOC: bootstrap intervals and the size of the misfit, eight shares on all households, 1 worker.
rem Waits for the application job and takes its worker. Resumable: shares on record are skipped.
rem Started by jobs\resume_all.ps1 (jobs\phase36_enigh_boot.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase36\enigh\logs
if not exist %L% mkdir %L%
:wait
if not exist jobs\phase36_enigh_formula_done.txt (
  if exist jobs\phase36_enigh_formula_failed.txt goto go
  ping -n 31 127.0.0.1 > nul
  goto wait
)
:go
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase36_enigh_boot.py --part run >> %L%\boot.log 2>&1
if errorlevel 1 (
  if %N% lss 3 goto loop
  echo gave up after %N% attempts %date% %time% > jobs\phase36_enigh_boot_failed.txt
  exit /b 1
)
%PY% experiments\phase36_enigh_boot.py --part report > %L%\boot_report.log 2>&1
echo done %date% %time% > jobs\phase36_enigh_boot_done.txt
