@echo off
rem Phase 28: Engel curves with two regressors on ENIGH 2022 (procedure P with household size exogenous).
rem Resumable: every part skips what its records already hold. One worker, so that it can share the cores with the
rem evaluations over d, n and instrument strength. Started by jobs\resume_all.ps1 (jobs\phase28.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase28\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase28_enigh2.py --part count > %L%\count.log 2>&1
if errorlevel 1 (
  echo the count failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase28_enigh2.py --part run --workers 1 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% failed %date% %time% >> %L%\chain_start.txt
  if %N% lss 20 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% -u experiments\phase28_enigh2.py --part analyse --workers 1 >> %L%\analyse.log 2>&1
if errorlevel 1 (
  echo analyse failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase28_enigh2.py --part report > %L%\report.log 2>&1
echo done %date% %time% > %L%\chain_done.txt
