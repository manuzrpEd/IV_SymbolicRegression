@echo off
rem Phase 26: the evaluation over d and n. Resumable: every part skips what its records already hold.
rem Started by jobs\resume_all.ps1 once jobs\phase26.job.json exists (it waits in jobs\pending\ until the specification is committed).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase26\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase26.py --part check > %L%\check.log 2>&1
if errorlevel 1 (
  echo the check of the draws failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase26.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% failed %date% %time% >> %L%\chain_start.txt
  if %N% lss 40 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% -u experiments\phase26.py --part analyse --workers 3 >> %L%\analyse.log 2>&1
if errorlevel 1 (
  echo analyse failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase26.py --part report > %L%\report.log 2>&1
%PY% experiments\phase26.py --part figures > %L%\figures.log 2>&1
%PY% experiments\phase26.py --part expectations > %L%\expectations.log 2>&1
echo done %date% %time% > %L%\chain_done.txt
