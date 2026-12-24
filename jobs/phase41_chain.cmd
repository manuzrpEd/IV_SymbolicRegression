@echo off
rem Phase 41 (DRAFT): the Monte Carlo calibrated to the three Engel samples and the application again
rem (experiments\phase41.py). Start it only after the specification is committed (SPECIFIED = True in the script;
rem until then the script refuses the parts run and app, and this chain ends as failed without running anything).
rem Resumable: each part skips the units whose records are on disk; the searches of the application are saved.
rem To be started by jobs\resume_all.ps1 once jobs\phase41.job.json.pending is renamed to jobs\phase41.job.json.
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase41\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase41.py --part count > %L%\count.log 2>&1
if errorlevel 1 (
  echo the count failed: a data file is missing or the seeds are not distinct %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:app
set /a N+=1
%PY% -u experiments\phase41.py --part app --workers 3 >> %L%\app.log 2>&1
if errorlevel 1 (
  echo app attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 4 goto app
  echo the application gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:run
set /a N+=1
%PY% -u experiments\phase41.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 6 goto run
  %PY% experiments\phase41.py --part report > %L%\report.log 2>&1
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase41.py --part report > %L%\report.log 2>&1
if errorlevel 1 (
  echo the report failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
