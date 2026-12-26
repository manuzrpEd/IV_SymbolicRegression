@echo off
rem Phase 42: the Monte Carlo calibrated to the Mexican survey (two regressors), the procedure on the survey and the Engel
rem samples with 999 resamples (experiments\phase42.py; its docstring is the specification once SPECIFIED is True).
rem Resumable: each part skips the units whose records are on disk; the searches of the application are saved.
rem Restarted at logon by jobs\resume_all.ps1 (jobs\phase42.job.json; the file is named .pending until the specification is committed).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase42\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase42.py --part count > %L%\count.log 2>&1
if errorlevel 1 (
  echo the count failed: a file is missing, the seeds are not distinct or the procedure is not that of Phase 41 %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:run
set /a N+=1
%PY% -u experiments\phase42.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 6 goto run
  %PY% experiments\phase42.py --part report > %L%\report.log 2>&1
  echo the Monte Carlo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:app
set /a N+=1
%PY% -u experiments\phase42.py --part app --workers 3 >> %L%\app.log 2>&1
if errorlevel 1 (
  echo app attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 4 goto app
  %PY% experiments\phase42.py --part report > %L%\report.log 2>&1
  echo the application gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase42.py --part report > %L%\report.log 2>&1
if errorlevel 1 (
  echo the report failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase42_expect.py > %L%\expect.log 2>&1
echo done %date% %time% > %L%\chain_done.txt
