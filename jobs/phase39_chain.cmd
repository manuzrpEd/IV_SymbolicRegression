@echo off
rem Phase 39: the procedure with the check of its condition on three public samples of household budgets
rem (experiments\phase39.py). Start it only after the specification is committed.
rem Waits for the job phase37_seeds (which waits for phase37_sens, which waits for Phase 38) so that no more than three of
rem our workers run. Resumable: the run skips the units whose records are on disk and reuses the saved searches.
rem Started by jobs\resume_all.ps1 (jobs\phase39.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase39\logs
set W=experiments\phase37\seeds\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
:wait
if not exist %W%\seeds_done.txt (
  if exist %W%\seeds_failed.txt goto go
  ping -n 61 127.0.0.1 > nul
  goto wait
)
:go
%PY% experiments\phase39.py --part count > %L%\count.log 2>&1
if errorlevel 1 (
  echo the count failed: a data file is missing or the seeds are not distinct %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase39.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 6 goto loop
  %PY% experiments\phase39.py --part analysis > %L%\analysis.log 2>&1
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase39.py --part analysis > %L%\analysis.log 2>&1
if errorlevel 1 (
  echo analysis failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
