@echo off
rem Phase 37, DEVELOPMENT (post hoc): the procedure with the searches run again (experiments\phase37_seeds.py).
rem Waits for the job phase37_sens (which waits for Phase 38) so that no more than three of our workers run. Resumable.
rem Started by jobs\resume_all.ps1 (jobs\phase37_seeds.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase37\seeds\logs
set W=experiments\phase37\sens\logs
if not exist %L% mkdir %L%
:wait
if not exist %W%\sens_done.txt (
  if exist %W%\sens_failed.txt goto go
  ping -n 61 127.0.0.1 > nul
  goto wait
)
:go
set N=0
:sim
set /a N+=1
%PY% -u experiments\phase37_seeds.py --part sim --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  if %N% lss 4 goto sim
  echo the simulation gave up after %N% attempts %date% %time% >> %L%\run.log
)
set N=0
:app
set /a N+=1
%PY% -u experiments\phase37_seeds.py --part app >> %L%\run.log 2>&1
if errorlevel 1 (
  if %N% lss 4 goto app
  %PY% -u experiments\phase37_seeds.py --part report >> %L%\run.log 2>&1
  echo gave up after %N% attempts %date% %time% > %L%\seeds_failed.txt
  exit /b 1
)
%PY% -u experiments\phase37_seeds.py --part report >> %L%\run.log 2>&1
echo done %date% %time% > %L%\seeds_done.txt
