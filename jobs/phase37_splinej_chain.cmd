@echo off
rem Phase 37, DEVELOPMENT (post hoc): the J test at the control-function spline on the 971 samples, one process.
rem Waits for the job phase37_cfdev so that no more than three of our workers run. Resumable: samples on record are skipped.
rem Started by jobs\resume_all.ps1 (jobs\phase37_splinej.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase37\cfdev\logs
if not exist %L% mkdir %L%
:wait
if not exist %L%\chain_done.txt (
  if exist %L%\chain_failed.txt goto go
  ping -n 61 127.0.0.1 > nul
  goto wait
)
:go
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase37_splinej.py >> %L%\splinej.log 2>&1
if errorlevel 1 (
  if %N% lss 3 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\splinej_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\splinej_done.txt
