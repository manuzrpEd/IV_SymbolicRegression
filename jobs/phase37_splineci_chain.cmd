@echo off
rem Phase 37, DEVELOPMENT (post hoc): bootstrap intervals for the control-function spline with less smoothing, 971 samples.
rem Waits for the job phase38_laws (three processes) so that no more than three of our workers run. Resumable.
rem Started by jobs\resume_all.ps1 (jobs\phase37_splineci.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase37\cfdev\logs
set W=experiments\phase38\logs
if not exist %L% mkdir %L%
:wait
if not exist %W%\laws_done.txt (
  if exist %W%\laws_failed.txt goto go
  ping -n 61 127.0.0.1 > nul
  goto wait
)
:go
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase37_splineci.py --workers 3 >> %L%\splineci.log 2>&1
if errorlevel 1 (
  if %N% lss 4 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\splineci_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\splineci_done.txt
