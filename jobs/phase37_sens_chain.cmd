@echo off
rem Phase 37, POST HOC: sensitivity of the procedure to the library size, the largest formula and the forms of the bootstrap.
rem 324 samples (cells base1000 and weak). Waits for the job phase38 so that no more than three of our workers run. Resumable.
rem Started by jobs\resume_all.ps1 (jobs\phase37_sens.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase37\sens\logs
set W=experiments\phase38\logs
if not exist %L% mkdir %L%
:wait
if not exist %W%\chain_done.txt (
  if exist %W%\chain_failed.txt goto go
  ping -n 61 127.0.0.1 > nul
  goto wait
)
:go
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase37_sens.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  if %N% lss 4 goto loop
  %PY% -u experiments\phase37_sens.py --part report >> %L%\run.log 2>&1
  echo gave up after %N% attempts %date% %time% > %L%\sens_failed.txt
  exit /b 1
)
%PY% -u experiments\phase37_sens.py --part report >> %L%\run.log 2>&1
echo done %date% %time% > %L%\sens_done.txt
