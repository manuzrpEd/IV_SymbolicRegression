@echo off
rem Phase 27: the curve over instrument strength. Resumable: every part skips what its records already hold.
rem It waits until the chain of Phase 26 has ended (its chain_done.txt or chain_failed.txt), so that the two do not share the cores.
rem Started by jobs\resume_all.ps1 (jobs\phase27.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase27\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
echo restart %date% %time% >> %L%\chain_start.txt
:wait
if exist experiments\phase26\logs\chain_done.txt goto start
if exist experiments\phase26\logs\chain_failed.txt goto start
powershell -NoProfile -Command "Start-Sleep -Seconds 600"
goto wait
:start
echo phase 26 ended; start %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase27.py --part check > %L%\check.log 2>&1
if errorlevel 1 (
  echo the check of the draws failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase27.py --part run --workers 4 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% failed %date% %time% >> %L%\chain_start.txt
  if %N% lss 40 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
rem a second pass runs the samples whose run raised twice in the first (it does nothing when every sample is done)
%PY% -u experiments\phase27.py --part run --workers 4 >> %L%\run.log 2>&1
%PY% -u experiments\phase27.py --part analyse --workers 4 >> %L%\analyse.log 2>&1
if errorlevel 1 (
  echo analyse failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase27.py --part report > %L%\report.log 2>&1
%PY% experiments\phase27.py --part figures > %L%\figures.log 2>&1
%PY% experiments\phase27.py --part expectations > %L%\expectations.log 2>&1
echo done %date% %time% > %L%\chain_done.txt
