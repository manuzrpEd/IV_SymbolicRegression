@echo off
rem Phase 37: when the pilot has ended, its report and then the laws for d = 3, in the worker that the pilot leaves.
rem The laws for d = 1 and 2 are drawn by another process; jobs\phase37_prep_chain.cmd does all of it after a restart.
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase37\logs
:wait
tasklist /FI "PID eq %1" /NH 2>nul | find "python" > nul
if not errorlevel 1 (
  ping -n 11 127.0.0.1 > nul
  goto wait
)
%PY% experiments\phase37_designs.py --part report > %L%\designs_report.log 2>&1
echo pilot ended %date% %time% > %L%\pilot_ended.txt
if not exist experiments\phase37\laws_d3.json %PY% -u experiments\phase37_laws.py --part draw --d 3 >> %L%\laws_d3.log 2>&1
:wait2
if not exist experiments\phase37\laws_d1.json goto pause2
if not exist experiments\phase37\laws_d2.json goto pause2
if not exist experiments\phase37\laws_d3.json goto pause2
if not exist experiments\phase37\laws.json %PY% experiments\phase37_laws.py --part merge >> %L%\laws_merge.log 2>&1
if exist experiments\phase37\laws.json echo done %date% %time% > jobs\phase37_prep_done.txt
exit /b
:pause2
ping -n 31 127.0.0.1 > nul
goto wait2
