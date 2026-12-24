@echo off
rem Phase 40, DEVELOPMENT (post hoc): gated averages, a richer lack-of-fit test, rivals with the control function and the
rem searches pooled, on the samples of Phases 37 and 38 (experiments\phase40_dev.py). No search is run. Two workers.
rem Resumable: every part skips the samples that have a record. Started by jobs\resume_all.ps1 (jobs\phase40_dev.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase40\dev\logs
if not exist %L% mkdir %L%
echo start %date% %time% >> %L%\chain_start.txt
set N=0
:pooled
set /a N+=1
%PY% -u experiments\phase40_dev.py --design 37 --part pooled --workers 2 >> %L%\pooled.log 2>&1
if errorlevel 1 if %N% lss 3 goto pooled
set N=0
:run38
set /a N+=1
%PY% -u experiments\phase40_dev.py --design 38 --part run --workers 2 >> %L%\run_38.log 2>&1
if errorlevel 1 if %N% lss 3 goto run38
set N=0
:run37
set /a N+=1
%PY% -u experiments\phase40_dev.py --design 37 --part run --workers 2 >> %L%\run_37.log 2>&1
if errorlevel 1 if %N% lss 3 goto run37
%PY% -u experiments\phase40_dev.py --part report >> %L%\report.log 2>&1
if errorlevel 1 (
  echo the report failed %date% %time% > %L%\dev_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\dev_done.txt
