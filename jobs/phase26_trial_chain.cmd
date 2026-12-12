@echo off
rem Phase 26 trial (trial seed indices; development only, never read by the analysis). Resumable.
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase26\trial\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase26.py --part check --trial > %L%\check.log 2>&1
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase26.py --part run --trial --workers 2 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% failed %date% %time% >> %L%\chain_start.txt
  if %N% lss 5 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% -u experiments\phase26.py --part analyse --trial --workers 2 >> %L%\analyse.log 2>&1
%PY% experiments\phase26.py --part report --trial > %L%\report.log 2>&1
%PY% experiments\phase26.py --part figures --trial > %L%\figures.log 2>&1
%PY% experiments\phase26.py --part expectations --trial > %L%\expectations.log 2>&1
echo done %date% %time% > %L%\chain_done.txt
