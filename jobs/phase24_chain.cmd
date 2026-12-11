@echo off
cd /d C:\Users\manuz\Desktop\Adm\Projects\IV_SymbolicRegression
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase24\logs
if exist %L%\chain_done.txt del %L%\chain_done.txt
echo restart %date% %time% >> %L%\chain_start.txt
set N=0
:loop
set /a N+=1
%PY% experiments\phase24.py --part run --workers 2 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% failed %date% %time% >> %L%\chain_start.txt
  if %N% lss 40 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase24.py --part analyse --workers 2 > %L%\analyse.log 2>&1
%PY% experiments\phase24.py --part report > %L%\report.log 2>&1
%PY% experiments\phase24.py --part expectations > %L%\expectations.log 2>&1
echo done %date% %time% > %L%\chain_done.txt
