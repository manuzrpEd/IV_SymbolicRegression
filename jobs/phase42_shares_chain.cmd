@echo off
rem Phase 42, the end of its chain after the error of the code on the seven other shares (experiments\phase42_shares.py):
rem the seven units of the application, then the report and the expectations of jobs\phase42_chain.cmd.
rem Resumable: the run skips the units whose records are on disk; the searches of each share are saved.
rem Restarted at logon by jobs\resume_all.ps1 (jobs\phase42_shares.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase42\logs
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\shares_failed.txt del %L%\shares_failed.txt
echo restart of the seven shares %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase42_shares.py --check > %L%\shares_check.log 2>&1
if errorlevel 1 (
  echo the points are not those of the specification %date% %time% > %L%\shares_failed.txt
  exit /b 1
)
set N=0
:app
set /a N+=1
%PY% -u experiments\phase42_shares.py --workers 3 >> %L%\app.log 2>&1
if errorlevel 1 (
  echo shares attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 4 goto app
  echo the seven shares gave up after %N% attempts %date% %time% > %L%\shares_failed.txt
  exit /b 1
)
%PY% experiments\phase42.py --part report > %L%\report.log 2>&1
if errorlevel 1 (
  echo the report failed %date% %time% > %L%\shares_failed.txt
  exit /b 1
)
%PY% experiments\phase42_expect.py > %L%\expect.log 2>&1
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo done %date% %time% > %L%\chain_done.txt
