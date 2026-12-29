@echo off
rem Phase 44 (DRAFT: do not start before the specification is committed with SPECIFIED = True; the job description is
rem named .pending until then). The count, the run, the report and the expectations of experiments\phase44.py.
rem Resumable: the run skips the units whose records are on disk. Restarted at logon by jobs\resume_all.ps1.
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase44\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase44.py --part count > %L%\count.log 2>&1
if errorlevel 1 (
  echo the count failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:run
set /a N+=1
%PY% -u experiments\phase44.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 6 goto run
  %PY% experiments\phase44.py --part report > %L%\report.log 2>&1
  echo the run gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase44.py --part report > %L%\report.log 2>&1
if errorlevel 1 (
  echo the report failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase44_expect.py > %L%\expect.log 2>&1
echo done %date% %time% > %L%\chain_done.txt
