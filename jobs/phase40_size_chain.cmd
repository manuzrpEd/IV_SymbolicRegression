@echo off
rem Phase 40: size and power of the tests of the procedure at fixed forms (experiments\phase40_size.py). One process.
rem Start it only after the specification is committed. Resumable: the run skips the chunks whose records are on disk.
rem Started by jobs\resume_all.ps1 (jobs\phase40_size.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase40\size\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase40_size.py --part count > %L%\count.log 2>&1
if errorlevel 1 (
  echo the count failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase40_size.py --part run >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with chunks not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 6 goto loop
  %PY% experiments\phase40_size.py --part report > %L%\report.log 2>&1
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase40_size.py --part report > %L%\report.log 2>&1
if errorlevel 1 (
  echo report failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
