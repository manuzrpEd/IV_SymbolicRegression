@echo off
rem Phase 46: the count, the run, the report and the expectations of experiments\phase46.py.
rem Resumable: the run skips the units whose records are on disk. Restarted at logon by jobs\resume_all.ps1 while
rem jobs\phase46.job.json exists and experiments\phase46\logs\chain_done.txt does not.
rem Ends for good in one of two ways: chain_done.txt (finished), or chain_failed.txt (the count failed, or six passes of
rem the run left units not done), in which case the job description is renamed to phase46.job.json.failed so that a logon
rem does not start it again. To try again after a failure: delete chain_failed.txt and rename the description back.
rem The run refuses to start while SPECIFIED is False in experiments\phase46.py (the count then prints the draft only).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase46\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt exit /b 0
if exist %L%\chain_failed.txt exit /b 1
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase46.py --part count > %L%\count.log 2>&1
if errorlevel 1 (
  echo the count failed %date% %time% > %L%\chain_failed.txt
  goto failed
)
set N=0
:run
set /a N+=1
%PY% -u experiments\phase46.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 6 goto run
  %PY% experiments\phase46.py --part report > %L%\report.log 2>&1
  echo the run gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  goto failed
)
%PY% experiments\phase46.py --part report > %L%\report.log 2>&1
if errorlevel 1 echo the report failed %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase46_expect.py > %L%\expect.log 2>&1
if errorlevel 1 echo the scoring of the expectations failed %date% %time% >> %L%\chain_start.txt
echo done %date% %time% > %L%\chain_done.txt
exit /b 0
:failed
if exist jobs\phase46.job.json ren jobs\phase46.job.json phase46.job.json.failed
exit /b 1
