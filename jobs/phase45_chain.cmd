@echo off
rem Phase 45 (DRAFT: not to be started before experiments\phase45.py is committed with SPECIFIED = True; the run refuses
rem to start while it is False, and the job description is kept as phase45.job.json.draft so that jobs\resume_all.ps1
rem does not see it. To launch after the specification is committed: rename it to phase45.job.json.)
rem The count, the run, the report and the expectations of experiments\phase45.py.
rem Resumable: the run skips the units whose records are on disk, and a unit resumes from its checkpoint of resamples.
rem Ends for good in one of two ways: chain_done.txt (finished), or chain_failed.txt (the count failed, or six passes of
rem the run left units not done), in which case the job description is renamed to phase45.job.json.failed so that a logon
rem does not start it again. To try again after a failure: delete chain_failed.txt and rename the description back.
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase45\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt exit /b 0
if exist %L%\chain_failed.txt exit /b 1
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase45.py --part count > %L%\count.log 2>&1
if errorlevel 1 (
  echo the count failed %date% %time% > %L%\chain_failed.txt
  goto failed
)
set N=0
:run
set /a N+=1
%PY% -u experiments\phase45.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with units not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 6 goto run
  %PY% experiments\phase45.py --part report > %L%\report.log 2>&1
  echo the run gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  goto failed
)
%PY% experiments\phase45.py --part report > %L%\report.log 2>&1
if errorlevel 1 echo the report failed %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase45_expect.py > %L%\expect.log 2>&1
if errorlevel 1 echo the scoring of the expectations failed %date% %time% >> %L%\chain_start.txt
echo done %date% %time% > %L%\chain_done.txt
exit /b 0
:failed
if exist jobs\phase45.job.json ren jobs\phase45.job.json phase45.job.json.failed
exit /b 1
