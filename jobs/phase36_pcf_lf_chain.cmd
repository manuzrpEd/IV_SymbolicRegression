@echo off
rem Phase 36 (pcf), EXPLORATORY: the lack-of-fit test of the forms of the parametric control-function arm on used samples
rem (experiments\phase36_pcf_lf.py): 3,024 samples, the first step refitted, no candidate refitted; 2 workers, about a quarter of an hour.
rem Resumable: a sample already in experiments\phase36\pcf\lf.jsonl is skipped. Started by jobs\resume_all.ps1 (jobs\phase36_pcf_lf.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase36\pcf\logs
if not exist %L% mkdir %L%
if exist %L%\lf_chain_done.txt del %L%\lf_chain_done.txt
if exist %L%\lf_chain_failed.txt del %L%\lf_chain_failed.txt
echo restart %date% %time% >> %L%\lf_chain_start.txt
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase36_pcf_lf.py --part run --workers 2 >> %L%\lf_run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with samples not done %date% %time% >> %L%\lf_chain_start.txt
  if %N% lss 6 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\lf_chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\lf_chain_done.txt
