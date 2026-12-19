@echo off
rem Phase 36, part B (EXPLORATORY): split-sample intervals on used samples, blocks 1 to 5 of experiments\phase36_inference.py (168 samples).
rem Resumable: the run skips the samples already in experiments\phase36\inference\split.jsonl. Started by hand or by jobs\resume_all.ps1
rem (jobs\phase36_inference.job.json). Two worker processes.
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase36\inference\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase36_inference.py --part run --workers 2 --blocks 5 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with samples not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 3 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
