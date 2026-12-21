@echo off
rem Phase 37, DEVELOPMENT (post hoc): baselines with the control function, the test LM2, intervals for the spline, on the
rem 971 samples of Phase 37 (no search). Resumable: samples in experiments\phase37\cfdev\records.jsonl are skipped.
rem Started by jobs\resume_all.ps1 (jobs\phase37_cfdev.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase37\cfdev\logs
if not exist %L% mkdir %L%
echo start %date% %time% >> %L%\chain_start.txt
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase37_cfdev.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with samples not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 4 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
