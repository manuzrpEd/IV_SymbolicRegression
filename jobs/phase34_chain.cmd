@echo off
rem Phase 34: the extended control function behind the test LM2, on new samples. Part N: 3,240 samples, first step only, no search.
rem Part F: 648 samples with the procedure P and its searches (run, analysis, candidate records, LM2 and x2 of each).
rem Resumable: the check is redone (it only draws), Part N skips the samples already in experiments\phase34\partN.jsonl, Part F skips the
rem samples already in experiments\phase34\candidates.jsonl and reuses the run records and the saved searches of a sample that was interrupted.
rem Started by jobs\resume_all.ps1 (jobs\phase34.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase34\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase34.py --part check > %L%\check.log 2>&1
if errorlevel 1 (
  echo the check of the draws failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set M=0
:loopN
set /a M+=1
%PY% -u experiments\phase34.py --part runN --workers 3 >> %L%\runN.log 2>&1
if errorlevel 1 (
  echo Part N attempt %M% ended with samples not done %date% %time% >> %L%\chain_start.txt
  if %M% lss 5 goto loopN
  echo Part N gave up after %M% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase34.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with samples not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 12 goto loop
  %PY% experiments\phase34.py --part analysis > %L%\analysis.log 2>&1
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase34.py --part analysis > %L%\analysis.log 2>&1
if errorlevel 1 (
  echo analysis failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
