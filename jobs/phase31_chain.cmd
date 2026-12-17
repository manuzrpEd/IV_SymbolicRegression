@echo off
rem Phase 31: the selection rule S2 and the verdict V2 on new samples of the heteroskedastic cell (216 samples: run, analysis and candidate records of each).
rem Resumable: the check is redone (it only draws), the run skips the samples already in experiments\phase31\candidates.jsonl
rem and reuses the run records and the saved searches of a sample that was interrupted. Started by jobs\resume_all.ps1 (jobs\phase31.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase31\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
%PY% experiments\phase31.py --part check > %L%\check.log 2>&1
if errorlevel 1 (
  echo the check of the draws failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase31.py --part run --workers 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with samples not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 12 goto loop
  %PY% experiments\phase31.py --part analysis > %L%\analysis.log 2>&1
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
%PY% experiments\phase31.py --part analysis > %L%\analysis.log 2>&1
if errorlevel 1 (
  echo analysis failed %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
