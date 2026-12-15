@echo off
rem Phase 29: every candidate of P in the finished runs of Phases 26 and 27, with its errors against the true law
rem (records for a study of the selection rule; no search, no new sample). Resumable: it skips the samples already
rem in experiments\phase29\candidates.jsonl. Started by jobs\resume_all.ps1 (jobs\phase29.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase29\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase29_candidates.py --part records --workers 3 >> %L%\records.log 2>&1
if errorlevel 1 (
  echo records attempt %N% failed %date% %time% >> %L%\chain_start.txt
  if %N% lss 5 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
