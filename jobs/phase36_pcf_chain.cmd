@echo off
rem Phase 36 (pcf), EXPLORATORY: the parametric control-function arm on used samples (experiments\phase36_pcf.py).
rem 3,024 samples in the order of their priority (Phase 26 homoskedastic group A, then B and C, Phase 27, the heteroskedastic cells of
rem Phases 26, 31 and 34); Phase 30 and the homoskedastic cell of Phase 34 Part F (priority 4) are left out. No search; 2 workers.
rem Resumable: a sample already in experiments\phase36\pcf\pcf.jsonl is skipped. Started by jobs\resume_all.ps1 (jobs\phase36_pcf.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase36\pcf\logs
if not exist %L% mkdir %L%
if exist %L%\chain_done.txt del %L%\chain_done.txt
if exist %L%\chain_failed.txt del %L%\chain_failed.txt
echo restart %date% %time% >> %L%\chain_start.txt
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase36_pcf.py --part run --workers 2 --max-priority 3 >> %L%\run.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with samples not done %date% %time% >> %L%\chain_start.txt
  if %N% lss 6 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\chain_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\chain_done.txt
