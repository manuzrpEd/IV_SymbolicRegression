@echo off
rem Phase 36 (pcf), EXPLORATORY: bootstrap intervals for the elasticities of the formula selected by the parametric
rem control-function arm, on used samples (experiments\phase36_pcf_boot.py); 1 worker while the lack-of-fit run is on, then 2.
rem Resumable: a sample already in experiments\phase36\inference\boot_pcf.jsonl is skipped. The seed index is the outer loop.
rem Started by jobs\resume_all.ps1 (jobs\phase36_pcf_boot.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=jobs
set INDICES=4
if exist %L%\phase36_pcf_boot_done.txt del %L%\phase36_pcf_boot_done.txt
if exist %L%\phase36_pcf_boot_failed.txt del %L%\phase36_pcf_boot_failed.txt
echo restart %date% %time% >> %L%\phase36_pcf_boot_start.txt
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase36_pcf_boot.py --part run --workers 2 --indices %INDICES% >> %L%\phase36_pcf_boot.log 2>&1
if errorlevel 1 (
  echo run attempt %N% ended with samples not done %date% %time% >> %L%\phase36_pcf_boot_start.txt
  if %N% lss 6 goto loop
  echo gave up after %N% attempts %date% %time% > %L%\phase36_pcf_boot_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\phase36_pcf_boot_done.txt
