@echo off
rem Phase 36 (formula), EXPLORATORY: the two corrected tests on the used samples, then the one-call procedure on used samples.
rem Resumable: samples on record are skipped. Started by jobs\resume_all.ps1 (jobs\phase36_formula.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase36\formula\logs
if not exist %L% mkdir %L%
if exist jobs\phase36_formula_done.txt del jobs\phase36_formula_done.txt
echo restart %date% %time% >> %L%\chain_start.txt
set N=0
:loop
set /a N+=1
%PY% -u experiments\phase36_pcf_lfg.py --part run --workers 1 >> experiments\phase36\pcf\logs\lfg_run.log 2>&1
if errorlevel 1 goto again
%PY% -u experiments\phase36_formula.py --part run --workers 1 --indices 4 >> %L%\run.log 2>&1
if errorlevel 1 goto again
%PY% experiments\phase36_formula.py --part report > %L%\report.log 2>&1
echo done %date% %time% > jobs\phase36_formula_done.txt
exit /b 0
:again
echo attempt %N% ended with samples not done %date% %time% >> %L%\chain_start.txt
if %N% lss 4 goto loop
echo gave up %date% %time% > jobs\phase36_formula_failed.txt
exit /b 1
