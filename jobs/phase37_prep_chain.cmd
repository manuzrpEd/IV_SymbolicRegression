@echo off
rem Before Phase 37: waits for the rehearsal, then the pilot of the two new designs on old laws, then the draw of the new laws.
rem Resumable: the pilot skips samples on record; a law file that exists is not drawn again. Started by jobs\resume_all.ps1.
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set L=experiments\phase37\logs
if not exist %L% mkdir %L%
:wait
if not exist jobs\phase36_formula_done.txt (
  if exist jobs\phase36_formula_failed.txt goto go
  ping -n 31 127.0.0.1 > nul
  goto wait
)
:go
%PY% -u experiments\phase37_designs.py --part run --workers 1 --indices 4 >> %L%\designs.log 2>&1
%PY% experiments\phase37_designs.py --part report > %L%\designs_report.log 2>&1
for %%d in (1 2 3) do if not exist experiments\phase37\laws_d%%d.json %PY% -u experiments\phase37_laws.py --part draw --d %%d >> %L%\laws_d%%d.log 2>&1
if not exist experiments\phase37\laws.json %PY% experiments\phase37_laws.py --part merge >> %L%\laws_merge.log 2>&1
if not exist experiments\phase37\laws.json (
  echo the laws were not drawn %date% %time% > jobs\phase37_prep_failed.txt
  exit /b 1
)
echo done %date% %time% > jobs\phase37_prep_done.txt
