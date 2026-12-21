@echo off
rem Phase 38: the laws (groups A, B, C by the generator of Phase 37 with new seeds; group N near the class), drawn once.
rem Waits for the development jobs of Phase 37 (phase37_cfdev, then phase37_splinej) so that at most three of our processes
rem run; then the three d in parallel, one process each. Resumable: a d whose file exists is not drawn again (the script
rem refuses to overwrite it). Started by jobs\resume_all.ps1 (jobs\phase38_laws.job.json).
cd /d "%~dp0.."
set PYTHONUTF8=1
set PY=.venv\Scripts\python.exe
set W=experiments\phase37\cfdev\logs
set L=experiments\phase38\logs
if not exist %L% mkdir %L%
:wait
if not exist %W%\splinej_done.txt (
  if exist %W%\splinej_failed.txt goto go
  ping -n 61 127.0.0.1 > nul
  goto wait
)
:go
echo start %date% %time% >> %L%\laws_start.txt
for %%d in (1 2) do (
  if exist %L%\laws_d%%d_ended.txt del %L%\laws_d%%d_ended.txt
  if not exist experiments\phase38\laws_d%%d.json start "" /b cmd /c "%PY% -u experiments\phase38_laws.py --part draw --d %%d >> %L%\laws_d%%d.log 2>&1 & echo ended > %L%\laws_d%%d_ended.txt"
  if exist experiments\phase38\laws_d%%d.json echo ended > %L%\laws_d%%d_ended.txt
)
if not exist experiments\phase38\laws_d3.json %PY% -u experiments\phase38_laws.py --part draw --d 3 >> %L%\laws_d3.log 2>&1
:waitall
if not exist %L%\laws_d1_ended.txt (
  ping -n 31 127.0.0.1 > nul
  goto waitall
)
if not exist %L%\laws_d2_ended.txt (
  ping -n 31 127.0.0.1 > nul
  goto waitall
)
for %%d in (1 2 3) do (
  if not exist experiments\phase38\laws_d%%d.json (
    echo the draw of d = %%d failed %date% %time% > %L%\laws_failed.txt
    exit /b 1
  )
)
if not exist experiments\phase38\laws.json %PY% experiments\phase38_laws.py --part merge >> %L%\laws_merge.log 2>&1
if not exist experiments\phase38\laws.json (
  echo the merge failed %date% %time% > %L%\laws_failed.txt
  exit /b 1
)
echo done %date% %time% > %L%\laws_done.txt
