@echo off
rem Phase 25 generation trials (trial seeds; development only). Resumable: run again after an interruption.
cd /d "%~dp0.."
set PYTHONUTF8=1
.venv\Scripts\python.exe -u experiments\phase25_generation.py --part run --workers 2 --minutes 900 >> experiments\phase25\trial\gen-run.out.log 2>> experiments\phase25\trial\gen-run.err.log
