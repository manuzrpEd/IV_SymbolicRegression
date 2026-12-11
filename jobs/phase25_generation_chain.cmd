@echo off
cd /d "%~dp0.."
call experiments\phase25_generation_run.cmd
if errorlevel 1 exit /b 1
echo done %date% %time% > experiments\phase25\trial\gen_done.txt
