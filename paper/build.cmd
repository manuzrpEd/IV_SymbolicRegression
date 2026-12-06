@echo off
rem Builds paper\main.pdf and paper\supplement.pdf with MiKTeX. The two documents refer to each other (package
rem xr-hyper), so each is compiled after the other's .aux file exists. Run from anywhere:  paper\build.cmd
rem MiKTeX (user install) is added to PATH for this session if it is not already there.
cd /d "%~dp0"
set MIKTEX=%LOCALAPPDATA%\Programs\MiKTeX\miktex\bin\x64
if exist "%MIKTEX%\pdflatex.exe" set PATH=%MIKTEX%;%PATH%
pdflatex -interaction=nonstopmode -halt-on-error main.tex > build.log || goto :fail
pdflatex -interaction=nonstopmode -halt-on-error supplement.tex >> build.log || goto :fail
bibtex main >> build.log || goto :fail
bibtex supplement >> build.log || goto :fail
for %%i in (1 2 3) do (
  pdflatex -interaction=nonstopmode -halt-on-error main.tex >> build.log || goto :fail
  pdflatex -interaction=nonstopmode -halt-on-error supplement.tex >> build.log || goto :fail
)
echo built main.pdf and supplement.pdf
exit /b 0
:fail
echo build failed; see paper\build.log, paper\main.log and paper\supplement.log
exit /b 1
