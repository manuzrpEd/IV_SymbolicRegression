@echo off
rem Builds paper\main.pdf and paper\supplement.pdf, then the record of the earlier evaluations, paper\record.pdf and
rem paper\record-supplement.pdf, with MiKTeX. The two documents of each pair refer to each other (package xr-hyper), so each
rem is compiled after the other's .aux file exists. Run from anywhere:  paper\build.cmd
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
pdflatex -interaction=nonstopmode -halt-on-error record.tex >> build.log || goto :fail
pdflatex -interaction=nonstopmode -halt-on-error record-supplement.tex >> build.log || goto :fail
bibtex record >> build.log || goto :fail
bibtex record-supplement >> build.log || goto :fail
for %%i in (1 2 3) do (
  pdflatex -interaction=nonstopmode -halt-on-error record.tex >> build.log || goto :fail
  pdflatex -interaction=nonstopmode -halt-on-error record-supplement.tex >> build.log || goto :fail
)
echo built main.pdf, supplement.pdf, record.pdf and record-supplement.pdf
exit /b 0
:fail
echo build failed; see paper\build.log and the .log file of the document that failed
exit /b 1
