@echo off
cd /d "%~dp0"
Rscript run_all.R report
if errorlevel 1 goto failed
Rscript verify.R
if errorlevel 1 goto failed
pause
exit /b 0
:failed
pause
exit /b 1
