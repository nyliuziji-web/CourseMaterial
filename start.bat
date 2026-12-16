@echo off
setlocal EnableExtensions DisableDelayedExpansion
cd /d "%~dp0"
title CourseMaterial
chcp 65001 >nul
echo [CourseMaterial] Starting...
python -B -X utf8 compile.py %*
set "CODE=%ERRORLEVEL%"
if not "%CODE%"=="0" echo [CourseMaterial] Exit code %CODE%.
echo [CourseMaterial] Press any key to close.
pause >nul
exit /b %CODE%
