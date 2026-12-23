@echo off
REM ===================================================================
REM  Diagnostic: what Python does this PC actually have?
REM  Double-click. It writes python_report.txt next to this file -
REM  send that file over and it will say exactly what is going on.
REM ===================================================================
setlocal
cd /d "%~dp0"
set "REPORT=%~dp0python_report.txt"

echo Collecting information...

> "%REPORT%" echo === Python diagnostic report ===
>>"%REPORT%" echo Date: %DATE% %TIME%
>>"%REPORT%" echo User: %USERNAME%
>>"%REPORT%" echo.

>>"%REPORT%" echo --- where python ---
>>"%REPORT%" 2>&1 where python

>>"%REPORT%" echo.
>>"%REPORT%" echo --- where py ---
>>"%REPORT%" 2>&1 where py

>>"%REPORT%" echo.
>>"%REPORT%" echo --- py -0p (all installed versions) ---
>>"%REPORT%" 2>&1 py -0p

>>"%REPORT%" echo.
>>"%REPORT%" echo --- python --version ---
>>"%REPORT%" 2>&1 python --version

>>"%REPORT%" echo.
>>"%REPORT%" echo --- standard install folders ---
>>"%REPORT%" 2>&1 dir /b "%LOCALAPPDATA%\Programs\Python"
>>"%REPORT%" 2>&1 dir /b "%ProgramFiles%\Python*"
>>"%REPORT%" 2>&1 dir /b "C:\Python*"

>>"%REPORT%" echo.
>>"%REPORT%" echo --- every python.exe under your user folder ---
>>"%REPORT%" 2>&1 dir /b /s "%USERPROFILE%\python.exe"

>>"%REPORT%" echo.
>>"%REPORT%" echo --- Python installers sitting in Downloads / Desktop ---
>>"%REPORT%" 2>&1 dir /b "%USERPROFILE%\Downloads\python-3*.exe"
>>"%REPORT%" 2>&1 dir /b "%USERPROFILE%\Desktop\python-3*.exe"

>>"%REPORT%" echo.
>>"%REPORT%" echo --- installed programs mentioning Python ---
>>"%REPORT%" 2>&1 reg query "HKCU\Software\Python" /s

echo.
echo  Done. Wrote:
echo    %REPORT%
echo.
echo  Send that file over - it shows exactly what this PC has.
echo.
start "" notepad "%REPORT%"
pause
