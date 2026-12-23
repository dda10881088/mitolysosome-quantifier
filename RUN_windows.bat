@echo off
REM ===================================================================
REM  Mitolysosome quantifier - launcher for Windows
REM  Double-click to start. Run INSTALL_windows.bat first, once.
REM
REM  You can also drag a folder of images onto this file to open it
REM  straight away.
REM ===================================================================
setlocal
cd /d "%~dp0"

if not exist ".venv\Scripts\python.exe" (
    echo.
    echo  [X] Not set up yet.
    echo      Double-click INSTALL_windows.bat first, then try again.
    echo.
    pause
    exit /b 1
)

call ".venv\Scripts\activate.bat"

echo  Starting napari - the window can take 10-20 seconds to appear.
echo  Leave this black window open while you work; closing it closes the tool.
echo.

python run_mitolyso.py %*

if errorlevel 1 (
    echo.
    echo  The tool exited with an error. The lines above say why.
    pause
)
