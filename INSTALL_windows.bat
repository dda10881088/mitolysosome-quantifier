@echo off
REM ===================================================================
REM  Mitolysosome quantifier - one-time setup for Windows
REM  Double-click this file. It creates a private Python environment
REM  inside this folder and installs everything the tool needs.
REM  Nothing is installed system-wide; deleting the folder removes it all.
REM ===================================================================
setlocal enabledelayedexpansion
cd /d "%~dp0"

echo.
echo  Mitolysosome quantifier - setup
echo  ================================
echo.

set "PYCMD="

REM --- 1. the py launcher ---------------------------------------------
REM  The python.org installer puts py.exe in C:\Windows, which is always on
REM  PATH, so this normally works even when "Add python.exe to PATH" was
REM  left unticked.
REM  Prefer 3.12 / 3.11: those have prebuilt wheels for every dependency.
REM  Very new versions often lack a Qt wheel, and pip then tries to
REM  compile Qt from source - which fails on a machine with no C++
REM  toolchain, with an error a long way from its real cause.
for %%V in (3.12 3.11 3.10) do (
    if not defined PYCMD (
        py -%%V -c "import sys" >nul 2>nul && set "PYCMD=py -%%V"
    )
)
if not defined PYCMD (
    py -3 -c "import sys" >nul 2>nul && set "PYCMD=py -3"
)

REM --- 2. python on PATH ------------------------------------------------
if not defined PYCMD (
    python -c "import sys" >nul 2>nul && set "PYCMD=python"
)

REM --- 3. the usual install folders -------------------------------------
REM  Reached when the installer ran but nothing was added to PATH. Rather
REM  than asking for a reinstall, just look where the installer puts things.
if not defined PYCMD (
    for %%V in (312 311 310 313) do (
        for %%R in (
            "%LOCALAPPDATA%\Programs\Python\Python%%V"
            "%ProgramFiles%\Python%%V"
            "%ProgramFiles(x86)%\Python%%V"
            "C:\Python%%V"
        ) do (
            if not defined PYCMD (
                if exist "%%~R\python.exe" set "PYCMD="%%~R\python.exe""
            )
        )
    )
)

REM --- 4. the Microsoft Store build --------------------------------------
if not defined PYCMD (
    if exist "%LOCALAPPDATA%\Microsoft\WindowsApps\python.exe" (
        "%LOCALAPPDATA%\Microsoft\WindowsApps\python.exe" -c "import sys" >nul 2>nul ^
            && set "PYCMD="%LOCALAPPDATA%\Microsoft\WindowsApps\python.exe""
    )
)

REM --- 5. last resort: search the whole user profile ---------------------
REM  Catches installs in unusual places (a per-user folder the user chose,
REM  Anaconda, a portable build). Slower, so it runs only after everything
REM  above has failed.
if not defined PYCMD (
    echo  Searching your user folder for python.exe - one moment...
    for /f "delims=" %%F in ('dir /b /s "%USERPROFILE%\python.exe" 2^>nul') do (
        if not defined PYCMD (
            "%%F" -c "import sys" >nul 2>nul && set "PYCMD="%%F""
        )
    )
)

if not defined PYCMD goto :nopython

echo  Found Python:
%PYCMD% -c "import sys; print('   ' + sys.executable); print('   version ' + sys.version.split()[0])"
echo.

REM --- create the environment -------------------------------------------
if exist ".venv\Scripts\python.exe" (
    echo  Existing environment found - reusing it.
) else (
    echo  Creating environment in .venv ...
    %PYCMD% -m venv .venv
    if errorlevel 1 (
        echo.
        echo  [X] Could not create the environment.
        echo      If this says "ensurepip is not available", reinstall Python
        echo      from python.org and keep the default components ticked.
        echo.
        pause
        exit /b 1
    )
)

call ".venv\Scripts\activate.bat"

echo.
echo  Installing packages. This takes a few minutes the first time.
echo.
python -m pip install --upgrade pip --quiet
python -m pip install -r requirements.txt
if errorlevel 1 (
    echo.
    echo  [X] Installation failed. The last lines above say why.
    echo      Send those lines over and they will point at the cause.
    echo.
    pause
    exit /b 1
)

echo.
echo  ================================
echo   Setup complete.
echo   Now double-click  RUN_windows.bat  to start the tool.
echo  ================================
echo.
pause
exit /b 0


:nopython
echo  [X] Could not find Python anywhere.
echo.
echo      Checked: the "py" launcher, "python" on PATH, and the usual
echo      install folders under
echo        %LOCALAPPDATA%\Programs\Python\
echo        %ProgramFiles%\
echo.
echo      Most likely you downloaded the installer but have not run it yet.
echo      Look in your Downloads folder for a file named something like
echo        python-3.12.x-amd64.exe
echo      and double-click it. On the installer's FIRST screen, tick
echo        [x] Add python.exe to PATH
echo      then choose "Install Now". Afterwards run this file again.
echo.

REM  Downloading the .exe does not install anything - it is the single most
REM  common reason to land here, so say so with the actual file in hand
REM  rather than as a general suggestion.
set "FOUNDINST="
for %%D in ("%USERPROFILE%\Downloads" "%USERPROFILE%\Desktop") do (
    for /f "delims=" %%F in ('dir /b "%%~D\python-3*.exe" 2^>nul') do (
        if not defined FOUNDINST set "FOUNDINST=%%~D\%%F"
    )
)
if defined FOUNDINST (
    echo  ------------------------------------------------------------
    echo   Found an installer you have already downloaded:
    echo     !FOUNDINST!
    echo.
    echo   Downloading it does not install Python - it still has to run.
    set /p RUNIT="  Open it now? [Y/N] "
    if /i "!RUNIT!"=="Y" (
        echo   Launching. Tick "Add python.exe to PATH", choose Install Now,
        echo   then run INSTALL_windows.bat again when it finishes.
        start "" "!FOUNDINST!"
        pause
        exit /b 1
    )
    echo  ------------------------------------------------------------
    echo.
)

echo      If you are sure Python is installed, open a Command Prompt
echo      (press Windows+R, type cmd, press Enter) and run these three:
echo        where python
echo        where py
echo        py -0p
echo      then send the output - it will show where it actually lives.
echo.
pause
exit /b 1
