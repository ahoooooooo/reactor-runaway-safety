@echo off
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
    echo Please complete README section 3.2 first.
    pause
    exit /b 1
)
echo Open the ReactorLab URL printed below. Press Ctrl+C to stop.
".venv\Scripts\python.exe" -B app.py
if errorlevel 1 (
    pause
    exit /b 1
)
