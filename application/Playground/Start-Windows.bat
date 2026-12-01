@echo off
rem Double-click me.
cd /d "%~dp0"
where julia >nul 2>nul
if errorlevel 1 (
  echo Julia is not installed yet: installing it from the Microsoft Store...
  winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore --accept-package-agreements --accept-source-agreements
  echo.
  echo Julia is installed. Close this window and double-click Start-Windows.bat again.
  pause
  exit /b
)
if exist build\playground.dll (
  julia --project=. -t auto --sysimage build\playground.dll run.jl
) else (
  julia --project=. -t auto run.jl
)
pause
