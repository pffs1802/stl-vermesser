@echo off
if "%~1"=="" (
  echo Bitte eine STL-Datei auf diese Datei ziehen.
  pause
  exit /b 1
)
python "%~dp0vermesser.py" mess "%~1"
if exist "%~dpn1_NACHBAU.stl" (
  explorer /select,"%~dpn1_NACHBAU.stl"
) else (
  if exist "%~dpn1_MESSBERICHT.md" explorer /select,"%~dpn1_MESSBERICHT.md"
)
pause
