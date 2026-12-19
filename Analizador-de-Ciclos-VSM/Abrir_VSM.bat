@echo off
REM Abre el analizador de ciclos de histeresis del VSM con uv.
REM El entorno virtual se guarda fuera de la carpeta del programa.
cd /d "%~dp0"
set "UV_PROJECT_ENVIRONMENT=%LOCALAPPDATA%\uv-envs\analizador-de-ciclos-vsm"
REM La cache de Python (__pycache__) tambien va afuera.
set "PYTHONPYCACHEPREFIX=%LOCALAPPDATA%\pycache\analizador-de-ciclos-vsm"
uv run vsm_gui.py %*
if errorlevel 1 pause
