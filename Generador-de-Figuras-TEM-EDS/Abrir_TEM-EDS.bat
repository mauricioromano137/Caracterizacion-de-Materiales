@echo off
REM Abre el programa que arma la figura TEM + EDS con uv.
REM El entorno virtual se guarda fuera de Google Drive para no sincronizarlo.
cd /d "%~dp0"
set "UV_PROJECT_ENVIRONMENT=%LOCALAPPDATA%\uv-envs\generador-de-figuras-tem-eds"
REM La cache de Python (__pycache__) tambien va fuera de Drive.
set "PYTHONPYCACHEPREFIX=%LOCALAPPDATA%\pycache\generador-de-figuras-tem-eds"
uv run eds_gui.py %*
if errorlevel 1 pause
