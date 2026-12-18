@echo off
REM Abre el analizador de difractogramas de rayos X (XRD) con uv.
REM El entorno virtual se guarda fuera de Google Drive para no sincronizarlo.
cd /d "%~dp0"
set "UV_PROJECT_ENVIRONMENT=%LOCALAPPDATA%\uv-envs\indexador-de-difractogramas"
REM La cache de Python (__pycache__) tambien va fuera de Drive.
set "PYTHONPYCACHEPREFIX=%LOCALAPPDATA%\pycache\indexador-de-difractogramas"
uv run xrd_gui.py %*
if errorlevel 1 pause
