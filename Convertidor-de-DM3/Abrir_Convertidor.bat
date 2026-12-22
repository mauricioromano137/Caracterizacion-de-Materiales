@echo off
REM Abre el convertidor de .dm3 a .png con uv.
REM El entorno virtual se guarda fuera de esta carpeta.
cd /d "%~dp0"
set "UV_PROJECT_ENVIRONMENT=%LOCALAPPDATA%\uv-envs\convertidor-de-dm3"
REM La cache de Python (__pycache__) tambien va fuera.
set "PYTHONPYCACHEPREFIX=%LOCALAPPDATA%\pycache\convertidor-de-dm3"
uv run conv_gui.py %*
if errorlevel 1 pause
