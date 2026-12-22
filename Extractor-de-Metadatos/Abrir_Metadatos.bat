@echo off
REM Abre el extractor de metadatos con uv.
REM El entorno virtual se guarda fuera de esta carpeta.
cd /d "%~dp0"
set "UV_PROJECT_ENVIRONMENT=%LOCALAPPDATA%\uv-envs\extractor-de-metadatos"
REM La cache de Python (__pycache__) tambien va fuera.
set "PYTHONPYCACHEPREFIX=%LOCALAPPDATA%\pycache\extractor-de-metadatos"
uv run meta_gui.py %*
if errorlevel 1 pause
