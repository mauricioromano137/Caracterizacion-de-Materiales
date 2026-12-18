@echo off
REM Abre el programa de medicion sobre FFT con uv.
REM El entorno virtual se guarda fuera de Google Drive para no sincronizarlo.
cd /d "%~dp0"
set "UV_PROJECT_ENVIRONMENT=%LOCALAPPDATA%\uv-envs\medidor-de-redes-hrtem"
REM La cache de Python (__pycache__) tambien va fuera de Drive.
set "PYTHONPYCACHEPREFIX=%LOCALAPPDATA%\pycache\medidor-de-redes-hrtem"
if exist ".venv" echo Aviso: hay una carpeta .venv dentro de Drive; se puede borrar, no se usa.
uv run fft_gui.py %*
if errorlevel 1 pause
