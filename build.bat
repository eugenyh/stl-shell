@echo off
cd /d "%~dp0"
py -3.13 --version || goto :nopython
if exist .venv rmdir /s /q .venv
py -3.13 -m venv .venv || goto :error
set PY=.venv\Scripts\python.exe
%PY% -m pip install --upgrade pip
%PY% -m pip install --only-binary=:all: pyinstaller trimesh numpy scipy scikit-image fast-simplification networkx manifold3d || goto :error
%PY% -m PyInstaller --noconfirm --clean --onefile --console --name stl_shell ^
  --collect-all skimage --collect-all fast_simplification --collect-all manifold3d --collect-submodules trimesh ^
  stl_shell.py || goto :error
echo.
echo Done: dist\stl_shell.exe
pause
exit /b 0
:nopython
echo.
echo Python 3.13 not found. Install it with:  py install 3.13
echo or download it from python.org, then run build.bat again.
pause
exit /b 1
:error
echo.
echo Build failed, see messages above.
pause
exit /b 1
