@echo off
setlocal
pushd "%~dp0" || (echo Cannot open the script folder. & pause & exit /b 1)
python.exe -V >nul 2>&1
if errorlevel 1 (
    py.exe -3 verify.py > verify-result.txt 2>&1
) else (
    python.exe verify.py > verify-result.txt 2>&1
)
set "status=%errorlevel%"
type verify-result.txt
echo.
if not "%status%"=="0" echo Verification failed. See the error above.
echo Output file: verify-result.txt
popd
pause
exit /b %status%
