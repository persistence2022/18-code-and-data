@echo off
setlocal
if not defined WELD_ABAQUS_COMMAND exit /b 20
if defined WELD_CXX_SETUP call "%WELD_CXX_SETUP%"
if defined WELD_FORTRAN_SETUP call "%WELD_FORTRAN_SETUP%" intel64
call "%WELD_ABAQUS_COMMAND%" %*
exit /b %errorlevel%
