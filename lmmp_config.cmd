@echo off
cmake -P "%~dp0cmake\lmmp\lmmp_config.cmake" -- %*
exit /b %errorlevel%
