@echo off
rem Build the Windows executables from source (needs Rust: https://rustup.rs).
rem The prebuilt spiderweb.exe / spiderweb-gui.exe in this folder already run
rem offline with no installation; this script is only for rebuilding.
setlocal
cd /d %~dp0
cargo build --release
if errorlevel 1 goto :fail
copy /y target\release\spiderweb.exe spiderweb.exe >nul
copy /y target\release\spiderweb-gui.exe spiderweb-gui.exe >nul
echo Built spiderweb.exe and spiderweb-gui.exe
goto :eof
:fail
echo Build failed. Install Rust from https://rustup.rs and retry.
exit /b 1
