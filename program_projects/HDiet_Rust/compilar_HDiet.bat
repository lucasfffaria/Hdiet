@echo off
setlocal EnableExtensions DisableDelayedExpansion
cd /d "%~dp0" || goto failed
if not exist "Cargo.toml" goto misplaced
if not exist "src\main.rs" goto misplaced
where cargo.exe >nul 2>&1
if errorlevel 1 goto missing
if not defined LOCALAPPDATA goto failed
rem Keep the long article directory out of the linker input paths.
set "CARGO_TARGET_DIR=%LOCALAPPDATA%\HDiet\build-v14"
set "CARGO_BUILD_BUILD_DIR=%CARGO_TARGET_DIR%"
echo Pasta de compilacao: "%CARGO_TARGET_DIR%"
echo [1/3] Testando o HDiet...
cargo test --locked
if errorlevel 1 goto failed
echo [2/3] Compilando o executavel para Windows...
cargo build --release --locked --bin HDiet
if errorlevel 1 goto failed
set "APP=%CARGO_TARGET_DIR%\release\HDiet.exe"
if not exist "%APP%" goto failed
echo [3/3] Copiando o executavel para a pasta do projeto...
if not exist "target\release\" mkdir "target\release"
if not exist "target\release\" goto copyfailed
copy /b /y "%APP%" "target\release\HDiet.exe" >nul
if errorlevel 1 goto copyfailed
echo.
echo Sucesso! Abra "%CD%\target\release\HDiet.exe"
pause
exit /b 0
:copyfailed
echo O programa foi compilado, mas a copia falhou. Feche o HDiet se estiver aberto.
echo O executavel compilado esta em "%APP%"
pause
exit /b 1
:misplaced
echo Coloque este BAT na pasta do HDiet que contem Cargo.toml e a pasta src.
pause
exit /b 1
:missing
echo Cargo nao encontrado. Confira o PATH do Rust e reabra este arquivo.
pause
exit /b 1
:failed
echo Confira a primeira mensagem de erro acima.
pause
exit /b 1
