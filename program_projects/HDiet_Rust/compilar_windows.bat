@echo off
setlocal
cd /d "%~dp0"
where cargo >nul 2>nul
if errorlevel 1 (
    echo Instale o Rust pelo rustup e reabra este arquivo.
    pause
    exit /b 1
)
cargo test --locked
if errorlevel 1 goto failed
cargo build --release --locked
if errorlevel 1 goto failed
echo Aplicativo gerado em "%CD%\target\release\HDiet.exe"
pause
exit /b 0
:failed
echo Falha nos testes ou na compilacao. Confira a mensagem acima.
pause
exit /b 1
