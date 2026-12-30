$ErrorActionPreference = "Stop"
$root = $PSScriptRoot
$venvPython = Join-Path $root ".venv\Scripts\python.exe"

if (-not (Test-Path -LiteralPath $venvPython)) {
    if (-not (Get-Command py -ErrorAction SilentlyContinue)) {
        throw "Python Launcher (py) was not found. Install Python 3.10 and enable the launcher."
    }
    & py -3.10 -m venv (Join-Path $root ".venv")
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}

& $venvPython -m pip install --upgrade pip
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& $venvPython -m pip install -r (Join-Path $root "requirements.txt")
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

if (-not (Get-Command Rscript -ErrorAction SilentlyContinue)) {
    throw "Rscript was not found on PATH. Install R before installing the isolated R dependencies."
}
& Rscript (Join-Path $root "install_R_dependencies.R")
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
Write-Output "Project-local Python and R dependencies are ready."
