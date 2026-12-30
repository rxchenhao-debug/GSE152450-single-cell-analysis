$ErrorActionPreference = "Stop"
$python = Join-Path $PSScriptRoot ".venv\Scripts\python.exe"
if (-not (Test-Path -LiteralPath $python)) {
    throw "Project environment is missing. Run .\setup.ps1 first."
}
& $python (Join-Path $PSScriptRoot "run_pipeline.py")
exit $LASTEXITCODE
