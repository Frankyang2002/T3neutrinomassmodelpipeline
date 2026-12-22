param(
    [string]$Root = (Resolve-Path (Join-Path $PSScriptRoot '../../..')).Path
)
$env:PYTHONDONTWRITEBYTECODE = '1'

$ErrorActionPreference = 'Stop'
Push-Location $Root
try {
    python .\research\running\workflows\RunGeneralT3EFT1ScalarPairMixing.py
    if ($LASTEXITCODE -ne 0) { throw "Stage 17 failed with exit code $LASTEXITCODE; inspect output/general_t3_stage17/stage17_summary.json" }
} finally { Pop-Location }
