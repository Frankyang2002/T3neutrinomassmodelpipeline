$env:PYTHONDONTWRITEBYTECODE = '1'
$ErrorActionPreference = 'Stop'
$repo = (Resolve-Path (Join-Path $PSScriptRoot "../../..")).Path
Set-Location $repo
python -X utf8 -m tests.python.test_t3_quartic_production_gate
if ($LASTEXITCODE -ne 0) { throw 'Production gate tests failed' }
python -X utf8 -m tests.python.test_t3_extended_simultaneouseft1
if ($LASTEXITCODE -ne 0) { throw 'Joint EFT1 tests failed' }
python -X utf8 -m research.running.workflows.RunT3SimultaneousEFT1All16 --self-test
if ($LASTEXITCODE -ne 0) { throw 'Ordinary solver regression failed' }
python -X utf8 -m research.matching.mixed.RunT3SimultaneousEFT1MixedBC --self-test
if ($LASTEXITCODE -ne 0) { throw 'Mixed solver regression failed' }
Write-Host 'PASS: Batch 5 tests; production remains blocked without independent native normalization and response binding.'
