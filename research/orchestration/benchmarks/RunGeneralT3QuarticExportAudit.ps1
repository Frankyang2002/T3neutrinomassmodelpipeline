param(
    [switch] $NumericProbe
)
$env:PYTHONDONTWRITEBYTECODE = '1'

$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot "../../..")).Path
Push-Location $root
try {
    $argv = @('-m', 'validation.rge.RunGeneralT3QuarticExportAudit')
    if ($NumericProbe) { $argv += '--numeric-probe' }
    & python @argv
    if ($LASTEXITCODE -ne 0) { throw "Stage 21 failed with exit code $LASTEXITCODE" }
}
finally { Pop-Location }
