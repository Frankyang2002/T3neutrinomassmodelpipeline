# Portable unit/physics and explicit native regression suites.
param([switch]$Full, [switch]$Native, [switch]$Artifacts, [switch]$VerboseTrace)
$ErrorActionPreference = 'Stop'
if (([int]$Full.IsPresent + [int]$Native.IsPresent + [int]$Artifacts.IsPresent) -gt 1) {
    throw 'Specify only one of -Full, -Native or -Artifacts.'
}
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$oldArtifactMode = $env:T3_REQUIRE_ARTIFACTS
Push-Location $root
try {
    $env:PYTHONUTF8 = '1'
    $env:PYTHONDONTWRITEBYTECODE = '1'
    $trace = if ($VerboseTrace) { 'short' } else { 'line' }
    if ($Native) {
        if (!(Get-Command wolframscript -ErrorAction SilentlyContinue)) {
            throw 'Native tests require wolframscript, Matchete and RGBeta.'
        }
        foreach ($file in @('CheckScalarOperatorEnumeration.wl', 'TestGeneralQuarticRegistration.wl', 'TestMatchingModules.wl',
                            'TestT3Conventions.wl', 'TestT3RGBeta.wl', 'TestT3RGEExport.wl')) {
            wolframscript -file (Join-Path $root "tests/wolfram/$file")
            if ($LASTEXITCODE -ne 0) { throw "Native test failed: $file ($LASTEXITCODE)" }
        }
        python -B -X utf8 tests/run_regression.py
    }
    elseif ($Artifacts) {
        $env:T3_REQUIRE_ARTIFACTS = '1'
        python -B -X utf8 -m pytest -q "--tb=$trace" -m artifact
    }
    elseif ($Full) {
        python -B -X utf8 -m pytest -q "--tb=$trace"
    }
    else {
        $tests = @(
            'tests/test_architecture.py',
            'tests/lagrangian/test_models.py',
            'tests/lagrangian/test_couplings.py',
            'tests/lagrangian/test_fermion_matching.py',
            'tests/numerical/test_state.py',
            'tests/numerical/test_thresholds.py',
            'tests/numerical/test_neutrino_observables.py',
            'tests/numerical/test_weinberg.py',
            'tests/integration/test_pipeline.py'
        )
        python -B -X utf8 -m pytest -q "--tb=$trace" -m 'not artifact' @tests
    }
    if ($LASTEXITCODE -ne 0) {
        throw "Tests failed (exit code $LASTEXITCODE)."
    }
}
finally {
    $env:T3_REQUIRE_ARTIFACTS = $oldArtifactMode
    Pop-Location
}
