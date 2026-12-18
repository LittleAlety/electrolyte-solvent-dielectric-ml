# Rebuild the WP2 cheap-layer dependency tree from the project's offline wheels.
#
# WHY THIS EXISTS
#   The WP2 cheap layer is pinned to Python 3.10.11 + rdkit 2026.09.1 +
#   scipy 1.15.3 + numpy 2.2.6. That pin is NOT cosmetic: a different rdkit
#   changes the ETKDG embedding, which changes P0 geometry and breaks byte
#   identity with the committed table. The project .venv is Python 3.12 and is
#   deliberately NOT the WP2 interpreter.
#
#   The dependency tree lives outside the git repository (.deps-wp2), so a clean
#   clone cannot reproduce the products without rebuilding it. That is why
#   .deps-wp2 is not an install contract and why this script exists.
#
# USAGE
#   pwsh ./scripts/bootstrap_wp2_env.ps1                 # verify + rebuild
#   pwsh ./scripts/bootstrap_wp2_env.ps1 -VerifyOnly     # verify wheels only
#   pwsh ./scripts/bootstrap_wp2_env.ps1 -Force          # wipe .deps-wp2 first
#   $env:PYTHONPATH = '<workspace>/.deps-wp2'            # then set this
#
# EXIT CODES
#   0 success (or -VerifyOnly found every wheel matching)
#   1 wrong interpreter, missing wheel, sha256 mismatch, or install/verify fail
#
# The script is ASCII-only on purpose: Windows PowerShell 5.1 misreads UTF-8
# files without a BOM, and a bootstrap tool must not depend on the console
# encoding.

[CmdletBinding()]
param(
    [string]$Python = "",
    [string]$Deps = "",
    [string]$Wheels = "",
    [switch]$VerifyOnly,
    [switch]$Force
)

$ErrorActionPreference = 'Stop'

$repoRoot  = Split-Path -Parent $PSScriptRoot
$workspace = Split-Path -Parent $repoRoot

if (-not $Deps) { $Deps = Join-Path $workspace ".deps-wp2" }
if (-not $Wheels) {
    $candidates = @(
        (Join-Path $workspace ".venv-review-20261103\wheels"),
        (Join-Path $repoRoot  ".venv\wheels")
    )
    foreach ($candidate in $candidates) {
        if (Test-Path -LiteralPath $candidate) { $Wheels = $candidate; break }
    }
}

# Pinned wheel names and sha256 -- must stay identical to
# wp2_pool_manifest.json -> runtime_environment.offline_wheels_sha256.
$expected = [ordered]@{
    'numpy-2.2.6-cp310-cp310-win_amd64.whl'    = 'f0fd6321b839904e15c46e0d257fdd101dd7f530fe03fd6359c1ea63738703f3'
    'scipy-1.15.3-cp310-cp310-win_amd64.whl'   = '9d61e97b186a57350f6d6fd72640f9e99d5a4a2b8fbf4b9ee9a841eab327dc13'
    'rdkit-2026.9.1-cp310-cp310-win_amd64.whl' = 'ecc05fd82b5e25565036d029827c717a0569d416f450496955fbda4dc23c0d56'
    'pillow-12.3.0-cp310-cp310-win_amd64.whl'  = '300557495eb45ebb8aec96c2da9c4be642fbf7cd937278b4013ba894ea8eb0eb'
}

$pin = [ordered]@{
    'python' = '3.10'
    'rdkit'  = '2026.09.1'
    'scipy'  = '1.15.3'
    'numpy'  = '2.2.6'
}

function Fail([string]$message) {
    Write-Host ""
    Write-Host "FAILED: $message" -ForegroundColor Red
    exit 1
}

# --- 1. interpreter -------------------------------------------------------
if (-not $Python) {
    $launcher = Get-Command py -ErrorAction SilentlyContinue
    if ($launcher) {
        $discovered = & py -3.10 -c "import sys;print(sys.executable)" 2>$null
        if ($LASTEXITCODE -eq 0 -and $discovered) { $Python = $discovered.Trim() }
    }
}
if (-not $Python) {
    $plain = Get-Command python -ErrorAction SilentlyContinue
    if ($plain) { $Python = $plain.Source }
}
if (-not $Python) { Fail "no Python interpreter found; pass -Python <path to python 3.10>" }
if (-not (Test-Path -LiteralPath $Python)) { Fail "interpreter not found: $Python" }

$pythonVersion = (& $Python -c "import sys;print('%d.%d' % sys.version_info[:2])").Trim()
Write-Host "interpreter : $Python"
Write-Host "version     : $pythonVersion (pinned $($pin['python']))"
if ($pythonVersion -ne $pin['python']) {
    Fail "this interpreter is $pythonVersion but the WP2 pin is $($pin['python'])"
}

# --- 2. wheels ------------------------------------------------------------
if (-not $Wheels -or -not (Test-Path -LiteralPath $Wheels)) {
    Fail "wheel directory not found; pass -Wheels <dir with the cp310 wheels>"
}
Write-Host "wheels      : $Wheels"
Write-Host ""

$verified = @()
$mismatches = @()
foreach ($name in $expected.Keys) {
    $path = Join-Path $Wheels $name
    if (-not (Test-Path -LiteralPath $path)) {
        $mismatches += "$name  MISSING"
        Write-Host ("  [FAIL] {0}  missing" -f $name) -ForegroundColor Red
        continue
    }
    $actual = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLower()
    $want   = $expected[$name].ToLower()
    if ($actual -eq $want) {
        $verified += $path
        Write-Host ("  [ OK ] {0}" -f $name) -ForegroundColor Green
        Write-Host ("         sha256 {0}" -f $actual)
    } else {
        $mismatches += ("{0}`n         expected {1}`n         actual   {2}" -f $name, $want, $actual)
        Write-Host ("  [FAIL] {0}" -f $name) -ForegroundColor Red
        Write-Host ("         expected {0}" -f $want)
        Write-Host ("         actual   {0}" -f $actual)
    }
}

if ($mismatches.Count -gt 0) {
    Write-Host ""
    Write-Host "wheel verification failed; nothing was installed." -ForegroundColor Red
    foreach ($line in $mismatches) { Write-Host "  $line" }
    exit 1
}

Write-Host ""
Write-Host "all $($expected.Count) wheels match the pinned sha256" -ForegroundColor Green

if ($VerifyOnly) {
    Write-Host "-VerifyOnly: stopping before install."
    exit 0
}

# --- 3. install -----------------------------------------------------------
# pip --find-links silently ignores a path it cannot parse, and non-ASCII paths
# do get mangled through some shells, so stage the verified wheels in an ASCII
# temp directory and install from there.
$staging = Join-Path ([System.IO.Path]::GetTempPath()) "wp2wheels"
New-Item -ItemType Directory -Force -Path $staging | Out-Null
foreach ($path in $verified) {
    Copy-Item -LiteralPath $path -Destination $staging -Force
}

if ($Force -and (Test-Path -LiteralPath $Deps)) {
    Write-Host "removing existing $Deps (-Force)"
    Remove-Item -LiteralPath $Deps -Recurse -Force
}

Write-Host "installing into $Deps"
& $Python -m pip install --no-index --find-links $staging --target $Deps `
    numpy scipy rdkit pillow --quiet
if ($LASTEXITCODE -ne 0) { Fail "pip install failed (exit $LASTEXITCODE)" }

# --- 4. verify the installed tree ----------------------------------------
$probe = @'
import json, sys
out = {"python": "%d.%d" % sys.version_info[:2]}
for name in ("rdkit", "scipy", "numpy"):
    try:
        module = __import__(name)
        out[name] = getattr(module, "__version__", None)
    except Exception:
        out[name] = None
print(json.dumps(out))
'@
$probeFile = Join-Path $staging "wp2_probe.py"
Set-Content -LiteralPath $probeFile -Value $probe -Encoding ASCII

$savedPythonPath = $env:PYTHONPATH
$env:PYTHONPATH = $Deps
try {
    $raw = & $Python $probeFile
    if ($LASTEXITCODE -ne 0) { Fail "version probe failed with PYTHONPATH=$Deps" }
    $report = $raw | ConvertFrom-Json
} finally {
    $env:PYTHONPATH = $savedPythonPath
    Remove-Item -LiteralPath $probeFile -Force -ErrorAction SilentlyContinue
}

Write-Host ""
Write-Host "installed tree:"
$bad = @()
foreach ($name in @('python', 'rdkit', 'scipy', 'numpy')) {
    $want = $pin[$name]
    $have = $report.$name
    if ($have -eq $want) {
        Write-Host ("  [ OK ] {0,-7} {1}" -f $name, $have) -ForegroundColor Green
    } else {
        Write-Host ("  [FAIL] {0,-7} {1}  (pinned {2})" -f $name, $have, $want) -ForegroundColor Red
        $bad += "$name = $have (pinned $want)"
    }
}

if ($bad.Count -gt 0) {
    Write-Host ""
    Write-Host "the rebuilt tree does not match the pin; nothing here is usable." -ForegroundColor Red
    foreach ($line in $bad) { Write-Host "  $line" }
    exit 1
}

Write-Host ""
Write-Host "done. Next:" -ForegroundColor Green
Write-Host "  `$env:PYTHONPATH = '$Deps'"
Write-Host "  & '$Python' scripts/build_wp2_pool.py --check"
Write-Host "  & '$Python' scripts/run_wp2_pool_p0.py --check"
exit 0
