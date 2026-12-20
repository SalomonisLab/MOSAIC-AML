# The upgrade test: what an installed MOSAIC-AML goes through when it updates itself.
#
#   1. install the PREVIOUS release (the installer users already have) the normal way: silent, default folder
#   2. put a canary patient folder in the user's data folder and start that old app
#   3. run THIS build's installer exactly as the old app's updater does (/S --updated --force-run) while the old app is
#      still running, and close the old app as the real app does once the installer has started
#   4. check that the new version is on disk, the bundled Python and engine are there, the user's data is untouched,
#      and the app started again by itself
#
# The CI fresh-install step cannot see any of this: an in-place update runs the OLD uninstaller first, over a folder with
# a running app and user data beside it. A failure here strands every installed copy, so it fails the build.
#
# It installs into the real per-user folders (the app's install folder, its registry entries, %APPDATA%), so it refuses
# to run anywhere but a CI runner. On success the upgraded app is left installed for the next step to smoke-test, and the
# step after that uninstalls it. If there is no earlier release it says so and does nothing.
#
#   pwsh scripts/smoke-upgrade.ps1 -NewInstaller release/MOSAIC-AML-Setup-x64.exe -Version 0.2.0 -Repo SalomonisLab/MOSAIC-AML
#
# Written for Windows PowerShell 5.1 and PowerShell 7 alike.
[CmdletBinding()]
param(
  [Parameter(Mandatory = $true)] [string] $NewInstaller,   # the installer this build made
  [Parameter(Mandatory = $true)] [string] $Version,        # the version it carries, e.g. 0.2.0
  [Parameter(Mandatory = $true)] [string] $Repo,           # owner/name: where the previous release is
  [string] $Work = (Join-Path ([System.IO.Path]::GetTempPath()) "mosaic-upgrade")
)
$ErrorActionPreference = "Stop"

if ($env:GITHUB_ACTIONS -ne "true") {
  throw "smoke-upgrade.ps1 installs into the real per-user folders (install folder, registry, %APPDATA%); it only runs on a CI runner."
}

# The apps this test starts itself (the previous release) must not run their own updater: it would ask GitHub for the newest release and
# could download 200 MB and start an installer in the middle of this test (both versions honour this variable).
# The UPDATED app is not started by this script but by the installer (--force-run), which does not hand it this variable: five seconds
# after it starts it runs its own update check. That is harmless only if no release is newer than the build under test (see below).
$env:MOSAIC_NO_AUTOUPDATE = "1"

# The Actions wrapper for pwsh ends the step with $LASTEXITCODE: a native command that failed on purpose (gh finding no
# release) must not turn a skip, or a pass, into a failed step.
function Complete-Step() { $global:LASTEXITCODE = 0 }

function Set-Output([string] $Name, [string] $Value) {
  if ($env:GITHUB_OUTPUT) { [System.IO.File]::AppendAllText($env:GITHUB_OUTPUT, "$Name=$Value`n", (New-Object System.Text.UTF8Encoding($false))) }
}

# Runs a native program, never lets its stderr turn into an exception, returns the exit code and the text.
function Invoke-Native([string] $File, [string[]] $Arguments) {
  $saved = $ErrorActionPreference
  $ErrorActionPreference = "Continue"
  try {
    $text = & $File @Arguments 2>&1 | ForEach-Object { "$_" }
    $code = $LASTEXITCODE
  } finally { $ErrorActionPreference = $saved }
  return [pscustomobject]@{ Code = $code; Text = ($text -join "`n") }
}

function Get-AppVersion([string] $Exe) {
  $v = (Get-Item $Exe).VersionInfo
  if ($v.ProductVersion) { return $v.ProductVersion.Trim() }
  return "$($v.FileVersion)".Trim()
}

function Test-IsVersion([string] $Actual, [string] $Wanted) {
  return ($Actual -eq $Wanted) -or $Actual.StartsWith("$Wanted.")
}

# A MOSAIC-AML that was already running before this test started is never touched (on a CI runner there is none).
$foreignPids = @(Get-Process -Name "MOSAIC-AML" -ErrorAction SilentlyContinue | ForEach-Object { $_.Id })

# Every process of the app this test installed (Electron starts several). Matched by the tail of the path, because the
# runner may spell its profile folder in the long or the 8.3 form.
function Get-AppProcesses() {
  return @(Get-Process -Name "MOSAIC-AML" -ErrorAction SilentlyContinue |
    Where-Object { $foreignPids -notcontains $_.Id -and $_.Path -like "*\Programs\MOSAIC-AML\MOSAIC-AML.exe" })
}

function Stop-AppProcesses() {
  Get-AppProcesses | ForEach-Object { try { Stop-Process -Id $_.Id -Force -ErrorAction Stop } catch { } }
}

function Wait-ProcessExit([System.Diagnostics.Process] $P, [int] $Minutes, [string] $What) {
  if (-not $P.WaitForExit($Minutes * 60 * 1000)) {
    try { $P.Kill() } catch { }
    throw "$What did not finish within $Minutes minutes"
  }
  [void] $P.Handle        # keeps the exit code readable
}

# A fingerprint of a folder: every file's relative path and SHA-256 (a missing folder has its own fingerprint).
function Get-TreeFingerprint([string] $Dir) {
  if (-not (Test-Path -Path $Dir)) { return "(folder missing)" }
  return (@(Get-ChildItem -Path $Dir -Recurse -File | Sort-Object FullName | ForEach-Object {
    "$($_.FullName.Substring($Dir.Length))=$((Get-FileHash -Path $_.FullName -Algorithm SHA256).Hash)"
  }) -join "`n")
}

# ---- the previous release ----------------------------------------------------------------------------------------------
$gh = Invoke-Native "gh" @("release", "view", "-R", $Repo, "--json", "tagName,assets")
if ($gh.Code -ne 0) {
  if ($gh.Text -match "release not found|no releases found|HTTP 404") {
    Write-Host "::notice::$Repo has no earlier release: there is nothing to upgrade from, so the upgrade test is skipped"
    Set-Output "tested" "false"
    Complete-Step
    return
  }
  throw "could not read the latest release of ${Repo}: $($gh.Text)"     # an outage or a bad token must not pass as 'nothing to test'
}
$prev = $gh.Text | ConvertFrom-Json
# A build older than the latest release would, once the installer has started it, download that release and install it over itself in
# the middle of the checks below (this made CI fail at random, in different steps). CI stamps a build that is not released with the
# version a release would get, so this holds there; a build run by hand must carry a version that is at least the latest release's.
try { $olderThanLatest = ([version]$Version) -lt ([version](($prev.tagName) -replace '^v', '')) } catch { $olderThanLatest = $false }
if ($olderThanLatest) { throw "this build is version $Version, older than the latest release $($prev.tagName): the updated app would update itself to that release during the test. Build it with a version of at least $($prev.tagName)." }
$assets = @($prev.assets | ForEach-Object { $_.name })
foreach ($need in @("MOSAIC-AML-Setup-x64.exe", "SHA256SUMS")) {
  if ($assets -notcontains $need) { throw "the latest release $($prev.tagName) has no $need, so installed apps could not update from it either" }
}
$oldDir = Join-Path $Work "previous"
New-Item -ItemType Directory -Force -Path $oldDir | Out-Null
$dl = Invoke-Native "gh" @("release", "download", $prev.tagName, "-R", $Repo, "-p", "MOSAIC-AML-Setup-x64.exe", "-p", "SHA256SUMS", "-D", $oldDir, "--clobber")
if ($dl.Code -ne 0) { throw "could not download the $($prev.tagName) installer: $($dl.Text)" }
$oldInstaller = Join-Path $oldDir "MOSAIC-AML-Setup-x64.exe"
# the check an installed app makes before it runs an installer
$want = $null
foreach ($line in (Get-Content -Path (Join-Path $oldDir "SHA256SUMS"))) {
  if ($line -match '^([0-9a-fA-F]{64})\s+\*?MOSAIC-AML-Setup-x64\.exe\s*$') { $want = $Matches[1]; break }
}
$got = (Get-FileHash -Path $oldInstaller -Algorithm SHA256).Hash
if (-not $want -or $want.ToLower() -ne $got.ToLower()) { throw "the $($prev.tagName) installer does not match its own SHA256SUMS" }

# ---- 1. install the previous release, the normal way ------------------------------------------------------------------
$installDir = Join-Path $env:LOCALAPPDATA "Programs\MOSAIC-AML"
$exe = Join-Path $installDir "MOSAIC-AML.exe"
if (Test-Path $exe) { throw "a MOSAIC-AML is already installed on this runner ($installDir); this test needs a clean machine" }
# /D= names the default folder outright, so a location an earlier install on this runner left in the registry cannot move it; the
# update below has no /D=, as the real updater has none: the new installer finds the folder through the registry, as it does for a user
$p = Start-Process -FilePath $oldInstaller -ArgumentList @("/S", "/D=$installDir") -PassThru
Wait-ProcessExit $p 10 "the $($prev.tagName) installer"
if ($p.ExitCode -ne 0) { throw "the $($prev.tagName) installer exited with code $($p.ExitCode)" }
if (-not (Test-Path $exe)) { throw "the $($prev.tagName) installer did not put MOSAIC-AML.exe in $installDir" }
$oldVersion = Get-AppVersion $exe
Write-Host "previous release $($prev.tagName) installed: version $oldVersion in $installDir"

# ---- 2. the user's data, and the old app running ----------------------------------------------------------------------
$canary = Join-Path $env:APPDATA "MOSAIC-AML\patients\upgrade-canary-0a1b2c"
New-Item -ItemType Directory -Force -Path (Join-Path $canary "run") | Out-Null
$utf8 = New-Object System.Text.UTF8Encoding($false)
$meta = '{"id":"upgrade-canary-0a1b2c","name":"upgrade canary","created":"2026-01-01T00:00:00.000Z","state":"failed","stage":"done","pct":100,"message":"written by the upgrade test; an update must not touch it","kind":"bulk"}'
[System.IO.File]::WriteAllText((Join-Path $canary "meta.json"), $meta, $utf8)
[System.IO.File]::WriteAllText((Join-Path $canary "run\notes.txt"), "canary $([guid]::NewGuid())", $utf8)
$dataBefore = Get-TreeFingerprint $canary

$oldApp = Start-Process -FilePath $exe -PassThru
Start-Sleep -Seconds 8
if ($oldApp.HasExited) { Write-Host "::warning::the previous version exited by itself within 8 seconds (exit code $($oldApp.ExitCode)); the update is tested without it running" }
else { Write-Host "the previous version is running (pid $($oldApp.Id))" }

# ---- 3. this build's installer, as the updater runs it ----------------------------------------------------------------
$newInstaller = (Resolve-Path $NewInstaller).Path
$oldPids = @(Get-AppProcesses | ForEach-Object { $_.Id })
$inst = Start-Process -FilePath $newInstaller -ArgumentList @("/S", "--updated", "--force-run") -WindowStyle Hidden -PassThru
Start-Sleep -Seconds 3
# the real app quits as soon as the installer has started: close the old app's processes, and only those (the installer may
# already have started the new app by now)
$oldPids | ForEach-Object { try { Stop-Process -Id $_ -Force -ErrorAction Stop } catch { } }
Wait-ProcessExit $inst 15 "the new installer"
if ($inst.ExitCode -ne 0) { throw "the new installer exited with code $($inst.ExitCode) when updating over version $oldVersion" }

# ---- 4. what is on disk now -------------------------------------------------------------------------------------------
if (-not (Test-Path $exe)) { throw "the update removed MOSAIC-AML.exe from $installDir" }
$newVersion = Get-AppVersion $exe
if (-not (Test-IsVersion $newVersion $Version)) { throw "after the update the app is version $newVersion, not $Version (it was $oldVersion)" }
foreach ($rel in @("resources\python\python.exe", "resources\mosaic\pipeline\ingest_patient.py", "Uninstall MOSAIC-AML.exe")) {
  if (-not (Test-Path (Join-Path $installDir $rel))) { throw "after the update $rel is missing from $installDir" }
}
if ($dataBefore -ne (Get-TreeFingerprint $canary)) { throw "the update changed the user's data in $canary" }

# the installer's --force-run must have started the app again, and it must stay up
$deadline = (Get-Date).AddSeconds(90)
do {
  Start-Sleep -Milliseconds 500
  $running = @(Get-AppProcesses)
} while ($running.Count -eq 0 -and (Get-Date) -lt $deadline)
if ($running.Count -eq 0) { throw "the app did not start again after the update (--force-run)" }
Start-Sleep -Seconds 6
$running = @(Get-AppProcesses)
if ($running.Count -eq 0) { throw "the app that started after the update exited again within 6 seconds" }
Write-Host "the app started again after the update and stayed up ($($running.Count) processes)"
Stop-AppProcesses
$deadline = (Get-Date).AddSeconds(30)
while (@(Get-AppProcesses).Count -gt 0 -and (Get-Date) -lt $deadline) { Start-Sleep -Seconds 1 }
if (@(Get-AppProcesses).Count -gt 0) { throw "the app would not stop; the smoke test and the uninstall after it need its files free" }

Write-Host "upgrade ok: $($prev.tagName) ($oldVersion) -> $newVersion, user data untouched, app restarted"
Set-Output "tested" "true"
Set-Output "dir" $installDir
Complete-Step
