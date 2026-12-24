# Windows: R with a temporary folder that has spaces, with short (8.3) names and with them switched off.
param([string]$Rscript, [string]$Case)
$ErrorActionPreference = 'Continue'
$failed = 0
# windows-clean-run.ps1 replaces PATH in this session.
$node = (Get-Command node).Source
$run = { param($files) & packaging\verify\windows-clean-run.ps1 -Bundle $env:BUNDLE -Script ci\.github\ux-spaces\run.R -NoBundleArgument -Arguments (@($env:GITHUB_WORKSPACE, $env:TEST_TOOLS) + $files); if ($LASTEXITCODE -ne 0) { $script:failed = 1 } }
fsutil 8dot3name query C:
"UXSPACES short names on: the whole process test with TEMP in a folder with spaces"
$spaced = "C:\ux spaces $([char]0xe9)\a  Temp"
New-Item -ItemType Directory -Force $spaced | Out-Null
$old = $env:TEMP, $env:TMP
$env:TEMP = $spaced; $env:TMP = $spaced
& $run @('test-workflow-execution-process.R')
"UXSPACES short names off"
fsutil 8dot3name set 1
$none = "C:\ux no short name\a  Temp"
New-Item -ItemType Directory -Force $none | Out-Null
$env:TEMP = $none; $env:TMP = $none
& $Rscript --vanilla -e "cat(tempdir())"
"UXSPACES control: R alone with TEMP '$none' exit $LASTEXITCODE (not 0 expected)"
if ($LASTEXITCODE -eq 0) { $failed = 1 }
$env:TEMP = $old[0]; $env:TMP = $old[1]
"UXSPACES short names off, usual TEMP: project folders with spaces have no short name"
& $run @('test-workflow-execution-process.R')
if ($Case -eq 'fix') {
  $env:MSR_TEMP_TEST_RSCRIPT = $Rscript; $env:MSR_TEMP_TEST_NO_SHORT_NAMES = '1'
  & $node --test packaging\electron\temp-folder.test.js
  if ($LASTEXITCODE -ne 0) { $failed = 1 }
  $env:TEMP = $none; $env:TMP = $none
  $made = & $node -e "const {spaceFreeTemp}=require('./packaging/electron/temp-folder');const env={...process.env};delete env.TMPDIR;console.log(spaceFreeTemp(env,true)||'')"
  "UXSPACES the installed application's folder for R: $made"
  if (-not $made) { $failed = 1 }
  $env:TMPDIR = $made
  & $run @('test-workflow-execution-process.R')
  $env:TEMP = $old[0]; $env:TMP = $old[1]; Remove-Item Env:TMPDIR -ErrorAction SilentlyContinue
}
exit $failed
