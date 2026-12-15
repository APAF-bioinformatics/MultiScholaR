# KIT-371: functions for the installer-time measurement steps of the Windows job in distributable.yml.
# Dot-sourced by each step; prints to the job log only. Nothing here is uploaded.
# Deadlines (fixed before the run, KIT-371 results section): uninstall 240 s; c0 install 600 s; c install 1500 s;
# d install 900 s; e extraction 600 s.

$script:K371 = Join-Path $env:RUNNER_TEMP 'k371'

# Write-Host, so that a function's return value is not mixed with its log lines.
function K371-Line([string]$text) { Write-Host "KIT371 $text" }

function K371-Defender {
  $s = Get-MpComputerStatus
  $p = Get-MpPreference
  [pscustomobject]@{
    RealTime  = [bool]$s.RealTimeProtectionEnabled
    OnAccess  = [bool]$s.OnAccessProtectionEnabled
    Ioav      = [bool]$s.IoavProtectionEnabled
    Behaviour = [bool]$s.BehaviorMonitorEnabled
    Mode      = [string]$s.AMRunningMode
    Exclusions = @($p.ExclusionPath | Where-Object { $_ })
  }
}

function K371-PrintDefender([string]$label) {
  try {
    $d = K371-Defender
    K371-Line ("{0}: RealTimeProtectionEnabled={1} OnAccessProtectionEnabled={2} IoavProtectionEnabled={3} BehaviorMonitorEnabled={4} AMRunningMode={5} exclusions={6} [{7}]" -f $label, $d.RealTime, $d.OnAccess, $d.Ioav, $d.Behaviour, $d.Mode, $d.Exclusions.Count, ($d.Exclusions -join '; '))
  } catch { K371-Line "$label : Defender state not readable: $($_.Exception.Message)" }
}

# Reads the state every 5 s for up to 60 s until the test passes; returns $true or $false.
function K371-WaitDefender([scriptblock]$test) {
  for ($waited = 0; $waited -le 60; $waited += 5) {
    try { if (& $test (K371-Defender)) { return $true } } catch { }
    Start-Sleep -Seconds 5
  }
  return $false
}

# Scanning on: both exclusions removed, real-time, IOAV and behaviour monitoring on; read back.
function K371-DefenderOn {
  try {
    $orig = (Get-Content -LiteralPath (Join-Path $script:K371 'defender-orig.json') -Raw | ConvertFrom-Json)
    foreach ($e in @($orig.Exclusions)) { Remove-MpPreference -ExclusionPath $e -ErrorAction Stop }
    Set-MpPreference -DisableRealtimeMonitoring $false -DisableIOAVProtection $false -DisableBehaviorMonitoring $false -ErrorAction Stop
  } catch { K371-Line "Defender on: Set-MpPreference refused or failed: $($_.Exception.Message)" }
  K371-WaitDefender { param($d) $d.RealTime -and $d.OnAccess -and $d.Ioav -and $d.Mode -eq 'Normal' -and $d.Exclusions.Count -eq 0 }
}

# The image's state: exclusions back, the protections as the image had them (from defender-orig.json); read back.
function K371-DefenderRestore {
  $orig = (Get-Content -LiteralPath (Join-Path $script:K371 'defender-orig.json') -Raw | ConvertFrom-Json)
  try {
    foreach ($e in @($orig.Exclusions)) { Add-MpPreference -ExclusionPath $e -ErrorAction Stop }
    Set-MpPreference -DisableRealtimeMonitoring (-not $orig.RealTime) -DisableIOAVProtection (-not $orig.Ioav) -DisableBehaviorMonitoring (-not $orig.Behaviour) -ErrorAction Stop
  } catch { K371-Line "Defender restore: Set-MpPreference refused or failed: $($_.Exception.Message)" }
  K371-WaitDefender {
    param($d)
    $same = (@($d.Exclusions | Sort-Object) -join '|') -eq (@($orig.Exclusions | Sort-Object) -join '|')
    ($d.RealTime -eq [bool]$orig.RealTime) -and ($d.OnAccess -eq [bool]$orig.OnAccess) -and ($d.Ioav -eq [bool]$orig.Ioav) -and $same
  }
}

# No installer or uninstaller process is left.
function K371-NoStrayProcess {
  $left = @(Get-Process -ErrorAction SilentlyContinue | Where-Object { $_.ProcessName -like 'MultiScholaR-Setup*' -or $_.ProcessName -like 'Uninstall MultiScholaR*' -or $_.ProcessName -eq 'Au_' })
  if ($left.Count) { K371-Line "stray processes: $(($left | ForEach-Object { $_.ProcessName }) -join ', ')" }
  return ($left.Count -eq 0)
}

function K371-Kill($process) {
  if ($process -and -not $process.HasExited) { & taskkill.exe /PID $process.Id /T /F *> $null }
  Get-Process -ErrorAction SilentlyContinue | Where-Object { $_.ProcessName -like 'MultiScholaR-Setup*' -or $_.ProcessName -like 'Uninstall MultiScholaR*' -or $_.ProcessName -eq 'Au_' } | ForEach-Object { & taskkill.exe /PID $_.Id /T /F *> $null }
}

# Starts the process, waits at most $deadline seconds, prints seconds or "longer than T s" (a lower bound), kills the tree if over.
# Returns @{ Seconds; Censored; ExitCode }.
function K371-Timed([string]$label, [string]$file, [string[]]$arguments, [int]$deadline) {
  $clock = [Diagnostics.Stopwatch]::StartNew()
  $p = if ($arguments) { Start-Process -FilePath $file -ArgumentList $arguments -PassThru } else { Start-Process -FilePath $file -PassThru }
  $null = $p.Handle
  $done = $p.WaitForExit($deadline * 1000)
  $seconds = [math]::Round($clock.Elapsed.TotalSeconds, 1)
  if ($done) {
    K371-Line "$label : $seconds s (exit $($p.ExitCode); deadline T = $deadline s)"
    return @{ Seconds = $seconds; Censored = $false; ExitCode = $p.ExitCode }
  }
  K371-Line "$label : longer than $deadline s (lower bound; process tree killed)"
  K371-Kill $p
  return @{ Seconds = $deadline; Censored = $true; ExitCode = $null }
}

function K371-Folder {
  $f = $env:APP_FOLDER
  if (-not $f) { return $null }
  return $f
}

# Uninstall: run the uninstaller, then wait until the app folder is gone. Returns @{ Seconds; Censored; Gone }.
function K371-Uninstall([int]$deadline) {
  $folder = K371-Folder
  $uninstaller = Join-Path $folder 'Uninstall MultiScholaR.exe'
  if (-not (Test-Path -LiteralPath $uninstaller)) { K371-Line "uninstall: $uninstaller not found"; return @{ Seconds = $null; Censored = $false; Gone = $false } }
  $clock = [Diagnostics.Stopwatch]::StartNew()
  $p = Start-Process -FilePath $uninstaller -ArgumentList '/S' -PassThru
  $null = $p.Handle
  while ((Test-Path -LiteralPath $folder) -and $clock.Elapsed.TotalSeconds -lt $deadline) { Start-Sleep -Milliseconds 500 }
  $seconds = [math]::Round($clock.Elapsed.TotalSeconds, 1)
  if (-not (Test-Path -LiteralPath $folder)) {
    # the relaunched copy in %TEMP% may still be finishing
    for ($i = 0; $i -lt 30 -and -not (K371-NoStrayProcess); $i++) { Start-Sleep -Seconds 1 }
    K371-Line "uninstall: app folder gone after $seconds s (deadline T = $deadline s)"
    return @{ Seconds = $seconds; Censored = $false; Gone = $true }
  }
  K371-Line "uninstall: longer than $deadline s (lower bound; app folder still there; process tree killed)"
  K371-Kill $p
  return @{ Seconds = $deadline; Censored = $true; Gone = $false }
}

# Installer in the scratch folder, silent per-user install; waits for MultiScholaR.exe (reported separately).
function K371-Install([string]$label, [int]$deadline, [string[]]$arguments = @('/S')) {  # KIT-430: no arguments = the GUI-mode install
  $setup = Get-Item (Join-Path $script:K371 'MultiScholaR-Setup-*.exe') | Select-Object -First 1
  $r = K371-Timed $label $setup.FullName $arguments $deadline
  $exe = Join-Path (K371-Folder) 'MultiScholaR.exe'
  $poll = [Diagnostics.Stopwatch]::StartNew()
  while (-not (Test-Path -LiteralPath $exe) -and $poll.Elapsed.TotalSeconds -lt 120 -and -not $r.Censored) { Start-Sleep -Seconds 5 }
  K371-Line ("{0} : MultiScholaR.exe present after the process exited: {1} (poll {2} s)" -f $label, (Test-Path -LiteralPath $exe), [math]::Round($poll.Elapsed.TotalSeconds, 1))
  return $r
}

# App folder in the expected state ('present' or 'absent') and no stray process; otherwise the step is "not measurable".
function K371-State([string]$expected, [string]$label) {
  $folder = K371-Folder
  $present = Test-Path -LiteralPath (Join-Path $folder 'MultiScholaR.exe')
  $stray = K371-NoStrayProcess
  $ok = $stray -and ((($expected -eq 'present') -and $present) -or (($expected -eq 'absent') -and -not (Test-Path -LiteralPath $folder)))
  if (-not $ok) { K371-Line "$label : not measurable (expected app $expected; MultiScholaR.exe present=$present; no stray process=$stray)" }
  return $ok
}
