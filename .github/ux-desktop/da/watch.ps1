# Test tooling only. Until the stop file appears: attaches ProcDump (dump on an unhandled exception) to every new
# R process of the installed application, records every R process's exit status, and samples memory and disk.
param([string]$AppDir, [string]$Out, [string]$ProcDump, [string]$Stop, [string]$Dumps)
$ErrorActionPreference = 'Continue'
New-Item -ItemType Directory -Force $Out, $Dumps | Out-Null
$root = $AppDir.TrimEnd('\') + '\'
Get-EventSubscriber -ErrorAction SilentlyContinue | Unregister-Event
Register-CimIndicationEvent -ClassName Win32_ProcessStopTrace -SourceIdentifier stopped | Out-Null
$seen = @{}; $next = Get-Date
"$((Get-Date).ToString('o')) watcher ready" | Add-Content "$Out\watch.log"
while (-not (Test-Path $Stop)) {
  foreach ($p in @(Get-Process Rscript, Rterm -ErrorAction SilentlyContinue)) {
    if ($seen.ContainsKey($p.Id)) { continue }
    $path = try { $p.Path } catch { $null }
    if (-not $path -or -not $path.StartsWith($root, 'OrdinalIgnoreCase')) { continue }
    $seen[$p.Id] = $true
    Start-Process -FilePath $ProcDump -ArgumentList "-accepteula -e -mm $($p.Id) `"$Dumps`"" -WindowStyle Hidden `
      -RedirectStandardOutput "$Out\procdump-$($p.Id).log" -RedirectStandardError "$Out\procdump-$($p.Id).err.log"
    "$((Get-Date).ToString('o')) attached $($p.Id) $($p.ProcessName) started $($p.StartTime.ToString('o'))" | Add-Content "$Out\watch.log"
  }
  foreach ($e in @(Get-Event -SourceIdentifier stopped -ErrorAction SilentlyContinue)) {
    $n = $e.SourceEventArgs.NewEvent
    if ($n.ProcessName -match '^(R|Rscript|Rterm)') { "$((Get-Date).ToString('o')) exit pid $($n.ProcessID) $($n.ProcessName) status $($n.ExitStatus) (0x$('{0:X8}' -f [uint32]$n.ExitStatus))" | Add-Content "$Out\watch.log" }
    Remove-Event -EventIdentifier $e.EventIdentifier
  }
  if ((Get-Date) -ge $next) {
    $next = (Get-Date).AddSeconds(5)
    $os = Get-CimInstance Win32_OperatingSystem
    $mem = Get-CimInstance Win32_PerfFormattedData_PerfOS_Memory
    $disk = (Get-PSDrive C, D -ErrorAction SilentlyContinue | ForEach-Object { "$($_.Name):$([int]($_.Free/1MB))" }) -join ' '
    $r = @(Get-Process Rscript, Rterm -ErrorAction SilentlyContinue | ForEach-Object { "$($_.Id):ws=$([int]($_.WorkingSet64/1MB)),private=$([int]($_.PrivateMemorySize64/1MB)),cpu=$([int]$_.CPU),threads=$($_.Threads.Count),handles=$($_.HandleCount)" }) -join ' '
    "$((Get-Date).ToString('o')) free_physical_MB=$([int]($os.FreePhysicalMemory/1KB)) commit_MB=$([int]($mem.CommittedBytes/1MB))/$([int]($mem.CommitLimit/1MB)) free_disk_MB=$disk | $r" | Add-Content "$Out\sample.log"
  }
  Start-Sleep -Milliseconds 300
}
