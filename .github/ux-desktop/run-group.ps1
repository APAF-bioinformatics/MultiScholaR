# Usage: run-group.ps1 <scenario> ... ; keeps only those named in plan.txt's windows line.
param([Parameter(ValueFromRemainingArguments)][string[]]$Items)
$here = $PSScriptRoot
$plan = ((Get-Content "$here\plan.txt" | Where-Object { $_ -like 'windows:*' }) -replace '^windows:\s*', '') -split '\s+'
foreach ($item in $Items) {
  if ($plan -notcontains $item) { "not in the plan: $item"; continue }
  "=============== $item"
  $script = if ($item -like 'w*') { 'install.js' } else { 'scenarios.js' }
  if ($item -eq 'offline') {
    Set-NetFirewallProfile -All -Enabled True
    Get-ChildItem -LiteralPath $env:UX_APPDIR -Recurse -File -Filter *.exe | ForEach-Object { New-NetFirewallRule -DisplayName "uxblock $($_.FullName)" -Direction Outbound -Action Block -Program $_.FullName | Out-Null }
    $env:UX_OFFLINE = '1'
    node "$here\scenarios.js" full
    "$item ended with $LASTEXITCODE"
    Remove-Item Env:UX_OFFLINE
    Remove-NetFirewallRule -DisplayName 'uxblock *'
    Get-ChildItem $env:UX_OUT -Filter 'full*' | ForEach-Object { Move-Item -Force $_.FullName (Join-Path $env:UX_OUT ($_.Name -replace '^full', 'offline')) }
  } elseif ($item -like 'disk-*') {
    $env:UX_DISK = $item.Substring(5)
    $env:UX_PROJECT_ROOT = if ($env:UX_DISK -eq 'exfat') { 'X:\project' } else { '\\localhost\uxshare\project' }
    node "$here\scenarios.js" disk
    "$item ended with $LASTEXITCODE"
    Get-ChildItem $env:UX_OUT -Filter 'disk*' | Where-Object Name -notmatch '^disk-' | ForEach-Object { Move-Item -Force $_.FullName (Join-Path $env:UX_OUT ($_.Name -replace '^disk', $item)) }
  } else {
    node "$here\$script" $item
    "$item ended with $LASTEXITCODE"
  }
}
exit 0
