param([string]$Group)
$here = $PSScriptRoot
function Go($mode, $tag, $route, $more = @{}) {
  "=============== $mode $tag $route"
  $env:UX_MODE = $mode; $env:UX_TAG = $tag; foreach ($k in $more.Keys) { Set-Item "Env:$k" $more[$k] }
  node "$here\audit.js" $route; "ended with $LASTEXITCODE"
  foreach ($k in $more.Keys) { Remove-Item "Env:$k" }
}
switch ($Group) {
  'w-special' { Go integration int integration; Go stop stop limpa }
  'r-wusb' {
    $img = "$env:RUNNER_TEMP\usb.vhdx"
    "create vdisk file=`"$img`" maximum=8000 type=expandable","select vdisk file=`"$img`"",'attach vdisk','create partition primary','format fs=exfat quick label=USB','assign letter=X' | Set-Content "$env:RUNNER_TEMP\dp.txt"
    diskpart /s "$env:RUNNER_TEMP\dp.txt" | Out-File "$env:UX_OUT\exfat.txt"; Get-Volume X | Out-File -Append "$env:UX_OUT\exfat.txt"
    foreach ($r in 'lfq','tmt') { Go route exfat $r @{UX_PROJ='X:\'; UX_SHORT='1'; UX_MINUTES='22'} }
    foreach ($r in 'dia','limpa') { Go refused refused $r @{UX_PROJ='X:\'; UX_MINUTES='12'} }
    Go forusb forusb dia
    New-Item -ItemType Directory -Force 'X:\copied' | Out-Null; Copy-Item -Recurse "$env:UX_WORK\projects\dia" 'X:\copied\dia'
    Go oncopy copied dia @{UX_PROJ='X:\copied'; UX_MINUTES='30'}
    New-Item -ItemType Directory -Force "$env:RUNNER_TEMP\shared\copied" | Out-Null; New-SmbShare -Name auditshare -Path "$env:RUNNER_TEMP\shared" -FullAccess Everyone | Out-Null
    icacls "$env:RUNNER_TEMP\shared" /grant 'Everyone:(OI)(CI)F' | Out-Null
    Go setuponly sharenew lfq @{UX_PROJ='\\localhost\auditshare'}
    Copy-Item -Recurse "$env:UX_WORK\projects\dia" "$env:RUNNER_TEMP\shared\copied\dia"
    Go oncopy sharecopy dia @{UX_PROJ='\\localhost\auditshare\copied'; UX_SHORT='1'; UX_MINUTES='20'} }
  'c-share' {
    New-Item -ItemType Directory -Force "$env:RUNNER_TEMP\shared\old" | Out-Null; New-SmbShare -Name auditshare -Path "$env:RUNNER_TEMP\shared" -FullAccess Everyone | Out-Null
    icacls "$env:RUNNER_TEMP\shared" /grant 'Everyone:(OI)(CI)F' | Out-Null
    Go lockint lockint integration @{UX_SHARE='\\localhost\auditshare'; UX_MINUTES='25'} }
  'n-share2' {
    New-Item -ItemType Directory -Force "$env:RUNNER_TEMP\shared\old" | Out-Null; New-SmbShare -Name auditshare -Path "$env:RUNNER_TEMP\shared" -FullAccess Everyone | Out-Null
    icacls "$env:RUNNER_TEMP\shared" /grant 'Everyone:(OI)(CI)F' | Out-Null
    Go lockexist lockexist lfq @{UX_SHARE='\\localhost\auditshare'; UX_MINUTES='44'}
    Go integration intshare integration @{UX_PROJ='\\localhost\auditshare\int'; UX_TRAINONLY='1'; UX_MINUTES='20'} }
  'n-share' {
    New-Item -ItemType Directory -Force "$env:RUNNER_TEMP\shared\old" | Out-Null; New-SmbShare -Name auditshare -Path "$env:RUNNER_TEMP\shared" -FullAccess Everyone | Out-Null
    icacls "$env:RUNNER_TEMP\shared" /grant 'Everyone:(OI)(CI)F' | Out-Null
    $rs = Get-ChildItem -Recurse -Filter Rscript.exe $env:UX_APPDIR | Select-Object -First 1 -ExpandProperty FullName
    New-Item -ItemType Directory -Force "$env:RUNNER_TEMP\names" | Out-Null
    & $rs --vanilla "$here\names.R" "$env:RUNNER_TEMP\names" 2>&1 | Out-File -Encoding utf8 "$env:UX_OUT\names.txt"; Get-Content "$env:UX_OUT\names.txt"
    Go lockexist lockexist lfq @{UX_SHARE='\\localhost\auditshare'; UX_MINUTES='44'}
    Go integration intshare integration @{UX_PROJ='\\localhost\auditshare\int'; UX_MINUTES='30'}
    Go integration intlocal integration @{UX_MINUTES='30'} }
  'r3w' {
    New-Item -ItemType Directory -Force "$env:RUNNER_TEMP\shared\lfq" | Out-Null; New-SmbShare -Name auditshare -Path "$env:RUNNER_TEMP\shared" -FullAccess Everyone | Out-Null
    icacls "$env:RUNNER_TEMP\shared" /grant 'Everyone:(OI)(CI)F' | Out-Null
    Go setuponly sharenew lfq @{UX_PROJ='\\localhost\auditshare'; UX_RO='1'; UX_MINUTES='10'}
    Get-ChildItem -Force -Recurse "$env:RUNNER_TEMP\shared" | Select-Object FullName | Out-File "$env:UX_OUT\share-left.txt" }
  'r-winst' { $env:UX_MINUTES = '35'; node "$here\install.js" ra }
  'w-integration' { Go integration int integration }
  'w-install' { Go route local dia; Go route first lfq @{UX_SHORT = '1' }; Go reopen reopen lfq; $env:UX_MINUTES = '30'; node "$here\install.js" w13 }
}
exit 0
