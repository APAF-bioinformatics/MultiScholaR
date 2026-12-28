param([string]$Action)
$dumps = "$env:RUNNER_TEMP\dumps"
if ($Action -eq 'on' -or $Action -eq 'pageheap') {
  New-Item -ItemType Directory -Force $dumps | Out-Null
  $k = 'HKLM:\SOFTWARE\Microsoft\Windows\Windows Error Reporting\LocalDumps'
  New-Item -Force $k | Out-Null
  New-ItemProperty -Force $k DumpFolder -Value $dumps -PropertyType ExpandString | Out-Null
  New-ItemProperty -Force $k DumpType -Value 1 -PropertyType DWord | Out-Null
  New-ItemProperty -Force $k DumpCount -Value 20 -PropertyType DWord | Out-Null
  $w = 'HKLM:\SOFTWARE\Microsoft\Windows\Windows Error Reporting'
  New-ItemProperty -Force $w DontShowUI -Value 1 -PropertyType DWord | Out-Null
  Remove-ItemProperty $w Disabled -ErrorAction SilentlyContinue
  if ($Action -eq 'pageheap') {
    $i = 'HKLM:\SOFTWARE\Microsoft\Windows NT\CurrentVersion\Image File Execution Options\Rterm.exe'
    New-Item -Force $i | Out-Null
    New-ItemProperty -Force $i GlobalFlag -Value 0x02000000 -PropertyType DWord | Out-Null
    New-ItemProperty -Force $i PageHeapFlags -Value 3 -PropertyType DWord | Out-Null
  }
  Get-ChildItem 'C:\Program Files (x86)\Windows Kits\10\Debuggers\x64\cdb.exe' -ErrorAction SilentlyContinue | ForEach-Object FullName
}
if ($Action -eq 'read') {
  Get-ChildItem 'HKLM:\SOFTWARE\Microsoft\Windows NT\CurrentVersion\Image File Execution Options\Rterm.exe' -ErrorAction SilentlyContinue
  Get-WinEvent -FilterHashtable @{LogName='Application'; Id=1000} -MaxEvents 25 -ErrorAction SilentlyContinue | ForEach-Object { "EVENT $($_.TimeCreated.ToString('HH:mm:ss')) " + (($_.Properties | ForEach-Object Value) -join ' | ') }
  $cdb = 'C:\Program Files (x86)\Windows Kits\10\Debuggers\x64\cdb.exe'
  $all = @(Get-ChildItem $dumps -Filter *.dmp -ErrorAction SilentlyContinue)
  "DUMPS $($all.Count)"
  if (Test-Path $cdb) { $all | Select-Object -First 6 | ForEach-Object { "=== $($_.Name)"; & $cdb -y "srv*$env:RUNNER_TEMP\sym*https://msdl.microsoft.com/download/symbols" -z $_.FullName -c '.ecxr; r; u @rip-20 @rip+10; kn 40; ~*kn 14; lmf; q' 2>&1 | Select-Object -First 420 } }
}
exit 0
