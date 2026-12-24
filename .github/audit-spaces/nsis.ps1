choco install nsis -y --no-progress | Out-Null
$mk = "${env:ProgramFiles(x86)}\NSIS\makensis.exe"
New-Item -ItemType Directory -Force C:\victims\nsis\sub, C:\nsisrun\a | Out-Null; "k" | Set-Content C:\victims\nsis\keep.txt; "k" | Set-Content C:\victims\nsis\sub\deep.txt
cmd /c mklink /J C:\nsisrun\a\j C:\victims\nsis; cmd /c mklink /J C:\nsistop C:\victims\nsis
@'
OutFile "C:\t.exe"
SilentInstall silent
RequestExecutionLevel user
Section
RMDir /r "C:\nsisrun"
SectionEnd
'@ | Set-Content C:\t.nsi
& $mk /V2 /VERSION; & $mk /V2 C:\t.nsi; Start-Process C:\t.exe -Wait
"AUDIT N RMDir /r with a junction inside: keep $(Test-Path C:\victims\nsis\keep.txt), deep $(Test-Path C:\victims\nsis\sub\deep.txt), folder left $(Test-Path C:\nsisrun)"
exit 0
