fsutil 8dot3name set 1 | Out-Null
New-Item -ItemType Directory -Force C:\auditout | Out-Null; icacls C:\auditout /grant "Everyone:(OI)(CI)F" | Out-Null
$pw = "Aud1t-$([guid]::NewGuid())"
New-LocalUser -Name audit2 -Password (ConvertTo-SecureString $pw -AsPlainText -Force) | Out-Null; Add-LocalGroupMember -Group Users -Member audit2 -ErrorAction SilentlyContinue
"AUDIT J groups of the other user: $((Get-LocalGroup | Where-Object { (Get-LocalGroupMember $_ -ErrorAction SilentlyContinue).Name -match 'audit2' }).Name -join ', ')"
@"
`$c = New-Object pscredential('$env:COMPUTERNAME\audit2', (ConvertTo-SecureString '$pw' -AsPlainText -Force))
Remove-Item C:\auditout\o.txt -ErrorAction SilentlyContinue
`$p = Start-Process cmd.exe -ArgumentList "/c (whoami & `$(Get-Content C:\auditout\cmd.txt)) > C:\auditout\o.txt 2>&1" -Credential `$c -WorkingDirectory C:\ -PassThru -WindowStyle Hidden
`$p.WaitForExit(30000) | Out-Null; (Get-Content C:\auditout\o.txt) -join ' / '
"@ | Set-Content C:\auditout\as-other.ps1
$j = "$PWD\ci\.github\audit-spaces\junction.js"
Push-Location packaging\electron; npm ci --no-audit --no-fund 2>&1 | Select-Object -Last 2; if (-not (Test-Path node_modules\electron\dist\electron.exe)) { node node_modules\electron\install.js }; Pop-Location
node $j
$env:ELECTRON_RUN_AS_NODE = '1'
& packaging\electron\node_modules\electron\dist\electron.exe $j | Out-Host
exit 0
