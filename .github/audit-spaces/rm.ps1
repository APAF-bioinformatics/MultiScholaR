fsutil 8dot3name set 1 | Out-Null
New-Item -ItemType Directory -Force C:\auditout | Out-Null; icacls C:\auditout /grant "Everyone:(OI)(CI)F" | Out-Null
"AUDIT R rights of ProgramData: $((icacls C:\ProgramData) -join ' ' -replace '\s+', ' ')"
$pw = "Aud1t-$([guid]::NewGuid())"
New-LocalUser -Name audit2 -Password (ConvertTo-SecureString $pw -AsPlainText -Force) | Out-Null; Add-LocalGroupMember -Group Users -Member audit2 -ErrorAction SilentlyContinue
@"
`$c = New-Object pscredential('$env:COMPUTERNAME\audit2', (ConvertTo-SecureString '$pw' -AsPlainText -Force))
`$f = if (`$args[0]) { 'C:\auditout\watch.txt' } else { 'C:\auditout\cmd.txt' }
Remove-Item C:\auditout\o.txt -ErrorAction SilentlyContinue
`$i = 0; while (-not (Test-Path `$f) -and `$i++ -lt 50) { Start-Sleep -Milliseconds 100 }
`$p = Start-Process cmd.exe -ArgumentList ("/c (" + (Get-Content `$f) + ") > C:\auditout\o.txt 2>&1") -Credential `$c -WorkingDirectory C:\ -PassThru -WindowStyle Hidden
`$p.WaitForExit(50000) | Out-Null; (Get-Content C:\auditout\o.txt) -join ' / '
"@ | Set-Content C:\auditout\as-other.ps1
Copy-Item (Get-Command node).Source C:\auditout\node.exe; $env:AUDIT_NODE = 'C:\auditout\node.exe'
$j = "$PWD\ci\.github\audit-spaces\rm.js"
Push-Location packaging\electron; npm ci --no-audit --no-fund 2>&1 | Select-Object -Last 2; if (-not (Test-Path node_modules\electron\dist\electron.exe)) { node node_modules\electron\install.js }; Pop-Location
$env:ELECTRON_RUN_AS_NODE = '1'
& packaging\electron\node_modules\electron\dist\electron.exe $j | Out-Host
exit 0
