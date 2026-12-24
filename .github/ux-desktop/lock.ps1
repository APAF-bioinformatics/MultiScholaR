# Holds the listed files open the way an office program does (others may read, not write or delete) until killed.
param([Parameter(Mandatory)][string]$List, [Parameter(Mandatory)][string]$Ready)
$held = foreach ($f in Get-Content -LiteralPath $List -Encoding utf8) { [System.IO.File]::Open($f, 'Open', 'Read', 'Read') }
Set-Content -LiteralPath $Ready -Value "$(@($held).Count)"
Start-Sleep -Seconds 900
