# Windows: rights of the folder the desktop application makes under ProgramData.
$node = (Get-Command node).Source
fsutil 8dot3name set 1 | Out-Null
$none = "C:\ux no short name\a  Temp"; New-Item -ItemType Directory -Force $none | Out-Null
$probe = New-Item -ItemType Directory "C:\ProgramData\audit-inherited"; "AUDIT ACL a new ProgramData folder inherits:"; icacls $probe.FullName
$script = @'
const {spaceFreeTemp}=require('./packaging/electron/temp-folder');const fs=require('fs');
const made=(e)=>{try{return spaceFreeTemp(e,true)}catch(x){return 'THROWS '+x.message}};
const env={...process.env};delete env.TMPDIR;env.TEMP=env.TMP=process.argv[1];
console.log(made(env));
const o=fs.mkdtempSync;let t;fs.mkdtempSync=(...a)=>{const r=o(...a);t=process.hrtime.bigint();return r};
const cp=require('child_process');
const e2={...env};delete e2.TMPDIR;made(e2);console.log('window between creation and closing of the rights, ms (upper bound):',Number(process.hrtime.bigint()-t)/1e6);
const e3={...env,ProgramData:'C:\\No such folder'};delete e3.TMPDIR;console.log(made(e3));
const e4={...env};delete e4.TMPDIR;console.log(made(e4));
'@
$lines = & $node -e $script $none
$lines | ForEach-Object { "AUDIT ACL node: $_" }
$made = $lines[-1]; "AUDIT ACL rights of ${made}:"; icacls $made
"secret" | Set-Content "$made\x.txt"; icacls "$made\x.txt"
$pw = ConvertTo-SecureString "Aud1t-$([guid]::NewGuid())" -AsPlainText -Force
foreach ($n in 'auditother', "J$([char]0xf6)hn Smith") {
  New-LocalUser -Name $n -Password $pw | Out-Null
  Add-LocalGroupMember -Group Users -Member $n -ErrorAction SilentlyContinue
}
$t = New-Item -ItemType Directory "C:\ProgramData\audit-grant"
& $node -e "const r=require('child_process').spawnSync('icacls.exe',[process.argv[1],'/inheritance:r','/grant:r',process.argv[2]+':(OI)(CI)F'],{encoding:'utf8'});console.log('AUDIT ACL icacls for a name with a space and a non-ASCII letter: exit',r.status,r.stdout,r.stderr)" $t.FullName "$env:COMPUTERNAME\J$([char]0xf6)hn Smith"
try {
  $cred = New-Object pscredential("$env:COMPUTERNAME\auditother", $pw)
  New-Item -ItemType Directory -Force C:\auditout | Out-Null; icacls C:\auditout /grant "Everyone:(OI)(CI)F" | Out-Null
  $p = Start-Process cmd.exe -ArgumentList "/c (dir `"$made`" & type `"$made\x.txt`" & echo planted>`"$made\p.txt`" & echo ok>`"C:\ProgramData\audit-inherited\p.txt`") > C:\auditout\o.txt 2>&1" -Credential $cred -WorkingDirectory C:\ -PassThru -WindowStyle Hidden
  $p.WaitForExit(30000) | Out-Null; "AUDIT ACL another user, on the app's folder:"; Get-Content C:\auditout\o.txt; "planted in the app's folder: $(Test-Path "$made\p.txt"); in an ordinary ProgramData folder: $(Test-Path C:\ProgramData\audit-inherited\p.txt)"
} catch { "AUDIT ACL the other user's process could not be started: $_" }
exit 0
