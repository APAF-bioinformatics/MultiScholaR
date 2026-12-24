# Windows: the sweep of ProgramData; what another user plants under this user's name pattern; a folder in use.
$node = (Get-Command node).Source
$mk = @'
const T=require('./packaging/electron/temp-folder');const fs=require('fs'),p=require('path'),cp=require('child_process');
const env={...process.env};delete env.TMPDIR;env.TEMP=env.TMP='C:\\ux no short name\\a  Temp';fs.mkdirSync(env.TEMP,{recursive:true});
const say=(...a)=>console.log('AUDIT PD',...a);
const go=()=>{delete env.TMPDIR;const t=Date.now();const f=T.spaceFreeTemp(env,true);return [f,Date.now()-t]};
const mine=()=>fs.readdirSync('C:\\ProgramData').filter(n=>n.startsWith('MultiScholaR-temp-'));
say('node',process.versions.node,'electron',process.versions.electron);const [a]=go();say('first start made',a);const pre=p.basename(a).slice(0,27);
fs.mkdirSync('C:\\victim',{recursive:true});fs.writeFileSync('C:\\victim\\keep.txt','keep');
fs.mkdirSync('C:\\ProgramData\\MultiScholaR-temp-deadbeef-other');
fs.writeFileSync('C:\\auditout\\prefix.txt',pre);
const pl=cp.spawnSync('pwsh',['-NoProfile','-NonInteractive','-File','C:\\auditout\\plant.ps1'],{stdio:['ignore','pipe','pipe'],encoding:'utf8',timeout:60000});say('plant exit',pl.status,pl.stdout,pl.stderr);
fs.mkdirSync(p.join('C:\\ProgramData',pre+'inner'));fs.symlinkSync('C:\\victim',p.join('C:\\ProgramData',pre+'inner','j'),'junction');
say('before the sweep',mine().join(' '));
const [b,ms]=go();say('second start made',b,'in ms',ms);say('after the sweep',mine().join(' '));say('victim',fs.existsSync('C:\\victim\\keep.txt'));
// a process whose working folder is in the made folder, as a running step's is
fs.mkdirSync(p.join(b,'Rtmp','msr-x'),{recursive:true});fs.writeFileSync(p.join(b,'Rtmp','result.tsv'),'x');
const h=cp.spawn('cmd.exe',['/c','ping -n 60 127.0.0.1 > nul'],{cwd:p.join(b,'Rtmp','msr-x'),stdio:'ignore'});
let t=Date.now();T.removeFolder(b);say('quit with a step running: removal took ms',Date.now()-t,'folder left',fs.existsSync(b),fs.existsSync(b)?fs.readdirSync(b,{recursive:true}).join(' '):'');
const [c,ms2]=go();say('start while the old process still runs: ms',ms2,'made',c);
cp.spawnSync('taskkill',['/pid',String(h.pid),'/T','/F']);const [d,ms3]=go();say('start after it ended: ms',ms3,'left',mine().join(' '));
fs.writeFileSync(p.join(d,'open.db'),'x');fs.writeFileSync(p.join(d,'other.tsv'),'x');
const k=cp.spawn('pwsh',['-NoProfile','-Command',"$f=[IO.File]::Open('"+p.join(d,'open.db')+"','Open','ReadWrite','None');Set-Content C:\\auditout\\held 1;Start-Sleep 4;$f.Close()"],{stdio:'ignore'});
while(!fs.existsSync('C:\\auditout\\held'))Atomics.wait(new Int32Array(new SharedArrayBuffer(4)),0,0,100);
t=Date.now();T.removeFolder(d);say('a file held open for 4 s: removal ms',Date.now()-t,'left',fs.existsSync(d),fs.existsSync(d)?fs.readdirSync(d).join(' '):'');fs.rmSync('C:\\auditout\\held');
'@
fsutil 8dot3name set 1 | Out-Null
New-Item -ItemType Directory -Force C:\auditout | Out-Null; icacls C:\auditout /grant "Everyone:(OI)(CI)F" | Out-Null
$pw = "Aud1t-$([guid]::NewGuid())"
New-LocalUser -Name audit2 -Password (ConvertTo-SecureString $pw -AsPlainText -Force) | Out-Null; Add-LocalGroupMember -Group Users -Member audit2 -ErrorAction SilentlyContinue
@"
`$c = New-Object pscredential('$env:COMPUTERNAME\audit2', (ConvertTo-SecureString '$pw' -AsPlainText -Force))
`$pre = Get-Content C:\auditout\prefix.txt
`$p = Start-Process cmd.exe -ArgumentList "/c (mkdir C:\ProgramData\`${pre}bait & echo x>C:\ProgramData\`${pre}bait\theirs.txt & mklink /J C:\ProgramData\`${pre}bait\j C:\victim & mklink /J C:\ProgramData\`${pre}junction C:\victim) > C:\auditout\plant.txt 2>&1" -Credential `$c -WorkingDirectory C:\ -PassThru -WindowStyle Hidden
`$p.WaitForExit(30000) | Out-Null; Get-Content C:\auditout\plant.txt | ForEach-Object { "AUDIT PD the other user: `$_" }
"@ | Set-Content C:\auditout\plant.ps1
& $node -e $mk
Remove-LocalUser audit2; Get-ChildItem C:\ProgramData -Filter 'MultiScholaR-temp-*' | ForEach-Object { cmd /c rmdir /s /q $_.FullName }
Push-Location packaging\electron; npm ci --no-audit --no-fund 2>&1 | Select-Object -Last 2; if (-not (Test-Path node_modules\electron\dist\electron.exe)) { node node_modules\electron\install.js }; Pop-Location
New-LocalUser -Name audit2 -Password (ConvertTo-SecureString $pw -AsPlainText -Force) | Out-Null; Add-LocalGroupMember -Group Users -Member audit2 -ErrorAction SilentlyContinue
$env:ELECTRON_RUN_AS_NODE = '1'; "AUDIT PD ==== the application's own Electron"
& packaging\electron\node_modules\electron\dist\electron.exe -e $mk | Out-Host
exit 0
