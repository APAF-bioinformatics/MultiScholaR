// KIT-430: build-time patch of one macro of electron-builder's NSIS template, so that the 7z payload is extracted straight
// into the install folder (no $PLUGINSDIR\7z-out copy, no CopyFiles). Pinned: the build stops unless app-builder-lib is
// exactly 26.18.0 and the template file is byte-identical to that release (sha256 below). app-builder-lib is MIT licensed;
// no part of the template is copied here, only the three lines that are replaced and their replacement.
'use strict';
const fs = require('fs');
const path = require('path');
const crypto = require('crypto');

const VERSION = '26.18.0';
const SHA256_BEFORE = 'e4174388a0f7a1df0b85a0742aa1ea7a4b2b18f9f29dccd6ef10a66212f68148';
const OLD = '    !insertmacro extractUsing7za "$PLUGINSDIR\\app-$packageArch.7z"\n';
const NEW = [
  '    ; KIT-430: extract straight into the install folder',
  '    ClearErrors',
  '    SetOutPath "$INSTDIR"',
  '    Nsis7z::Extract "$PLUGINSDIR\\app-$packageArch.7z"',
  '    IfFileExists "$INSTDIR\\${APP_EXECUTABLE_FILENAME}" +4',
  '      MessageBox MB_OK|MB_ICONEXCLAMATION "$(decompressionFailed)" /SD IDOK',
  '      SetErrorLevel 2',
  '      Quit',
  ''
].join('\n');

const pkgJson = require.resolve('app-builder-lib/package.json', { paths: [process.cwd()] });
const version = JSON.parse(fs.readFileSync(pkgJson, 'utf8')).version;
if (version !== VERSION) throw new Error(`app-builder-lib is ${version}, the NSIS patch is pinned to ${VERSION}`);
const file = path.join(path.dirname(pkgJson), 'templates', 'nsis', 'include', 'extractAppPackage.nsh');
const text = fs.readFileSync(file, 'utf8');
const sha = crypto.createHash('sha256').update(text).digest('hex');
if (sha !== SHA256_BEFORE) throw new Error(`${file} has sha256 ${sha}, expected ${SHA256_BEFORE}`);
if (text.split(OLD).length !== 2) throw new Error('the line to replace does not occur exactly once');
fs.writeFileSync(file, text.replace(OLD, () => NEW));
console.log(`KIT430 NSIS patch applied to ${file} (app-builder-lib ${version})`);
