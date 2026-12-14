; In-place patch of an installed MultiScholaR test build (Windows, per user, no administrator rights).
; Built by .github/workflows/patch-installer.yml:
;   makensis /DBASE_COMMIT=<sha> /DPATCH_COMMIT=<sha> /DPATCH_LABEL=<text> /DPATCH_VERSION=<x.y.z.0> /DPAYLOAD=<folder> /DOUTFILE=<exe> patch.nsi
; <folder> holds MultiScholaR\ (the installed R package) and VERSION.json (the stamp About reads).
;
; What it does: finds the install (the per-user uninstall registry entry the full installer wrote, else
; %LOCALAPPDATA%\Programs\multischolar); refuses unless its VERSION.json names commit BASE_COMMIT; refuses while
; MultiScholaR runs (a file-lock probe on MultiScholaR.exe and R.dll; no child process); unpacks the new package beside the library; moves the old package folder and VERSION.json to
; resources\patch-backup\ and the new ones into place, restoring the old ones if a move fails. KIT-367: before the move it copies the
; installed duckdb\windows_amd64\manifest.rds over the new package's (exit 6 if that fails), because the patch's own manifest names the
; patch runner's fastduckdb build, not the installed one. Valid only for installs from a full installer.
;
; Exit codes (silent runs, /S): 0 patched; 2 no install found; 3 the install is not the expected test build;
; 4 this patch is already installed (nothing changed: a second run refuses); 5 MultiScholaR is running or its files
; are in use (nothing changed); 6 the update failed and the previous version was restored; 7 the update failed and the
; restore failed too.

Unicode true
!include LogicLib.nsh

!macro Required name
  !ifndef ${name}
    !error "define ${name} (BASE_COMMIT, PATCH_COMMIT, PATCH_LABEL, PATCH_VERSION, PAYLOAD and OUTFILE are required)"
  !endif
!macroend
!insertmacro Required BASE_COMMIT
!insertmacro Required PATCH_COMMIT
!insertmacro Required PATCH_LABEL
!insertmacro Required PATCH_VERSION
!insertmacro Required PAYLOAD
!insertmacro Required OUTFILE

; File version information (a Windows resource; PATCH_VERSION is the DESCRIPTION version as x.y.z.0, not a package version). DRAFT strings.
VIProductVersion "${PATCH_VERSION}"
VIAddVersionKey "ProductName" "MultiScholaR"
VIAddVersionKey "CompanyName" "APAF bioinformatics"
VIAddVersionKey "FileDescription" "MultiScholaR update: ${PATCH_LABEL}"
VIAddVersionKey "FileVersion" "${PATCH_VERSION}"
VIAddVersionKey "LegalCopyright" "APAF bioinformatics. LGPL (>= 3)"

Name "MultiScholaR ${PATCH_LABEL}"
Caption "MultiScholaR update: ${PATCH_LABEL}"
OutFile "${OUTFILE}"
RequestExecutionLevel user
SetCompressor /SOLID lzma
ShowInstDetails show
Page instfiles

Var Hay
Var Needle
Var Found
Var Res
Var Lib
Var Bak
Var Stage

!define UNINSTALL_ROOT "Software\Microsoft\Windows\CurrentVersion\Uninstall"

; $Found = 1 when $Hay contains $Needle (case-insensitive). Uses $3 to $6.
Function Contains
  StrLen $3 $Needle
  StrLen $4 $Hay
  StrCpy $5 0
  StrCpy $Found 0
  loop:
    IntCmp $5 $4 done 0 done
    StrCpy $6 $Hay $3 $5
    StrCmp $6 $Needle 0 +3
      StrCpy $Found 1
      Goto done
    IntOp $5 $5 + 1
    Goto loop
  done:
FunctionEnd

; $Found = 1 when the folder $Res is an installed MultiScholaR.
Function IsInstall
  StrCpy $Found 0
  ${If} ${FileExists} "$Res\MultiScholaR.exe"
  ${AndIf} ${FileExists} "$Res\resources\VERSION.json"
  ${AndIf} ${FileExists} "$Res\resources\runtime\R\library\MultiScholaR\DESCRIPTION"
    StrCpy $Found 1
  ${EndIf}
FunctionEnd

Function Refuse ; message on the stack, then the exit code
  Exch $0
  Exch
  Exch $1
  MessageBox MB_OK|MB_ICONSTOP "$0" /SD IDOK
  SetErrorLevel $1
  Quit
FunctionEnd
!macro Refuse code message
  Push "${code}"
  Push "${message}"
  Call Refuse
!macroend

; Refuse with 5 when the file exists and cannot be opened for append (a program holds it). Never writes; closes at once.
!macro Probe target
  ${If} ${FileExists} "${target}"
    ClearErrors
    FileOpen $0 "${target}" a
    ${If} ${Errors}
      !insertmacro Refuse 5 "MultiScholaR is running. Please close MultiScholaR (all its windows), then run this update again. Nothing was changed."
    ${EndIf}
    FileClose $0
  ${EndIf}
!macroend

Function .onInit
  ; 1. The install: the full installer's per-user uninstall entry (DisplayName "MultiScholaR ..."), else the default folder.
  StrCpy $INSTDIR ""
  StrCpy $0 0
  enum:
    EnumRegKey $1 HKCU "${UNINSTALL_ROOT}" $0
    StrCmp $1 "" enum_done
    IntOp $0 $0 + 1
    ReadRegStr $2 HKCU "${UNINSTALL_ROOT}\$1" "DisplayName"
    StrCpy $2 $2 12
    StrCmp $2 "MultiScholaR" 0 enum
    ReadRegStr $Res HKCU "${UNINSTALL_ROOT}\$1" "InstallLocation"
    ${If} $Res == ""
      ; UninstallString is "<folder>\Uninstall MultiScholaR.exe" /currentuser
      ReadRegStr $2 HKCU "${UNINSTALL_ROOT}\$1" "UninstallString"
      StrCpy $3 $2 1
      ${If} $3 == '"'
        StrCpy $2 $2 "" 1
        StrCpy $4 0
        quote:
          StrCpy $3 $2 1 $4
          StrCmp $3 "" quote_done
          StrCmp $3 '"' quote_done
          IntOp $4 $4 + 1
          Goto quote
        quote_done:
        StrCpy $2 $2 $4
      ${EndIf}
      ; the folder of the uninstaller
      StrLen $4 $2
      parent:
        IntOp $4 $4 - 1
        IntCmp $4 0 enum enum
        StrCpy $3 $2 1 $4
        StrCmp $3 "\" 0 parent
      StrCpy $Res $2 $4
    ${EndIf}
    Call IsInstall
    StrCmp $Found 1 0 enum
    StrCpy $INSTDIR $Res
  enum_done:
  ${If} $INSTDIR == ""
    StrCpy $Res "$LOCALAPPDATA\Programs\multischolar"
    Call IsInstall
    ${If} $Found == 1
      StrCpy $INSTDIR $Res
    ${EndIf}
  ${EndIf}
  ${If} $INSTDIR == ""
    !insertmacro Refuse 2 "MultiScholaR was not found on this computer for this Windows user.$\r$\n$\r$\nThis update only changes an existing installation of the MultiScholaR test build. Install the test build first, then run this update again. Nothing was changed."
  ${EndIf}

  ; 2. The stamp: this patch only applies to the test build made from BASE_COMMIT.
  StrCpy $Lib 0
  StrCpy $Bak 0
  ClearErrors
  FileOpen $0 "$INSTDIR\resources\VERSION.json" r
  ${IfNot} ${Errors}
    read:
      FileRead $0 $Hay
      IfErrors read_done
      StrCpy $Needle '"commit": "${BASE_COMMIT}"'
      Call Contains
      StrCmp $Found 1 0 +2
        StrCpy $Lib 1
      StrCpy $Needle '"commit": "${PATCH_COMMIT}"'
      Call Contains
      StrCmp $Found 1 0 +2
        StrCpy $Bak 1
      Goto read
    read_done:
    FileClose $0
  ${EndIf}
  ${If} $Bak == 1
    !insertmacro Refuse 4 "This update (${PATCH_LABEL}) is already installed in $INSTDIR. Nothing was changed."
  ${EndIf}
  ${If} $Lib != 1
    !insertmacro Refuse 3 "The MultiScholaR installed in $INSTDIR is not the test build this update is for (commit ${BASE_COMMIT}).$\r$\n$\r$\nCheck Help > About in MultiScholaR. Nothing was changed."
  ${EndIf}

  ; 3. Not while MultiScholaR runs: a running window (MultiScholaR.exe) or its R (R.dll) holds its file, so a file-lock probe
  ;    refuses. No process is started. The probe opens each file for append (never "w", which empties it) and closes it at once.
  !insertmacro Probe "$INSTDIR\MultiScholaR.exe"
  !insertmacro Probe "$INSTDIR\resources\runtime\R\bin\x64\R.dll"
FunctionEnd

Section
  StrCpy $Lib "$INSTDIR\resources\runtime\R\library"
  StrCpy $Bak "$INSTDIR\resources\patch-backup"
  StrCpy $Stage "$INSTDIR\resources\patch-staging"
  DetailPrint "MultiScholaR found in $INSTDIR"
  ; leftovers of an earlier attempt that did not finish (the stamp still names the base, so the live files are the base's)
  RMDir /r "$Stage"
  RMDir /r "$Bak"

  ; 1. Unpack the new package next to the library (same drive, so the moves below are renames).
  DetailPrint "Unpacking the updated MultiScholaR package"
  ClearErrors
  SetOutPath "$Stage\MultiScholaR"
  File /r "${PAYLOAD}\MultiScholaR\*"
  SetOutPath "$Stage"
  File "${PAYLOAD}\VERSION.json"
  SetOutPath "$TEMP"
  ${If} ${Errors}
  ${OrIfNot} ${FileExists} "$Stage\MultiScholaR\DESCRIPTION"
  ${OrIfNot} ${FileExists} "$Stage\VERSION.json"
    RMDir /r "$Stage"
    !insertmacro Refuse 6 "The update could not be unpacked into $INSTDIR (is the disk full?). Nothing was changed."
  ${EndIf}

  ; 1b. KIT-367 (DRAFT): keep the installed DIA engine record. The new package's own manifest.rds names the fastduckdb build
  ;     of the machine that built the patch, not the one installed here, so the DIA precursor rollup would refuse it. The
  ;     installed record (from a full installer) is copied over it before anything is moved. A file copy, no child process.
  ;     Valid only while src/, configure, configure.win and configure.ucrt are unchanged (the plan job refuses otherwise).
  Delete "$Stage\MultiScholaR\duckdb\windows_amd64\manifest.rds"
  CreateDirectory "$Stage\MultiScholaR\duckdb\windows_amd64"
  ClearErrors
  ${If} ${FileExists} "$Lib\MultiScholaR\duckdb\windows_amd64\manifest.rds"
    CopyFiles /SILENT "$Lib\MultiScholaR\duckdb\windows_amd64\manifest.rds" "$Stage\MultiScholaR\duckdb\windows_amd64"
  ${EndIf}
  ${If} ${Errors}
  ${OrIfNot} ${FileExists} "$Stage\MultiScholaR\duckdb\windows_amd64\manifest.rds"
    RMDir /r "$Stage"
    !insertmacro Refuse 6 "The update could not keep this installation's DIA engine record (duckdb\windows_amd64\manifest.rds). Nothing was changed."
  ${EndIf}

  ; 2. Back up the old package folder: one rename. It fails while a program holds a file in it.
  CreateDirectory "$Bak"
  ClearErrors
  Rename "$Lib\MultiScholaR" "$Bak\MultiScholaR"
  ${If} ${Errors}
    RMDir /r "$Stage"
    RMDir /r "$Bak"
    !insertmacro Refuse 5 "MultiScholaR's files are in use (is MultiScholaR or its R still running?). Please close MultiScholaR, then run this update again. Nothing was changed."
  ${EndIf}

  ; 3. The new package into place; on failure the old one goes back.
  ClearErrors
  Rename "$Stage\MultiScholaR" "$Lib\MultiScholaR"
  ${If} ${Errors}
    ClearErrors
    Rename "$Bak\MultiScholaR" "$Lib\MultiScholaR"
    ${If} ${Errors}
      !insertmacro Refuse 7 "The update failed and the previous MultiScholaR package could not be put back. It is in $Bak\MultiScholaR. Please reinstall the test build."
    ${EndIf}
    RMDir /r "$Stage"
    RMDir /r "$Bak"
    !insertmacro Refuse 6 "The update failed; the previous version was restored. Nothing was changed."
  ${EndIf}

  ; 4. The stamp (Help > About); on failure the old stamp and the old package go back.
  StrCpy $0 0
  ClearErrors
  Rename "$INSTDIR\resources\VERSION.json" "$Bak\VERSION.json"
  ${IfNot} ${Errors}
    Rename "$Stage\VERSION.json" "$INSTDIR\resources\VERSION.json"
    ${If} ${Errors}
      ClearErrors
      Rename "$Bak\VERSION.json" "$INSTDIR\resources\VERSION.json"
      ${If} ${Errors}
        StrCpy $0 2
      ${EndIf}
    ${Else}
      StrCpy $0 1
    ${EndIf}
  ${EndIf}
  ${If} $0 != 1
    ClearErrors
    Rename "$Lib\MultiScholaR" "$Stage\MultiScholaR"
    Rename "$Bak\MultiScholaR" "$Lib\MultiScholaR"
    ${If} ${Errors}
    ${OrIf} $0 == 2
      !insertmacro Refuse 7 "The update failed and the previous version could not be fully put back (backup in $Bak). Please reinstall the test build."
    ${EndIf}
    RMDir /r "$Stage"
    RMDir /r "$Bak"
    !insertmacro Refuse 6 "The update failed; the previous version was restored. Nothing was changed."
  ${EndIf}
  RMDir /r "$Stage"
  DetailPrint "Updated to ${PATCH_LABEL} (commit ${PATCH_COMMIT}); the previous version is kept in $Bak"
  MessageBox MB_OK|MB_ICONINFORMATION "MultiScholaR was updated to ${PATCH_LABEL}.$\r$\n$\r$\nYou can start MultiScholaR as usual. Help > About now shows commit ${PATCH_COMMIT}." /SD IDOK
  SetErrorLevel 0
SectionEnd
