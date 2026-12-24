; G6-05: what uninstalling removes and keeps. The uninstaller also runs, silently, when a newer installer replaces the
; program: nothing is done or said then. Project folders, settings and logs are never touched; the program's own working
; files (the run folders) and the installer's copy go. DRAFT wording.
!macro customUnInstall
  ${ifNot} ${isUpdated}
    SetOutPath $TEMP
    RMDir /r "$LOCALAPPDATA\MultiScholaR\run"
    RMDir "$LOCALAPPDATA\MultiScholaR"
    Delete "$LOCALAPPDATA\multischolar-updater\installer.exe"
    RMDir "$LOCALAPPDATA\multischolar-updater"
    ; This macro runs before the program files go (electron-builder's uninstaller.nsh), so the box says so.
    ; The one-click uninstaller turns itself silent after its own question, so IfSilent cannot tell: look for /S.
    ${GetParameters} $R0
    ClearErrors
    ${GetOptions} $R0 "/S" $R1
    IfErrors 0 msr_un_said
    MessageBox MB_OK|MB_ICONINFORMATION "Press OK to finish removing MultiScholaR.$\r$\n$\r$\nYour project folders are not touched. Settings and logs stay in $APPDATA\MultiScholaR; you can delete that folder."
    msr_un_said:
  ${endIf}
!macroend
