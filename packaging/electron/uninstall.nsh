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

; G1-36: the installer and the uninstaller close a running application, and the application's own question before closing
; is not asked then. electron-builder's box only says that it is running; this one says what is lost. Defining the macro
; replaces electron-builder's include of getProcessInfo.nsh and its $pid, so both are here. An update closes the
; application as before. DRAFT wording.
!include "getProcessInfo.nsh"
Var pid

!macro customCheckAppRunning
  !insertmacro IS_POWERSHELL_AVAILABLE
  ${GetProcessInfo} 0 $pid $1 $2 $3 $4
  ${ifNot} ${isUpdated}
    !insertmacro FIND_PROCESS "${APP_EXECUTABLE_FILENAME}" $R0
    ${if} $R0 == 0
      MessageBox MB_OKCANCEL|MB_ICONEXCLAMATION "MultiScholaR is open. If you press OK it is closed now: a step that is running is stopped and its result is not saved, and the open analysis cannot be continued.$\r$\n$\r$\nPress Cancel to keep it open." /SD IDOK IDOK msr_close_app
      Quit
      msr_close_app:
      !insertmacro KILL_PROCESS "${APP_EXECUTABLE_FILENAME}" 1
      Sleep 1000
    ${endIf}
  ${endIf}
  !insertmacro _CHECK_APP_RUNNING
!macroend
