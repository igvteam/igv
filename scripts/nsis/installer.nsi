!include "MUI2.nsh"

Name "IGV"

OutFile "IGV_Win_@VERSION@-installer.exe"
InstallDir "$PROGRAMFILES64\IGV_@VERSION@"

ShowInstDetails nevershow
ShowUninstDetails nevershow
SetCompressor lzma
AutoCloseWindow true
!define MUI_ICON "IGV_@VERSION@\IGV_64.ico"
!define MUI_LICENSEPAGE_RADIOBUTTONS

!define UNINST_KEY "Software\Microsoft\Windows\CurrentVersion\Uninstall\IGV_@VERSION@"

# Finish page.  IGV is started through Explorer so that it runs as the logged-in user, not with the
# administrator rights of the installer, and from the Start menu shortcut so that it runs minimized.
!define MUI_FINISHPAGE_TEXT "IGV @VERSION@ has been installed.$\r$\n$\r$\nTo start IGV use the IGV_@VERSION@ shortcut on the desktop or in the Start menu."
!define MUI_FINISHPAGE_RUN
!define MUI_FINISHPAGE_RUN_TEXT "Start IGV now"
!define MUI_FINISHPAGE_RUN_FUNCTION LaunchIGV

!insertmacro MUI_PAGE_LICENSE "license_win.txt"
!insertmacro MUI_PAGE_DIRECTORY
!insertmacro MUI_PAGE_INSTFILES
!insertmacro MUI_PAGE_FINISH
!insertmacro MUI_UNPAGE_INSTFILES

!insertmacro MUI_LANGUAGE "English"

Function LaunchIGV
    SetShellVarContext all
    Exec '"$WINDIR\explorer.exe" "$SMPROGRAMS\IGV_@VERSION@\IGV.lnk"'
FunctionEnd


section
     SetShellVarContext all
     setOutPath "$INSTDIR"
     File /a /r IGV_@VERSION@\*.*
     # The shortcuts run minimized so that the console window of the launcher script does not appear.
     createShortCut "$DESKTOP\IGV_@VERSION@.lnk" "$INSTDIR\igv-launcher.bat" "" "$INSTDIR\IGV_64.ico" 0 SW_SHOWMINIMIZED
     createDirectory "$SMPROGRAMS\IGV_@VERSION@"
     createShortCut "$SMPROGRAMS\IGV_@VERSION@\IGV.lnk" "$INSTDIR\igv-launcher.bat" "" "$INSTDIR\IGV_64.ico" 0 SW_SHOWMINIMIZED
     #createShortCut "$SMPROGRAMS\IGV_@VERSION@\IGVTools.lnk" "$INSTDIR\igvtools_gui.bat"
     
     WriteUninstaller $INSTDIR\uninstaller.exe
     createShortCut "$SMPROGRAMS\IGV_@VERSION@\uninstaller.lnk" "$INSTDIR\uninstaller.exe"

     # Register with Windows "Programs and Features"
     SetRegView 64
     WriteRegStr HKLM "${UNINST_KEY}" "DisplayName" "IGV @VERSION@"
     WriteRegStr HKLM "${UNINST_KEY}" "DisplayVersion" "@VERSION@"
     WriteRegStr HKLM "${UNINST_KEY}" "Publisher" "IGV Team"
     WriteRegStr HKLM "${UNINST_KEY}" "DisplayIcon" "$INSTDIR\IGV_64.ico"
     WriteRegStr HKLM "${UNINST_KEY}" "InstallLocation" "$INSTDIR"
     WriteRegStr HKLM "${UNINST_KEY}" "UninstallString" '"$INSTDIR\uninstaller.exe"'
     WriteRegStr HKLM "${UNINST_KEY}" "QuietUninstallString" '"$INSTDIR\uninstaller.exe" /S'
     WriteRegDWORD HKLM "${UNINST_KEY}" "NoModify" 1
     WriteRegDWORD HKLM "${UNINST_KEY}" "NoRepair" 1
sectionEnd

Function un.onInit
    MessageBox MB_YESNO "This will uninstall IGV_@VERSION@.  Continue?" /SD IDYES IDYES NoAbort
      Abort ; causes uninstaller to quit.
    NoAbort:
FunctionEnd

#RequestExecutionLevel admin

section "Uninstall"
    SetShellVarContext all
	setAutoClose true
	Delete "$SMPROGRAMS\IGV_@VERSION@\IGV.lnk"
	Delete "$SMPROGRAMS\IGV_@VERSION@\uninstaller.lnk"
	RMDir /r "$SMPROGRAMS\IGV_@VERSION@"
	Delete "$Desktop\IGV_@VERSION@.lnk"
	
	# NSIS bset-practice recommends not using RMDir /r $INSTDIR... 
	RMDir /r /REBOOTOK $INSTDIR\*.*
	RMDir /REBOOTOK $INSTDIR

	SetRegView 64
	DeleteRegKey HKLM "${UNINST_KEY}"
sectionEnd