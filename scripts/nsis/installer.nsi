Name "IGV"

OutFile "IGV_Win_@VERSION@@JVM_INCL@-installer.exe"
InstallDir "$PROGRAMFILES64\IGV_@VERSION@"

ShowInstDetails nevershow
ShowUninstDetails nevershow
SetCompressor lzma
AutoCloseWindow true
Icon "IGV_@VERSION@\IGV_64.ico"
LicenseData license_win.txt
LicenseForceSelection radiobuttons

!define UNINST_KEY "Software\Microsoft\Windows\CurrentVersion\Uninstall\IGV_@VERSION@"

Page license
Page directory
Page instfiles
UninstPage instfiles

section
     SetShellVarContext all
     setOutPath "$INSTDIR"
     File /a /r IGV_@VERSION@\*.*
     createShortCut "$DESKTOP\IGV_@VERSION@.lnk" "$INSTDIR\igv-launcher.bat" "" "$INSTDIR\IGV_64.ico"
     createDirectory "$SMPROGRAMS\IGV_@VERSION@"
     createShortCut "$SMPROGRAMS\IGV_@VERSION@\IGV.lnk" "$INSTDIR\igv-launcher.bat" "" "$INSTDIR\IGV_64.ico"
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