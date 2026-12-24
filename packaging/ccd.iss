; Inno Setup script for Computational Cloning Designer
#define MyAppName "Computational Cloning Designer"
#define MyAppVersion "0.2.2"
#define MyAppPublisher "Tafsirul22"
#define MyAppURL "https://github.com/Tafsirul22/Computational-Cloning-Designer"
#define MyAppExeName "CloningDesigner.exe"

[Setup]
AppId={{8D4F6A2E-1B3C-4E9A-9D2B-7F8C5E1A3B4C}
AppName={#MyAppName}
AppVersion={#MyAppVersion}
AppPublisher={#MyAppPublisher}
AppPublisherURL={#MyAppURL}
DefaultDirName={autopf}\CloningDesigner
DefaultGroupName={#MyAppName}
LicenseFile=..\LICENSE
OutputDir=..\release
OutputBaseFilename=CloningDesigner-v{#MyAppVersion}-Setup
SetupIconFile=..\ccd\gui\assets\icon.ico
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
PrivilegesRequired=lowest

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Files]
Source: "..\dist\CloningDesigner\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\{#MyAppName}"; Filename: "{app}\{#MyAppExeName}"
Name: "{autodesktop}\{#MyAppName}"; Filename: "{app}\{#MyAppExeName}"; Tasks: desktopicon

[Run]
Filename: "{app}\{#MyAppExeName}"; Description: "{cm:LaunchProgram,{#StringChange(MyAppName, '&', '&&')}}"; Flags: nowait postinstall skipifsilent
