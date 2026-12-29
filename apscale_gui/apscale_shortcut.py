import os
import sys
import subprocess
import stat

# Creates a shortcut that starts APSCALE-GUI with a double-click (no terminal needed):
#   Windows: "Start APSCALE-GUI.bat" + shortcuts with the APSCALE-GUI icon on the Desktop and in the Start menu
#   macOS:   "APSCALE-GUI.app" on the Desktop and in the Applications folder of the user
#   Linux:   "APSCALE-GUI.desktop" on the Desktop and in the app menu
# The shortcut starts APSCALE-GUI in the same Python (conda) environment in which this command was run.
# Usage: apscale_gui --shortcut

icon_folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons')

def conda_paths():
    # Conda: the environment (e.g. .../envs/APSCALE-GUI) and the conda installation (e.g. .../miniconda3); None if APSCALE-GUI is not installed with conda
    env = sys.prefix
    if not os.path.isdir(os.path.join(env, 'conda-meta')):
        return None, None
    root = os.path.dirname(os.path.dirname(env)) if os.path.basename(os.path.dirname(env)) == 'envs' else env
    return env, root

def desktop_folder():
    # The Desktop folder (macOS and Linux)
    return os.path.join(os.path.expanduser('~'), 'Desktop')

def create_windows_shortcut():
    env, root = conda_paths()
    folder = os.path.join(os.path.expanduser('~'), '.apscale_gui')
    os.makedirs(folder, exist_ok=True)

    # 1) Start script: activate the conda environment, then start APSCALE-GUI without a terminal window (pythonw)
    bat_file = os.path.join(folder, 'Start APSCALE-GUI.bat')
    with open(bat_file, 'w') as f:
        f.write('@echo off\n')
        f.write('REM Starts APSCALE-GUI (created with: apscale_gui --shortcut)\n')
        if env:
            # activate the conda environment (programs such as vsearch or blastn are then found)
            # (activate.bat is in "condabin" or "Scripts", depending on the conda installation, e.g. Miniforge or Miniconda)
            activate = [i for i in [os.path.join(root, 'condabin', 'activate.bat'), os.path.join(root, 'Scripts', 'activate.bat')] if os.path.isfile(i)]
            if activate:
                f.write(f'call "{activate[0]}" "{env}"\n')
            else:
                # no activation script found: put the folders of the environment on the PATH directly
                folders = [env] + [os.path.join(env, i) for i in [r'Library\mingw-w64\bin', r'Library\usr\bin', r'Library\bin', 'Scripts', 'bin']]
                f.write(f'set "PATH={";".join(folders)};%PATH%"\n')
        # start with the full path of pythonw.exe of this environment (does not depend on the PATH)
        pythonw = os.path.join(os.path.dirname(sys.executable), 'pythonw.exe')
        if not os.path.isfile(pythonw):
            pythonw = sys.executable # no pythonw.exe: python.exe also works (with a terminal window)
        f.write(f'start "" "{pythonw}" -m apscale_gui\n')

    # 2) Shortcuts with the APSCALE-GUI icon on the Desktop and in the Start menu (the short terminal window of the .bat stays minimized)
    #    (PowerShell finds the folders, also when the Desktop was moved, e.g. to OneDrive)
    created = []
    for folder_name in ['Desktop', 'Programs']:
        command = (f"$folder = [Environment]::GetFolderPath('{folder_name}'); "
                   "$s = (New-Object -ComObject WScript.Shell).CreateShortcut((Join-Path $folder 'APSCALE-GUI.lnk')); "
                   f"$s.TargetPath = '{bat_file}'; "
                   f"$s.IconLocation = '{os.path.join(icon_folder, 'apscale_gui_icon.ico')}'; "
                   f"$s.WorkingDirectory = '{os.path.expanduser('~')}'; "
                   "$s.WindowStyle = 7; $s.Description = 'APSCALE-GUI'; $s.Save(); Join-Path $folder 'APSCALE-GUI.lnk'")
        result = subprocess.run(['powershell', '-NoProfile', '-Command', command], capture_output=True, text=True)
        if result.returncode == 0:
            created.append(result.stdout.strip())
        else:
            print(result.stderr)
    return [bat_file] + created

def create_mac_app():
    env, root = conda_paths()
    created = []
    for folder in [os.path.join(os.path.expanduser('~'), 'Applications'), desktop_folder()]:
        app = os.path.join(folder, 'APSCALE-GUI.app')
        os.makedirs(os.path.join(app, 'Contents', 'MacOS'), exist_ok=True)
        os.makedirs(os.path.join(app, 'Contents', 'Resources'), exist_ok=True)

        # 1) Start script: activate the conda environment and start APSCALE-GUI
        script = os.path.join(app, 'Contents', 'MacOS', 'APSCALE-GUI')
        with open(script, 'w') as f:
            f.write('#!/bin/bash\n')
            f.write('# Starts APSCALE-GUI (created with: apscale_gui --shortcut)\n')
            if env:
                f.write(f'source "{os.path.join(root, "etc", "profile.d", "conda.sh")}"\n')
                f.write(f'conda activate "{env}"\n')
                f.write('exec python -m apscale_gui\n')
            else:
                f.write(f'exec "{sys.executable}" -m apscale_gui\n')
        os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

        # 2) Icon and app information (name, icon)
        with open(os.path.join(icon_folder, 'apscale_gui_icon.icns'), 'rb') as source, open(os.path.join(app, 'Contents', 'Resources', 'apscale_gui_icon.icns'), 'wb') as target:
            target.write(source.read())
        with open(os.path.join(app, 'Contents', 'Info.plist'), 'w') as f:
            f.write('''<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleName</key><string>APSCALE-GUI</string>
    <key>CFBundleDisplayName</key><string>APSCALE-GUI</string>
    <key>CFBundleIdentifier</key><string>de.uni-trier.apscale-gui</string>
    <key>CFBundleExecutable</key><string>APSCALE-GUI</string>
    <key>CFBundleIconFile</key><string>apscale_gui_icon.icns</string>
    <key>CFBundlePackageType</key><string>APPL</string>
    <key>CFBundleVersion</key><string>2</string>
</dict>
</plist>
''')
        created.append(app)
    return created

def create_linux_shortcut():
    env, root = conda_paths()

    # 1) Start script: activate the conda environment and start APSCALE-GUI
    folder = os.path.join(os.path.expanduser('~'), '.apscale_gui')
    os.makedirs(folder, exist_ok=True)
    script = os.path.join(folder, 'start_apscale_gui.sh')
    with open(script, 'w') as f:
        f.write('#!/bin/bash\n')
        f.write('# Starts APSCALE-GUI (created with: apscale_gui --shortcut)\n')
        if env:
            f.write(f'source "{os.path.join(root, "etc", "profile.d", "conda.sh")}"\n')
            f.write(f'conda activate "{env}"\n')
            f.write('exec python -m apscale_gui\n')
        else:
            f.write(f'exec "{sys.executable}" -m apscale_gui\n')
    os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    # 2) Entries in the app menu and on the Desktop
    text = ('[Desktop Entry]\nType=Application\nName=APSCALE-GUI\nComment=Process DNA metabarcoding raw data with APSCALE\n'
            f'Exec="{script}"\nIcon={os.path.join(icon_folder, "apscale_gui_icon.png")}\nTerminal=false\nCategories=Science;\n')
    created = []
    for folder in [os.path.join(os.path.expanduser('~'), '.local', 'share', 'applications'), desktop_folder()]:
        if not os.path.isdir(folder) and 'Desktop' in folder:
            continue # no Desktop folder (e.g. on a server)
        os.makedirs(folder, exist_ok=True)
        path = os.path.join(folder, 'APSCALE-GUI.desktop')
        with open(path, 'w') as f:
            f.write(text)
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
        created.append(path)
    return [script] + created

def create_shortcut():
    # Creates the shortcut for the current operating system and returns the created files
    if os.name == 'nt':
        return create_windows_shortcut()
    if sys.platform == 'darwin':
        return create_mac_app()
    return create_linux_shortcut()
