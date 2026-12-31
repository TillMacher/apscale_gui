import subprocess
import sys
import os
import signal
import socket
import time
import urllib.request
import webbrowser

# Start APSCALE-GUI:
#   apscale_gui                 -> APSCALE-GUI opens in its own window (closing the window stops APSCALE-GUI)
#   apscale_gui dark            -> the same in dark mode
#   apscale_gui --browser       -> APSCALE-GUI opens in the web browser (e.g. on a server); stop it with CTRL + C
#   apscale_gui --shortcut      -> creates a shortcut on the Desktop (start APSCALE-GUI with a double-click, see apscale_shortcut.py)

def free_port():
    # A free port on this computer (several APSCALE-GUI windows can be open at the same time)
    with socket.socket() as s:
        s.bind(('localhost', 0))
        return s.getsockname()[1]

def wait_for_server(url, process, timeout=120):
    # Wait until Streamlit answers (or stopped with an error)
    start = time.time()
    while time.time() - start < timeout:
        if process.poll() is not None:
            return False
        try:
            urllib.request.urlopen(f'{url}/_stcore/health', timeout=2)
            return True
        except Exception:
            time.sleep(0.5)
    return False

def stop_server(process):
    # Stop the Streamlit server (first politely, then forced)
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()

def webview2_installed():
    # Windows: the own window needs the Microsoft Edge WebView2 Runtime.
    # It is missing e.g. in Windows Sandbox (Windows 10 and 11) and on some older Windows 10 PCs.
    # (check as recommended by Microsoft: version number of the runtime in the registry)
    import winreg
    key = r'Microsoft\EdgeUpdate\Clients\{F3017226-FE2A-4295-8BDF-00C3A9A7E4C5}'
    for root, path in [(winreg.HKEY_LOCAL_MACHINE, 'SOFTWARE\\WOW6432Node\\' + key),
                       (winreg.HKEY_LOCAL_MACHINE, 'SOFTWARE\\' + key),
                       (winreg.HKEY_CURRENT_USER, 'Software\\' + key)]:
        try:
            with winreg.OpenKey(root, path) as registry_key:
                version = winreg.QueryValueEx(registry_key, 'pv')[0]
                if version and version != '0.0.0.0':
                    return True
        except OSError:
            pass
    return False

def open_window(url):
    # The APSCALE-GUI window (runs as its own process, started by main)
    try:
        import webview
    except ImportError:
        print('pywebview is not installed (pip install pywebview).')
        sys.exit(2)
    if os.name == 'nt' and not webview2_installed():
        # without WebView2 the window cannot be opened: the program opens in the web browser instead (see main)
        print('The Microsoft Edge WebView2 Runtime is not installed (needed for the own window).')
        print('To get the own window, install it from https://developer.microsoft.com/microsoft-edge/webview2/ ("Evergreen Bootstrapper").')
        sys.exit(3)
    webview.settings['ALLOW_DOWNLOADS'] = True # e.g. "Download plot as png" in the plot toolbar

    # Program icon and name in the Dock / taskbar (instead of the Python logo)
    icon_folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons')
    icon = os.path.join(icon_folder, 'apscale_gui_icon.ico' if os.name == 'nt' else 'apscale_gui_icon.png')
    if os.name == 'nt':
        # Windows: an own taskbar entry for APSCALE-GUI (otherwise it is grouped with Python)
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID('APSCALE-GUI')
    if sys.platform == 'darwin':
        # macOS: "APSCALE-GUI" instead of "Python" in the menu bar
        try:
            from Foundation import NSBundle
            info = NSBundle.mainBundle().localizedInfoDictionary() or NSBundle.mainBundle().infoDictionary()
            info['CFBundleName'] = 'APSCALE-GUI'
        except Exception:
            pass

    webview.create_window('APSCALE-GUI', url, width=1500, height=950, min_size=(900, 600))
    webview.start(icon=icon)
    sys.exit(0)

def main():
    # The APSCALE-GUI window (started below as its own process)
    if len(sys.argv) == 3 and sys.argv[1] == '--window':
        open_window(sys.argv[2])

    # Create a shortcut on the Desktop
    if '--shortcut' in sys.argv:
        try:
            from apscale_gui.apscale_shortcut import create_shortcut
        except ImportError:
            from apscale_shortcut import create_shortcut
        for path in create_shortcut():
            print(f'Created: {path}')
        print('Start APSCALE-GUI with a double-click on the shortcut "APSCALE-GUI".')
        return

    # Started with a double-click (no terminal): messages are written to a log file instead
    log = None
    if sys.stdout is None:
        log_folder = os.path.join(os.path.expanduser('~'), '.apscale_gui')
        os.makedirs(log_folder, exist_ok=True)
        log = open(os.path.join(log_folder, 'apscale_gui_log.txt'), 'w', buffering=1) # buffering=1: each line is written at once
        sys.stdout = sys.stderr = log

    # Determine theme and mode
    arguments = [i.lower() for i in sys.argv[1:]]
    theme = 'dark' if 'dark' in arguments else 'light'
    browser_mode = '--browser' in arguments

    script_dir = os.path.dirname(os.path.abspath(__file__))
    script_path = os.path.join(script_dir, 'apscale_gui.py')
    port = free_port()
    url = f'http://localhost:{port}'
    # Started with the shortcut on Windows (pythonw.exe): run the server with python.exe (its terminal window stays hidden, see no_window).
    # Programs started by pythonw.exe have no error output. The parallel workers (joblib) need it and would crash, e.g. during the PE merging.
    python = sys.executable
    if os.name == 'nt' and os.path.basename(python).lower() == 'pythonw.exe':
        python = os.path.join(os.path.dirname(python), 'python.exe')
    command = [python, '-m', 'streamlit', 'run', script_path,
               '--theme.base', theme,
               '--server.address', 'localhost',
               '--server.port', str(port),
               '--server.headless', 'true', # headless: Streamlit does not open a browser itself
               '--client.toolbarMode', 'minimal', # no "Deploy" button in the top right corner
               '--browser.gatherUsageStats', 'false'] # Streamlit does not send usage statistics

    # Without a terminal (e.g. started from a desktop shortcut with pythonw), Windows would open an empty terminal window for the server
    no_window = subprocess.CREATE_NO_WINDOW if os.name == 'nt' and log is not None else 0

    # 1) Start the Streamlit server in the background
    print(f'Starting APSCALE-GUI in {theme} mode...')
    process = subprocess.Popen(command, creationflags=no_window, stdout=log, stderr=log)
    signal.signal(signal.SIGTERM, lambda signum, frame: sys.exit(0)) # also stop the server if this launcher is ended by the system
    try:
        if not wait_for_server(url, process):
            print('APSCALE-GUI could not be started (see the messages above).')
            stop_server(process)
            sys.exit(1)

        # 2) Open APSCALE-GUI in its own window (a separate small process, see open_window)
        #    - window closed by the user -> APSCALE-GUI is stopped
        #    - "Quit APSCALE-GUI" clicked in APSCALE-GUI -> the window is closed
        #    - the window cannot be opened (e.g. pywebview or Linux window libraries missing) -> APSCALE-GUI opens in the web browser
        if not browser_mode:
            window = subprocess.Popen([sys.executable, os.path.abspath(__file__), '--window', url], creationflags=no_window, stdout=log, stderr=log)
            print('APSCALE-GUI opens in its own window. Close the window to stop APSCALE-GUI.')
            while window.poll() is None and process.poll() is None:
                time.sleep(0.5)
            if process.poll() is not None: # APSCALE-GUI was stopped from inside
                window.terminate()
                return
            if window.returncode == 0: # the user closed the window
                return
            print('APSCALE-GUI cannot open its own window (see the message above). Opening APSCALE-GUI in the web browser instead.')

        # 3) Browser mode: APSCALE-GUI runs until CTRL + C is pressed in this terminal (or "Quit APSCALE-GUI" is clicked)
        webbrowser.open(url)
        print(f'APSCALE-GUI is running at {url}')
        print('Closing the browser tab does NOT stop APSCALE-GUI. Press CTRL + C here (or click "Quit APSCALE-GUI" in APSCALE-GUI) to stop it.')
        process.wait()

    except KeyboardInterrupt:
        print('Exiting...')
    finally:
        stop_server(process)

if __name__ == "__main__":
    main()
