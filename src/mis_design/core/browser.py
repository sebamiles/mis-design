"""Cross-platform browser launcher.

Handles opening HTML files in a real GUI browser across:
- WSL2 -> Windows browsers (Chrome, Edge, Firefox)
- Linux -> xdg-open or direct browser binary
- macOS -> open command
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Optional


# Default browser paths on Windows (accessible from WSL via /mnt/c/)
WINDOWS_BROWSER_PATHS = {
    "chrome": '/mnt/c/Program Files/Google/Chrome/Application/chrome.exe',
    "edge": '/mnt/c/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',
    "firefox": '/mnt/c/Program Files/Mozilla Firefox/firefox.exe',
    "brave": '/mnt/c/Program Files/Google/BraveSoftware/Brave-Browser/Application/brave.exe',
}

# Linux browser names (in PATH)
LINUX_BROWSERS = [
    'firefox', 'google-chrome', 'chrome', 'chromium-browser',
    'chromium', 'microsoft-edge', 'brave-browser', 'vivaldi',
]


def is_wsl() -> bool:
    """Detect if running inside WSL."""
    try:
        with open('/proc/version', 'r') as f:
            return 'microsoft' in f.read().lower()
    except Exception:
        return False


def find_windows_browser(preferred: str = "") -> Optional[str]:
    """Find a working Windows browser from WSL."""
    # Check preferred first
    if preferred:
        browser_path = WINDOWS_BROWSER_PATHS.get(preferred, preferred)
        if os.path.exists(browser_path):
            return browser_path
        # Try as absolute path on Windows (via /mnt/c/)
        if os.path.exists(preferred):
            return preferred

    # Check all known browsers
    for name, path in WINDOWS_BROWSER_PATHS.items():
        if os.path.exists(path):
            return path

    # Try finding via wslview
    if shutil.which('wslview'):
        return 'wslview'

    return None


def _wsl_to_windows_path(linux_path: Path) -> str:
    """Convert a WSL Linux path to a Windows path using wslpath."""
    try:
        result = subprocess.run(
            ['wslpath', '-w', str(linux_path.absolute())],
            capture_output=True, text=True, timeout=5,
        )
        if result.returncode == 0 and result.stdout.strip():
            return result.stdout.strip()
    except Exception:
        pass
    # Fallback: manual conversion for /mnt/X/ paths
    posix = str(linux_path.absolute())
    if posix.startswith('/mnt/') and len(posix) > 5:
        drive = posix[5].upper()
        rest = posix[6:].replace('/', '\\')
        return f"{drive}:{rest}"
    return str(linux_path.absolute())


def prepare_html_path(html_path: Path) -> str:
    """Prepare an HTML file path for opening in a browser.

    On WSL, converts the Linux path to a Windows path so the Windows
    browser can actually find the file.

    Returns a file:// URL string ready for the browser.
    """
    if is_wsl():
        win_path = _wsl_to_windows_path(html_path)
        # Windows file:// URLs use forward slashes and triple-slash prefix
        win_url_path = win_path.replace('\\', '/')
        return f"file:///{win_url_path}"
    else:
        return f"file://{html_path.absolute()}"


def open_in_browser(
    file_path: Path,
    browser: str = "",
) -> bool:
    """Open a file in a GUI browser. Returns True if successful.

    Args:
        file_path: Path to the HTML file.
        browser: Browser name or path. Empty = auto-detect.
                 Options: 'chrome', 'edge', 'firefox', 'brave', 'wslview',
                 'xdg-open', or a full path to a browser executable.
                 Also respects the MIS_BROWSER environment variable.
    """
    # Check env var override
    if not browser:
        browser = os.environ.get("MIS_BROWSER", "")

    # Build the URL appropriate for the platform
    url = prepare_html_path(file_path)

    # === WSL2: Call Windows browser ===
    if is_wsl():
        browser_path = find_windows_browser(browser)
        if browser_path:
            try:
                if browser_path == 'wslview':
                    # wslview handles file:// URLs
                    subprocess.Popen(
                        ['wslview', url],
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                    )
                else:
                    # Direct call to Windows .exe
                    subprocess.Popen(
                        [browser_path, url],
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                    )
                return True
            except Exception:
                pass

        # Fallback: Use powershell to open in default Windows browser
        try:
            subprocess.Popen(
                ['powershell.exe', '-Command', f'Start-Process "{url}"'],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            return True
        except Exception:
            pass

        # Fallback: Use cmd.exe
        try:
            subprocess.Popen(
                ['cmd.exe', '/c', 'start', url],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            return True
        except Exception:
            pass

    # === Native Linux ===
    else:
        # Method 1: xdg-open
        if shutil.which('xdg-open'):
            try:
                subprocess.run(
                    ['xdg-open', str(file_path)],
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                    timeout=5,
                )
                return True
            except Exception:
                pass

        # Method 2: Direct browser binary
        if browser and shutil.which(browser):
            try:
                subprocess.Popen(
                    [browser, url],
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )
                return True
            except Exception:
                pass

        for b in LINUX_BROWSERS:
            if shutil.which(b):
                try:
                    subprocess.Popen(
                        [b, url],
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                    )
                    return True
                except Exception:
                    pass

    # === macOS ===
    try:
        subprocess.Popen(
            ['open', str(file_path)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        return True
    except Exception:
        pass

    return False


def get_available_browsers() -> list[str]:
    """Return list of available browser names."""
    available = []

    if is_wsl():
        for name in WINDOWS_BROWSER_PATHS:
            if find_windows_browser(name):
                available.append(name)
        if shutil.which('wslview'):
            available.append('wslview')
        # Check if powershell/cmd can open default browser
        if shutil.which('powershell.exe') or shutil.which('cmd.exe'):
            available.append('default-windows')
    else:
        # Linux
        if shutil.which('xdg-open'):
            available.append('xdg-open')
        for b in LINUX_BROWSERS:
            if shutil.which(b):
                available.append(b)

    # macOS
    if shutil.which('open'):
        available.append('open')

    return available
