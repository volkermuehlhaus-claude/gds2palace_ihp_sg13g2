"""Render an SVG file to a PNG with transparent background, using Chrome, Chromium or Edge without a window."""
import os
import pathlib
import shutil
import subprocess
import tempfile

BROWSERS = ["google-chrome", "chromium", "chromium-browser", "chrome", "msedge",
            r"C:\Program Files\Google\Chrome\Application\chrome.exe",
            r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"]


def svg_to_png(svg, png, width, height, scale=2):
    browser = next((b for b in map(shutil.which, BROWSERS) if b), None)
    if browser is None:
        raise SystemExit("No Chrome, Chromium or Edge found: the SVG is written, the PNG is not.")
    if os.path.exists(png):
        os.remove(png)      # so that a failed run does not leave the old picture
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as profile:
        subprocess.run([browser, "--headless=new", "--disable-gpu", "--hide-scrollbars", f"--user-data-dir={profile}",
                        f"--force-device-scale-factor={scale}", f"--window-size={width},{height}",
                        "--default-background-color=00000000", f"--screenshot={os.path.abspath(png)}",
                        pathlib.Path(svg).resolve().as_uri()], check=True, capture_output=True)
    if not os.path.exists(png):
        raise SystemExit(f"The browser wrote no PNG for {svg}")
    print("written:", png)
