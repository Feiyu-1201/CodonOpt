"""Capture real screenshots of the running Streamlit application."""
from __future__ import annotations

import time
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "screenshots"
URL = "http://127.0.0.1:8501"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    with sync_playwright() as p:
        browser = p.chromium.launch(
            headless=True,
            executable_path="/usr/bin/chromium", args=["--no-sandbox", "--disable-dev-shm-usage", "--font-render-hinting=none"]
        )
        page = browser.new_page(viewport={"width": 1500, "height": 1000}, device_scale_factor=2)
        page.goto(URL, wait_until="networkidle", timeout=90000)
        page.wait_for_selector("text=密码子优化", timeout=90000)
        time.sleep(2)
        page.screenshot(path=str(OUT / "web_home.png"), full_page=True)
        print("saved web_home.png")

        page.get_by_role("button", name="开始密码子优化").click()
        page.wait_for_selector("text=完成 1 条序列的优化", timeout=120000)
        page.wait_for_selector("text=CAI", timeout=120000)
        time.sleep(3)
        page.screenshot(path=str(OUT / "web_result.png"), full_page=True)
        print("saved web_result.png")

        page.get_by_text("与朴素频率法对比").scroll_into_view_if_needed()
        time.sleep(1)
        page.screenshot(path=str(OUT / "web_chart.png"))
        print("saved web_chart.png")

        # Switch to the sequence tab of the first result.
        tabs = page.get_by_role("tab", name="优化序列")
        tabs.first.click()
        time.sleep(2)
        page.get_by_text("优化后 CDS").scroll_into_view_if_needed()
        time.sleep(1)
        page.screenshot(path=str(OUT / "web_sequence.png"))
        print("saved web_sequence.png")
        browser.close()


if __name__ == "__main__":
    main()
