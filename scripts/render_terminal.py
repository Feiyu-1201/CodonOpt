"""Render exact slices of run_log.txt as terminal-style PNGs."""
from __future__ import annotations

import html
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
LINES = (ROOT / "run_log.txt").read_text(encoding="utf-8").splitlines()
OUT = ROOT / "screenshots"


def find(needle: str, start: int = 0) -> int:
    for idx in range(start, len(LINES)):
        if needle in LINES[idx]:
            return idx
    raise ValueError(needle)


def block(first: int, last: int, title: str) -> str:
    rows = []
    for idx in range(first, last + 1):
        rows.append(
            '<div class="line"><span class="ln">%d</span>'
            '<span class="code">%s</span></div>'
            % (idx + 1, html.escape(LINES[idx]) or "&nbsp;")
        )
    return f"""
<!doctype html><html><head><meta charset="utf-8"><style>
* {{ box-sizing: border-box; }}
body {{ margin: 0; background: #0b1220; padding: 24px; }}
#term {{ width: max-content; min-width: 1080px; border-radius: 10px; overflow: hidden;
        box-shadow: 0 18px 50px rgba(0,0,0,.55); border: 1px solid #26344d; }}
.bar {{ display: flex; align-items: center; gap: 8px; background: #16233a; padding: 10px 14px;
       font-family: "DejaVu Sans", "Noto Sans CJK SC", sans-serif; color: #a9b8d0; font-size: 13px; }}
.dot {{ width: 12px; height: 12px; border-radius: 50%; display: inline-block; }}
.red {{ background: #ff5f56; }} .yellow {{ background: #ffbd2e; }} .green {{ background: #27c93f; }}
.title {{ margin-left: 10px; letter-spacing: .3px; }}
.body {{ background: #0d1526; padding: 14px 18px 16px; }}
.line {{ display: flex; font-family: "DejaVu Sans Mono", "Noto Sans CJK SC", monospace;
        font-size: 13.5px; line-height: 1.55; color: #dbe7f3; }}
.ln {{ width: 52px; flex: none; text-align: right; padding-right: 16px; color: #5b6f8c;
      user-select: none; border-right: 1px solid #1d2b42; margin-right: 14px; }}
.code {{ white-space: pre; }}
</style></head><body>
<div id="term">
  <div class="bar"><span class="dot red"></span><span class="dot yellow"></span><span class="dot green"></span>
  <span class="title">{html.escape(title)}</span></div>
  <div class="body">{''.join(rows)}</div>
</div>
</body></html>"""


def main() -> None:
    slices = []
    t0 = find("[2] 单元测试") - 1
    t1 = find("64 passed in")
    slices.append(("terminal_tests.png", t0, t1, "run_log.txt — pytest（真实行号）"))

    b0 = find("Aggregate by method") - 2
    b1 = find("Wall time: 24.4 s")
    slices.append(("terminal_benchmark.png", b0, b1, "run_log.txt — 72 次主实验汇总（真实行号）"))

    a0 = find("Ablation summary") - 2
    a1 = find("Wall time: 93.8 s")
    slices.append(("terminal_ablation.png", a0, a1, "run_log.txt — 144 次消融实验汇总（真实行号）"))

    with sync_playwright() as p:
        browser = p.chromium.launch(
            headless=True,
            executable_path="/usr/bin/chromium",
            args=["--no-sandbox", "--font-render-hinting=none"],
        )
        page = browser.new_page(viewport={"width": 1400, "height": 1200}, device_scale_factor=2)
        for name, first, last, title in slices:
            page.set_content(block(first, last, title), wait_until="load")
            page.locator("#term").screenshot(path=str(OUT / name))
            print(f"saved {name}: lines {first + 1}-{last + 1}")
        browser.close()


if __name__ == "__main__":
    main()
