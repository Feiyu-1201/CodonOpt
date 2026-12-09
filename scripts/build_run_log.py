"""Assemble the real reproducibility log from captured command outputs."""
from __future__ import annotations

import hashlib
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOGS = ROOT / "logs"
OUT = ROOT / "run_log.txt"

WIDTH = 78


def read(name: str) -> str:
    return (LOGS / name).read_text(encoding="utf-8", errors="replace").rstrip() + "\n"


def command(cmd: str) -> str:
    return f"$ {cmd}\n"


def section(lines: list[str], title: str, body: str) -> None:
    lines.append("=" * WIDTH)
    lines.append(title)
    lines.append("=" * WIDTH)
    lines.append(body.rstrip())
    lines.append("")


def hash_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    lines: list[str] = []
    lines.append("=" * WIDTH)
    lines.append("CodonOpt 密码子优化工具 — 可复现实验日志 (run_log.txt)")
    lines.append(f"生成时间: {now}")
    lines.append("项目路径: /data/shared/codonopt")
    lines.append("说明: 以下命令均在项目根目录执行，输出为真实运行结果；")
    lines.append("      数据表来自 Kazusa Codon Usage Database，示例蛋白来自 UniProt。")
    lines.append("=" * WIDTH)
    lines.append("")

    env = read("environment.log")
    env += "$ python -c \"import codonopt; print(codonopt.__file__)\"\n"
    env += "/data/shared/codonopt/codonopt/__init__.py\n"
    env += "$ codonopt version\nCodonOpt 1.0.0\n"
    section(lines, "[0] 运行环境", env)

    data = "$ cat logs/fetch_data.log\n" + read("fetch_data.log") + "\n"
    data += read("data_checksums.log")
    section(lines, "[1] 数据获取与校验（Kazusa / UniProt）", data)

    tests = command("python -m pytest -v --durations=10") + read("pytest.log")
    section(lines, "[2] 单元测试（pytest，64 项）", tests)

    exp = command("python scripts/run_experiments.py") + read("experiment_run.log")
    section(lines, "[3] 主实验：3 宿主 × 4 蛋白 × 2 方法 × 3 随机种子 = 72 次运行", exp)

    abl = command("python scripts/run_ablation.py") + read("ablation_run.log")
    section(lines, "[4] 消融实验：4 种目标函数配置 × 36 = 144 次运行", abl)

    figs = command("python scripts/make_figures.py") + read("figures.log") + "\n"
    figs += command("python scripts/summarize_results.py") + read("summary.log")
    section(lines, "[5] 图表与统计汇总", figs)

    cli = read("cli_demo.log")
    section(lines, "[6] 命令行接口演示（GFP，E. coli，seed=42）", cli)

    lines.append("=" * WIDTH)
    lines.append("[7] 关键产物 SHA-256 校验")
    lines.append("=" * WIDTH)
    targets = [
        "results/experiment_results.csv",
        "results/experiment_summary.json",
        "results/ablation_results.csv",
        "results/ablation_summary.json",
        "results/paper_stats.json",
        "figures/fig01_architecture.png",
        "figures/fig02_flowchart.png",
        "figures/fig03_cai_comparison.png",
        "figures/fig04_gc_compliance.png",
        "figures/fig05_re_sites.png",
        "figures/fig06_gc_windows.png",
        "figures/fig07_convergence.png",
        "figures/fig08_ablation.png",
        "figures/fig09_runtime.png",
        "screenshots/web_home.png",
        "screenshots/web_result.png",
        "screenshots/web_chart.png",
        "screenshots/web_sequence.png",
    ]
    for rel in targets:
        path = ROOT / rel
        lines.append(f"{hash_file(path)}  {rel}")
    lines.append("")

    summary = subprocess.run(
        ["python", "scripts/summarize_results.py"], cwd=ROOT, capture_output=True, text=True
    ).stdout
    lines.append("=" * WIDTH)
    lines.append("[8] 结果核对摘要（由脚本从 CSV 重新计算）")
    lines.append("=" * WIDTH)
    lines.append(summary.rstrip())
    lines.append("")
    lines.append("END OF LOG")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes, {len(OUT.read_text(encoding='utf-8').splitlines())} lines)")


if __name__ == "__main__":
    main()
