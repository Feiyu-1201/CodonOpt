#!/usr/bin/env python3
"""Generate all paper figures from the real benchmark outputs."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Noto Sans CJK SC", "Noto Sans CJK JP", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "savefig.dpi": 300,
    "figure.dpi": 120,
})

HOSTS = ["e_coli", "s_cerevisiae", "h_sapiens"]
HOST_CN = {"e_coli": "大肠杆菌", "s_cerevisiae": "酿酒酵母", "h_sapiens": "人"}
PROTEINS = ["gfp", "insulin", "lysozyme", "albumin"]
PROTEIN_CN = {"gfp": "GFP", "insulin": "胰岛素前体", "lysozyme": "溶菌酶 C", "albumin": "血清白蛋白"}
METHOD_CN = {"full": "CodonOpt", "naive": "朴素频率法"}
COLORS = {"e_coli": "#1f6f8b", "s_cerevisiae": "#d98e04", "h_sapiens": "#8c4a6b"}
METHOD_COLORS = {"full": "#1d4e89", "naive": "#d9822b"}


def load_rows(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for row in rows:
        for key in ["cai", "gc", "runtime_s", "gc_window_min", "gc_window_max"]:
            if key in row:
                row[key] = float(row[key])
        for key in ["restriction_sites_total", "longest_homopolymer", "gc_window_violations",
                    "gc_in_range", "homopolymer_ok", "constraints_satisfied"]:
            if key in row:
                row[key] = int(float(row[key]))
    return rows


def box(ax, x, y, w, h, text, fc="#ffffff", ec="#1d4e89", fs=9.5, bold=False, rounded=0.12):
    patch = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.02,rounding_size={rounded}",
                           linewidth=1.1, edgecolor=ec, facecolor=fc, zorder=2)
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", zorder=3, linespacing=1.35)


def arrow(ax, xy1, xy2, color="#40566d", lw=1.2, style="-|>", connectionstyle="arc3,rad=0"):
    ax.add_patch(FancyArrowPatch(xy1, xy2, arrowstyle=style, mutation_scale=12,
                                 linewidth=lw, color=color, zorder=1,
                                 connectionstyle=connectionstyle))


def fig_architecture():
    fig, ax = plt.subplots(figsize=(11, 6.6))
    ax.set_xlim(0, 11)
    ax.set_ylim(0, 6.6)
    ax.axis("off")
    ax.text(5.5, 6.35, "CodonOpt 系统架构", ha="center", va="center", fontsize=15, fontweight="bold")

    # interface layer
    ax.add_patch(FancyBboxPatch((0.4, 4.75), 10.2, 1.25, boxstyle="round,pad=0.02,rounding_size=0.10",
                                facecolor="#eef4fb", edgecolor="#c6d7ea", linewidth=1))
    ax.text(0.65, 5.80, "用户接口层", fontsize=10, color="#5b6b7f")
    box(ax, 0.75, 4.95, 2.6, 0.68, "CLI\ncodonopt / python -m codonopt", fc="#ffffff", bold=True)
    box(ax, 4.2, 4.95, 2.6, 0.68, "Streamlit Web\n参数面板 · 图表 · 下载", fc="#ffffff", bold=True)
    box(ax, 7.65, 4.95, 2.6, 0.68, "Python API\ncodonopt.optimize()", fc="#ffffff", bold=True)

    # application layer
    ax.add_patch(FancyBboxPatch((0.4, 2.95), 10.2, 1.45, boxstyle="round,pad=0.02,rounding_size=0.10",
                                facecolor="#f3f8f4", edgecolor="#cfe3d4", linewidth=1))
    ax.text(0.65, 4.18, "应用服务层", fontsize=10, color="#5b6b7f")
    box(ax, 0.75, 3.10, 3.0, 0.90, "优化配置\n宿主 · 目标区间 · 约束 · 种子 · 预算", fc="#ffffff")
    box(ax, 4.05, 3.10, 3.0, 0.90, "优化引擎\n模拟退火 + 增量评估 + 约束修复", fc="#ffffff", bold=True)
    box(ax, 7.35, 3.10, 2.9, 0.90, "报告生成\nJSON · CSV · 文本 · FASTA", fc="#ffffff")

    # core layer
    ax.add_patch(FancyBboxPatch((0.4, 0.55), 10.2, 2.05, boxstyle="round,pad=0.02,rounding_size=0.10",
                                facecolor="#fdf6ec", edgecolor="#ecd9b8", linewidth=1))
    ax.text(0.65, 2.38, "核心计算层", fontsize=10, color="#7a6a4f")
    box(ax, 0.75, 1.55, 2.2, 0.68, "密码子表\nKazusa 三宿主", fc="#ffffff")
    box(ax, 3.15, 1.55, 2.2, 0.68, "序列 I/O\nFASTA · 翻译校验", fc="#ffffff")
    box(ax, 5.55, 1.55, 2.2, 0.68, "指标计算\nCAI · GC · 位点 · 同聚物", fc="#ffffff")
    box(ax, 7.95, 1.55, 2.3, 0.68, "约束模型\n14 种限制酶 · 惩罚函数", fc="#ffffff")
    box(ax, 0.75, 0.72, 3.2, 0.58, "内置数据：data/codon_tables/*.csv", fc="#fffdf8", fs=8.6)
    box(ax, 4.2, 0.72, 3.2, 0.58, "示例蛋白：4 条 UniProt 序列", fc="#fffdf8", fs=8.6)
    box(ax, 7.65, 0.72, 2.6, 0.58, "测试与实验脚本", fc="#fffdf8", fs=8.6)

    for x in [2.05, 5.5, 8.95]:
        arrow(ax, (x, 4.75), (x, 4.40))
    for x in [2.25, 5.55, 8.95]:
        arrow(ax, (x, 2.95), (x, 2.55))
    fig.tight_layout()
    fig.savefig(FIG / "fig01_architecture.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_flowchart():
    fig, ax = plt.subplots(figsize=(9.5, 11))
    ax.set_xlim(0, 9.5)
    ax.set_ylim(0, 11)
    ax.axis("off")
    ax.text(4.75, 10.72, "密码子优化算法流程", ha="center", va="center", fontsize=15, fontweight="bold")
    cx, w, h = 4.3, 4.0, 0.62
    ys = [9.65, 8.55, 7.45, 6.35, 5.25, 4.05, 2.75, 1.60, 0.45]
    labels = [
        "输入蛋白序列（FASTA / 纯文本）",
        "解析、合法性校验与长度检查",
        "载入宿主密码子使用表（Kazusa）",
        "按密码子频率加权采样初始化 CDS",
        "计算 CAI、GC、限制酶位点、同聚物与目标函数 J",
        "模拟退火迭代：随机同义替换 → 增量评估 ΔJ\n按 Metropolis 准则接受，几何降温",
        "约束修复：针对残余位点 / 同聚物 / GC 越界贪心搜索",
        "翻译一致性校验：translate(CDS) == 输入蛋白",
        "输出 CDS（FASTA）与 JSON / CSV / 文本报告",
    ]
    for y, label in zip(ys, labels):
        fc = "#eef4fb" if y not in (5.25, 2.75) else "#fff2e6"
        box(ax, cx, y, w, h, label, fc=fc, fs=9.2, bold=y == 5.25)
    for i in range(len(ys) - 1):
        arrow(ax, (cx + w / 2, ys[i]), (cx + w / 2, ys[i + 1] + h), lw=1.3)
    # self-loop on the simulated-annealing box
    sa_y = ys[5] + h / 2
    arrow(ax, (cx + w - 0.05, sa_y + 0.18), (cx + w - 0.05, sa_y - 0.18),
          connectionstyle="arc3,rad=-2.2", lw=1.3)
    ax.text(cx + w + 0.55, sa_y, "重复至\n预算耗尽", fontsize=8.4,
            va="center", ha="left", color="#40566d")
    ax.text(cx + w / 2 + 0.12, ys[5] - 0.31, "预算耗尽", fontsize=8.0, color="#40566d")
    fig.tight_layout()
    fig.savefig(FIG / "fig02_flowchart.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_cai(rows):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.0), sharey=True)
    x = np.arange(len(PROTEINS))
    width = 0.24
    for ax, method in zip(axes, ["full", "naive"]):
        for i, host in enumerate(HOSTS):
            vals = []
            for protein in PROTEINS:
                subset = [r for r in rows if r["method"] == method and r["host"] == host and r["name"] == protein]
                vals.append(np.mean([r["cai"] for r in subset]))
            bars = ax.bar(x + (i - 1) * width, vals, width, color=COLORS[host],
                          label=HOST_CN[host], edgecolor="white", linewidth=0.4)
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2, v + 0.008, f"{v:.3f}",
                        ha="center", va="bottom", fontsize=6.6, rotation=90)
        ax.set_xticks(x, [PROTEIN_CN[p] for p in PROTEINS])
        ax.set_ylim(0.6, 1.06)
        ax.set_ylabel("CAI")
        ax.set_title(f"{METHOD_CN[method]}（{'full' if method == 'full' else 'naive'}）")
        ax.grid(axis="y", linewidth=0.4, alpha=0.35)
        ax.legend(frameon=False, fontsize=8, loc="lower left", ncol=3)
    fig.suptitle("三种宿主下各蛋白的 CAI（3 个随机种子均值）", fontsize=12, y=1.02)
    fig.tight_layout()
    fig.savefig(FIG / "fig03_cai_comparison.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_gc(rows):
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    ax.axhspan(40, 60, color="#d8f0e2", alpha=0.75, zorder=0, label="目标区间 40–60%")
    rng = np.random.default_rng(7)
    for i, method in enumerate(["full", "naive"]):
        subset = [r for r in rows if r["method"] == method]
        xs = i + rng.uniform(-0.16, 0.16, len(subset))
        ax.scatter(xs, [r["gc"] * 100 for r in subset], s=26,
                   c=[COLORS[r["host"]] for r in subset], alpha=0.8, edgecolor="white", linewidth=0.4, zorder=3)
        means = [np.mean([r["gc"] * 100 for r in subset if r["host"] == h]) for h in HOSTS]
        ax.scatter([i - 0.02] * 3, means, marker="_", s=500, color="#1a1a1a", linewidth=2.2, zorder=4)
    ax.set_xticks([0, 1], [METHOD_CN["full"], METHOD_CN["naive"]])
    ax.set_ylabel("全局 GC 含量 (%)")
    ax.set_ylim(20, 75)
    ax.grid(axis="y", linewidth=0.4, alpha=0.35)
    handles = [plt.Line2D([], [], marker="o", linestyle="", color=COLORS[h], label=HOST_CN[h]) for h in HOSTS]
    handles.append(plt.Rectangle((0, 0), 1, 1, color="#d8f0e2", label="目标区间"))
    ax.legend(handles=handles, frameon=False, fontsize=8, loc="lower left", ncol=4)
    ax.set_title("全部 72 次运行的 GC 含量分布（横线为宿主均值）")
    fig.tight_layout()
    fig.savefig(FIG / "fig04_gc_compliance.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_re_sites(rows):
    fig, ax = plt.subplots(figsize=(8.2, 4.2))
    x = np.arange(len(PROTEINS))
    width = 0.34
    for i, method in enumerate(["full", "naive"]):
        vals, errs = [], []
        for protein in PROTEINS:
            subset = [r for r in rows if r["method"] == method and r["name"] == protein]
            counts = [r["restriction_sites_total"] for r in subset]
            vals.append(np.mean(counts))
            errs.append(np.std(counts))
        bars = ax.bar(x + (i - 0.5) * width, vals, width, yerr=errs, capsize=3,
                      color=METHOD_COLORS[method], label=METHOD_CN[method], edgecolor="white")
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.08, f"{v:.2f}", ha="center",
                    va="bottom", fontsize=8)
    ax.set_xticks(x, [PROTEIN_CN[p] for p in PROTEINS])
    ax.set_ylabel("禁用限制酶位点数（均值 ± 标准差）")
    ax.set_title("优化后序列中的禁用限制酶位点（3 宿主 × 3 种子）")
    ax.legend(frameon=False)
    ax.grid(axis="y", linewidth=0.4, alpha=0.35)
    fig.tight_layout()
    fig.savefig(FIG / "fig05_re_sites.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_gc_windows():
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
    for ax, host in zip(axes, HOSTS):
        ax.axhspan(40, 60, color="#d8f0e2", alpha=0.7, zorder=0)
        for method, ls in [("full", "-"), ("naive", "--")]:
            path = RESULTS / "reports" / f"albumin_{host}_{method}_s1.json"
            if not path.exists():
                continue
            data = json.loads(path.read_text(encoding="utf-8"))
            windows = data["metrics"]["gc_windows"]
            ax.plot([w["start"] for w in windows], [w["gc"] * 100 for w in windows],
                    ls, color=METHOD_COLORS[method], linewidth=1.2, label=METHOD_CN[method])
        ax.set_title(HOST_CN[host])
        ax.set_xlabel("CDS 位置 (nt)")
        ax.set_ylim(20, 85)
        ax.grid(linewidth=0.35, alpha=0.35)
    axes[0].set_ylabel("90 nt 窗口 GC (%)")
    axes[0].legend(frameon=False, fontsize=8, loc="lower right")
    fig.suptitle("人血清白蛋白成熟肽的 GC 窗口曲线（seed = 1）", fontsize=12, y=1.02)
    fig.tight_layout()
    fig.savefig(FIG / "fig06_gc_windows.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_convergence():
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9))
    for host in HOSTS:
        path = RESULTS / "convergence" / f"albumin_{host}_full_s1.json"
        if not path.exists():
            continue
        data = json.loads(path.read_text(encoding="utf-8"))
        hist = data["history"]
        it = [h["iteration"] for h in hist]
        cai = [h["current_cai"] for h in hist]
        sites = [h["current_sites"] for h in hist]
        best_cai, best_sites = [], []
        for c, s in zip(cai, sites):
            best_cai.append(max(best_cai[-1], c) if best_cai else c)
            best_sites.append(min(best_sites[-1], s) if best_sites else s)
        axes[0].plot(it, cai, color=COLORS[host], linewidth=0.9, alpha=0.3)
        axes[0].plot(it, best_cai, color=COLORS[host], linewidth=1.5, label=HOST_CN[host])
        axes[1].plot(it, sites, color=COLORS[host], linewidth=0.9, alpha=0.3)
        axes[1].plot(it, best_sites, color=COLORS[host], linewidth=1.5, label=HOST_CN[host])
    axes[0].set_xlabel("迭代次数")
    axes[0].set_ylabel("CAI")
    axes[0].set_title("(a) CAI 收敛过程（粗线为历史最优）")
    axes[1].set_xlabel("迭代次数")
    axes[1].set_ylabel("禁用位点数")
    axes[1].set_title("(b) 位点消除过程（粗线为历史最优）")
    for ax in axes:
        ax.grid(linewidth=0.35, alpha=0.35)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("血清白蛋白优化收敛曲线（seed = 1，8000 次迭代）", fontsize=12, y=1.02)
    fig.tight_layout()
    fig.savefig(FIG / "fig07_convergence.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_ablation():
    path = RESULTS / "ablation_summary.json"
    data = json.loads(path.read_text(encoding="utf-8"))["by_profile"]
    profiles = ["cai_only", "gc", "gc_re", "full"]
    labels = ["仅 CAI", "+ GC 约束", "+ 限制酶", "完整方法"]
    colors = ["#b8c4d4", "#7fa8c9", "#3f7fae", "#1d4e89"]
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.6))
    for ax, key, ylabel in zip(
        axes,
        ["cai_mean", "restriction_sites_mean", "constraints_satisfied_rate"],
        ["平均 CAI", "平均禁用位点数", "全部约束满足率"],
    ):
        vals = [data[p][key] for p in profiles]
        bars = ax.bar(range(4), vals, color=colors, edgecolor="white")
        for b, v in zip(bars, vals):
            text = f"{v * 100:.0f}%" if key.endswith("rate") else f"{v:.3f}"
            ax.text(b.get_x() + b.get_width() / 2, v + (0.02 if max(vals) <= 1 else 0.02),
                    text, ha="center", va="bottom", fontsize=8)
        ax.set_xticks(range(4), labels, rotation=15)
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", linewidth=0.35, alpha=0.35)
    fig.suptitle("消融实验：逐项加入约束后的指标变化（36 次运行/组）", fontsize=12, y=1.03)
    fig.tight_layout()
    fig.savefig(FIG / "fig08_ablation.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_runtime(rows):
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    lengths = {"gfp": 238, "insulin": 110, "lysozyme": 148, "albumin": 585}
    for host in HOSTS:
        subset = [r for r in rows if r["method"] == "full" and r["host"] == host]
        xs = [lengths[r["name"]] for r in subset]
        ax.scatter(xs, [r["runtime_s"] for r in subset], s=26, color=COLORS[host],
                   alpha=0.75, edgecolor="white", linewidth=0.4, label=HOST_CN[host])
    ax.set_xlabel("蛋白长度 (aa)")
    ax.set_ylabel("运行时间 (s)")
    ax.set_title("完整优化模式的运行时间（36 次运行）")
    ax.grid(linewidth=0.35, alpha=0.35)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "fig09_runtime.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    rows = load_rows(RESULTS / "experiment_results.csv")
    fig_architecture()
    fig_flowchart()
    fig_cai(rows)
    fig_gc(rows)
    fig_re_sites(rows)
    fig_gc_windows()
    fig_convergence()
    fig_ablation()
    fig_runtime(rows)
    for path in sorted(FIG.glob("*.png")):
        print(f"wrote {path.relative_to(ROOT)} ({path.stat().st_size / 1024:.0f} KiB)")


if __name__ == "__main__":
    main()
