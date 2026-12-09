"""Streamlit web interface for CodonOpt."""

from __future__ import annotations

import json
from importlib.resources import files

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from codonopt import __version__, optimize
from codonopt.codon_tables import load_table
from codonopt.constraints import DEFAULT_ENZYMES
from codonopt.optimizer import OptimizationConfig
from codonopt.report import result_to_dict
from codonopt.seqio import parse_fasta

st.set_page_config(page_title="CodonOpt", page_icon=None, layout="wide")

plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

HOST_LABELS = {
    "e_coli": "Escherichia coli（大肠杆菌）",
    "s_cerevisiae": "Saccharomyces cerevisiae（酿酒酵母）",
    "h_sapiens": "Homo sapiens（人）",
}

CSS = """
<style>
.block-container {padding-top: 1.2rem; padding-bottom: 2rem; max-width: 1250px;}
.hero {background: linear-gradient(120deg, #0b2545 0%, #134074 55%, #1d6fa5 100%);
       color: #ffffff; padding: 26px 32px; border-radius: 16px; margin-bottom: 18px;}
.hero h1 {font-size: 2.1rem; margin: 0 0 6px 0; letter-spacing: 1px;}
.hero p {margin: 0; color: #d7e7f5; font-size: 1.0rem;}
.card {background: #ffffff; border: 1px solid #e3e9f2; border-radius: 12px;
       padding: 16px 18px; margin-bottom: 12px;}
.small {color: #5b6b7f; font-size: 0.86rem;}
div[data-testid="stMetric"] {background: #ffffff; border: 1px solid #e3e9f2;
       border-radius: 12px; padding: 12px 14px;}
div[data-testid="stMetricLabel"] {color: #5b6b7f;}
.stButton>button {border-radius: 9px;}
</style>
"""
st.markdown(CSS, unsafe_allow_html=True)


@st.cache_data(show_spinner=False)
def example_text(name: str) -> str:
    return files("codonopt").joinpath(f"data/examples/{name}.fasta").read_text(encoding="utf-8")


def gc_figure(result) -> plt.Figure:
    m = result.metrics
    positions = [w["start"] for w in m.gc_windows]
    values = [w["gc"] * 100 for w in m.gc_windows]
    low = result.config.gc_low * 100
    high = result.config.gc_high * 100
    fig, ax = plt.subplots(figsize=(9.2, 3.4), dpi=160)
    ax.axhspan(low, high, color="#d8f0e2", alpha=0.75, label=f"目标区间 {low:.0f}–{high:.0f}%")
    ax.plot(positions, values, color="#1d6fa5", linewidth=1.8, label="GC 窗口含量")
    ax.axhline(m.gc * 100, color="#e07a1f", linewidth=1.2, linestyle="--",
               label=f"全局 GC {m.gc * 100:.1f}%")
    ax.set_xlabel("CDS 位置 (nt)")
    ax.set_ylabel("GC (%)")
    ax.set_ylim(0, 100)
    ax.grid(True, linewidth=0.4, alpha=0.35)
    ax.legend(loc="lower right", fontsize=8, frameon=False, ncol=3)
    fig.tight_layout()
    return fig


def render_record(result, baseline=None) -> None:
    m = result.metrics
    st.subheader(f"序列：{result.name}（{len(result.protein)} aa / {len(result.cds)} nt）")
    cols = st.columns(6)
    cols[0].metric("CAI", f"{m.cai:.4f}")
    cols[1].metric("GC 含量", f"{m.gc * 100:.2f}%",
                   delta=(f"{(m.gc - baseline.metrics.gc) * 100:+.2f} pp" if baseline else None))
    cols[2].metric("禁用位点", f"{m.site_total}",
                   delta=(m.site_total - baseline.metrics.site_total if baseline else None),
                   delta_color="inverse")
    cols[3].metric("最长同聚物", f"{m.longest_homopolymer}",
                   delta=(m.longest_homopolymer - baseline.metrics.longest_homopolymer if baseline else None),
                   delta_color="inverse")
    cols[4].metric("GC 窗口越界", f"{m.gc_window_violations}")
    cols[5].metric("运行时间", f"{result.runtime_s:.2f} s")

    status = "通过" if result.constraints_satisfied else "未完全满足"
    st.markdown(
        f"<div class='card'><b>约束状态：{status}</b>　"
        f"表内禁用酶 {len(DEFAULT_ENZYMES)} 种；GC 窗口 {result.config.window_nt} nt / 步长 "
        f"{result.config.step_nt} nt；最长同聚物上限 {result.config.max_homopolymer}；"
        f"随机种子 {result.seed}。</div>",
        unsafe_allow_html=True,
    )

    tab1, tab2, tab3, tab4 = st.tabs(["指标与图表", "优化序列", "报告下载", "限制酶明细"])
    with tab1:
        left, right = st.columns([3, 2])
        with left:
            fig = gc_figure(result)
            st.pyplot(fig, use_container_width=True)
            plt.close(fig)
        with right:
            if baseline is not None:
                st.markdown("**与朴素频率法对比**")
                cmp_df = pd.DataFrame({
                    "指标": ["CAI", "GC (%)", "禁用位点", "最长同聚物", "窗口越界"],
                    "朴素频率法": [
                        f"{baseline.metrics.cai:.4f}", f"{baseline.metrics.gc * 100:.2f}",
                        baseline.metrics.site_total, baseline.metrics.longest_homopolymer,
                        baseline.metrics.gc_window_violations,
                    ],
                    "CodonOpt": [
                        f"{m.cai:.4f}", f"{m.gc * 100:.2f}", m.site_total,
                        m.longest_homopolymer, m.gc_window_violations,
                    ],
                })
                st.dataframe(cmp_df, hide_index=True, use_container_width=True)
            st.markdown("**GC 窗口统计**")
            st.write(f"最低 {m.gc_window_min * 100:.2f}%　最高 {m.gc_window_max * 100:.2f}%　"
                     f"共 {len(m.gc_windows)} 个窗口")
            st.markdown("**初始与最终目标值**")
            st.write(f"初始目标值 {result.initial_score:.4f} → 最终 {result.final_score:.4f}")
    with tab2:
        st.text_area("优化后 CDS", result.cds, height=220, key=f"cds_{result.name}_{result.seed}")
        st.caption("翻译校验：优化 CDS 翻译回蛋白与输入完全一致。")
        fasta = f">{result.name}|host={result.host}|CAI={m.cai:.4f}|GC={m.gc:.4f}\n" + \
                "\n".join(result.cds[i:i + 60] for i in range(0, len(result.cds), 60)) + "\n"
        st.download_button("下载 CDS FASTA", fasta, file_name=f"{result.name}_{result.host}.fasta",
                           mime="text/plain", key=f"fa_{result.name}_{result.seed}")
    with tab3:
        payload = json.dumps(result_to_dict(result), indent=2, ensure_ascii=False)
        st.download_button("下载 JSON 报告", payload,
                           file_name=f"{result.name}_{result.host}_report.json",
                           mime="application/json", key=f"json_{result.name}_{result.seed}")
        st.code(payload[:2200] + ("\n... (完整内容见下载文件)" if len(payload) > 2200 else ""),
                language="json")
    with tab4:
        if m.site_hits:
            st.dataframe(pd.DataFrame(m.site_hits), hide_index=True, use_container_width=True)
        else:
            st.success("未检测到任何禁用限制酶位点。")


st.markdown(
    "<div class='hero'><h1>CodonOpt</h1>"
    "<p>面向合成生物学的多目标密码子优化工具　·　CAI / GC / 限制酶位点 / 同聚物联合优化　·　"
    "本地离线运行</p></div>",
    unsafe_allow_html=True,
)

if "protein_input" not in st.session_state:
    st.session_state.protein_input = example_text("gfp")

with st.sidebar:
    st.markdown("### 参数设置")
    host = st.selectbox("宿主", list(HOST_LABELS), format_func=lambda k: HOST_LABELS[k])
    method = st.radio("优化模式", ["full", "naive"],
                      format_func=lambda x: "完整多目标优化" if x == "full" else "朴素频率法（对照）")
    gc_low, gc_high = st.slider("GC 目标区间 (%)", 20, 80, (40, 60), step=1)
    enzyme_names = st.multiselect("禁用的限制酶", list(DEFAULT_ENZYMES), default=list(DEFAULT_ENZYMES))
    max_hp = st.number_input("同聚物最大长度", min_value=2, max_value=12, value=5)
    seed = st.number_input("随机种子", min_value=0, max_value=10**6, value=42)
    iterations = st.slider("迭代预算", 500, 30000, 8000, step=500)
    with st.expander("高级参数"):
        window_nt = st.number_input("GC 窗口长度 (nt)", min_value=30, max_value=300, value=90, step=30)
        step_nt = st.number_input("窗口步长 (nt)", min_value=3, max_value=90, value=30, step=3)
        profile = st.selectbox("惩罚项组合（消融）", ["full", "cai_only", "gc", "gc_re"])
    with_comparison = st.checkbox("同时运行朴素频率法对照", value=True)

col_input, col_info = st.columns([3, 2])
with col_input:
    st.markdown("#### 蛋白序列输入")
    text = st.text_area("支持 FASTA 多记录或纯文本序列", height=210,
                        label_visibility="collapsed", key="protein_input")
    b1, b2, b3, b4 = st.columns(4)
    if b1.button("载入 GFP", use_container_width=True):
        st.session_state.protein_input = example_text("gfp")
        st.rerun()
    if b2.button("载入胰岛素", use_container_width=True):
        st.session_state.protein_input = example_text("insulin")
        st.rerun()
    if b3.button("载入溶菌酶", use_container_width=True):
        st.session_state.protein_input = example_text("lysozyme")
        st.rerun()
    if b4.button("载入白蛋白", use_container_width=True):
        st.session_state.protein_input = example_text("albumin")
        st.rerun()
    run = st.button("开始密码子优化", type="primary", use_container_width=True)
with col_info:
    table = load_table(host)
    st.markdown(
        f"<div class='card'><b>宿主密码子表</b><br>"
        f"{table.species}<br>"
        f"<span class='small'>Kazusa Codon Usage Database<br>"
        f"{table.n_cds:,} CDS / {table.n_codons:,} codons<br>"
        f"下载日期：{table.fetched_at}</span></div>",
        unsafe_allow_html=True,
    )
    st.markdown(
        "<div class='card'><b>约束目标</b><br>"
        "<span class='small'>CAI 最大化、GC 落入目标区间、清除禁用限制酶位点、"
        "限制同聚物长度；种子固定可复现。</span></div>",
        unsafe_allow_html=True,
    )

if run:
    try:
        records = parse_fasta(text, source="<web input>")
    except ValueError as exc:
        st.error(f"序列解析失败：{exc}")
        st.stop()
    if not enzyme_names:
        st.warning("未选择任何限制酶，将跳过限制酶位点约束。")
    results = []
    baselines = []
    progress = st.progress(0.0, text="正在优化…")
    for idx, rec in enumerate(records):
        cfg = OptimizationConfig(
            host=host, method=method, profile=profile,
            gc_low=gc_low / 100, gc_high=gc_high / 100,
            enzymes=tuple(enzyme_names), max_homopolymer=int(max_hp),
            seed=int(seed), iterations=int(iterations),
            window_nt=int(window_nt), step_nt=int(step_nt),
        )
        results.append(optimize(rec.sequence, cfg, name=rec.name))
        if with_comparison and method == "full":
            base_cfg = OptimizationConfig(host=host, method="naive", gc_low=gc_low / 100,
                                          gc_high=gc_high / 100, enzymes=tuple(enzyme_names),
                                          max_homopolymer=int(max_hp), seed=int(seed),
                                          window_nt=int(window_nt), step_nt=int(step_nt))
            baselines.append(optimize(rec.sequence, base_cfg, name=rec.name))
        progress.progress((idx + 1) / len(records), text=f"已完成 {idx + 1}/{len(records)}")
    progress.empty()
    st.session_state.results = results
    st.session_state.baselines = baselines
    st.success(f"完成 {len(results)} 条序列的优化。")

if "results" in st.session_state and st.session_state.results:
    results = st.session_state.results
    baselines = st.session_state.get("baselines", [])
    if len(results) > 1:
        names = [r.name for r in results]
        pick = st.selectbox("选择要查看的序列", names)
        idx = names.index(pick)
        render_record(results[idx], baselines[idx] if idx < len(baselines) else None)
        st.markdown("#### 批量结果")
        st.dataframe(pd.DataFrame([r.summary_row() for r in results]), hide_index=True,
                     use_container_width=True)
        combined = "".join(
            f">{r.name}|host={r.host}|CAI={r.metrics.cai:.4f}\n" +
            "\n".join(r.cds[i:i + 60] for i in range(0, len(r.cds), 60)) + "\n"
            for r in results
        )
        st.download_button("下载全部 CDS (FASTA)", combined, file_name="codonopt_batch.fasta",
                           mime="text/plain")
    else:
        render_record(results[0], baselines[0] if baselines else None)

st.markdown(
    f"<hr><div class='small'>CodonOpt v{__version__}　·　密码子表：Kazusa Codon Usage Database"
    "（Nakamura et al., 2000）　·　仅供科研与教学使用　·　MIT License</div>",
    unsafe_allow_html=True,
)
