"""Cover, abstracts and table of contents."""
from __future__ import annotations

from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_TAB_ALIGNMENT, WD_TAB_LEADER
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm

from scripts.thesis_lib import (
    BODY_FONT,
    HEAD_FONT,
    SIZE,
    ThesisBuilder,
    para_format,
    set_run_font,
)

TITLE_CN = "基于多目标优化的密码子优化工具 CodonOpt 的设计与实现"
TITLE_EN = "Design and Implementation of CodonOpt: A Multi-objective Codon Optimization Tool"

STUDENT = {
    "姓　　名": "邱宇翔",
    "学　　号": "102400326",
    "学　　院": "计算机与大数据学院",
    "专　　业": "软件工程",
    "指导教师": "胡　桓",
}


def build_cover(doc) -> None:
    section = doc.sections[0]
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.top_margin = Cm(2.5)
    section.bottom_margin = Cm(2.0)
    section.left_margin = Cm(2.5)
    section.right_margin = Cm(2.0)

    for _ in range(3):
        p = doc.add_paragraph()
        para_format(p, line=20, align=WD_ALIGN_PARAGRAPH.CENTER)
        set_run_font(p.add_run(""), BODY_FONT, 12)

    p = doc.add_paragraph()
    para_format(p, line=36, align=WD_ALIGN_PARAGRAPH.CENTER)
    set_run_font(p.add_run("福州大学本科生毕业设计（论文）"), HEAD_FONT, 22)

    for _ in range(3):
        p = doc.add_paragraph()
        para_format(p, line=20, align=WD_ALIGN_PARAGRAPH.CENTER)

    p = doc.add_paragraph()
    para_format(p, line=30, align=WD_ALIGN_PARAGRAPH.CENTER)
    set_run_font(p.add_run(TITLE_CN), HEAD_FONT, 16)

    p = doc.add_paragraph()
    para_format(p, line=26, align=WD_ALIGN_PARAGRAPH.CENTER)
    set_run_font(p.add_run(TITLE_EN), "Times New Roman", 14)

    for _ in range(4):
        p = doc.add_paragraph()
        para_format(p, line=22, align=WD_ALIGN_PARAGRAPH.CENTER)

    table = doc.add_table(rows=0, cols=2)
    table.autofit = False
    table.alignment = 1
    for label, value in STUDENT.items():
        row = table.add_row()
        c0, c1 = row.cells
        c0.width = Cm(4.2)
        c1.width = Cm(7.0)
        p0 = c0.paragraphs[0]
        para_format(p0, line=28, align=WD_ALIGN_PARAGRAPH.RIGHT)
        set_run_font(p0.add_run(label + "："), BODY_FONT, 14)
        p1 = c1.paragraphs[0]
        para_format(p1, line=28, align=WD_ALIGN_PARAGRAPH.CENTER)
        set_run_font(p1.add_run(value), BODY_FONT, 14)
        from docx.oxml import OxmlElement
        from docx.oxml.ns import qn
        tc_pr = c1._tc.get_or_add_tcPr()
        borders = OxmlElement("w:tcBorders")
        bottom = OxmlElement("w:bottom")
        bottom.set(qn("w:val"), "single")
        bottom.set(qn("w:sz"), "6")
        bottom.set(qn("w:color"), "000000")
        borders.append(bottom)
        tc_pr.append(borders)

    for _ in range(5):
        p = doc.add_paragraph()
        para_format(p, line=20, align=WD_ALIGN_PARAGRAPH.CENTER)

    p = doc.add_paragraph()
    para_format(p, line=24, align=WD_ALIGN_PARAGRAPH.CENTER)
    set_run_font(p.add_run("2026 年 12 月"), BODY_FONT, 14)


def build_abstract(doc, builder: ThesisBuilder) -> None:
    p = doc.add_paragraph()
    para_format(p, line=30, align=WD_ALIGN_PARAGRAPH.CENTER, keep_next=True)
    set_run_font(p.add_run(TITLE_CN), HEAD_FONT, 18)

    p = doc.add_paragraph()
    para_format(p, line=24, align=WD_ALIGN_PARAGRAPH.CENTER, before=6, after=6, keep_next=True)
    set_run_font(p.add_run("摘　要"), HEAD_FONT, 14)

    abstract = (
        "随着合成生物学与基因工程的发展，按照目标宿主的密码子偏好重新设计蛋白质编码序列，已成为异源表达、"
        "基因线路构建和代谢工程中的关键步骤。然而，密码子优化并非单一指标的最优化问题：提高密码子适应指数"
        "（CAI）可能带来 GC 含量偏移、GC 窗口越界、限制酶位点残留和同聚物过长等问题，这些问题会直接影响"
        "基因合成、克隆操作与表达稳定性。现有工具大多侧重单一指标，参数与随机过程难以复现，且缺少面向教学"
        "与科研的完整工程实现。针对上述问题，本文设计并实现了多目标密码子优化工具 CodonOpt。"
        "系统以 Kazusa 密码子使用数据库为基础，内置大肠杆菌、酿酒酵母和人三套密码子使用表；采用宿主频率"
        "加权采样生成初始序列，以 CAI 为主要目标，结合全局 GC 含量、90 nt 滑动窗口 GC、14 种常用限制酶"
        "位点及最长同聚物长度构建加权目标函数，并使用带增量评估的模拟退火算法进行多目标搜索，对残余冲突"
        "执行贪心修复和翻译一致性断言。系统提供 Python 包、命令行和 Streamlit Web 三种使用方式，支持多记录"
        "FASTA 批处理、固定随机种子复现以及 JSON、CSV 和文本报告输出。"
        "在 3 个宿主、4 个真实蛋白、2 种优化方法和 3 个随机种子构成的 72 次实验中，CodonOpt 的 36 次完整"
        "优化全部满足约束，平均 CAI 为 0.8888；朴素频率法的 CAI 为 1.0000，但约束通过率为 0。消融实验表明，"
        "逐项引入 GC、限制酶和同聚物约束可使约束通过率由 0 提升至 100%，平均 CAI 仅由 0.9391 降至 0.8888。"
        "全部 64 项单元测试通过，所有优化 CDS 翻译回蛋白质后与输入序列完全一致。结果表明，CodonOpt 能够在"
        "可接受的计算开销下生成兼顾翻译效率与可制造性约束的编码序列，为合成生物学基因设计提供了一种可复现、"
        "可扩展的开源工具。"
    )
    p = doc.add_paragraph()
    para_format(p, line=20, indent=24, align=WD_ALIGN_PARAGRAPH.LEFT)
    set_run_font(p.add_run(abstract), BODY_FONT, 12)

    p = doc.add_paragraph()
    para_format(p, line=16, before=10, align=WD_ALIGN_PARAGRAPH.LEFT)
    set_run_font(p.add_run("关键词："), HEAD_FONT, 12)
    set_run_font(p.add_run("密码子优化；多目标优化；模拟退火；密码子适应指数；合成生物学"), BODY_FONT, 12)

    doc.add_page_break()

    p = doc.add_paragraph()
    para_format(p, line=30, align=WD_ALIGN_PARAGRAPH.CENTER, keep_next=True)
    set_run_font(p.add_run(TITLE_EN), "Arial Black", 15)

    p = doc.add_paragraph()
    para_format(p, line=24, align=WD_ALIGN_PARAGRAPH.CENTER, before=6, after=6, keep_next=True)
    set_run_font(p.add_run("Abstract"), "Arial Black", 14)

    abstract_en = (
        "With the rapid development of synthetic biology and genetic engineering, redesigning protein-coding "
        "sequences according to the codon usage of a target host has become a key step in heterologous "
        "expression, genetic circuit construction and metabolic engineering. Codon optimization, however, is "
        "not a single-objective problem: maximizing the codon adaptation index (CAI) may cause GC-content "
        "deviation, GC-window violations, residual restriction-enzyme sites and overlong homopolymers, all of "
        "which affect gene synthesis, cloning and expression stability. Existing tools often focus on a single "
        "metric, and their parameters and stochastic processes are difficult to reproduce. This thesis designs "
        "and implements CodonOpt, a multi-objective codon optimization tool. Based on the Kazusa codon usage "
        "database, CodonOpt provides built-in tables for Escherichia coli, Saccharomyces cerevisiae and Homo "
        "sapiens. Initial sequences are generated by host-frequency weighted sampling. A weighted objective "
        "combines CAI with global GC content, GC content in 90-nt sliding windows, the sites of 14 common "
        "restriction enzymes and the longest homopolymer. Simulated annealing with incremental evaluation "
        "searches the sequence space, followed by greedy repair and a translation-consistency assertion. "
        "CodonOpt offers a Python package, a command-line interface and a Streamlit web application, and "
        "supports multi-record FASTA input, reproducible seeds and JSON, CSV and text reports. In 72 runs "
        "covering three hosts, four real proteins, two methods and three seeds, all 36 full optimizations "
        "satisfied every constraint with a mean CAI of 0.8888, whereas the naive frequency method achieved "
        "CAI = 1.0000 but a constraint pass rate of 0. Ablation experiments showed that adding GC, "
        "restriction-site and homopolymer constraints one by one raised the pass rate from 0 to 100% while "
        "mean CAI decreased only from 0.9391 to 0.8888. All 64 unit tests passed, and every optimized CDS "
        "translated back to the input protein exactly. These results show that CodonOpt can generate coding "
        "sequences that balance translational efficiency and manufacturability constraints at acceptable "
        "computational cost, providing a reproducible and extensible open-source tool for synthetic biology."
    )
    p = doc.add_paragraph()
    para_format(p, line=16, indent=24, align=WD_ALIGN_PARAGRAPH.LEFT)
    set_run_font(p.add_run(abstract_en), "Times New Roman", 12)

    p = doc.add_paragraph()
    para_format(p, line=16, before=10, align=WD_ALIGN_PARAGRAPH.LEFT)
    set_run_font(p.add_run("Key words: "), "Arial Black", 12)
    set_run_font(
        p.add_run("codon optimization; multi-objective optimization; simulated annealing; codon adaptation index; synthetic biology"),
        "Times New Roman",
        12,
    )


def build_toc(doc, builder: ThesisBuilder, headings: list[tuple[int, str]]) -> None:
    p = doc.add_paragraph()
    para_format(p, line=32, align=WD_ALIGN_PARAGRAPH.CENTER, after=12, keep_next=True)
    set_run_font(p.add_run("目　录"), HEAD_FONT, 18)

    top = 0
    for level, text in headings:
        p = doc.add_paragraph()
        para_format(p, line=22, indent=0, align=WD_ALIGN_PARAGRAPH.LEFT)
        pf = p.paragraph_format
        pf.tab_stops.add_tab_stop(Cm(16.2), WD_TAB_ALIGNMENT.RIGHT, WD_TAB_LEADER.DOTS)
        if level == 1:
            pf.left_indent = Cm(0)
            run = p.add_run(text)
            set_run_font(run, BODY_FONT, 12, bold=True)
        else:
            pf.left_indent = Cm(0.74)
            run = p.add_run(text)
            set_run_font(run, BODY_FONT, 12)
        page = builder.toc_pages.get(text, "0")
        run = p.add_run("\t" + page)
        set_run_font(run, BODY_FONT, 12, bold=(level == 1))
