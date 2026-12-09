"""References, acknowledgements and appendices."""
from __future__ import annotations

from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Cm

from paper.references import REFERENCES
from scripts.thesis_lib import SIZE, ThesisBuilder, para_format, set_run_font

TEST_FUNCTIONS = {
    "tests/test_codon_tables.py": [
        "test_standard_code_has_64_codons", "test_tables_load_and_are_complete",
        "test_relative_adaptiveness_range", "test_unknown_host_raises", "test_host_registry",
    ],
    "tests/test_seqio.py": [
        "test_parse_multi_record_fasta", "test_parse_plain_text", "test_trailing_stop_is_removed",
        "test_invalid_residue_rejected", "test_internal_stop_rejected", "test_empty_input_rejected",
        "test_examples_have_expected_lengths", "test_translate_known_sequence",
        "test_translate_rejects_internal_stop", "test_translate_rejects_bad_length",
        "test_format_fasta_roundtrip",
    ],
    "tests/test_metrics.py": [
        "test_gc_content", "test_gc_windows_cover_sequence", "test_gc_windows_short_sequence",
        "test_cai_of_optimal_codons_is_one", "test_cai_of_rare_codons_is_lower",
        "test_cai_excludes_met_trp", "test_longest_homopolymer", "test_homopolymer_penalty",
        "test_scan_sites_known_sequence", "test_scan_sites_overlapping",
        "test_scan_sites_both_strands_non_palindromic", "test_resolve_enzymes",
        "test_evaluate_sequence_schema",
    ],
    "tests/test_optimizer.py": [
        "test_translation_fidelity", "test_constraints_satisfied", "test_seed_reproducibility",
        "test_different_seed_changes_sequence", "test_naive_method", "test_no_enzymes",
        "test_all_met_protein", "test_invalid_config", "test_invalid_protein",
        "test_report_metrics_are_consistent_with_sequence",
    ],
    "tests/test_report.py": [
        "test_result_to_dict_schema", "test_write_json", "test_write_text_report",
        "test_summary_row", "test_write_summary_csv",
    ],
    "tests/test_cli.py": [
        "test_version_and_lists", "test_cli_optimize", "test_cli_batch_directory",
        "test_cli_multi_record_and_all_hosts", "test_cli_invalid_input",
    ],
}


def build_references(b: ThesisBuilder) -> None:
    b.h1("参考文献", page_break=True)
    for idx, key in enumerate(b.ref_order, start=1):
        text = REFERENCES[key]["gbt"]
        p = b.doc.add_paragraph()
        para_format(p, line=17, before=0, after=0, align=WD_ALIGN_PARAGRAPH.LEFT)
        pf = p.paragraph_format
        pf.left_indent = Cm(0.74)
        pf.first_line_indent = Cm(-0.74)
        run = p.add_run(f"[{idx}] ")
        set_run_font(run, "宋体", SIZE["wu"])
        # Latin text in references uses Times New Roman; CJK falls back to 宋体.
        run = p.add_run(text)
        set_run_font(run, "宋体", SIZE["wu"])


def build_acknowledgements(b: ThesisBuilder) -> None:
    b.h1("致谢", page_break=True)
    b.p(
        "本论文的完成离不开许多人的帮助。首先感谢我的指导教师胡桓老师。从选题、研究思路到系统实现和"
        "论文修改，胡老师都给予了耐心细致的指导，提出了许多宝贵的意见，使我能够在有限的时间内把握"
        "研究重点，并养成严谨、可复现的科研习惯。"
    )
    b.p(
        "感谢计算机与大数据学院的各位老师。四年的本科课程为我打下了编程、算法和软件工程的基础，"
        "也让我认识到跨学科问题需要扎实的工程能力与清晰的表达。感谢在课程学习和项目实践中给予我"
        "帮助的同学们，与你们的讨论让我少走了许多弯路。"
    )
    b.p(
        "感谢开源社区。Python、NumPy、pandas、Matplotlib、Streamlit 和 pytest 等工具为本项目的实现"
        "与验证提供了坚实基础；Kazusa 密码子使用数据库和 UniProt 提供的公开数据使实验得以复现。"
        "本文引用的文献作者们的工作为研究提供了重要的理论依据。"
    )
    b.p(
        "最后感谢我的家人。你们一直以来的理解、支持和鼓励，是我能够安心完成学业的最大动力。"
        "谨向所有关心和帮助过我的人致以诚挚的谢意。"
    )


def build_appendix_a(b: ThesisBuilder) -> None:
    b.h1("附录A　项目结构与使用说明", page_break=True)
    b.h2("A.1 项目目录结构")
    b.p(
        "项目采用“核心包 + 脚本 + 数据 + 论文”分离的布局，核心算法不依赖第三方库，Web 与绘图依赖"
        "作为可选安装项。主要目录与文件如下。"
    )
    b.code(
        "CodonOpt/\n"
        "├── codonopt/                 # 核心 Python 包\n"
        "│   ├── codon_tables.py       # 遗传密码、Kazusa 表加载与校验\n"
        "│   ├── seqio.py              # FASTA/纯文本解析、翻译、输出\n"
        "│   ├── metrics.py            # CAI、GC、窗口、同聚物与综合指标\n"
        "│   ├── constraints.py        # 14 种限制酶定义与双链位点扫描\n"
        "│   ├── optimizer.py          # 加权采样、模拟退火、贪心修复\n"
        "│   ├── report.py             # JSON、文本与 CSV 报告\n"
        "│   ├── cli.py                # argparse 命令行入口\n"
        "│   ├── webapp.py             # Streamlit Web 界面\n"
        "│   └── data/                 # 三套密码子表 CSV\n"
        "├── tests/                    # 64 项 pytest 测试\n"
        "├── examples/                 # 4 条真实蛋白 FASTA\n"
        "├── scripts/                  # 实验、消融、绘图、日志与截图脚本\n"
        "├── results/                  # 实验 CSV/JSON 与收敛历史\n"
        "├── figures/                  # 论文插图（PNG，300 dpi）\n"
        "├── screenshots/              # Web 与终端真实截图\n"
        "├── paper/                    # 论文各章生成脚本与参考文献\n"
        "├── outputs/                  # 命令行演示输出\n"
        "├── docs/                     # 使用说明与算法说明\n"
        "├── README.md                 # 中文项目说明\n"
        "├── requirements.txt          # 依赖清单\n"
        "├── pyproject.toml            # 打包与 console_scripts 配置\n"
        "└── LICENSE                   # MIT 许可证",
        width_cm=15.6,
        font_size=7.8,
    )

    b.h2("A.2 安装与快速开始")
    b.p(
        "推荐使用 Python 3.10 及以上版本。在项目根目录执行以下命令安装核心包及 Web、测试依赖，"
        "安装完成后可通过 codonopt 命令或 python -m codonopt 调用。"
    )
    b.code(
        "python -m pip install -e \".[web,dev]\"\n"
        "codonopt list-hosts\n"
        "codonopt list-enzymes\n"
        "codonopt optimize -i examples/gfp.fasta -o outputs/gfp \\\n"
        "    --host e_coli --seed 42 --iterations 8000\n"
        "codonopt batch -i examples -o outputs/batch --host s_cerevisiae --method all\n"
        "codonopt web --port 8501\n"
        "python -m pytest -q",
        width_cm=15.6,
        font_size=8.2,
    )
    b.p(
        "optimize 子命令输出 optimized_sequences.fasta、summary.csv、单条 CDS FASTA 以及 JSON/文本"
        "报告；batch 子命令对目录或多记录 FASTA 逐条优化并输出 batch_summary.csv。Web 界面默认监听"
        "127.0.0.1:8501，包含参数面板、示例序列、指标卡片、GC 曲线与报告下载。"
    )

    b.h2("A.3 实验复现流程")
    b.p(
        "论文中的全部数值由以下脚本生成。脚本使用固定种子，重复执行会覆盖同名结果文件，但统计量保持"
        "一致（运行时间随机器负载略有波动）。建议在空目录中按顺序执行，并将输出重定向到日志文件。"
    )
    b.code(
        "python scripts/fetch_reference_data.py      # 下载并校验 Kazusa 密码子表\n"
        "python -m pytest -v --durations=10 > logs/pytest.log\n"
        "python scripts/run_experiments.py --seeds 1 2 3 --iterations 8000\n"
        "python scripts/run_ablation.py --seeds 1 2 3 --iterations 8000\n"
        "python scripts/summarize_results.py         # 生成 paper_stats.json\n"
        "python scripts/make_figures.py              # 生成 9 张论文插图\n"
        "python scripts/build_run_log.py             # 汇总 run_log.txt\n"
        "python scripts/build_thesis.py              # 生成论文 DOCX\n"
        "soffice --headless --convert-to pdf paper/*.docx",
        width_cm=15.6,
        font_size=8.2,
    )


def build_appendix_b(b: ThesisBuilder) -> None:
    b.h1("附录B　关键代码与测试清单", page_break=True)
    b.h2("B.1 贪心约束修复核心代码")
    b.p(
        "以下代码节选自 codonopt/optimizer.py 的 _repair 函数，展示了候选位置收集、全量评估与严格改进"
        "接受三个关键步骤。为适应版面，长行做了换行处理，变量名与逻辑未改动。"
    )
    b.code(
        "def _repair(codons, protein, table, enzymes, config, rng, max_rounds):\n"
        "    codons = list(codons)\n"
        "    for _ in range(max_rounds):\n"
        "        cds = \"\".join(codons)\n"
        "        hits = scan_sites(cds, enzymes)\n"
        "        hp_excess, _ = homopolymer_penalty(cds, config.max_homopolymer)\n"
        "        gc = gc_content(cds)\n"
        "        windows = gc_windows(cds, config.window_nt, config.step_nt)\n"
        "        win_viol = [w for w in windows\n"
        "                    if w[\"gc\"] < config.gc_low or w[\"gc\"] > config.gc_high]\n"
        "        if not hits and hp_excess == 0 and config.gc_low <= gc <= config.gc_high \\\n"
        "                and not win_viol:\n"
        "            break\n"
        "        candidate_positions = set()\n"
        "        for hit in hits:                       # 位点覆盖的密码子\n"
        "            start0 = hit[\"position\"] - 1\n"
        "            for p in range(start0 // 3, min(len(codons), (start0 + 5) // 3 + 1)):\n"
        "                candidate_positions.add(p)\n"
        "        for run in homopolymer_runs(cds, config.max_homopolymer + 1):\n"
        "            start0 = run[\"start\"] - 1\n"
        "            end0 = start0 + run[\"length\"] - 1\n"
        "            for p in range(start0 // 3, min(len(codons), end0 // 3 + 1)):\n"
        "                candidate_positions.add(p)\n"
        "        current_score = _score_cds(cds, table, enzymes, config)\n"
        "        best_score, best_move = current_score, None\n"
        "        for p in sorted(candidate_positions):\n"
        "            for alt in [c for c in AA_CODONS[protein[p]] if c != codons[p]]:\n"
        "                trial = list(codons); trial[p] = alt\n"
        "                score = _score_cds(\"\".join(trial), table, enzymes, config)\n"
        "                if score > best_score + 1e-9:   # 只接受严格改进\n"
        "                    best_score, best_move = score, (p, alt)\n"
        "        if best_move is None:\n"
        "            break\n"
        "        codons[best_move[0]] = best_move[1]\n"
        "    return codons",
        width_cm=15.6,
        font_size=7.6,
    )

    b.h2("B.2 测试用例清单", page_break=True)
    b.p(
        "以下按测试文件列出全部 49 个测试函数；其中部分函数使用 pytest 参数化，在三个宿主或多种输入"
        "上展开，因此 pytest 报告的用例总数为 64。完整用例名称、断言与运行结果可通过 python -m pytest "
        "-v 查看，输出已收录于 run_log.txt。"
    )
    for path, names in TEST_FUNCTIONS.items():
        p = b.doc.add_paragraph()
        para_format(p, line=13, before=6, after=0, align=WD_ALIGN_PARAGRAPH.LEFT, keep_next=True)
        run = p.add_run(path + "（%d）" % len(names))
        set_run_font(run, "黑体", 9, ascii_font="黑体")
        p = b.doc.add_paragraph()
        para_format(p, line=11.5, before=0, after=0, align=WD_ALIGN_PARAGRAPH.LEFT)
        pairs = [names[i:i + 2] for i in range(0, len(names), 2)]
        for idx, pair in enumerate(pairs):
            run = p.add_run("    ".join(pair))
            set_run_font(run, "Consolas", 7.8, ascii_font="Consolas")
            if idx < len(pairs) - 1:
                run.add_break()
