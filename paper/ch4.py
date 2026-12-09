"""Chapter 4: implementation."""
from __future__ import annotations

from pathlib import Path

from scripts.thesis_lib import ThesisBuilder

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
SHOT = ROOT / "screenshots"


def build(b: ThesisBuilder) -> None:
    b.h1("第4章 系统实现")

    b.h2("4.1 开发环境")
    b.p(
        "CodonOpt 在 Linux x86_64 环境下开发与测试，硬件为 4 核 AMD EPYC 处理器、7.8 GiB 内存。"
        "核心算法使用 Python 3.12 标准库实现，数据分析与可视化使用 NumPy、pandas 和 Matplotlib，"
        "Web 界面使用 Streamlit，测试使用 pytest。主要软件版本如表 4-1 所示。项目采用 pyproject.toml "
        "管理构建与依赖，支持 pip 可编辑安装；命令行入口为 codonopt，安装后可在任意目录调用。"
    )
    b.table(
        "表 4-1 开发与运行环境",
        ["项目", "版本/配置", "用途"],
        [
            ["操作系统", "Linux 5.10（x86_64）", "开发、测试与实验"],
            ["CPU / 内存", "AMD EPYC，4 核 / 7.8 GiB", "性能测试"],
            ["Python", "3.12.16", "运行时"],
            ["CodonOpt", "1.0.0", "本文实现的工具"],
            ["pytest", "9.2.0", "单元测试"],
            ["Streamlit", "1.68.0", "Web 界面"],
            ["NumPy / pandas", "2.5.4 / 3.1.1", "数值计算与统计"],
            ["Matplotlib", "3.11.2", "图表绘制"],
            ["LibreOffice", "7.3.7.2", "DOCX 转 PDF"],
            ["Chromium", "152.0.7977.82", "Web 截图与终端渲染"],
        ],
        widths=[4.0, 5.6, 6.0],
        align=["left", "left", "left"],
        note="注：版本信息由实际运行环境采集，见 run_log.txt 第 [0] 节。",
    )

    b.h2("4.2 代码组织与模块实现")
    b.p(
        "项目根目录包含 codonopt 包、tests 测试目录、scripts 实验脚本、data 原始数据、examples 示例序列、"
        "results 实验结果、figures 图表和 paper 论文源文件。codonopt 包内按职责拆分为八个模块，"
        "与第3章的表 3-1 对应。包内 data/codon_tables 存放三套密码子表，data/examples 存放示例 FASTA，"
        "均通过 pyproject.toml 的 package-data 声明随包分发。"
    )

    b.h3("4.2.1 密码子表模块")
    b.p(
        "codon_tables.py 定义了标准遗传密码、氨基酸名称、密码子集合和 CodonTable 数据类。CodonTable "
        "以不可变对象保存物种、taxid、CDS 数、密码子总数、来源、下载时间、频率、每千密码子数和整数计数，"
        "并提供 codons_for、frequency、optimal_codon、relative_adaptiveness 和 gc_at_optimal 等方法。"
        "load_table(host) 使用 lru_cache 缓存解析结果，首次调用时读取 CSV、解析注释头、校验 64 个密码子，"
        "并按氨基酸重新计算频率。相对适应度以密码子频率除以同义密码子最大频率得到，结果缓存在对象内部。"
    )
    b.p(
        "该模块的一个关键实现是“整数计数优先”。Kazusa 网页以两位小数展示频率，直接使用会导致 Ile 等"
        "氨基酸的频率和不为 1。加载器读取 count 字段后，按氨基酸分组计算 sum(count)，再用 count/sum "
        "得到精确频率。若某个密码子的 count 缺失或为负，加载器抛出异常并提示具体行号。该设计使后续 CAI "
        "计算和加权采样均建立在一致的频率体系上。"
    )

    b.h3("4.2.2 序列读写与指标模块")
    b.p(
        "seqio.py 负责序列输入输出。parse_fasta 同时支持标准多记录 FASTA 和纯文本序列：若输入不含“>”"
        "开头，则视为单条序列；若含“>”，则按记录拆分并保留名称与描述。_clean_sequence 将序列转为大写、"
        "去除空白、允许一个末尾“*”并拒绝内部终止符和非标准氨基酸。translate 使用标准遗传密码翻译 CDS，"
        "遇到长度非 3 的倍数、内部终止密码子或非法碱基时抛出 SequenceError。"
    )
    b.p(
        "metrics.py 实现 GC 含量、GC 窗口、CAI、最长同聚物、同聚物区段和综合指标。GC 窗口按 1-based "
        "闭区间输出，步长可配置；对短于窗口长度的序列，使用实际长度作为分母，避免出现负值或除零。CAI "
        "计算排除 Met、Trp 和终止密码子，对相对适应度取对数后求平均，再取指数；若没有可计算位置，则"
        "返回 1.0。evaluate_sequence 将上述指标与限制酶位点、约束满足标志组合为 SequenceMetrics，"
        "供报告和测试使用。"
    )

    b.h3("4.2.3 优化器模块")
    b.p(
        "optimizer.py 是系统的核心，包含 OptimizationConfig、OptimizationResult、_State、_repair 和 "
        "optimize 等对象/函数。OptimizationConfig 使用冻结数据类保存全部参数，并在 validate 中检查宿主、"
        "方法、profile、GC 区间、同聚物上限、迭代次数和窗口参数。OptimizationResult 保存蛋白质、CDS、"
        "指标、历史、配置和运行时间，并提供 summary_row 方法用于 CSV 汇总。"
    )
    b.p(
        "_State 维护当前密码子列表、DNA 序列、GC 计数、窗口 GC 计数、限制酶位点列表、同聚物超出量和 CAI "
        "对数和。delta(i, new_codon) 计算一次替换引起的目标变化，apply(i, new_codon) 将变化写入状态。"
        "为避免浮点误差累积，优化器每隔 256 次迭代调用 _hp_excess_full 和 compute_score 进行精确重算。"
        "核心增量逻辑的简化代码如下："
    )
    b.code(
        "old_log = _log_weight(old_codon, self.weights)\n"
        "new_log = _log_weight(new_codon, self.weights)\n"
        "d_cai = (new_log - old_log) / self.cai_n if self.cai_n else 0.0\n"
        "d_gc = self._codon_gc(new_codon) - self._codon_gc(old_codon)\n"
        "# 更新全局 GC 惩罚、窗口惩罚、局部限制酶位点与同聚物\n"
        "delta = state.delta(i, new_codon)\n"
        "if delta >= 0 or rng.random() < math.exp(delta / temp):\n"
        "    state.apply(i, new_codon)",
        caption="代码 4-1 增量评估与 Metropolis 接受（摘自 codonopt/optimizer.py）",
        font_size=8.5,
    )
    b.p(
        "optimize 函数按以下顺序执行：校验参数与蛋白质序列、加载密码子表、解析酶集合、初始化随机数、"
        "生成加权采样初始序列、构建 _State、执行模拟退火、可选贪心修复、翻译一致性断言、重新计算最终"
        "指标、组装结果。naive 方法不执行模拟退火，直接按每个氨基酸的最优密码子拼接 CDS，用于对照实验。"
        "两种方法共享同一套指标和报告逻辑，保证对比公平。"
    )

    b.h3("4.2.4 报告与命令行模块")
    b.p(
        "report.py 定义 SCHEMA_VERSION、result_to_dict、write_json、write_text_report、SUMMARY_FIELDS 和 "
        "write_summary_csv。JSON 报告包含序列、运行信息、参数、密码子表来源、最终指标、初始指标、收敛"
        "历史和运行环境；文本报告以人类可读的格式列出关键指标和限制酶明细；CSV 汇总表每行对应一次运行，"
        "字段与实验脚本保持一致。"
    )
    b.p(
        "cli.py 使用 argparse 构建子命令，_collect_records 负责展开文件、目录和多记录 FASTA，并生成安全"
        "的文件名。optimize 子命令按宿主和方法组合逐个运行，写入 sequences/、reports/、summary.csv 和 "
        "optimized_sequences.fasta；batch 子命令输出 batch_summary.csv。所有业务异常被转换为 "
        "FileNotFoundError 或 ValueError，由 main 统一捕获并返回退出码 2，便于在脚本和 CI 中判断失败。"
    )

    b.h2("4.3 Web 界面实现")
    b.p(
        "webapp.py 基于 Streamlit 实现。页面顶部使用自定义 CSS 渲染标题区，左侧边栏提供宿主、方法、GC "
        "区间、禁用酶、同聚物上限、种子、迭代数和高级参数；主区域提供序列输入框和四个示例按钮。示例"
        "按钮通过 st.session_state.protein_input 更新输入，避免重复渲染导致的状态丢失。点击“开始密码子"
        "优化”后，程序解析输入、逐条调用 optimize，并用进度条显示进度。"
    )
    b.p(
        "结果区以六张 st.metric 卡片展示 CAI、GC 含量、禁用位点、最长同聚物、GC 窗口越界和运行时间，"
        "并在有对照时显示与朴素频率法的差值。下方使用四个标签页组织内容：“指标与图表”展示 GC 窗口曲线、"
        "对比表和窗口统计；“优化序列”展示 CDS 文本和 FASTA 下载；“报告下载”提供 JSON 报告和预览；"
        "“限制酶明细”列出位点位置、酶名和链方向。GC 曲线使用 Matplotlib 绘制，并显式设置 Noto Sans CJK "
        "字体以正确显示中文。"
    )
    b.p(
        "Web 界面的真实运行截图如图 4-1 至图 4-3 所示。截图由 Playwright 驱动 Chromium 在 headless 模式"
        "下访问本地 Streamlit 服务获得，页面中的数值为实际优化结果（GFP，大肠杆菌，seed=42，8 000 次"
        "迭代）：CAI 0.9096、GC 43.84%、禁用位点 0、最长同聚物 5、窗口越界 0。该结果与命令行同参数"
        "运行一致，说明 Web 与 CLI 共享同一算法。"
    )
    b.fig(SHOT / "web_home.png", "图 4-1 CodonOpt Web 界面首页", width_cm=15.5)
    b.fig(SHOT / "web_result.png", "图 4-2 Web 界面优化结果与指标卡片", width_cm=15.5)
    b.fig(SHOT / "web_chart.png", "图 4-3 Web 界面 GC 窗口曲线与朴素频率法对比", width_cm=15.5)

    b.h2("4.4 测试与质量保障")
    b.h3("4.4.1 测试设计")
    b.p(
        "测试目录包含 conftest.py 和六个测试文件，共 64 项测试，覆盖密码子表、序列读写、指标、优化器、"
        "报告和命令行。测试按模块组织，使用 pytest 参数化覆盖三个宿主、四种示例蛋白和多种边界条件。"
        "核心测试包括：64 个密码子完整性、氨基酸频率和为 1、CAI 最优序列为 1、稀有密码子降低 CAI、"
        "Met/Trp 排除、GC 窗口短序列处理、EcoRI 重叠位点、非回文酶双链扫描、同聚物惩罚、翻译一致性、"
        "约束满足、种子可复现、不同种子产生不同序列、全 Met 序列、空酶集合、非法参数、JSON/CSV 报告"
        "字段、CLI 正常与错误路径等。"
    )
    b.table(
        "表 4-2 测试模块与用例数量",
        ["测试文件", "覆盖内容", "用例数"],
        [
            ["test_codon_tables.py", "密码子表完整性、频率归一化、相对适应度", "7"],
            ["test_seqio.py", "FASTA/纯文本解析、序列清洗、翻译", "11"],
            ["test_metrics.py", "GC、窗口、CAI、同聚物、约束扫描", "13"],
            ["test_optimizer.py", "翻译一致性、约束、种子、边界与错误", "23"],
            ["test_report.py", "JSON、文本、CSV 报告", "5"],
            ["test_cli.py", "版本、列表、优化、批处理、错误码", "5"],
        ],
        widths=[5.2, 8.8, 2.5],
        align=["left", "left", "center"],
        note="注：合计 64 项，全部通过，总耗时 2.49 s。",
    )

    b.h3("4.4.2 测试结果")
    b.p(
        "在项目根目录执行“python -m pytest -v --durations=10”，64 项测试全部通过，总耗时 2.49 s。"
        "最慢的用例是三个宿主的约束满足测试（各约 0.24 s），其次是批处理目录测试（0.23 s）和命令行"
        "列表测试（0.19 s）。测试输出已写入 run_log.txt，并通过真实日志渲染为终端截图（图 4-4），"
        "图中行号与 run_log.txt 完全一致。"
    )
    b.fig(SHOT / "terminal_tests.png", "图 4-4 pytest 测试结果（真实 run_log.txt 行号）", width_cm=15.5)
    b.p(
        "除单元测试外，实验脚本还对 72 次基准运行进行了端到端校验：所有运行的 translation_ok 均为真，"
        "完整方法的 constraints_satisfied 均为真。测试与实验共同构成了系统的质量保障：单元测试保证"
        "模块行为，端到端实验保证组合行为，run_log.txt 保证结果可追溯。"
    )

    b.h2("4.5 本章小结")
    b.p(
        "本章介绍了 CodonOpt 的实现细节：开发环境与软件版本、六个核心模块、Streamlit Web 界面以及"
        "64 项测试。实现中坚持核心算法零第三方依赖、模块职责单一、报告字段稳定、随机过程可复现，"
        "为下一章实验提供了可靠基础。"
    )
