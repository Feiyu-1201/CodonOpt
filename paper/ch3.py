"""Chapter 3: system design."""
from __future__ import annotations

from pathlib import Path

from scripts.thesis_lib import ThesisBuilder

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"


def build(b: ThesisBuilder) -> None:
    b.h1("第3章 系统设计")

    b.h2("3.1 需求分析")
    b.h3("3.1.1 功能需求")
    b.p(
        "CodonOpt 的目标用户包括合成生物学研究者、基因合成工程师和生物信息学课程学生。围绕“输入蛋白质—"
        "输出可合成 CDS”这一核心流程，系统需要满足以下功能需求。第一，序列输入：支持 FASTA 文件、纯文本"
        "序列和多记录 FASTA，自动忽略空白字符和末尾终止符，拒绝非标准氨基酸。第二，宿主选择：内置大肠杆菌、"
        "酿酒酵母和人三套密码子使用表，并允许通过列表命令查看数据来源。第三，参数配置：支持 GC 目标区间、"
        "禁用限制酶集合、同聚物上限、随机种子、迭代次数、GC 窗口长度与步长等参数。第四，优化与对比：提供"
        "完整多目标优化和朴素频率法两种模式，便于对照。第五，结果输出：输出优化 CDS、FASTA 文件、JSON/"
        "CSV/文本报告，报告包含 CAI、GC 含量、GC 窗口曲线、限制酶位点明细、最长同聚物、运行时间和随机种子"
        "等字段。第六，批处理：支持一次处理多条序列、多个宿主和多种方法，并生成汇总表。第七，Web 交互："
        "提供参数面板、序列输入、指标卡片、GC 曲线、序列查看和报告下载。"
    )

    b.h3("3.1.2 非功能需求")
    b.p(
        "除功能需求外，系统还需满足以下非功能需求。（1）正确性：优化后的 CDS 翻译回蛋白质必须与输入完全"
        "一致，任何内部终止密码子、移码或氨基酸替换都应被拒绝。（2）可复现性：相同输入、参数和随机种子"
        "必须产生完全相同的序列和指标；密码子表、示例序列和报告均携带来源与版本信息。（3）性能：在普通"
        "四核 CPU 上，单条 600 个氨基酸左右蛋白的 8 000 次迭代应控制在 1 秒量级，批量实验可在分钟级完成。"
        "（4）可用性：命令行参数命名清晰，错误信息可定位；Web 界面无需安装前端工具，浏览器即可使用。"
        "（5）可测试性：核心算法与界面解耦，关键函数可独立测试；测试覆盖正常路径、边界条件和错误输入。"
        "（6）可移植性：核心算法只依赖 Python 标准库，避免复杂系统依赖；Web 与绘图依赖作为可选安装项。"
    )

    b.h2("3.2 总体架构设计")
    b.p(
        "CodonOpt 采用分层架构，自下而上分为数据层、算法层和交互层，如图 3-1 所示。数据层负责密码子表、"
        "示例序列和元数据的加载与校验；算法层负责序列解析、指标计算、约束扫描、模拟退火和报告生成；"
        "交互层提供命令行和 Streamlit Web 两种入口。各层之间通过明确的数据结构（CodonTable、ProteinRecord、"
        "SequenceMetrics、OptimizationResult）传递信息，避免界面代码侵入算法逻辑。"
    )
    b.fig(FIG / "fig01_architecture.png", "图 3-1 CodonOpt 系统总体架构", width_cm=15.5)
    b.p(
        "数据层以 CSV 形式随包分发三套密码子表，加载时解析注释头、校验 64 个密码子、根据整数计数重算频率，"
        "并构建相对适应度缓存。算法层不直接读取网页或数据库，而是通过统一的 load_table(host) 接口获取"
        "不可变的 CodonTable 对象，从而保证实验可重复。交互层只负责参数收集、结果展示和文件下载，不参与"
        "优化决策。这种分层设计使同一套算法可以同时服务于命令行、Web 和二次开发。"
    )
    b.p(
        "系统的模块划分如表 3-1 所示。每个模块对应一个 Python 文件，职责单一，便于单元测试和维护。"
        "其中 optimizer 是核心模块，包含配置校验、加权采样初始化、增量状态维护、模拟退火、贪心修复和"
        "最终校验；constraints 与 metrics 提供无状态的纯函数，便于独立验证。"
    )
    b.table(
        "表 3-1 CodonOpt 模块划分与职责",
        ["模块", "主要职责", "关键接口"],
        [
            ["codon_tables", "密码子表加载、频率归一化、相对适应度与最优密码子查询", "load_table, CodonTable"],
            ["seqio", "FASTA/纯文本解析、序列清洗、翻译、FASTA 输出", "parse_fasta, translate"],
            ["metrics", "GC 含量、GC 窗口、CAI、同聚物与综合指标", "evaluate_sequence"],
            ["constraints", "限制酶定义、双链位点扫描、GC 与同聚物惩罚", "scan_sites, gc_penalty"],
            ["optimizer", "参数校验、加权采样、增量状态、模拟退火、修复", "optimize, OptimizationConfig"],
            ["report", "JSON、文本和 CSV 报告生成", "result_to_dict, write_summary_csv"],
            ["cli", "argparse 子命令、批处理、错误码与文件输出", "main, build_parser"],
            ["webapp", "Streamlit 页面、参数面板、图表与下载", "render_record, gc_figure"],
        ],
        widths=[3.0, 8.2, 5.0],
        align=["left", "left", "left"],
        note="注：模块均位于 codonopt 包内，测试代码位于 tests 目录。",
    )

    b.h2("3.3 数据设计")
    b.p(
        "密码子表采用 CSV 格式，每行包含 codon、amino_acid、fraction、per_thousand 和 count 五个字段。"
        "文件头部以注释形式记录来源、文献、物种、taxid、GenBank 版本、CDS 数、密码子总数、下载时间和 URL。"
        "加载器会校验密码子总数为 64、氨基酸均为标准氨基酸、count 为非负整数，并按氨基酸分组重算 fraction。"
        "这种“原始计数 + 派生频率”的设计既保留了数据溯源能力，又避免了网页舍入误差。"
    )
    b.p(
        "示例序列采用 FASTA 格式，头部包含 UniProt 登录号、蛋白名称、物种和长度，序列为去除信号肽后的"
        "成熟肽或全长蛋白。JSON 报告采用稳定的 schema，顶层包含 schema_version、sequence、run、parameters、"
        "codon_table、metrics、initial_metrics、convergence 和 environment 等字段。其中 sequence 保存"
        "输入蛋白与优化 CDS，run 保存运行时间与随机种子，codon_table 保存数据来源，metrics 保存最终指标，"
        "convergence 保存每 50 次迭代的采样快照，environment 保存 Python 与平台信息。"
    )
    b.p(
        "命令行输出目录采用固定布局：summary.csv 保存本次运行的汇总指标；sequences/ 保存每条序列的 CDS "
        "FASTA；reports/ 保存 JSON 和文本报告；optimized_sequences.fasta 保存合并后的 FASTA。批处理模式"
        "使用 batch_summary.csv 作为汇总文件。所有文件名由序列名、宿主、方法和种子组合而成，避免冲突，"
        "也便于在实验脚本中稳定引用。"
    )

    b.h2("3.4 优化算法设计")
    b.h3("3.4.1 序列表示与初始化")
    b.p(
        "优化问题的决策变量是每个氨基酸对应的同义密码子。设蛋白质序列为 P = (a_1, …, a_L)，第 i 个位置"
        "的候选密码子集合为 C(a_i)。Met 和 Trp 只有一个密码子，位置固定；其余位置在候选集合中选择。"
        "若完全随机初始化，初始序列的 CAI 可能很低，模拟退火需要大量迭代才能达到较高水平；若直接使用"
        "最优密码子初始化，序列又会陷入强 GC 偏置和大量限制酶位点。本文采用宿主频率加权采样："
    )
    b.formula(
        [
            ("P", True), ("(", False), ("c", True), ("~i~", False), (" = ", False), ("c", True),
            (") = ", False), ("f", True), ("(", False), ("c", True), (") / ", False),
            ("Σ", False), ("~c′∈C(a~", False), ("~i~", False), ("~)~", False),
            (" ", False), ("f", True), ("(", False), ("c", True), ("′)", False),
        ],
        "3-1",
    )
    b.p(
        "其中 f(c) 为密码子 c 在宿主中的使用频率。加权采样使初始序列在统计上接近宿主的整体密码子分布，"
        "既保留了较高的初始 CAI，又引入了足够的多样性，为后续搜索提供不同起点。随机数由 random.Random(seed) "
        "产生，保证同一 seed 下初始化完全一致。"
    )

    b.h3("3.4.2 目标函数")
    b.p(
        "目标函数沿用第2章的加权和形式：J = CAI − 4·P_gc − 2·P_win − 4·N_re − 2·E_hp。权重在代码中"
        "以 PENALTY_WEIGHTS 常量集中定义，并通过 profile 参数支持 cai_only、gc、gc_re 和 full 四种配置，"
        "分别用于消融实验。初始序列通常满足 GC 区间，但可能存在限制酶位点和较长同聚物。以 GFP 在大肠杆菌"
        "中的一次运行为例，初始目标值约为 −133，主要来自限制酶位点和同聚物惩罚；随着搜索进行，惩罚项被"
        "逐步消除，目标值上升至 0.91 左右。"
    )

    b.h3("3.4.3 邻域移动与增量评估")
    b.p(
        "邻域移动有两种策略。第一种是随机选择一个长度大于 1 的氨基酸位置，将其密码子替换为另一个同义"
        "密码子；第二种是以一定概率瞄准当前限制酶位点，在位点覆盖的密码子范围内选择替换位置。第二种策略"
        "提高了修复效率，使算法不必完全依赖随机命中。对于同聚物和 GC 窗口，算法也会根据当前状态选择"
        "候选位置，但最终是否接受仍由 Metropolis 准则决定。"
    )
    b.p(
        "若每次移动都重新计算整条序列的 CAI、GC、窗口和限制酶位点，8 000 次迭代的计算量将难以接受。"
        "本文将状态拆分为若干可增量更新的分量：CAI 的对数和、GC 计数、每个窗口的 GC 计数、每种限制酶的"
        "位点列表、同聚物超出量。一次密码子替换只影响一个密码子、最多两个窗口和位点长度范围内的局部"
        "序列，因此可以在 O(E·l) 时间内更新，其中 E 为酶种类数，l 为位点长度。每隔 256 次迭代，算法"
        "对同聚物进行一次精确重算，防止增量误差累积。该设计使 8 000 次迭代的单次运行稳定在 1 秒以内。"
    )

    b.h3("3.4.4 模拟退火流程")
    b.p(
        "模拟退火的主流程如算法 3-1 所示。算法首先加权采样初始化，记录当前解和历史最优解；然后在每次"
        "迭代中计算温度、选择位置和候选密码子、计算目标增量、按 Metropolis 准则接受或拒绝；若新解优于"
        "历史最优，则更新最优解；每 50 次迭代记录一次收敛快照。迭代结束后，若启用修复且当前 profile 为"
        "full，则执行贪心修复；最后进行翻译一致性断言并重新计算全部指标。算法的总体流程如图 3-2 所示。"
    )
    b.fig(FIG / "fig02_flowchart.png", "图 3-2 密码子优化算法总体流程", width_cm=11.5)
    b.algo(
        "算法 3-1 多目标模拟退火密码子优化",
        [
            "输入：蛋白质序列 P，宿主密码子表 T，参数 θ（种子、迭代数、GC 区间、酶集合、同聚物上限）",
            "输出：优化 CDS S*，指标 M*，收敛历史 H",
            "1  S ← WeightedSample(P, T, θ.seed)；初始化状态与 J(S)",
            "2  S* ← S；J* ← J(S)；H ← ∅",
            "3  for k = 1 to θ.N do",
            "4      Tk ← T0 · (Tend / T0)^(k / N)",
            "5      i ← SelectPosition(S, θ)          // 以一定概率瞄准限制酶位点",
            "6      c′ ← RandomSynonymousCodon(P[i], T)",
            "7      ΔJ ← J(S with ci→c′) − J(S)",
            "8      if ΔJ ≥ 0 or rand() < exp(ΔJ / Tk) then",
            "9          S ← S with ci→c′；增量更新状态",
            "10         if J(S) > J* then S* ← S；J* ← J(S)",
            "11     end if",
            "12     if k mod 50 = 0 then H ← H ∪ {Snapshot(S)}",
            "13     if k mod 256 = 0 then RecomputeHomopolymer(S)",
            "14 end for",
            "15 if θ.repair and θ.profile = full then S* ← GreedyRepair(S*)",
            "16 assert Translate(S*) = P；M* ← Evaluate(S*)",
            "17 return S*, M*, H",
        ],
    )

    b.h3("3.4.5 约束修复与正确性校验")
    b.p(
        "模拟退火结束后，少量约束可能仍未满足，尤其是同聚物和窗口边界。为此，算法设计了贪心修复："
        "扫描当前序列的限制酶位点、同聚物超出段和 GC 越界窗口，收集覆盖这些区域的密码子位置；对每个"
        "候选位置尝试所有同义密码子，完整评估目标函数，选择使目标提升最大的替换；重复该过程最多 6 轮，"
        "直到没有可改进的替换或所有约束满足。修复过程只接受使目标严格增加的移动，因此不会破坏已满足的"
        "约束。"
    )
    b.p(
        "正确性校验包括三层。第一，输入校验：拒绝空序列、非标准氨基酸和内部终止符。第二，翻译断言："
        "优化结束后用标准遗传密码翻译 CDS，若与输入蛋白不一致则抛出异常；该检查在全部 72 次基准实验和"
        "全部单元测试中均通过。第三，指标复核：最终指标由 evaluate_sequence 重新计算，而不是直接使用"
        "增量状态，确保报告中的 CAI、GC、位点和同聚物与序列一致。约束是否满足由 gc_in_range、"
        "gc_window_violations、restriction_sites_total 和 longest_homopolymer 共同判定，避免单一指标"
        "误判。"
    )

    b.h2("3.5 接口设计")
    b.h3("3.5.1 命令行接口")
    b.p(
        "命令行接口基于 argparse 实现，主命令为 codonopt，包含 optimize、batch、list-hosts、list-enzymes、"
        "web 和 version 六个子命令。optimize 支持一个或多个输入文件/目录、宿主（含 all）、方法（含 all）、"
        "GC 区间、酶列表、同聚物上限、种子、迭代数、窗口和步长等参数；batch 与 optimize 类似，但输出"
        "batch_summary.csv。错误输入统一转换为非零退出码，便于脚本调用。"
    )
    b.p(
        "表 3-2 列出了主要优化参数及其默认值。默认值面向常见的大肠杆菌基因合成场景：GC 40%～60%、"
        "14 种常用限制酶、最长同聚物 5、种子 42、迭代 8 000 次、窗口 90 nt、步长 30 nt。用户可以通过"
        "命令行或 Web 界面覆盖这些参数。"
    )
    b.table(
        "表 3-2 主要优化参数与默认值",
        ["参数", "默认值", "说明"],
        [
            ["host", "e_coli", "宿主密码子表：e_coli / s_cerevisiae / h_sapiens"],
            ["method", "full", "优化方法：full（多目标）或 naive（朴素频率法）"],
            ["profile", "full", "惩罚配置：full / cai_only / gc / gc_re"],
            ["gc_low, gc_high", "0.40, 0.60", "全局 GC 目标区间"],
            ["enzymes", "14 种", "禁用限制酶集合，可设为 none"],
            ["max_homopolymer", "5", "允许的最长同聚物长度"],
            ["seed", "42", "随机种子，决定初始化与搜索轨迹"],
            ["iterations", "8 000", "模拟退火迭代次数"],
            ["window_nt, step_nt", "90, 30", "GC 窗口长度与滑动步长"],
            ["history_every", "50", "收敛快照间隔"],
            ["repair_rounds", "6", "贪心修复最大轮数"],
        ],
        widths=[4.2, 3.0, 8.8],
        align=["left", "center", "left"],
        note="注：参数定义见 codonopt/optimizer.py 中的 OptimizationConfig。",
    )

    b.h3("3.5.2 Python API")
    b.p(
        "Python API 以 optimize(protein, config, name) 为核心，返回 OptimizationResult 对象，包含优化"
        "CDS、最终指标、初始指标、收敛历史、运行时间和配置等信息。用户可以直接读取 result.cds、"
        "result.metrics.cai 等属性，也可以调用 result_to_dict 转换为可序列化的字典。该接口与命令行、"
        "Web 共用同一套算法，保证不同入口的结果一致。"
    )

    b.h3("3.5.3 Web 界面")
    b.p(
        "Web 界面基于 Streamlit 实现，左侧为参数面板，右侧为序列输入、宿主信息、约束目标和结果区域。"
        "参数面板支持宿主、方法、GC 区间、禁用酶、同聚物上限、种子、迭代数和高级参数；序列输入区提供"
        "GFP、胰岛素、溶菌酶和白蛋白四个示例按钮；结果区以六张指标卡片展示 CAI、GC 含量、禁用位点、"
        "最长同聚物、窗口越界和运行时间，并提供 GC 窗口曲线、与朴素频率法的对比表、优化序列、JSON 报告"
        "和限制酶明细四个标签页。界面中的所有数值均来自实时优化结果，不使用静态占位数据。"
    )

    b.h2("3.6 本章小结")
    b.p(
        "本章完成了 CodonOpt 的需求分析、总体架构、数据设计、算法设计与接口设计。功能需求覆盖序列输入、"
        "宿主选择、参数配置、优化对比、结果输出、批处理和 Web 交互；非功能需求强调正确性、可复现性、"
        "性能、可用性、可测试性和可移植性。系统采用数据层、算法层和交互层三层架构，模块职责清晰。"
        "算法设计以加权采样初始化、加权目标函数、增量评估的模拟退火、贪心修复和翻译一致性校验为核心，"
        "并通过命令行、Python API 和 Web 三种接口对外提供服务。下一章将介绍这些设计的具体实现。"
    )
