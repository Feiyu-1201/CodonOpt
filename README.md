# CodonOpt

**面向合成生物学的多目标密码子优化工具**

CodonOpt 是一个纯 Python 实现的密码子优化与基因序列设计工具，支持大肠杆菌（*Escherichia coli*）、酿酒酵母（*Saccharomyces cerevisiae*）和人（*Homo sapiens*）三种宿主。它在最大化密码子适应指数（CAI）的同时，将 GC 含量约束在目标区间、清除指定的限制酶识别位点，并限制同聚物长度；随机种子固定后可完全复现。

- 命令行工具（CLI）：`codonopt` / `python -m codonopt`
- Python 包 API：`from codonopt import optimize`
- Streamlit 交互式 Web 界面：`codonopt web`
- 内置 Kazusa Codon Usage Database 密码子使用表（Nakamura et al., 2000）
- 完整 pytest 测试：翻译保真、指标计算、约束满足、种子复现、CLI 端到端

## 特性

| 特性 | 说明 |
| --- | --- |
| 三种宿主 | *E. coli*、*S. cerevisiae*、*H. sapiens*，密码子表随包分发 |
| 多目标优化 | CAI 最大化 + GC 区间 + 限制酶位点 + 同聚物长度联合打分 |
| GC 窗口控制 | 默认 90 nt 窗口 / 30 nt 步长，避免局部 GC 尖峰 |
| 限制酶扫描 | 默认禁用 EcoRI、BamHI、HindIII、NotI、XbaI、XhoI、SalI、PstI、KpnI、SacI、NdeI、NheI、BglII、SmaI 共 14 种 |
| 翻译保真 | 优化后 CDS 翻译回蛋白与输入严格一致，并在运行时断言 |
| 可复现 | `--seed` 固定随机数生成器，同一参数得到同一 CDS |
| 批量处理 | 多记录 FASTA、目录批处理，输出逐条报告与汇总 CSV |
| 双模式 | `full` 多目标优化 vs `naive` 朴素频率法，便于对照 |
| 报告 | FASTA + JSON + CSV + 可读文本，含 GC 窗口曲线与位点明细 |
| Web 界面 | 参数面板、指标卡片、GC 曲线、下载按钮、朴素法对照 |

## 安装

要求 Python 3.10 及以上。

```bash
git clone https://github.com/Feiyu-1201/CodonOpt.git
cd CodonOpt
python -m pip install -e ".[web,dev]"
```

仅使用 CLI 与核心算法时，可直接安装：

```bash
python -m pip install -e .
```

依赖：Web 界面需要 `streamlit`、`pandas`、`matplotlib`；测试需要 `pytest`。完整环境见 `requirements.txt`。

## 快速开始

### 命令行

```bash
# 单条蛋白，E. coli，完整多目标优化
codonopt optimize -i examples/gfp.fasta -o outputs/gfp \
  --host e_coli --seed 42 --iterations 8000

# 多记录 FASTA / 目录批量，输出汇总 CSV
codonopt batch -i examples -o outputs/batch \
  --host s_cerevisiae --seed 7 --iterations 8000

# 朴素频率法对照
codonopt optimize -i examples/lysozyme.fasta -o outputs/naive \
  --method naive --host h_sapiens

# 查看内置宿主与限制酶
codonopt list-hosts
codonopt list-enzymes

# 等价模块入口
python -m codonopt optimize -i examples/gfp.fasta -o outputs/gfp
```

### Python API

```python
from codonopt import OptimizationConfig, optimize
from codonopt.seqio import read_proteins

protein = read_proteins("examples/gfp.fasta")[0]
result = optimize(
    protein.sequence,
    OptimizationConfig(host="e_coli", gc_low=0.40, gc_high=0.60,
                       seed=42, iterations=8000),
    name=protein.name,
)
print(result.metrics.cai, result.metrics.gc, result.metrics.site_total)
print(result.cds)
```

### Web 界面

```bash
codonopt web --port 8501
# 浏览器打开 http://127.0.0.1:8501
```

页面包含：宿主选择、GC 目标区间、限制酶多选、同聚物上限、随机种子、迭代预算、优化模式；运行后展示 CAI、GC、位点数、最长同聚物、运行时间等指标卡片，GC 窗口曲线，优化序列与 FASTA/JSON 下载。

## 参数说明

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `--host` | `e_coli` | 宿主：`e_coli`、`s_cerevisiae`、`h_sapiens`，或 `all` |
| `--method` | `full` | `full` 多目标优化；`naive` 朴素频率法；`all` 两者都跑 |
| `--profile` | `full` | 惩罚项组合：`full`、`cai_only`、`gc`、`gc_re`，用于消融实验 |
| `--gc-min` / `--gc-max` | `0.40` / `0.60` | GC 目标区间，可写小数或百分数（如 `40`、`60`） |
| `--enzymes` | `default` | 逗号分隔的酶名；`default` 为全部 14 种；`none` 关闭 |
| `--max-homopolymer` | `5` | 允许的最长同聚物长度 |
| `--seed` | `42` | 随机种子 |
| `--iterations` | `8000` | 模拟退火迭代预算 |
| `--window` / `--step` | `90` / `30` | GC 滑动窗口长度与步长（nt） |
| `--name` | 无 | 单条序列重命名 |

## 输出说明

每次运行在输出目录下生成：

```text
outputs/gfp/
├── optimized_sequences.fasta        # 全部优化 CDS（FASTA）
├── summary.csv                      # 汇总指标（每次运行重写）
├── sequences/
│   └── gfp_e_coli_full.cds.fasta    # 单条 CDS
└── reports/
    ├── gfp_e_coli_full.report.json  # 完整报告：参数、指标、窗口曲线、位点、收敛历史
    └── gfp_e_coli_full.report.txt   # 人可读报告
```

JSON 报告包含：

- `sequence`：输入蛋白与优化 CDS
- `run`：宿主、方法、种子、迭代数、运行时间、约束是否满足
- `codon_table`：Kazusa 物种、CDS/密码子数、下载日期、来源 URL
- `metrics`：CAI、GC、GC 窗口曲线、限制酶位点明细、同聚物
- `convergence`：每 50 次迭代的目标值与当前指标

CSV 摘要字段包括 `cai`、`gc`、`gc_in_range`、`restriction_sites_total`、`longest_homopolymer`、`runtime_s`、`constraints_satisfied` 等，便于统计分析。

## 算法简述

对每条蛋白序列，CodonOpt 在保持氨基酸序列不变的前提下搜索同义密码子组合。目标函数为：

```
J = CAI − w_gc·P_gc − w_win·P_win − w_re·N_re − w_hp·E_hp
```

其中 `P_gc` 为全局 GC 越界惩罚，`P_win` 为滑动窗口越界惩罚，`N_re` 为禁用限制酶位点数，`E_hp` 为同聚物超出上限的碱基数。默认权重为 `w_gc=4`、`w_win=2`、`w_re=4`、`w_hp=2`。

算法分两阶段：

1. **初始化**：按宿主密码子频率加权采样，得到初始 CDS。
2. **模拟退火 + 增量评估**：随机选择可同义替换的密码子，按 Metropolis 准则接受；CAI、GC、窗口、位点、同聚物均增量更新。温度从 0.05 几何降温到 0.0008。
3. **约束修复**：对残余位点/同聚物/GC 越界做贪心局部搜索，只在目标函数严格改进时接受。

最终 CDS 会再次翻译并与输入蛋白比对，不一致则抛出异常。

## 项目结构

```text
CodonOpt/
├── codonopt/
│   ├── codon_tables.py     # 标准遗传密码、Kazusa 表加载与校验
│   ├── seqio.py            # FASTA/纯文本解析、翻译、写出
│   ├── metrics.py          # CAI、GC 窗口、限制酶位点、同聚物
│   ├── constraints.py      # 14 种限制酶、位点扫描、惩罚函数
│   ├── optimizer.py        # 模拟退火、增量评估、约束修复
│   ├── report.py           # JSON/CSV/文本报告
│   ├── cli.py              # argparse CLI
│   ├── webapp.py           # Streamlit 界面
│   └── data/               # 内置密码子表与示例序列
├── tests/                  # pytest 测试
├── examples/               # 4 条真实蛋白（UniProt）
├── scripts/                # 数据下载、实验、绘图、复现脚本
├── results/                # 基准实验 CSV/JSON
├── figures/                # 论文图表
├── docs/                   # 额外文档
├── pyproject.toml
├── requirements.txt
├── LICENSE
└── README.md
```

## 测试

```bash
pytest -q
```

测试覆盖：三种宿主密码子表完整性、FASTA 多记录解析、翻译保真、CAI 边界、限制酶扫描、同聚物、优化结果约束满足、同种子复现、CLI 端到端、报告字段。测试全部通过后才会用于论文实验。

## 数据来源与可复现性

- 密码子使用表：Kazusa Codon Usage Database，GenBank Release 160.0（2007-06-15）快照；下载日期见各 CSV 头部注释与 `data/metadata.json`。
- 引用：Nakamura Y, Gojobori T, Ikemura T. Codon usage tabulated from international DNA sequence databases: status for the year 2000. *Nucleic Acids Research*, 2000, 28(1): 292.
- 示例蛋白：UniProt P42212（GFP）、P01308（人胰岛素前体）、P61626（人溶菌酶 C）、P02768（人血清白蛋白成熟肽）。
- 实验脚本 `scripts/run_experiments.py` 与日志 `run_log.txt` 记录完整命令、环境、随机种子与结果，可端到端复跑。

## License

MIT License，版权人 Qiu Yuxiang，详见 [LICENSE](LICENSE)。
