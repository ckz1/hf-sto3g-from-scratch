<h1 align="center">从零实现 H₂ RHF/STO-3G</h1>

<p align="center">
  <strong>一个可检查、面向教学的氢分子限制性 Hartree–Fock 实现。</strong>
</p>

<p align="center">
  <img alt="CI Python 3.9 和 3.14" src="https://img.shields.io/badge/CI%20Python-3.9%20%7C%203.14-3776AB?logo=python&logoColor=white" />
  <img alt="NumPy 和 SciPy" src="https://img.shields.io/badge/Numerics-NumPy%20%2B%20SciPy-4D77CF" />
  <img alt="pytest" src="https://img.shields.io/badge/Tests-pytest-0A9EDC?logo=pytest&logoColor=white" />
  <img alt="XeLaTeX" src="https://img.shields.io/badge/Docs-XeLaTeX-008080?logo=latex&logoColor=white" />
  <img alt="MIT 许可证" src="https://img.shields.io/badge/License-MIT-2EA44F" />
</p>

<p align="center">
  <a href="README.md">English</a> · <strong>简体中文</strong>
</p>

<p align="center">
  <a href="#为什么做这个项目">项目价值</a> ·
  <a href="#最小运行示例">快速开始</a> ·
  <a href="#测试与开发检查">测试</a> ·
  <a href="#验证">验证</a> ·
  <a href="#编译报告">报告</a>
</p>

项目将双电子自洽场计算背后的小型矩阵和积分表达式直接呈现出来，适合希望
从原初 Gaussian 积分一直跟踪到收敛轨道能量的学生、教师和读者。

> [!IMPORTANT]
> 当前实现专门面向两个原子、两个基函数的 H₂/STO-3G 问题，不是通用
> 量子化学程序。

---

## 为什么做这个项目

| 项目特点 | 实际价值 |
| --- | --- |
| **数值过程透明** | 矩阵规模小，公式和中间步骤便于逐项检查 |
| **范围明确诚实** | 聚焦双电子 RHF，不宣称支持通用分子或基组 |
| **复现上下文清晰** | 同时保留脚本、Notebook、中文报告、参考值和 Gaussian 对比资料 |
| **工程检查可执行** | 提供回归测试、静态检查、CI 配置、UTF-8/LF 规则和明确的已知失败 |

## 已实现功能

- 归一化原初 Gaussian 的重叠、动能、核吸引和双电子积分；
- STO-3G 收缩基下的重叠矩阵、核心 Hamiltonian 和双电子积分张量；
- 对称正交化、密度矩阵与 Fock 矩阵构造，以及 Roothaan–Hall 自洽迭代；
- 不同 H–H 键长下的轨道能量和总能量扫描；
- 探索性 Jupyter Notebook、中文 LaTeX 报告和已有参考/验证资料；
- 数值回归、入口程序、Notebook 结构和文档资源的自动化测试。

## 计算流程

```mermaid
flowchart LR
    A["H₂ 几何结构<br/>STO-3G 基组"] --> B["一电子与双电子积分"]
    B --> C["S、H_core 与 TEI"]
    C --> D["构造并变换 Fock 矩阵"]
    D --> E["求解 Roothaan–Hall 方程"]
    E --> F["更新密度矩阵与 G 矩阵"]
    F --> G{"max |Δε| ≤ 10⁻⁶？"}
    G -- "否" --> D
    G -- "是" --> H["收敛的 SCF 状态"]
    H --> I["轨道能量"]
    H --> J["电子能量 + 核间排斥能"]
    J --> K["可选的总能量扫描"]
```

## 技术栈与项目形态

- Python、NumPy 和 SciPy：核心计算；
- Matplotlib：总能量曲线；
- Jupyter：探索性 Notebook；
- XeLaTeX、`ctex` 和 BibTeX：中文报告；
- pytest 和 Ruff：开发检查；
- GitHub Actions：Python 持续集成。

当前仓库是一组可直接执行的脚本，不是可通过 `pip install .` 安装的 Python
包。`requirements.txt` 是当前 pip 依赖清单，尚未锁定版本。Notebook 元数据
记录了 Python 3.9.1/3.9.2；CI 配置覆盖 Python 3.9 和 3.14，但尚未声明更广泛
的正式支持版本范围。

Gaussian 09 只出现在已有验证资料中，不是运行 Python 实现或自动化测试的依赖。

---

## 安装

请从仓库根目录执行命令。

Windows PowerShell：

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

POSIX shell：

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

## 最小运行示例

```powershell
python .\main.py
```

`main.py` 调用核心实现，分别计算 `2.0` 和 `1.4 a.u.` 的 H–H 键长。
当前运行输出为：

```text
[[-0.46647552  0.        ]
 [ 0.          0.42092598]]
[[-0.57820294  0.        ]
 [ 0.          0.67026677]]
```

末位数字可能随数值环境略有差异。

## 其他运行方式

轨道能量扫描：

```powershell
python .\scf_orbital_energies.py
```

脚本先计算 `R = 1.3459 a.u.`，随后打印已提交参考网格中 16 个键长的轨道能量。

总能量扫描和绘图：

```powershell
python .\scf_total_energy.py
```

脚本打印 `R = 1.3459 a.u.` 处的总能量，扫描更密的键长网格，将
`E_tot_dense_scan.pdf` 写入进程当前工作目录，并调用 Matplotlib 交互显示。
无图形界面的 PowerShell 环境可执行：

```powershell
$env:MPLBACKEND = "Agg"
python .\scf_total_energy.py
```

打开 Notebook：

```powershell
jupyter notebook .\notebooks
```

使用 **Run All** 前请阅读
[Notebook 状态与执行说明](notebooks/README.md)。

---

## 测试与开发检查

安装开发依赖：

```powershell
python -m pip install -r requirements-dev.txt
```

执行检查：

```powershell
python -m compileall -q integral_scf.py integral_scf_class_based.py main.py scf_orbital_energies.py scf_total_energy.py tests
python -m ruff check .
python -m pytest
```

测试套件有一个针对 `R = 100.0 a.u.` 的严格预期失败（`xfail`），用于记录
已知数值缺陷，不能把它视为验证通过。CI 执行 Python 检查，但不会运行所有
Notebook，也不会安装完整 TeX 发行版。

## 验证

[`validation/`](validation/README.md) 保存 16 点轨道能量 CSV、Gaussian 输入、
已有 Gaussian 09 Rev. E.01 优化输出、格式化 checkpoint、截图和人工对比记录。

测试和现有资料记录了以下可验证事实：

- 积分矩阵具有预期形状和置换对称性；
- `R = 1.4` 与 `2.0 a.u.` 的轨道能量复现当前基线；
- 参考网格前 15 行与四位小数参考值的误差不超过
  `5.5 × 10⁻⁵ Hartree`；
- Gaussian 优化日志记录的平衡键长为 `0.7122 Å`
  （约 `1.3459 a.u.`），RHF/STO-3G 总能量为
  `−1.11750588516 Hartree`。

在 `R = 100.0 a.u.` 处，当前 SCF 结果与参考值明显不一致。

## 编译报告

报告包含中文，应使用 XeLaTeX 构建：

```powershell
Set-Location .\docs\H2_RHF_STO-3G
latexmk -xelatex main.tex
```

命令会把生成且被 Git 忽略的 PDF 写入
`docs/H2_RHF_STO-3G/main.pdf`。当前源文件在已测试的 TeX Live 环境中可生成
16 页 PDF，同时保留少量已记录的非致命警告。详见
[报告构建与复现说明](docs/H2_RHF_STO-3G/README.md)。

---

## 目录结构

```text
.
├─ .github/workflows/ci.yml       # Python CI
├─ tests/                         # 回归与烟雾测试
├─ notebooks/                     # 探索性计算 Notebook
├─ docs/
│  ├─ H2_RHF_STO-3G/             # 中文 LaTeX 报告与图片
│  └─ references/                 # 待复核的参考文档
├─ validation/                    # 参考 CSV 与 Gaussian 资料
├─ integral_scf.py                # 核心积分和 SCF 实现
├─ main.py                        # 两个几何结构的最小示例
├─ integral_scf_class_based.py    # 输出详细信息的类式替代实现
├─ scf_orbital_energies.py       # 轨道能量扫描
├─ scf_total_energy.py            # 总能量扫描与绘图
├─ pyproject.toml                 # pytest 与 Ruff 配置
├─ requirements.txt              # 运行和 Notebook 依赖
├─ requirements-dev.txt          # 开发检查依赖
├─ CONTRIBUTING.md
├─ LICENSE.txt
├─ README.md
└─ README-zh.md
```

根目录 Python 文件保持原位，因为入口程序、同目录导入、文档和历史脚本依赖
当前路径。只有在单独规划兼容方案并处理导入副作用后，才适合迁移到 `src/`。

---

## 已知限制

- SCF 循环没有最大迭代次数、阻尼/DIIS、密度或总能量收敛判据；
- `R = 100.0 a.u.` 处的简并、轨道占据和现有收敛判据共同产生错误结果；
- `main.py`、`integral_scf_class_based.py`、`scf_orbital_energies.py` 和
  `scf_total_energy.py` 在模块导入时直接执行计算；总能量模块还会写出图片；
- 多个历史脚本重复实现积分和 SCF 流程，部分类式版本在双电子积分中使用模块
  全局基组和坐标数组；
- 实现硬编码为两个氢原子、两个收缩基函数、每个收缩函数三个原初函数以及
  一个占据空间轨道；
- Notebook 保留未完成单元、非线性执行顺序和历史错误输出；
- 报告中的代码是历史副本，不会自动与根目录 Python 文件同步；
- 依赖未锁定，项目没有可发布的 Python 包或锁文件。

## 贡献

开发环境、检查命令、数值变更要求和文档规则见
[`CONTRIBUTING.md`](CONTRIBUTING.md)。

---

## 许可证与公开发布检查

仓库包含 [MIT 许可证](LICENSE.txt)。该许可证不会覆盖第三方参考文档、截图
或专有程序输出中可能存在的其他权利。
