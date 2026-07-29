# H₂ RHF / STO-3G from scratch

简体中文 | [English](README.en.md)

这是一个教学型、从零实现的 H₂ / STO-3G 限制性闭壳层
Hartree–Fock（RHF）项目。项目包含一电子与双电子积分、Roothaan 方程和
SCF 迭代的 Python 实现，并提供键长扫描、探索性 Jupyter Notebook、
中文 LaTeX 报告，以及基于 Szabo 教材和 Gaussian 09 的验证资料。

当前实现专门面向两电子、两个基函数的 H₂ / STO-3G 算例，不是通用量子化学程序。

## 项目内容

- 计算重叠积分、动能积分、核吸引积分和双电子积分；
- 构造重叠矩阵、核心 Hamiltonian、密度矩阵和 Fock 矩阵；
- 迭代求解 Roothaan–Hall 方程；
- 扫描不同 H–H 键长下的轨道能量和总能量；
- 使用 Notebook 记录理论推导、绘图和探索性计算；
- 使用中文 LaTeX 报告汇总理论、程序和验证结果；
- 保存 Gaussian 09 输入、已有输出、参考数据和人工对比资料。

## 技术栈

- Python、NumPy、SciPy、Matplotlib
- Jupyter Notebook
- XeLaTeX、`ctex`、BibTeX
- Gaussian 09（仅用于已有验证资料，不是运行 Python 代码的依赖）

Notebook 元数据记录了 Python 3.9.1/3.9.2，但项目目前没有声明或系统测试
支持的 Python 版本范围。`requirements.txt` 仅列出直接依赖，未锁定版本。

## 目录结构

```text
.
├─ .gitignore
├─ README.md
├─ README.en.md
├─ requirements.txt
├─ main.py
├─ integral_scf.py
├─ integral_scf_class_based.py
├─ scf_orbital_energies.py
├─ scf_total_energy.py
├─ notebooks/
│  ├─ compare_reference_orbital_energies.ipynb
│  ├─ electron_integral_hf_scf.ipynb
│  └─ electron_integral_hf_scf_comparison.ipynb
├─ docs/
│  ├─ H2_RHF_STO-3G/
│  │  ├─ main.tex
│  │  ├─ ref.bib
│  │  └─ figures/
│  └─ references/
│     └─ szabo_appendix_a_1s_primitive_gaussian_integrals.pdf
├─ validation/
│  ├─ h2_sto3g_orbital_energies.csv
│  ├─ H2_OPT_STO_3G.gjf
│  ├─ H2_OPT_STO_3G.log
│  ├─ H2_OPT_STO_3G.fchk
│  ├─ H2_ENE_STO_3G.gjf
│  └─ 图片和人工对比记录
└─ .vscode/
   └─ settings.json
```

主要文件职责：

| 路径 | 作用 |
| --- | --- |
| `integral_scf.py` | `main.py` 使用的核心积分与 SCF 实现 |
| `main.py` | 在 2.0 和 1.4 a.u. 键长下运行两个最小示例 |
| `integral_scf_class_based.py` | 输出详细中间矩阵的类式替代实现 |
| `scf_orbital_energies.py` | 在参考键长网格上扫描并打印轨道能量 |
| `scf_total_energy.py` | 扫描总能量并生成势能曲线 |
| `notebooks/` | 推导、绘图和探索性计算快照 |
| `docs/` | 中文报告、报告图片和教材参考资料 |
| `validation/` | Gaussian 资料、参考 CSV、截图和人工对比记录 |

## 安装

在 Windows PowerShell 中可执行：

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

## 运行

### 最小示例

```powershell
python .\main.py
```

该命令调用 `integral_scf.py`，分别计算 H–H 键长为 2.0 和 1.4 a.u.
时的轨道能量。

### 轨道能量扫描

```powershell
python .\scf_orbital_energies.py
```

脚本首先计算 `R = 1.3459 a.u.`，随后打印 16 个参考键长
（0.6–100.0 a.u.）上的轨道能量。脚本目前没有命令行参数。

### 总能量扫描

```powershell
python .\scf_total_energy.py
```

脚本计算 `R = 1.3459 a.u.` 处的总能量，并扫描一组键长生成势能曲线。
`E_tot_dense_scan.pdf` 会写入运行命令的当前工作目录，随后调用 Matplotlib
显示图窗；它不会自动写入报告的 `figures/` 目录。

### Notebook

```powershell
jupyter notebook .\notebooks
```

Notebook 中的 `savefig(...)` 使用相对路径，因此重新运行后文件的落点取决于
Jupyter 服务器和内核的当前工作目录。

## 编译 LaTeX 报告

中文报告应使用 XeLaTeX。请从报告目录执行构建，以便正确解析 `ref.bib`
和 `figures/` 的相对路径：

```powershell
Set-Location .\docs\H2_RHF_STO-3G
latexmk -xelatex main.tex
```

如果环境没有 `latexmk`，可按项目当前的 BibTeX 写法执行：

```powershell
xelatex main.tex
bibtex main
xelatex main.tex
xelatex main.tex
```

报告可以构建为 16 页 PDF，但当前仍有少量弃用提示和轻微的
`Overfull \hbox` 警告。

## 验证资料

`validation/` 保存 Gaussian 09 Rev. E.01 的输入与已有输出、Szabo 参考轨道
能量 CSV、截图和人工对比记录。现有优化日志正常结束，记录的平衡键长为
0.7122 Å（约 1.3459 a.u.），RHF/STO-3G 总能量为
−1.11750588516 Hartree。

参考网格前 15 个键长的轨道能量与当前脚本结果误差不超过约
`5.5 × 10⁻⁵ Hartree`。在 `R = 100.0 a.u.` 处，当前脚本结果与参考值明显
不一致，该点应视为未解决的数值问题，而不是有效验证结果。

`H2_ENE_STO_3G.gjf` 没有对应的输出日志，二进制 `.chk` 文件也未包含在项目中，
因此验证目录不是每次原始 Gaussian 运行的完整归档。

## 已知限制

- `R = 100.0 a.u.` 处存在由简并、轨道占据和收敛判据共同暴露的数值问题；
- `scf_total_energy.py`、`scf_orbital_energies.py`、
  `integral_scf_class_based.py` 和 `main.py` 含有模块级执行代码，导入时可能
  触发计算、打印、绘图或文件写入；
- 多个 Python 文件重复实现积分和 SCF 流程，部分版本的双电子积分仍依赖
  模块全局的基组和坐标变量；
- SCF 循环尚未提供最大迭代数、阻尼/DIIS、密度或总能量收敛判据；
- 三个 Notebook 是探索性快照，不保证能够通过“全部运行”从头无错执行，
  其中保留了未完成代码和历史错误输出；
- 报告中嵌入的大段代码不会自动与当前 Python 源文件同步；
- 项目尚无自动化测试、持续集成和依赖锁定文件。

Notebook 的历史 traceback 和 Gaussian 日志保留了旧的本地路径、用户名、
主机名和执行日期。公开发布仓库前，请先人工审查这些元数据。

## 编码

项目文本文件使用 UTF-8。中文 LaTeX 报告应优先使用 XeLaTeX 或 LuaLaTeX，
不要使用 `pdflatex` 直接编译。

## 许可证

本项目目前尚未声明开源许可证。
