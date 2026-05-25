# 拟一维收缩-扩张喷管流动 CFD 仿真

本工程使用 MATLAB 完成收缩-扩张喷管内拟一维可压缩流动数值模拟，使用 Python 后处理生成科研图件，并使用 LaTeX 生成中文期刊论文和 Beamer 项目汇报 PPT。

## 项目结构

```text
.
├── run_quasi1d_nozzle_cfd.m        # 主仿真脚本
├── quasi1d_nozzle_solver.m         # 有限体积求解器
├── quasi1d_exact_solution.m        # 等熵解析解
├── run_grid_study.m                # 网格无关性分析
├── plot_nozzle_science.py          # Python 后处理绘图
├── results/                        # 仿真数据和图件
├── paper/                          # 中文期刊论文 tex/pdf
└── slides/                         # Beamer 汇报 PPT tex/pdf
```

## 运行方法

在 MATLAB 当前目录切换到本文件夹后运行：

```matlab
run_quasi1d_nozzle_cfd
```

也可以在命令行中运行：

```powershell
matlab -batch "run('D:/DeskTopProjects/xielinf/run_quasi1d_nozzle_cfd.m')"
```

运行网格无关性分析：

```powershell
matlab -batch "run('D:/DeskTopProjects/xielinf/run_grid_study.m')"
```

## 物理模型

喷管面积分布为：

```text
A(x) = 1 + 2.2(x - 1.5)^2,  0 <= x <= 3
```

求解的控制方程为守恒形式拟一维 Euler 方程：

```text
d(rho A)/dt + d(rho u A)/dx = 0
d(rho u A)/dt + d((rho u^2 + p)A)/dx = p dA/dx
d(rho E A)/dt + d(u(rho E + p)A)/dx = 0
```

其中：

```text
E = e + u^2/2
p = (gamma - 1) rho e
gamma = 1.4
R = 287 J/(kg K)
```

## 数值方法

程序采用有限体积离散和显式时间推进：

- 对流通量使用 Rusanov/Lax-Friedrichs 数值通量。
- 时间步长由 CFL 条件确定。
- 入口给定总压和总温，出口按设计背压处理。
- 同时计算等熵面积-马赫数解析解，用于和 CFD 结果对比。

## MATLAB 输出文件

运行后结果会保存到 `results` 文件夹：

- `flow_variables.png`：马赫数、静压、静温、密度分布及解析解对比。
- `overview.png`：喷管面积、残差历史、质量流量和马赫数误差。
- `velocity_and_normalized.png`：速度分布和归一化流动变量。
- `nozzle_solution.csv`：所有网格点的 CFD 与解析解数据。
- `grid_study.csv`：网格无关性分析结果。
- `summary.txt`：网格数、迭代步数、残差、出口马赫数等摘要。

## Python 后处理

完成 MATLAB 仿真后运行：

```powershell
python plot_nozzle_science.py
```

该脚本读取 `results/nozzle_solution.csv`，并在 `results/scienceplots` 中输出 PDF、PNG 和 TIFF 三种格式：

- `fig1_flow_variables.*`：双栏四子图，对比 CFD 和等熵解析解。
- `fig2_conservation_error.*`：质量流量守恒和误差分布。
- `fig3_compact_profile.*`：单栏紧凑型喷管流动剖面图。

绘图设置采用 serif 字体、数学字体、内向刻度、上下左右边框刻度、色盲友好配色和 600 dpi 输出。

## 论文与汇报材料

已生成中文期刊论文式稿件：

```text
paper/nozzle_cfd_paper.tex
paper/nozzle_cfd_paper_final.pdf
```

重新编译论文：

```powershell
cd paper
xelatex -interaction=nonstopmode -halt-on-error -jobname=nozzle_cfd_paper_final nozzle_cfd_paper.tex
xelatex -interaction=nonstopmode -halt-on-error -jobname=nozzle_cfd_paper_final nozzle_cfd_paper.tex
```

已生成 Beamer 项目汇报 PPT：

```text
slides/nozzle_cfd_beamer.tex
slides/nozzle_cfd_beamer.pdf
slides/nozzle_cfd_speaker_notes.md
```

重新编译 PPT：

```powershell
cd slides
xelatex -interaction=nonstopmode -halt-on-error nozzle_cfd_beamer.tex
xelatex -interaction=nonstopmode -halt-on-error nozzle_cfd_beamer.tex
```

PPT 当前标题为：

```text
拟一维收缩–扩张喷管流动的 CFD 仿真
有限体积求解、等熵解验证与Python后处理
```

逐页汇报讲稿位于 `slides/nozzle_cfd_speaker_notes.md`。讲稿与 26 页 PPT 一一对应，每页末尾包含 `【翻页】` 提示，最后一页为 `【结束】`，建议汇报时长为 12-18 分钟。

## 关键交付物

- `results/nozzle_solution.csv`：基准网格完整数值数据。
- `results/grid_study.csv`：网格无关性分析数据。
- `results/scienceplots/fig1_flow_variables.pdf`：流动变量对比图。
- `results/scienceplots/fig2_conservation_error.pdf`：守恒性和误差图。
- `results/scienceplots/fig3_compact_profile.pdf`：紧凑剖面图。
- `paper/nozzle_cfd_paper_final.pdf`：中文论文 PDF。
- `slides/nozzle_cfd_beamer.pdf`：项目汇报 PDF。
- `slides/nozzle_cfd_speaker_notes.md`：逐页汇报讲稿。

## 本次运行结果

本次验证运行收敛到：

```text
Iterations: 3108
Final residual: 4.965579e-08
Max Mach (CFD): 3.1840
Exit Mach (CFD): 3.1840
Exit Mach (Exact): 3.3590
```

网格无关性分析结果：

```text
N=61:  L2 Mach error = 0.1440, Mass-flow CV = 0.1001
N=121: L2 Mach error = 0.0755, Mass-flow CV = 0.0497
N=241: L2 Mach error = 0.0387, Mass-flow CV = 0.0248
```

数值结果整体呈现典型收缩-扩张喷管加速规律：入口亚音速，喉部附近达到声速，扩张段进入超音速并持续加速；静压、静温和密度沿程下降。

## 开源许可证

本项目采用 MIT License 开源，详见 `LICENSE`。
