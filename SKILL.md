---
name: "course-material-tex"
description: "课程资料 TeX 工程规范：目录与命名、组卷与配图命令、排版与宏规定、题解编辑标准、审校清单与提交约定。"
metadata:
  short-description: "课程资料 TeX - 工程规范与题解标准"
---

# 课程资料 TeX 工程规范

本文是本仓库唯一的规范来源：新增题源、改动宏、绘制配图、审阅题解，都以这里为准。

## 0. 工程概况

- `exam/`、`homework/`：按课程、教师分层存放题源；题目与解答写在同一文件，解答是否显示由编译开关决定。
- 配图以 PDF 随源码入库，生成脚本与输入数据同目录存放。
- `example/`：已编译的题目版与解析版 PDF，供直接阅读。
- `material/`：讲义与复习资料。

## 1. 目录与命名

### 1.1 目录树

```
exam/<课程>/<教师>/<卷名>.tex          试卷与解答
homework/<课程>/<教师>/<作业名>.tex    作业与解答
exam|homework/<课程>/<教师>/figures/   配图：成品 .pdf、生成脚本 .py、数据 .csv/.json
exam|homework/<课程>/<教师>/data/      脚本的输入数据
exam|homework/<课程>/<教师>/programs/  绘图脚本的落脚点
example/                               已编译示例 PDF
material/                              讲义与复习资料
compile.py  preamble.tex  preamble.py
```

`preamble.tex`、`preamble.py`、`compile.py` 只有根目录一份，课程目录下不得出现同名副本。

### 1.2 命名

| 内容 | 格式 | 示例 |
|------|------|------|
| 试卷 | `<课程>-<教师>-<年份><学期>-<类型>.tex` | `电动力学-slj-25秋-期末.tex` |
| 模拟题 | `<课程>-<教师>-模拟题<N>-<期中\|期末>.tex` | `固体物理学-lj-模拟题2-期末.tex` |
| 作业 | `第<N>次作业.tex` | `第3次作业.tex` |
| 配图 | `<所属卷名>-fig<NN>.pdf` | `量子力学-wf-23秋-期中-fig01.pdf` |
| 生成脚本 | 与所产配图同名 `.py` | `quantum_bound_states.py` |
| 数据 | 与所产配图同名 `.csv` 或 `.json` | `第7次作业-fig01.csv` |

- 年份两位，学期写 `春`/`秋`，类型写 `期中`/`期末`/`免修考`/`样题`。
- 模拟题序号在前、时段在后（`模拟题2-期末`），不写 `模拟题-期末2`。
- 教师目录名即文件名中的 `<教师>` 字段；统考写 `common`，免修考写 `EX`。
- `\heading{...}` 与该文件 stem 一致；教师名含 `&` 时写成 `\&`。
- 同一位教师同一时段只留一份文件。合并同类课程（例如荣誉课并入同名课程）时，与已有文件重号的模拟题顺延编号，并在正文 `\heading` 同步改号。
- 文件名不带设备名、日期、副本后缀；同一份题不允许以不同文件名重复入库。

### 1.3 单份题源的结构

每个 `.tex` 是被 `\subimport` 引入的片段，首行只能是 `\heading{...}`：

```latex
\heading{电动力学-slj-25秋-期末}

\begin{question}
  题面，需要分问时用 enumerate。
  \begin{enumerate}
    \item 第一小问
    \item 第二小问
  \end{enumerate}
  \begin{solution}
    \begin{enumerate}
      \item 第一小问的解答
      \item 第二小问的解答
    \end{enumerate}
  \end{solution}
\end{question}
```

- 片段内禁止 `\documentclass`、`\input{preamble.tex}`、`\begin{document}`、`\end{document}`，也不要自行切换 `\ShowSolutions`：这些由 `compile.py` 生成的卷首统一提供。
- `\end{solution}` 必须写在 `\end{question}` 之前。
- `question` 不接受可选标题；题号由环境从 1 连续生成，不沿用教材编号，也不写 `\setcounter{question}`。

## 2. 环境与命令

### 2.1 依赖

- TeX Live 2024 或 MacTeX，XeLaTeX 编译；需含 `ctex`、`xeCJK`、Fandol、`fontspec`、`unicode-math`、Latin Modern Roman/Math、`amsmath`、`mathtools`、`enumitem`、`tcolorbox`、`tikz`、`pgfplots`、`standalone`、`import`、`siunitx`、`dsfont`、`wasysym`、`calc`、`needspace`、`titlesec`、`fancyhdr`、`lastpage`、`totcount`、`fancyvrb`。
- Python 3.10 以上；绘图另需 `numpy`、`scipy`、`matplotlib`：`python -m pip install -r requirements.txt`。
- 非标准安装位置可用环境变量 `XELATEX` 指定编译器路径。

### 2.2 组卷

`compile.py` 把所选题源拼成一份卷子，产物写入 `build/`，并在根目录回写 `main.tex`（中间文件，不入库）。

- 题源按 `<课程>/<教师>` 分组连续输出：目录与正文依次为课程、题目；不单独设教师标题或教师目录层级。题目显示标题与页眉自动带课程名和教师前缀（如 `量子场论-yzh-第1次作业`），`\heading{...}` 只写学科内容名（如 `第1次作业`）。

| 参数 | 作用 |
|------|------|
| `-m exam\|homework` | 题源类型；省略则交互询问 |
| `-c N [N ...]` | 按交互列表中的课程序号选课 |
| `-f C.N [C.N ...]` | 选到具体某份（第 C 门课的第 N 份） |
| `-a q\|s\|b` | 只出题目、只出解答、两版都出（默认 `b`） |
| `--toc` / `--no-toc` | 强制加/不加目录；默认加 |
| `-o NAME` | 输出名，默认 `compiled` |
| `--no-open` | 编译后不打开 PDF |

```bash
python compile.py                                  # 全交互：模式、课程、答案版、目录、输出名
python compile.py -m exam -c 5 --no-open            # 第 5 门考试课，题目版 + 解析版
python compile.py -m homework -c 3 -f 3.2 -a s --no-open
python compile.py -m exam -c 1 2 3 -o 期中合集 --no-toc --no-open
```

产物在 `build/`：默认 `-a b` 出 `<输出名>-questions.pdf` 与 `<输出名>-solutions.pdf`；指定 `-a q` 或 `-a s` 时只出一版，文件名就是 `<输出名>.pdf`。

### 2.3 重建示例 PDF

```bash
python example/update-example.py
```

按课程逐门编译题目版与解析版，写入 `example/<课程>往年题-题目.pdf`、`-解析.pdf`（作业为 `<课程>作业题-*`）。脚本用 `git diff` 判断受影响的课程，只重编这些课程；`preamble.tex` 有改动或无法取得变更列表时全量重建。示例 PDF 必须来自当轮源码，不得沿用旧文件。

### 2.4 配图与独立编译

每个配图脚本都能单独运行：产物路径、配套数据与公共样式都由脚本按自身位置解析，与当前工作目录无关。个别脚本的输入来自仓库之外（如外部 ROOT 程序的文本输出），执行时按 `--help` 给出路径即可。

```bash
python exam/<课程>/<教师>/figures/<脚本名>.py
```

以 `.tex` 单独保存的 TikZ 图直接用 `xelatex` 编译，跑两遍让引用收敛；写在题源里的 `tikzpicture` 跟随正文一起编译。

题源 `.tex` 是片段，不能单独编译；要出整卷必须经 `compile.py`——它拼出 `main.tex` 再调用 XeLaTeX。

## 3. 内容规范

目标：题解应像**优秀考生在答卷上写出的正式解答**——有问必答、分点对应、结论就地突出；推导不跳步、条件不漏项；文字无废话、答案不重复；题外不扩展。

### 3.1 直接作答，不设小标题

- 解答正文不出现 `\paragraph`、`\subsubsection`、`\textbf{思路：}`、`\textbf{分析：}`、`\textbf{方法一：}`、`\textbf{结论：}` 等标题。
- 单问复杂题直接分自然段，靠逻辑转折组织，不按"思路—代入—化简—结果"的模板切块。
- 只有题目明确要求"分别用两种方法"时才分方法，不自行添加第二种解法。

### 3.2 逐问对应，答案只出现一次

- 题干有小问时，解答用同序 `enumerate` 逐项回答，数量与顺序一致；只有一问的题不加列表。
- 每问的核心结论写在对应小问推导结束处，必要时用一次 `\boxed{}` 就地框出；判断、存在性、证明类用一句明确结论即可。
- 禁止"综上""最终答案"再抄一遍同一公式；禁止先用显示公式给出结果、紧接着原样再框一次。要突出就把原先那一式改成带框形式。
- 条件、定义域、分支、归一化、量纲中属于结论的部分，写在结论所在位置，不留在数段以前。

### 3.3 推导完整，条件齐全

- 积分写清变量代换、Jacobi 因子、上下限、分部积分的边界项、收敛条件；矩阵、指标缩并、Wick 收缩、对称性因子、基变换、微分方程、变分、配分函数等非平凡步骤列出可复算的中间等式。
- 不以"显然""易得""整理得"替代本课程真正复杂的运算；不把答案正确当作过程正确，逐个检查符号、常数因子、测度、共轭与厄米性、对易关系、边界项。
- 除法、开根、取对数、求逆、对角化、级数交换、积分号下求导都要检查合法性并讨论参数区间、临界值、端点与稳定性；不得除掉零模或漏掉退化分支。
- 合法的无解、发散、空集、零模、不稳定分支必须保留并证明，不能为了结果好看而删掉真实存在的情形。
- 证明题须确认所证命题与题干一致，并交代必要的边界条件与假设；局部守恒与积分守恒、必要与充分、解析与近似不得混用。
- 符号验算、量纲检查、极限退化属于内部审校手段，只有题干要求或它是证明环节时才写进正文。

### 3.4 该删与该补

- 删：教学套话、动机渲染、泛泛总结、题外推广、"教材习题 X.Y"式出处、"前一版存在错误"式自我说明、错误试算与重复验算、没有新增信息的量纲检查。
- 补：被"解得"跳过的关键代数与积分、缺失的适用条件、缺失的中间结论。
- 不以缩短篇幅为目标，也不设"不得超过原文 N 倍"的机械上限；不同难度的题允许篇幅自然不同。

### 3.5 题干补全的边界

- 缺失或不足的题干，可依据现有解答、图形、相邻条件与明确的应用场景补成完整、自洽、可独立求解的教学题：对象、参数范围、边界条件、所求量写清。
- 补写内容不得冒充为经核验的原卷原文；重构依据记录在工程之外的审校台账里，教学正文不留"待补""待核"缺口。
- 不删题、不重排题号；明显的单位、符号、数值错误就地改正。

### 3.6 语言

- 题干与解答的自然语言一律中文；图内使用统一的英文技术标注，符号与单位在中文题干或图注中定义。
- 数学符号、代码标识符、必要的标准缩写保留其技术含义。
- 不保留"编者的话""题目回忆提示""评注"等编务说明。

## 4. 排版与宏

公共环境与命令全部定义在 `preamble.tex`，题源内不得重复定义。

### 4.1 数学常数

| 命令 | 错误写法 | 命令 | 错误写法 |
|------|----------|------|----------|
| `\ee^{x}` | `e^{x}` | `\ii` | `i`、`\mathrm{i}` |
| `\dd x` | `dx`、`\mathrm{d}x` | `\E[X]` | 裸 `E[X]` |

- `\ee`：指数函数用；元电荷 `e^2`、`eB` 不替换。
- `\ii`：虚数单位用；下标 `_i`、`\psi_i` 不替换。
- `\dd`：微分用且不接可选参数——`\dd x`、`\dd^{3}x`、`\dd\bigl[f(x)\bigr]`；作为变量名（`d=2r`）不替换。
- `\E`：统计期望用；物理能量不替换。

### 4.2 符号与字体

- 拉丁向量 `\mathbf{...}`，希腊向量 `\boldsymbol{...}`；字体按主体符号判定，不因带希腊下标而切换。
- 笛卡尔单位矢量写 `\hat{\mathbf{x}}`、`\hat{\mathbf{y}}`、`\hat{\mathbf{z}}`；矩阵与列向量转置写 `^{\mathsf T}`，只用于真正表示转置的场合。
- 命名下标用正体：`\mu_{\mathrm{B}}`、`E_{\mathrm{F}}`、`k_{\mathrm{F}}`；真实变量与指标保留斜体。
- 分式用 `\frac`、`\tfrac`，禁止 `\over`；正体标签用 `\mathrm{...}`，禁止 `\rm`。
- 偏导直接写 `\frac{\partial f}{\partial x}`；梯度算符写 `\nabla`；玻尔兹曼常数 `\kB`；真空介电常数 `\epsilon_0`。
- 已有公共宏：`\ket`、`\bra`、`\braket`（双参）、`\mel`（三参）、`\Var`、`\Cov`、`\Tr`、`\diag`、`\erf`、`\sinc`、`\argmin`、`\argmax` 等；不引入 `physics`、`statmath` 的重叠语法，不在题源另造别名。
- 约化矩阵元保留双竖线，Weyl 旋量保留各自的角括号/方括号，群生成关系与条件平均不得改成 Dirac 记号。

### 4.3 公式与分页

- 行内不堆叠多层 `\frac`、连串根式、宽矩阵与长求和；确需复杂表达式就转为行间公式，但也不把每个简单式子单独成行。长定义、独立结果、多行等式链与含矩阵/积分/求和的式子，即使原稿写在 `\(...\)` 中，也应改为行间公式。
- 多步变形用 `align`/`aligned`，在同一等号列对齐；一行放得下就不强行断行，超宽时在逻辑断点处换行，不让等号或运算符悬空。
- 公式编号只给被后文引用的式子；删除模板化编号与重复 `\label`，引用必须落在实际小问上。
- 不用全局缩小字号、`\small` 或极小图例去掩盖排版拥挤。
- 表格留白统一由 `preamble.tex` 控制：`tabular`/`longtable` 内 `\arraystretch=1.25`、`\extrarowheight=1pt`、`\tabcolsep=7.5pt`，booktabs 上下规则间距 `0.6ex`，表格前后留 `0.6em` 垂直间距（`longtable` 用 `\LTpre/\LTpost`）。题源不再局部收紧行距或列距；不要用 `@{}` 去掉有竖线表格的内边距。

### 4.4 统计分位数

统一采用**下侧累积概率**：`q_p` 满足 `P(X ≤ q_p) = p`，`0 < p < 1`。卡方与 t 分位数写 `\chi^2_{\nu,p}`、`t_{\nu,p}`（先自由度、后概率）；F 分位数写 `F_{\nu_1,\nu_2;p}`（先两个自由度，再以下侧概率分号分隔）。上尾显著性水平 `\alpha` 用下侧概率 `1-\alpha`，双侧等尾用 `\alpha/2` 与 `1-\alpha/2`。改写旧记号要核对尾部含义，保留原数值与检验结论。

### 4.5 列表、选项与填空

| 层级 | 标号 |
|------|------|
| 1–4 | 全部 `(a)` `(b)` `(c)` |

```latex
\begin{choiceoptions}[2]      % 选择题选项，双栏
  \optionitem{选项一}
  \optionitem{选项二}
\end{choiceoptions}

\blank                        % 填空，公共宽度 2cm，不接参数
```

始终用环境自动编号：禁止手写 `(1)`、`(a)`、`①`、`\item[(a)]`、`start=4`。小问数量在题干与解答中必须相等。算法题的待填表达式统一写 10 个下划线，不改动 `__init__` 等有效标识符。

### 4.6 图、代码与答案框

```latex
\pyfig[0.72\linewidth]{figures/量子力学-wf-23秋-期中-fig01.pdf}{图注}
\ansmath{E=mc^2}          \anstext{正确答案}

\begin{ttbox}  ...  \end{ttbox}      % 通用代码，需转义 _ & { }
\begin{codebox} ... \end{codebox}    % 算法/伪代码，verbatim
\begin{pycode} ... \end{pycode}      % Python，verbatim + 行号
```

图必须与题目物理一致、尺度与箭头规范、标签无遮挡，插在相关题解附近；图内不堆冗余说明，图注只写必要参数。图内标签与解答文字使用的记号必须同一套。

### 4.7 TikZ 与 Feynman 图

能画则优先 TikZ，仅复杂几何或照片改用 `\pyfig`。全库样式已在 `preamble.tex` 统一：线宽 0.75pt、圆头圆角接头、Stealth 箭头 2mm×1.4mm、图内字号 12/14pt、六色板 `CourseBlue/Orange/Purple/Green/Gold/Gray`。题内只允许局部节点样式（如二叉树节点），不得改全局 `every picture`、字体或颜色。

Feynman 图一律使用 `preamble.tex` 的共享样式与宏，不在题源或脚本里重造线型、箭头和顶点：传播子 `feynfermion`、`feynscalar`、`feynphoton`、`feyngluon`，带箭头线 `feynarrow`、`feynscalararrow`，叠加箭头 `feynmarkarrow`，反项顶点 `feynct`，以及 `\feynvertex`、`\feynext`、`\feynlabelfont`、`\feyncapfont`、`\feyntag`、`\feynrow`、`\feyncaption`。独立编译的 TikZ 图使用

```latex
\documentclass[tikz,border=2pt]{standalone}
\def\CourseFigureStandalone{1}
\input{../../../../preamble.tex}
```

Python 脚本不得自行绘制 Feynman 线型或箭头，应改为共享样式 TikZ 图。

```latex
\begin{tikzpicture}[level distance=9mm,
  every node/.style={draw,circle,minimum size=6mm,inner sep=1pt},
  level 1/.style={sibling distance=26mm}]
  \node {根} child {node {左子}} child {node {右子}};
\end{tikzpicture}
```

## 5. 配图与样式

### 5.1 单一来源

- `preamble.tex`：文档、独立 TikZ、Python PGF 三处共用。文件开头以 `\ifdefined\CourseFigureStandalone` 区分——配图模式只加载数学、字体与 tikz，正文模式才加载页面、题目与解答环境。
- `preamble.py`：matplotlib 的唯一入口。字体经 `kpsewhich` 定位 Latin Modern OTF；字号正文 16、轴标签 18、刻度 15、图例 15；线宽 1.9、marker 5、去上右框线、白底；`COLORS` 即 `preamble.tex` 中的六个课程色。

### 5.2 渲染链路

`save_figure()` 以 `pgf` 后端输出 PDF，并把 `\def\CourseFigureStandalone{1}\input{preamble.tex}` 写入 `pgf.preamble`：图内文字由 XeLaTeX 用同一份 preamble 排版，因此配图与正文、与 TikZ 图字体和数学符号完全一致。该路径必须以正斜杠写入（`as_posix()`），反斜杠会被 TeX 当成控制序列而报 `Undefined control sequence`。输出时用 `bbox_extra_artists` 保证图例与轴标签不被裁切，抹去时间戳元数据以便复现。

### 5.3 脚本规范

- 只允许从 `preamble.py` 取 `apply_style`、`save_figure`、`COLORS` 及 `outside_legend`、`style_3d` 等公共辅助；禁止自写 `rcParams`、字体设置、`plt.savefig`、硬编码颜色与字号。
- 图件尺寸按版面设计：多子图优先横排或 `2x2` 紧凑网格，避免纵向堆叠和一图占大半页；图宽通常为 `0.75–0.95\linewidth`，自然高度不超过约 `0.28\textheight`。`\pyfig[宽度]` 中的宽度与 `\includegraphics[width=...]` 均按最大宽度处理，不放大原始图件；图注简洁、与正文记号一致。
- 每个脚本自带数据：CSV/JSON 与产物同目录同名，脚本内联模型参数，不依赖外部输入。
- 同一张图只有一个生成脚本；脚本改动后必须重跑，确认同名路径上的 PDF 已更新。

### 5.4 只保留绘图脚本

仓库只收纳能产出配图的脚本。纯数值验证、基准对比、自检类程序不随题源入库：它们会随题目改动而失效，且不参与排版。需要记录的计算核验放在工程之外的台账里。

## 6. 常见错误

**A 类（必须修）**

| 代码 | 类型 | 描述 |
|------|------|------|
| A1 | 数学计算 | 数值、积分、导数、符号错误 |
| A2 | 物理推理 | 推理错误、量纲不匹配 |
| A3 | 建模错误 | 数学模型用错 |
| A4 | 条件缺失 | 题干条件不足以求解 |
| A5 | 答非所问 | 解答与题目要求不符 |
| A6 | OCR 严重 | 误读改变题意（`$2n$` → `$2^n$`） |

**B 类（按优先级修）**

| 代码 | 问题 | 修复 |
|------|------|------|
| B1 | 裸数学常数 | `e^x`→`\ee^{x}`，`i`→`\ii`，`dx`→`\dd x` |
| B2 | 全角括号 `（）` | 改半角 |
| B3 | 手写小问 `(1)`、`(a)` | 用 `enumerate` |
| B4 | 手写选项 `A.` | 用 `choiceoptions` |
| B5 | 手绘填空线 | 统一 `\blank` |
| B6 | 环境嵌套颠倒 | `\end{solution}` 移到 `\end{question}` 之前 |
| B7 | `\heading` 缺失或与文件名不符 | 补齐并一致 |
| B8 | 题源内重复 `\newcommand` | 删除，`preamble.tex` 已有 |
| B9 | 杂散 BEL 字节 0x07 | OCR 或 Python 转义残留 |
| B10 | 宏中双反斜杠 | `\\\\qquad` → `\qquad` |
| B11 | `\dd{}` 空参数 | 写 `\dd{\theta}`，不写 `\dd{}\theta` |
| B12 | 裸 `E[X]` | 改 `\E[X]` |
| B13 | 解答跳步 | 补必要推导 |
| B14 | 重复段落或重复答案 | 删除其一 |
| B15 | 复制粘贴杂字 | 清理 |

**C 类（风格）**：缩进不一致、死代码残留、注释与内容不符。

## 7. 提交前核对

- [ ] 首行 `\heading{...}` 与文件名 stem 一致，文件名符合 1.2 的格式
- [ ] 无 `\documentclass`、`\input{preamble.tex}`、`\begin{document}`，是纯片段
- [ ] `question` / `solution` / `enumerate` / `choiceoptions` 结构正确，`\end{solution}` 在 `\end{question}` 前
- [ ] 题干从第一题开始，无分值、无量纲、无卷首说明，无"附加题"
- [ ] 小问全用 `enumerate`，题干与解答数量、顺序一致
- [ ] 每问答案在对应位置出现一次，无"综上"重复框写
- [ ] 无裸 `e`/`i`/`d`/`E[X]`，无全角括号，无手写列表、选项、填空线
- [ ] 非平凡推导有中间步骤，参数分支与边界条件无遗漏
- [ ] 无悬空引用（不写"见 Q36"），跨卷说明改用文字
- [ ] 配图路径存在，图意与题目一致，脚本样式来自 `preamble.py`
- [ ] `python compile.py -m exam` 与 `-m homework` 对应课程实际编译通过，题目版与解析版都能出
- [ ] `example/` 对应课程的 PDF 已由本轮源码重建
- [ ] 交付目录无 `main.tex`、`build/`、`__compile_temp.*`、`__pycache__`

## 8. 协作与提交

- 并行修订时按课程目录切分，范围不重叠；每人交付逐题审校记录、实质修改、补题依据与编译状态，完成一份登记一份。
- 发生冲突逐段核对双方改动，不以整文件选取某一方的方式丢弃已完成修订。

```bash
git checkout master && git pull --rebase
git checkout -b feat/<主题>
git add <files> && git commit -m "<type>: <描述>"
git push origin feat/<主题>
```

| 类型 | 用途 | 示例 |
|------|------|------|
| feat | 新增题源或课程 | `feat: add QM 24Fall final` |
| fix | 修正内容或排版 | `fix: correct Maxwell distribution exponent` |
| docs | 文档更新 | `docs: tighten solution rules` |
| chore | 工程维护 | `chore: drop unused figure scripts` |
| refactor | 结构或命名调整 | `refactor: merge QMA into QM` |

课程改名或合并时，四处必须同步：目录、文件名、`\heading`、题内插图路径，外加 `example/` 对应 PDF 重建。

## 附录 A：常见编译错误

| 报错 | 原因 | 修复 |
|------|------|------|
| `Undefined control sequence` | 命令拼写错误或宏未定义 | 核对命令名，公共宏写进 `preamble.tex` |
| `Missing \endgroup` / `Missing $ inserted` | 环境或数学模式未配对 | 检查 `\begin`/`\end`、`$` |
| `Extra } or forgotten $` | 花括号不匹配 | 逐层核对 `{` `}` |
| `Misplaced alignment tab &` | 文本中 `&` 未转义 | 写 `\&`（如 `cjh\&lxj`） |
| `Command \ee already defined` | 题源内重复定义 | 删除该行 |
| `Can be used only in preamble` | 片段里写了导言区命令 | 删掉，交由 `compile.py` 的卷首提供 |
| 中文乱码或 `Text line contains an invalid character` | 编码或 BOM | 存为 UTF-8 无 BOM |

注意：`xelatex` 在 `scrollmode` 下即便出错也可能产出残缺 PDF，判定成功要看日志是否有 `!` 开头的错误行。

## 附录 B：OCR 清理

| 伪影 | 修复 | 伪影 | 修复 |
|------|------|------|------|
| `$2n$` 应为 `$2^n$` | 按上下文核对 | `r`/`t`、`0`/`O` 混淆 | 校对 |
| `$...$` 跨行断开 | 合并 | `x_i` → `xi` | 补 `_`、`^` |
| `\frac{a}{b}` 被压成 `a/b` | 重建 | `\int_0^1` 丢上下限 | 恢复 |
| 乱码、`\unichar` | 转 UTF-8 | 0x07 BEL 字节 | 删除 |
| 文件头 BOM | 删除；片段被 `\subimport` 引入时会变成正文隐形字符 | | |

清理顺序：恢复环境结构 → 重建数学命令 → 统一符号宏 → 半角与列表环境 → 编译复核。
