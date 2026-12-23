# Stata 数据分析课程大纲 / Stata for Data Analysis — Course Syllabus

> 对象 / Audience: **编程零基础 + 统计学零基础的初学者**（Beginners with zero programming AND zero statistics background）
> 周期 / Duration: **5 周 · 10 节 / 5 weeks · 10 sessions**
> 节奏 / Schedule: 每周 2 节，每节 90 分钟 / Two 90-min sessions per week
> 单节结构 / Per-session: **30 min 理论 Theory（含统计学原理 incl. statistics from zero）+ 30 min 演示 Demo + 30 min 练习答疑 In-class Practice**

---

## 1. 课程简介与总目标 / Course Introduction & Goals

**中文：** 本课程面向 **既没写过代码、也没学过统计学** 的初学者。目标是在 5 周内让零基础的你从零成长为"能独立用 Stata 做数据分析"：会管理和清洗数据、做描述统计、画图、跑一元与多元 OLS 回归并正确解读结果。与一般 Stata 教程不同，本课程 **每引入一个统计工具之前，先用 30 分钟理论时间把它背后的统计学原理从零讲清楚**——什么是均值方差、什么是分布、什么是假设检验和 p 值、OLS 到底在"最小化"什么——保证你不是在"背命令"，而是理解每一行代码在算什么。

**English:** This course takes a complete beginner with **zero coding and zero statistics background** to "can independently analyze data in Stata" in five weeks. Unlike typical Stata tutorials, every statistical tool is preceded by a from-scratch explanation of the underlying theory — mean/variance, distributions, hypothesis tests and p-values, and what OLS actually minimizes — so you understand what each command computes, not just how to type it.

### 课程特点 / Key Features

| 维度 / Dimension | 本课程 / This course |
|---|---|
| 目标读者 / Audience | 编程 **与** 统计学双零基础的初学者 / beginners with zero programming AND statistics |
| 节奏 / Schedule | 每周 2 节 × **90 分钟** / two 90-min sessions per week |
| 单节结构 / Per-session | 30' 理论 + 30' 演示 + 30' 练习 / theory + demo + in-class practice |
| 统计理论 / Stats theory | **每个统计概念从零讲起**（专设"统计小课堂"板块）/ every concept explained from scratch |
| 工具 / Tool | Stata do-file 编辑器 / Stata do-file editor |

### 总目标（可检验）/ Learning Outcomes (assessable)

完成课程后，你应能 / After this course, you will be able to:
1. 独立用 Stata 导入 CSV/Excel 数据，生成/修改变量、筛选观测、处理缺失值 / Independently import CSV/Excel data, create/modify variables, filter observations, handle missing values.
2. 用 `summarize` / `tabulate` / `tabstat` 做描述统计，并说清楚均值、中位数、标准差、分位数各自的含义 / Produce descriptive statistics and explain what mean, median, SD, and percentiles mean.
3. 用 `histogram` / `twoway scatter` / `graph bar` 画出带标题标签的图，并会看分布与相关关系 / Make annotated plots and read distributions and relationships.
4. 解释什么是假设检验和 p 值，会跑 `ttest` 和 `correlate` 并解读 / Explain hypothesis testing and p-values; run and interpret `ttest` and `correlate`.
5. 理解 OLS 的最小二乘原理，用 `regress` 跑一元与多元回归（含 `i.` 虚拟变量），正确解读系数、标准误、t 值、p 值、置信区间、R² / Understand least squares; run simple and multiple OLS (incl. factor-variable dummies) and read coefficients, SEs, t, p, CIs, and R².
6. 用 do 文件 + log 文件完成一份 **可复现** 的 gapminder 真实数据分析报告 / Deliver a reproducible gapminder report via do-file + log.

---

## 2. 课前准备 / Before the Course

> 完整《Stata 安装与使用指南》单独成文（`SETUP_GUIDE.md`，课前发放）。此处仅列要点。

1. **安装 Stata**（本课程按 Stata 17+ 编写，在 StataNow/MP 19.5 下逐文件运行验证；Stata 14 及以上均兼容绝大多数内容）。
2. **认识四个窗口**：Command（命令）、Results（结果）、Variables（变量）、Properties（属性）；以及 **Do-file Editor**（本课程的主战场）。
3. **数据准备**：课程数据集已放在 `data/` 目录，无需联网。do 文件在各 `weekN/` 目录下用相对路径 `../data/...` 读取——**打开 do 文件后先 `cd` 到该 do 文件所在的 weekN 目录**（每个 do 文件开头有提示）。
4. **验证环境**：打开 Stata，在 Command 窗口输入 `sysuse auto` 回车，再输入 `summarize`，能看到一张统计表即成功。

### 课程数据 / Data

- `data/tips.csv` — 餐厅小费数据（244 行：total_bill, tip, smoker, day, time, size），贯穿描述统计 / 画图 / t 检验 / 入门回归。**注意：本数据集无 sex 列。**
- `data/macrodata.csv` — 美国宏观经济季度数据（203 行, 1959–2009），用于第 4 周消费函数与菲利普斯曲线回归。
- `data/gapminder.csv` — 全球各国 1952–2007 预期寿命/人口/人均 GDP（1704 行），用于第 5 周实战项目。
- `data/ex1.csv`, `ex2.csv`, `ex1.xlsx` — 微型导入练习文件（ex2.csv 无表头）。
- Stata 内置数据：`sysuse auto`（74 辆 1978 年的汽车）、`sysuse lifeexp` 等，第 1–3 节起步用，零文件依赖。

---

## 3. 难度递进总原则 / Progressive Difficulty Rule

**硬性约束一：每节课只能使用之前节次已教过的命令。** 严格单向递进，绝不"超前引用"。
**硬性约束二：每个统计概念在第一次被代码用到之前，必须先在"统计小课堂"里从零讲解原理。**

命令解锁顺序 / Command unlock order:
```
S1  display / help / sysuse / describe / list / summarize / count
S2  generate / replace / if 条件 / keep / drop / rename / label / sort / gsort / missing (.)
S3  summarize,detail / tabulate / tabstat / bysort / egen (mean/median)
S4  cd / import delimited / import excel / save / use / export delimited / misstable / duplicates
S5  histogram / twoway scatter / twoway line / graph bar / 图形选项(title/xtitle/ytitle) / graph export
S6  correlate / pwcorr / ttest
S7  regress(一元) / predict / twoway lfit / 回归输出表解读
S8  regress(多元) / i.因子变量 / encode / 调整R² / est store & est table(简单模型比较)
S9  无新命令（综合运用 S1–S8）+ log using/close
S10 gen ln() 对数变换（display ln() 在 S1 计算器已见）；无其他新命令
```

统计概念解锁顺序 / Statistics unlock order:
```
S1 数据=观测×变量；连续 vs 分类变量
S2 均值 vs 中位数（稳健性）；缺失值为什么危险
S3 方差与标准差（为什么要平方）；分位数；分布形状（对称/右偏）
S4 总体 vs 样本；为什么用样本推断总体
S5 直方图=分布的画像；散点图=两变量关系
S6 正态分布直觉；假设检验四步；p 值到底是什么；相关系数 [-1,1]；相关≠因果
S7 线性模型 y=β0+β1x+ε；残差；最小二乘；标准误与置信区间；系数的 t 检验（复用 S6 的 p 值）；R²
S8 "其他条件不变"；虚拟变量=组间平均差异；遗漏变量偏差直觉；调整 R²
S9 可复现研究；探索性数据分析(EDA)
S10 为什么取对数（边际递减/弹性解读）；报告写作规范
```

---

## 4. 文件产出结构约定 / File & Naming Conventions

每节产出三个 do 文件，放在对应周目录下：

```
stata-course/
├── README.md            # 课程说明 / course overview
├── SYLLABUS.md          # 本文件 / this file
├── SETUP_GUIDE.md       # Stata 安装与使用指南 / setup guide
├── data/                # 课程数据集 / datasets
├── week1/
│   ├── session1_lecture.do    # 理论(注释块) + 演示 + 课堂练习（答案附文件末尾）
│   ├── session1_homework.do   # 课后作业题面（提示为注释，留空待填）
│   ├── session1_answers.do    # 课后作业答案（完整可运行）
│   └── session2_*.do
├── week2/ (session3–4)
├── week3/ (session5–6)
├── week4/ (session7–8)
└── week5/ (session9–10)       # 真实数据实战项目
```

Do 文件内部规范 / Inside each do-file:
- **UTF-8 编码**，双语注释（中文为主 + English 关键句）。
- 结构固定为四段：
  `Part 0 开场与目标` → `Part 1 理论（30 min，大段注释 + 少量演示命令）` → `Part 2 演示（30 min，主体代码）` → `Part 3 课堂练习（30 min，题目为注释 + 参考答案紧随其后）`。
- 统计原理讲解统一放在醒目的 `*── 统计小课堂 / STATS CORNER ──*` 注释块中，**先原理后代码**。
- 每个 lecture do 文件 **从头到尾可一键运行**（`do session*_lecture.do` 无报错）：`browse`/`edit` 等 GUI 命令只写在注释里；文件开头 `clear all` + `capture log close`。
- 图形导出到本目录 png（`graph export ..., replace`），文件名带 session 前缀。
- 数据路径一律 `../data/xxx.csv`，并在开头注释提醒学生先 `cd` 到本 do 文件所在目录。
- 例子尽量贴近生活与经济直觉（价格、工资、GDP、小费），降低认知距离。
- homework.do：题目全部为注释 + 空白代码区（整个文件直接运行不报错）；answers.do：完整可运行、含简短解读注释。

---

## 5. 逐节课计划 / Session-by-Session Plan

---

### Week 1 — 认识 Stata 与数据管理 / Meeting Stata & Data Management

---

#### Week 1 · Session 1 — 你的第一条 Stata 命令：界面、语法与第一份数据 / Your First Stata Command

**学习目标 / Objectives**
- 认识 Stata 四窗口 + Do-file 编辑器，会新建、保存、运行 do 文件（选中行 Ctrl/Cmd+Shift+D）。
- 理解 Stata 命令的通用语法骨架：`命令 变量, 选项`。
- 会用 `display` 当计算器；会用 `help` 自助查文档。
- 加载内置数据 `sysuse auto`，用 `describe` / `list` / `summarize` / `count` 做第一次"数据体检"。

**统计小课堂 (30' 理论内含) / Stats Corner**
- **什么是数据？** 一张表：行 = 观测（一辆车、一个人、一个国家），列 = 变量（价格、重量、身高）。
- **变量的两大类**：数值型（连续：价格；离散计数：维修次数）vs 分类型（国产/进口）。Stata 里的对应：numeric vs string，以及"用数字编码的分类变量 + value label"。
- 为什么先"体检"再分析：不了解数据就跑模型 = 闭着眼睛开车。

**理论要点 (30')**
- Stata 是什么、经济/社科研究为什么用它（论文标配、命令简洁、结果表规范）。
- 界面导览；Command 窗口 vs do 文件（**一切写进 do 文件** = 可复现的实验记录）。
- 语法骨架 `command varlist, options`；注释写法 `*`、`//`、`/* */`。
- `display` 计算器：`display (100-80)/80*100`、`display sqrt(2)`、`display ln(100)`。
- `help summarize` 怎么读：Syntax / options / examples。

**演示内容 (30')**
- `sysuse auto, clear` → `describe`（几行几列、每列类型）→ `list make price in 1/5` → `summarize`（初读：Obs/Mean/Min/Max）→ `summarize price, detail` 暂不讲 detail，仅预告 → `count` / `count if foreign==1`（if 只演示这一处，细讲留到 S2）。
- 故意打错命令看报错（`summarise` → r(199)），教"看红字不慌"。

**课堂练习 (30')**
- 用 `display` 算：三年 GDP 从 90 万亿涨到 121 万亿的总增长率；`sqrt(50)`。
- `sysuse lifeexp`：描述数据、列出前 8 行、汇总 `lexp`，回答"平均预期寿命是多少？最低的多少？"

**课后作业 (~45')**
- do 文件补全：display 计算器 3 题（复利、百分比变化、对数）；auto 数据 5 问（几个观测？price 均值/最值？国产车几辆？）。附答案。

**仅用命令 / Allowed:** display, help, sysuse, describe, list, summarize, count（含 in/if 的最简用法）。

---

#### Week 1 · Session 2 — 数据管理核心：造变量、筛观测、贴标签 / Core Data Management

**学习目标 / Objectives**
- 用 `generate` / `replace` 创建和修改变量。
- 熟练使用 `if` 条件（==, !=, >, <, >=, <=, &, |）筛选。
- 用 `keep` / `drop` 删行删列；`rename`；`sort` / `gsort` 排序。
- 给变量和取值贴标签（`label variable`, `label define/values`）。
- 认识缺失值 `.`，知道 **缺失值在 Stata 里是"最大的数"** 这一大坑。

**统计小课堂 / Stats Corner**
- **均值 vs 中位数**：把所有人的工资加起来除以人数 vs 排队站中间那个人。马云走进酒吧，人均收入上亿——均值怕极端值，中位数稳健。
- **缺失值为什么危险**：`price > 10000` 会把缺失值也选进来（缺失=+∞）；正确写法 `price > 10000 & !missing(price)`。

**理论要点 (30')**
- `generate 新变量 = 表达式`（每一行各算各的）；`replace` 修改已有变量。
- 条件表达式与逻辑运算符；`if` 挂在几乎所有命令后面的通用性。
- `keep if` / `drop if`（删观测）vs `keep 变量名` / `drop 变量名`（删变量）——同名两用，靠语法区分。
- 标签三件套：变量标签、取值标签定义、挂接。
- `sort`（升序）与 `gsort -var`（降序）。

**演示内容 (30')**
- auto 数据：`gen price_k = price/1000`；`gen expensive = price > 10000`（顺势暴露缺失值坑并修正 `& !missing()`——auto 的 rep78 有 5 个缺失，用它演示）；`label variable`；给 foreign 看已有 value label（`label list`）；造 `gen good_mpg = mpg >= 25` 并贴 0/1 标签；`keep`/`drop`；按 price 排序看最贵最便宜的车。
- 均值 vs 中位数演示：`summarize price` 对比手工排序后中间值（中位数命令细讲留 S3 的 detail）。

**课堂练习 (30')**
- 造 `weight_ton = weight/2000`，贴变量标签。
- 筛出"省油且国产"（mpg>=25 & foreign==0）的车并 list。
- 按 mpg 降序排序，说出最省油的 3 辆车。

**课后作业 (~45')**
- lifeexp 数据：造人均 GNP 千美元变量；造"高寿命国家"0/1 变量（>=75）并贴标签；筛选并列出高寿命国家；按 lexp 排序找最高/最低。含一道"缺失值陷阱"改错题。附答案。

**仅用命令 / Allowed:** 前述 + generate, replace, if 全套, keep, drop, rename, sort, gsort, label variable/define/values/list, missing()。

---

### Week 2 — 描述统计与真实数据 / Descriptive Statistics & Real Data

---

#### Week 2 · Session 3 — 描述统计：一组数怎么"长"？/ Describing Data Properly

**学习目标 / Objectives**
- 理解并会解读：方差、标准差、分位数（p25/p50/p75）、偏态。
- `summarize, detail` 全表解读；`tabulate` 做频数表（一维/二维）；`tabstat` 定制统计表。
- 用 `bysort ... :` 分组计算；用 `egen` 造"组均值"变量。

**统计小课堂 / Stats Corner（本节重头）**
- **离散程度**：两个班平均分都是 70，一个班全考 70，一个班一半 100 一半 40——均值相同，"散开程度"完全不同。
- **方差**：每个点到均值的距离取平方再平均。为什么平方？（正负抵消问题 + 放大远离者）。**标准差** = 方差开根号，单位回到原始单位，"典型偏离幅度"。
- **分位数**：p50=中位数、p25/p75、IQR；"你考了 p90"是什么意思。
- **分布形状**：对称 vs 右偏（工资、房价几乎都右偏——均值 > 中位数是右偏信号）。

**理论要点 (30')**
- `summarize, detail` 输出全解剖：Percentiles、Mean、Std. dev.、Variance、Skewness（只讲符号含义）。
- 分类变量用频数不用均值：`tabulate foreign`；二维 `tabulate foreign rep78`。
- `tabstat price, statistics(mean sd p50 min max)`；`tabstat ..., by(foreign)`。
- `bysort foreign: summarize price`；`egen avg_p = mean(price), by(foreign)`（egen 只教 mean/median 两个）。

**演示内容 (30')**
- auto：price 的 detail 表逐行读（右偏：mean 6165 > p50 5006）；按 foreign 分组比较价格/油耗；tab 二维表；egen 组均值后 `gen above = price > avg_p` 找"组内偏贵"的车。

**课堂练习 (30')**
- mpg 的 detail 表：说出 p25/p50/p75，判断偏态方向。
- 按 foreign 分组的 weight 统计表（tabstat）。
- 用 egen+gen 找出"比同组平均更省油"的车的数量。

**课后作业 (~45')**
- lifeexp：safewater 的 detail 解读；按 region 分组统计 lexp（均值/中位数/标准差各说一句话）；一道"均值中位数谁大→判断偏态"推理题。附答案。

**仅用命令 / Allowed:** 前述 + summarize,detail, tabulate(一维/二维), tabstat(含 by), bysort, egen mean/median。

---

#### Week 2 · Session 4 — 导入真实数据与清洗 / Importing & Cleaning Real Data

**学习目标 / Objectives**
- 理解 总体 vs 样本；知道我们手里的数据几乎永远是样本。
- `import delimited` 读 CSV（含无表头文件）；`import excel` 读 Excel；`save`/`use` .dta；`export delimited` 写出。
- 建立"导入后必体检"流程：describe → summarize → tabulate → misstable。
- 缺失值处理：`misstable summarize`、删除 vs 填补的取舍；`duplicates report/drop` 去重。
- 第一次接触贯穿后半课程的 `tips.csv`。

**统计小课堂 / Stats Corner**
- **总体与样本**：想知道全国 14 亿人的平均身高，不可能都量——抽 1 万人。总体参数（真值，未知）vs 样本统计量（我们算出来的，带随机性）。这是第 6 节假设检验的地基。
- **样本会"骗人"吗？** 每抽一次样，均值都略不同（抽样波动）——为后面"标准误"埋伏笔。

**理论要点 (30')**
- 工作目录与路径：`cd`、相对路径 `../data/`；.dta 是 Stata 的母语格式。
- `import delimited "../data/tips.csv", clear`；无表头：`, varnames(nonames)` 后手动 rename。
- `import excel "../data/ex1.xlsx", firstrow clear`。
- 体检四板斧 + `misstable summarize`；处理缺失的三种策略（删、留、填）及何时用。
- `duplicates report` / `duplicates drop`。
- `save mydata.dta, replace` / `use mydata.dta, clear` / `export delimited`。

**演示内容 (30')**
- 读 ex1.csv（有表头）、ex2.csv（无表头，练 varnames(nonames)+rename）。
- 读 tips.csv → 完整体检：244 行 6 列；total_bill/tip 的 summarize；tabulate day、smoker；misstable（tips 无缺失——展示"干净"长什么样）；存成 tips.dta。
- 用 auto 的 rep78（5 个缺失）演示 misstable 与 `drop if missing(rep78)` 前后对比。

**课堂练习 (30')**
- 自己重新导入 tips.csv，报告行数、tip 的均值与最大值、day 的取值分布。
- 筛出 Dinner 的子集另存为 csv 导出。

**课后作业 (~45')**
- 完整走一遍：导入 macrodata.csv → 体检（几行几列？unemp 均值？infl 最值？）→ 造 `high_unemp` 0/1 变量 → 保存为 dta。附答案。

**仅用命令 / Allowed:** 前述 + cd, import delimited, import excel, save, use, export delimited, misstable, duplicates。

---

### Week 3 — 可视化与统计推断入门 / Visualization & Intro to Inference

---

#### Week 3 · Session 5 — 用图说话：Stata 绘图 / Telling Stories with Graphs

**学习目标 / Objectives**
- 会画四种基本图：直方图、散点图、折线图、条形图，并加标题/轴标签。
- 知道"什么问题配什么图"：分布→直方图；两连续变量关系→散点；时间趋势→折线；组间比较→条形。
- `graph export` 导出 png。

**统计小课堂 / Stats Corner**
- **直方图是分布的画像**：横轴分箱、纵轴频数；从图上直接看中心（峰）、离散（宽窄）、偏态（尾巴方向）——把 S3 的数字概念变成形状。
- **散点图是关系的第一眼**：向右上倾斜=正相关雏形；先看图再谈任何"相关/回归"。

**理论要点 (30')**
- `histogram price`（频数版 `, frequency`；分箱 `, bin(20)`）。
- `twoway scatter y x`；`twoway line y x`（先 sort 时间）。
- `graph bar (mean) tip, over(day)`——注意 graph bar 画的是统计量不是原始值。
- 通用选项：`title() xtitle() ytitle()`；`graph export "xxx.png", replace`。

**演示内容 (30')**
- tips.dta（S4 存的）：total_bill 直方图（右偏！呼应 S3）；tip vs total_bill 散点（正相关雏形，"下周我们量化它"）；按 day 的平均小费条形图；按 time 的平均账单条形图。
- macrodata：realgdp 随年份折线（先 `keep if quarter==1` 简化）；unemp 直方图。
- 每张图配标题标签并导出一张 png 示范。

**课堂练习 (30')**
- 画 tips 中 size 的直方图（离散变量，讨论 discrete 选项）。
- 画 tip vs size 散点 + 标题。
- 按 smoker 分组的平均 tip 条形图，口头解读。

**课后作业 (~45')**
- macrodata：infl 直方图（判断偏态）；unemp vs infl 散点（菲利普斯曲线的第一眼！为 S7 埋伏笔）；realcons 随年折线。每图加标题并导出 png。附答案。

**仅用命令 / Allowed:** 前述 + histogram, twoway scatter/line, graph bar, title/xtitle/ytitle/bin/frequency/discrete/over, graph export。

---

#### Week 3 · Session 6 — 相关系数与假设检验：p 值从零讲起 / Correlation & Hypothesis Testing from Zero

**学习目标 / Objectives**
- 说清楚假设检验的完整逻辑链与 p 值的准确含义。
- 会跑 `ttest`（单样本、按组两样本）并逐行解读输出。
- 用 `correlate` / `pwcorr, sig` 计算相关系数并解读大小、方向、显著性。
- 牢记"相关 ≠ 因果"。

**统计小课堂 / Stats Corner（全课程最重要的 30 分钟）**
- **正态分布直觉**：身高、测量误差都近似钟形；68–95–99.7 法则；很多统计量在大样本下近似正态（不推导，给直觉）。
- **抽样分布与标准误**：把 S4 的"每次抽样均值略不同"接上——样本均值自身的波动幅度就是 **标准误**。
- **假设检验四步**：① 立原假设 H0（如"吸烟者与非吸烟者小费均值相同"）② 算检验统计量 t =（观察差异）/（标准误）——"信号除以噪音" ③ 问：如果 H0 为真，出现这么极端的数据的概率多大？→ **这就是 p 值** ④ p < 0.05 → 拒绝 H0（"显著"）。
- **p 值最常见的误读**：p 不是"H0 为真的概率"，是"H0 为真时数据这么极端的概率"。用法庭比喻：无罪推定 → 证据极不可能出现 → 推翻无罪假设。
- **相关系数 r**：[-1,1]；0.1/0.3/0.5 的直观感受配散点图；**相关≠因果**（冰淇淋销量与溺水人数）。

**理论要点 (30')**
- 上述统计小课堂占满理论时间（这节理论最多、命令最少——刻意设计）。

**演示内容 (30')**
- `ttest tip == 3`（单样本：平均小费是 3 美元吗？）逐行读输出：mean, se, t, p 三种备择假设怎么看。
- `ttest tip, by(smoker)`（两组比较）：结论"差异不显著"长什么样。
- `ttest total_bill, by(time)`（Lunch vs Dinner：显著）。
- `correlate total_bill tip size`；`pwcorr total_bill tip, sig`。
- 每个 p 值都口头翻译成人话。

**课堂练习 (30')**
- 检验"平均账单 = 20 美元"；解读 p 值。
- 按 time 比较 tip 是否有显著差异。
- 算 tip 与 size 的相关系数并造句解读。

**课后作业 (~45')**
- macrodata：检验"平均失业率 = 6%"；相关矩阵 realcons/realdpi/realgdp 并解读最强相关；一道 p 值概念选择题（辨析常见误读）。附答案。

**仅用命令 / Allowed:** 前述 + ttest(单样本/by), correlate, pwcorr(sig)。

---

### Week 4 — OLS 回归 / OLS Regression

---

#### Week 4 · Session 7 — 一元 OLS：给关系装上斜率 / Simple OLS Regression

**学习目标 / Objectives**
- 理解模型 y = β0 + β1·x + ε 每个符号的含义；理解"最小二乘"最小化的是什么。
- 会跑 `regress y x`，把输出表 **每个格子** 讲清楚：Coef., Std. err., t, P>|t|, [95% CI], R², F。
- 用 `predict` 生成拟合值与残差；画 散点 + `lfit` 回归线。
- 会把回归结果翻译成一句人话（单位！）。

**统计小课堂 / Stats Corner**
- **从相关到回归**：r 只说"有多像一条线"，回归给出"这条线的斜率"——x 每多 1 单位，y 平均变多少。
- **残差**：每个点到直线的竖直距离 = 真实值 − 预测值。**OLS = 挑一条让所有残差平方和最小的直线**（为什么平方：同 S3 方差逻辑）。画图直觉：橡皮筋拉直线。
- **回归里的假设检验**（复用 S6 全套）：H0: β1=0（x 和 y 没线性关系）；t = 系数/标准误；p<0.05 → 斜率显著。置信区间："β1 的合理取值范围"，不含 0 ⇔ 显著。
- **R²**：y 的波动中被 x 解释的比例；0.3 在社科很常见，不必追求 0.9。

**理论要点 (30')**
- 上述原理 + `regress` 输出表的"地图"：左上 ANOVA 块只看 R²；下方系数表是主角。

**演示内容 (30')**
- tips：`regress tip total_bill` → 逐格解读（斜率≈0.105："账单每多 1 美元，小费平均多 10.5 美分"）；`predict tip_hat` / `predict resid, residuals`；`twoway (scatter tip total_bill) (lfit tip total_bill)` 并导出。
- macrodata：消费函数 `regress realcons realdpi` → 斜率 = **边际消费倾向 MPC**（每多 1 美元可支配收入，消费多约 0.9 美元）——第一堂经济学课。

**课堂练习 (30')**
- 跑 `regress tip size`：写出斜率、p 值、R² 各一句话。
- 画 tip~size 散点+回归线。
- 概念题：这条回归的截距有没有现实含义？

**课后作业 (~45')**
- macrodata 菲利普斯曲线 `regress infl unemp`：报告并解读斜率符号、显著性、R²（呼应 S5 作业画过的散点）；画散点+lfit；用 predict 算残差并 summarize 验证"残差均值≈0"。附答案。

**仅用命令 / Allowed:** 前述 + regress(一元), predict(xb/residuals), twoway lfit。

---

#### Week 4 · Session 8 — 多元 OLS 与虚拟变量 / Multiple OLS & Dummy Variables

**学习目标 / Objectives**
- 理解"控制其他变量"（其他条件不变）的含义与价值。
- 会跑多元回归 `regress y x1 x2 ...`；会用 `i.分类变量` 自动生成虚拟变量并解读"相对基准组"。
- 字符串分类变量先 `encode` 再进回归。
- 用调整 R² 比较模型；`estimates store` + `estimates table` 并排对比。
- 初步理解遗漏变量偏差（为什么加了控制变量系数会变）。

**统计小课堂 / Stats Corner**
- **为什么一元不够**：账单高的桌子往往人也多——tip~total_bill 的斜率里混着 size 的功劳。多元回归 = 给每个变量"单独结算"。
- **虚拟变量**：把"吸烟/不吸烟"变成 0/1；系数 = 控制其他变量后，吸烟组比基准组平均高/低多少。
- **遗漏变量偏差直觉**：漏掉一个"既影响 x 又影响 y"的变量，斜率就会张冠李戴（冰淇淋—溺水背后的气温）。
- **R² vs 调整 R²**：多塞变量 R² 永远不降——调整 R² 给"塞变量"加惩罚，比较模型用它。

**理论要点 (30')**
- 多元模型写法与系数解读句式："控制 __ 后，x 每 +1，y 平均变 β"。
- `i.` 因子变量语法；基准组是谁、怎么换（`ib2.` 提一句）。
- `encode strvar, gen(newvar)`；为什么字符串不能直接进回归。

**演示内容 (30')**
- tips：先 encode smoker/day/time → `regress tip total_bill size` 对比 S7 一元（total_bill 系数下降——遗漏变量现身说法）→ `regress tip total_bill size i.smoker_n` 解读虚拟变量 → `regress tip total_bill size i.day_n` 找"哪天更慷慨"。
- `estimates store m1 ... ; estimates table m1 m2 m3, stats(r2 r2_a N) b(%9.3f) star` 三模型并排。
- macrodata：`regress realcons realdpi realint` 对比一元消费函数。

**课堂练习 (30')**
- 跑 `regress tip total_bill i.time_n`：午餐晚餐小费差异显著吗？
- 对比加入 size 前后 total_bill 系数与调整 R² 的变化并解释。

**课后作业 / 综合小项目 (~60')**
- tips 或 macrodata 二选一，完整走闭环：导入体检 → 清洗/造变量 → 一张图 → 一元 OLS → 多元 OLS（至少一个 i. 虚拟变量）→ estimates table 对比 → 6–8 句双语结论（系数、p 值、调整 R²）。提供评分要点 + 完整答案。

**仅用命令 / Allowed:** 前述 + regress(多元), i.factor, encode, estimates store/table。

---

### Week 5 — gapminder 真实数据可复现实战 / Real-world Reproducible Project

> 本周不引入新统计概念，仅新增 `log using` 与 `ln()` 变换。贯穿问题：**人均 GDP 如何影响预期寿命？是否边际递减？各大洲有何差异？**

---

#### Week 5 · Session 9 — 项目启动与探索性分析 / Project Kickoff & EDA

**学习目标 / Objectives**
- 理解"可复现研究"：do 文件 + log 文件 = 任何人可重跑出同样结果。
- 为真实数据提出可回答的研究问题；完成 gapminder 的导入、体检、取 2007 截面。
- 综合运用 S3/S5/S6：分组统计、直方图、散点、相关，形成初步发现（关系是弯的！）。

**统计小课堂 / Stats Corner**
- **可复现性危机一句话**：很多论文别人重跑跑不出来——do 文件就是你的实验记录本。
- **EDA 的三问**：分布长什么样？组间差多少？变量之间什么关系？先看数据再建模，防止"跑黑箱"。

**理论要点 (30')**
- `log using project.log, text replace` / `log close`；do+log+data 三件套目录规范。
- 研究问题怎么提：从"寿命和钱有关吗"到"控制大洲后，人均 GDP 翻倍与预期寿命的关联"。
- 认识 gapminder 变量；面板结构（国家×年）简介，本项目先取 2007 横截面。

**演示内容 (30')**
- 开 log → import gapminder（注意变量名大小写）→ 体检 → `keep if year==2007` → 存 dta。
- EDA：lifeexp 直方图（左偏）；gdppercap 直方图（严重右偏→预告取对数）；`bysort continent: summarize lifeexp`；`tabstat lifeexp gdppercap, by(continent)`；散点 lifeexp~gdppercap（**弯的！**）；correlate。

**课堂练习 (30')**
- 取 1952 年截面：各大洲平均寿命；和 2007 对比（世界变好了吗？）。
- 2007 年寿命最高/最低的 5 个国家（sort + list）。

**课后作业 (~45')**
- 数据理解报告：行列数、年份范围、各大洲国家数；2007 截面的分组统计表 + 两张图（直方图 + 散点）+ 3 句双语观察（其中一句必须提到"散点不是直线"）。附答案。

**仅用命令 / Allowed:** S1–S8 全部 + log using/close。

---

#### Week 5 · Session 10 — 建模、报告与结课 / Modeling, Report & Wrap-up

**学习目标 / Objectives**
- 理解为什么对右偏变量取对数；会解读 log-x 模型系数（"GDP 翻倍 ≈ 寿命 +β·ln2"，给简化句式）。
- 三步建模并比较：直线 → 取对数 → 加大洲虚拟变量。
- 组装最终可复现报告（do + log + png + 双语结论）。
- 展望后续学习方向。

**统计小课堂 / Stats Corner**
- **为什么取对数**：从 1000→2000 美元和从 40000→41000 美元，哪个对寿命影响大？收入的作用是"按比例"的——取 ln 后，等距离 = 等比例。右偏分布取对数后更对称（画图验证）。
- **系数解读**：lifeexp ~ ln(gdp)，β≈7 ⇒ GDP 每翻一倍，寿命平均 +7×0.693≈4.9 年（给学生现成句式，不推导微积分）。

**理论要点 (30')**
- 上述 + 报告结构：问题 → 数据 → 方法 → 结果（表+图）→ 结论与局限（相关≠因果！横截面不能说"GDP 导致长寿"）。

**演示内容 (30')**
- m1: `regress lifeexp gdppercap`（R²≈0.46，且富国区间明显拟合差）→ `gen ln_gdp = ln(gdppercap)` → 对比直方图 → m2: `regress lifeexp ln_gdp`（R²≈0.65）→ m3: `+ i.continent_n`（调整R²≈0.76）→ `estimates table m1 m2 m3` → 散点+lfit（用 ln_gdp）→ 全程写进 log。
- 报告组装示范：把关键输出粘进结论模板。

**课堂练习 (30')**
- 跑 `regress lifeexp ln_gdp i.continent_n` 换基准组（ib. 试一次）；说出亚洲相对非洲的系数含义。
- 比较 m2/m3 调整 R²，一句话选择模型。

**结课作业 (~60–75')**
- **gapminder 完整可复现项目**：新建 do 文件从零走完 问题→导入清洗→EDA（≥2 图）→ m1/m2/m3 → estimates table → 双语结论 5–8 句（必须含：对数系数解读、一个虚拟变量解读、调整 R² 比较、"相关≠因果"局限声明）→ 提交 do + log + png。提供评分要点 + 完整答案 do 文件。
- **结课寄语**（讲义末尾）：下一步方向——面板数据与固定效应（xtreg）、稳健标准误（vce(robust) 一句预告）、工具变量与因果推断、时间序列、esttab/outreg2 论文表格、以及把 Python 作为第二语言。只指路，不展开。

**仅用命令 / Allowed:** 全部已学 + gen ln()（ib. 基准组切换仅演示）。

---

## 6. 评估方式 / Assessment

- **课堂练习** 10 次（参与度，课上完成，答案就在 lecture do 文件末尾）。
- **课后作业** 10 份，每份附答案自评；第 8 节为综合小项目，第 10 节为结课项目。
- 通过标准：能 **独立** 完成真实数据的"导入→清洗→描述统计→画图→一元/多元 OLS→双语解读"闭环；能用自己的话说清 p 值、标准差、R²、虚拟变量系数的含义。

## 7. 设计取舍说明 / Design Notes

- **统计零基础是最大差异点**：每节"统计小课堂"先原理后命令；S6 整节理论几乎全给假设检验与 p 值——这是全课程的概念地基，宁慢勿快。
- **不教**：矩阵语言 Mata、循环与宏（foreach/local，超出 10 节容量，结课寄语点名）、面板回归 xtreg、稳健标准误细节、外部命令（esttab/outreg2 需联网安装，仅在寄语提及）——全部超出零基础 10 节目标。
- **单节容量按 90 分钟设计**：理论/演示/练习各 30 分钟，内容量充实；若某节超时，练习第 3 题均设计为"弹性题"，可移作课后。
- **工具选择**：全程 do 文件而非 Command 窗口敲一次性命令——从第 1 节就建立"代码即实验记录"的可复现习惯，为第 5 周 log 报告铺路。
- **数据选用经典公开数据集**（tips/macrodata/gapminder），皆为教学常用数据，便于与其他 Python/Stata 教程互相参照同一份数据的不同做法。

---
*本大纲为教学计划框架；各 do 文件具体内容在对应 `weekN/sessionM_*.do` 中实现。*
