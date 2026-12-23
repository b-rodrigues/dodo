*==============================================================================*
* Week 4 · Session 8 — 课后作业：综合小项目 / Homework: Mini Research Project
*==============================================================================*
* 姓名 / Name: ______        预计用时 / Est. time: ~60 min
*
* ⚠ 运行前请先 cd 到本文件所在的 week4 目录！
* ⚠ Before running, cd to the week4 folder where this file lives!
*
* 这是你的第一个完整"研究闭环"：从生数据一路走到双语结论。
* Your first complete research loop: raw data all the way to conclusions.
* 它也是第 5 周 gapminder 结课项目的彩排。
* It doubles as the dress rehearsal for the Week 5 gapminder project.
*
* ★ 二选一 / Choose ONE track:
*   A 轨 tips.csv      —— 研究问题：什么决定小费？
*                         Research question: what drives tips?
*   B 轨 macrodata.csv —— 研究问题：什么决定美国居民消费？
*                         Research question: what drives US consumption?
*   （答案文件给出 A 轨完整示范 + B 轨要点。）
*   (Answers file: full walkthrough of Track A + key points for Track B.)
*
* 规则 / Rules: 只用 S1–S8 已解锁的命令 / Only commands unlocked so far.
*==============================================================================*

clear all
capture log close

*==============================================================================*
* 评分要点清单 / GRADING CHECKLIST（交作业前逐项自查 / self-check first!）
*==============================================================================*
* □ 1. 导入 + 体检：describe / summarize / tabulate / misstable 至少三样 (10分)
*      Import + health check: at least 3 of the 4 commands
* □ 2. 清洗/造变量：至少造 1 个新变量；分类变量正确 encode (15分)
*      Cleaning: create >=1 new variable; encode categoricals correctly
* □ 3. 一张带标题、轴标签并导出 png 的图 (10分)
*      One titled, labeled, exported graph
* □ 4. 一元 OLS + 三句解读（斜率含义带单位 / p 值 / R²）(20分)
*      Simple OLS + 3-sentence reading (slope with units / p / R²)
* □ 5. 多元 OLS，至少含一个 i. 虚拟变量 + 系数解读（标准句式！）(20分)
*      Multiple OLS with >=1 i.dummy + interpretations (standard sentence!)
* □ 6. estimates store + estimates table 并排对比（含 N r2 r2_a 和星号）(10分)
*      Side-by-side estimates table with N, r2, r2_a, stars
* □ 7. 6–8 句双语结论：必须涉及 系数、显著性(p)、调整R²比较、
*      以及一句局限性（如"相关≠因果"）(15分)
*      6–8 bilingual conclusion sentences: coefficients, significance,
*      adjusted-R² comparison, and one limitation (e.g. corr ≠ causation)
* □ 8. 整个 do 文件从头到尾一键运行零报错（硬性要求！）
*      The whole file runs top-to-bottom with ZERO errors (mandatory!)
*==============================================================================*

*---------------------------------------------------------------*
* 第 1 步 / Step 1 — 导入与体检 / Import & health check
* A 轨：import delimited "../data/tips.csv", clear
* B 轨：import delimited "../data/macrodata.csv", clear
* 然后至少三样：describe / summarize / tabulate / misstable summarize
* 用 1–2 句注释记录体检发现（几行几列？有无缺失？）。
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 2 步 / Step 2 — 清洗与造变量 / Clean & create variables
* 要求 / Required:
*   a) 至少造 1 个有意义的新变量并贴变量标签，例如：
*      A 轨：小费率 tip_pct = tip/total_bill*100（百分比）
*      B 轨：储蓄率代理 save_rate = (realdpi-realcons)/realdpi*100
*   b) A 轨：把要用的字符串分类变量 encode（如 smoker/day/time）
*      B 轨：造一个 0/1 虚拟变量（如 high_unemp = unemp>=6，
*            注意 S2 学过的缺失值陷阱写法！），本数据无字符串可 encode。
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 3 步 / Step 3 — 一张图 / One graph
* 画一张与你的研究问题相关的图（直方图/散点/条形皆可），
* 加标题和轴标签，导出为 session8_hw_plot.png。
* 用一句注释说出这张图告诉你什么。
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 4 步 / Step 4 — 一元 OLS / Simple OLS
* A 轨建议：regress tip total_bill      B 轨建议：regress realcons realdpi
* 三句注释：斜率（带单位的人话）/ p 值结论 / R² 含义。
* Three comments: slope in plain words WITH UNITS / p-value / R².
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 5 步 / Step 5 — 多元 OLS（含 i. 虚拟变量）/ Multiple OLS with i.dummy
* A 轨建议：regress tip total_bill size i.smoker_n （或 i.day_n / i.time_n）
* B 轨建议：regress realcons realdpi realint i.high_unemp
* 要求逐个解读系数：连续变量用"控制__后，x 每+1，y 平均变β"句式；
* 虚拟变量用"控制__后，该组比基准组平均高/低__"句式；每个都说显著与否。
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 6 步 / Step 6 — 模型对比表 / Model comparison table
* 把第 4、5 步的模型（可再加一个中间模型）estimates store，
* 用 estimates table 并排展示，要求带 stats(N r2 r2_a) 和 star。
* 一句注释：按调整 R²，你选哪个模型？
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 7 步 / Step 7 — 双语结论 / Bilingual conclusions (6–8 句 / sentences)
* 全部写成注释。必须覆盖 / Must cover:
*   ① 核心自变量的系数解读（带单位）② 至少一个 p 值/显著性判断
*   ③ 虚拟变量组间差异一句 ④ 调整 R² 的模型比较一句
*   ⑤ 一句局限性（相关≠因果 / 遗漏变量 / 时间序列R²虚高 任选）
*---------------------------------------------------------------*

* --- 你的结论 / your conclusions here ---
* 1.
* 2.
* 3.
* 4.
* 5.
* 6.




*==============================================================================*
* 作业结束。先自查评分清单，再运行整个文件确认零报错，
* 最后对照 session8_answers.do 自评。
* Done! Self-check the grading list, run the file end-to-end (zero errors),
* then self-grade against session8_answers.do.
*==============================================================================*
