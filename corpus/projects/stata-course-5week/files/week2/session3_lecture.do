*==============================================================================*
*  Week 2 · Session 3 — 描述统计：一组数怎么"长"？
*  Week 2 · Session 3 — Describing Data Properly
*
*  课程 / Course : Stata 数据分析 · 零基础 5 周课 / Stata for Data Analysis — from Zero
*  时长 / Length : 90 分钟 = 30' 理论 + 30' 演示 + 30' 练习
*==============================================================================*

*------------------------------------------------------------------------------*
* Part 0 · 开场与学习目标 / Opening & Objectives
*------------------------------------------------------------------------------*
* 【运行前提醒 / Before you run】
*   请先把 Stata 的工作目录切换到本文件所在的 week2 目录：
*   File > Change Working Directory... 选到 .../stata-course/week2
*   Please cd to the week2 folder where this do-file lives before running.
*
* 【本节学习目标 / Objectives】
*   1. 理解方差、标准差、分位数、偏态这四个概念（先原理后命令）。
*      Understand variance, SD, percentiles, and skewness — theory first.
*   2. 会读 summarize, detail 的完整输出表。
*      Read every part of the summarize, detail output.
*   3. 会用 tabulate 做频数表（一维/二维），用 tabstat 定制统计表。
*      Frequency tables with tabulate; custom stats tables with tabstat.
*   4. 会用 bysort 分组统计，用 egen 造"组均值"变量。
*      Group statistics with bysort; group-mean variables with egen.
*
* 上节回顾 / Recap of S2: generate/replace 造变量、if 条件筛选、
*   keep/drop、label 标签、sort/gsort 排序、缺失值 . 是"最大的数"。

clear all
capture log close

*------------------------------------------------------------------------------*
* Part 1 · 理论 30 分钟 / Theory (30 min)
*------------------------------------------------------------------------------*

*──────────────── 统计小课堂 / STATS CORNER ① 离散程度 ────────────────*
* 【故事 / Story】两个班期中考试，平均分都是 70 分：
*   A 班：全班每个人都考 70 分。
*   B 班：一半人考 100，一半人考 40。
* 两个班的"平均水平"一模一样，但你会觉得它们是同一种班吗？显然不是。
* Two classes both average 70 — one everyone scores 70, the other is half
* 100s and half 40s. Same mean, totally different classes.
*
* 均值只回答"中心在哪"，没回答"散得多开"。
* The mean tells you the CENTER; it says nothing about the SPREAD.
* 描述一组数，至少要两句话：中心 + 离散程度。
*───────────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ② 方差与标准差 ────────────────*
* 【方差 Variance】想量"散开程度"，自然的想法是：
*   每个点到均值的距离，平均一下。
* 但直接算 (每个数 - 均值) 再平均，正负会互相抵消，永远等于 0！
*   B 班：(100-70) + (40-70) = 30 + (-30) = 0 —— 白算了。
* 解决办法：先【平方】再平均。平方有两个好处：
*   (1) 负号消失，不再抵消 / squaring kills the minus signs;
*   (2) 离得越远，惩罚越重（30 的平方是 900，10 的平方只有 100）。
*   方差 = 每个点到均值距离的平方的平均值。
*   Variance = average of squared deviations from the mean.
*
* 【标准差 SD】方差有个尴尬：单位是"分的平方"、"美元的平方"——没法读。
* 把方差开根号，单位就回到原始单位，这就是标准差 (Standard Deviation)。
*   标准差 ≈ "一个典型的观测离均值大概有多远"。
*   SD = a typical distance from the mean, in the ORIGINAL units.
* 直觉：B 班标准差 30 分——随便抓一个学生，他离 70 分大概差 30 分。

* 【演示：用 display 手算 B 班的方差和标准差】
* B 班 4 个学生：100, 100, 40, 40，均值 70。
display "B班方差 Variance = " ((100-70)^2 + (100-70)^2 + (40-70)^2 + (40-70)^2)/4
display "B班标准差 SD    = " sqrt(900)
* A 班每人 70，方差 = 0，标准差 = 0 —— 完全不散开。
display "A班标准差 SD    = " sqrt(((70-70)^2*4)/4)
*───────────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ③ 分位数 ────────────────*
* 【分位数 Percentiles】把所有人从小到大排成一队：
*   p50 = 站在正中间那个人 = 中位数（S2 讲过它抗极端值）。
*   p25 = 从头数 25% 位置的人；p75 = 数到 75% 位置的人。
*   "你考了 p90" = 你超过了 90% 的人 —— 这就是"百分位"的含义。
*   IQR = p75 - p25，中间那 50% 的人占据的分数带，越宽越分散。
* Percentile p90 means you beat 90% of people. IQR = p75 - p25 is the
* range covered by the middle half of the data.
*───────────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ④ 分布形状：对称与右偏 ────────────────*
* 【右偏 Right-skewed】想象把全国人的工资画成一堆：
*   大多数人挤在中低收入区，极少数人工资极高，拖出一条长长的右尾巴。
*   工资、房价、餐厅账单……经济数据几乎都长这样。
* Wages, house prices, restaurant bills — almost all right-skewed:
* most people bunch on the left, a few giants stretch the right tail.
*
* 【一个超实用的判断信号 / A handy signal】
*   右偏 → 均值 > 中位数（少数超高值把均值"拽"上去了，中位数不受影响）。
*   Right skew  =>  mean > median (the giants drag the mean up).
*   左偏 → 均值 < 中位数。对称 → 两者接近。
* 这正是 S2 说的"马云走进酒吧"：均值上亿，中位数纹丝不动。
*
* 【Skewness 偏度】Stata 会算一个叫 Skewness 的数字：
*   > 0 右偏；< 0 左偏；≈ 0 大致对称。本课只看符号，不管公式。
*   We only read its SIGN in this course: positive = right-skewed.
*───────────────────────────────────────────────────────────────────────*

* 【本节四个新命令预告 / Four new commands today】
*   summarize 变量, detail   → 一张"全景体检报告"：分位数+方差+偏度
*   tabulate 变量            → 分类变量的频数表（每类几个？占比多少？）
*   tabstat 变量, statistics(...) by(...) → 自选统计量、可分组的定制表
*   bysort 组变量: 命令      → 按组分别执行
*   egen 新变量 = mean(x), by(组)  → 给每一行填上"它所在组的均值"
*
* 【为什么分类变量不能用均值？/ Why no mean for categories?】
*   foreign 取 0/1 还勉强能读（均值=比例），但如果 1=北京 2=上海 3=广州，
*   "城市的均值是 1.8"毫无意义。分类变量要数个数 —— 用 tabulate。
*   For categorical variables we COUNT, not average.

*------------------------------------------------------------------------------*
* Part 2 · 演示 30 分钟 / Demo (30 min)
*------------------------------------------------------------------------------*

* 载入老朋友：74 辆 1978 年的汽车 / Load the auto data again.
sysuse auto, clear

*=== 2.1 summarize, detail：价格的全景体检报告 ===*
* 我们要干什么：给 price 拍一张"X 光片"，逐行读懂输出。
summarize price, detail

* 【逐行解读 / Reading the output】
*   Percentiles 列：p25=4195, p50=5006.5, p75=6342
*     → 中间一半的车价在 4195~6342 之间，IQR = 6342-4195 = 2147 美元。
*   Mean = 6165.257 —— 注意！均值 6165 明显大于中位数 5006.5。
*     → 均值 > 中位数 = 右偏信号！少数豪车把均值拽高了。
*     Mean (6165) > median (5006.5): classic right-skew signal.
*   Std. dev. = 2949.5 —— 一辆典型的车，价格离均值大概差 2900 多美元。
*   Variance = 8699526 —— 单位是"美元的平方"，没法直接读，所以我们用 SD。
*   Skewness = 1.65 > 0 —— 数字也确认：右偏。
*   Largest 一栏能看到最贵的几辆：15906 美元，是中位数的 3 倍多。
display "IQR of price = " 6342 - 4195

*=== 2.2 tabulate：分类变量数个数 ===*
* 我们要干什么：看国产/进口车各多少辆。看输出的 Freq.（频数）和 Percent。
tabulate foreign
* 解读：Domestic 52 辆 (70.27%)，Foreign 22 辆 (29.73%)。
* 频数表一眼看出"每类多少、占比多少" —— 这就是分类变量的"描述统计"。

* rep78（1978年维修记录，1~5 分）也是分类变量，而且它有缺失值：
tabulate rep78
* 注意 Total = 69，不是 74！tabulate 默认悄悄丢掉缺失值。
* 加上 missing 选项，把缺失也显示出来（呼应 S2：缺失值必须心里有数）：
tabulate rep78, missing
* 解读：5 辆车 (6.76%) 的维修记录是缺失的 "." —— 现在 Total = 74 了。

*=== 2.3 二维 tabulate：两个分类变量的交叉表 ===*
* 我们要干什么：国产/进口 × 维修评分，交叉数个数。
* 看输出：行=foreign，列=rep78，每个格子=同时满足行列条件的车数。
tabulate foreign rep78
* 解读：国产车集中在评分 3（27 辆）；进口车集中在评分 4 和 5。
* 一句话发现：进口车的维修记录整体更好。
* Cross-tab insight: foreign cars cluster at ratings 4-5.

*=== 2.4 tabstat：自己点菜的统计表 ===*
* summarize 给的统计量是固定套餐；tabstat 可以自己点菜。
* 我们要干什么：只要 均值/标准差/中位数/最小/最大 这五样。
tabstat price mpg, statistics(mean sd p50 min max)

* 加 by() 分组 —— 一张表直接对比国产 vs 进口：
tabstat price mpg, statistics(mean sd p50 min max) by(foreign)
* 解读：
*   价格：进口均值 6385 vs 国产 6072 —— 差不多，但进口的中位数 5759
*         明显高于国产 4782.5（国产车里几辆豪车拽高了均值）。
*   油耗：进口 24.77 mpg vs 国产 19.83 mpg —— 进口车明显更省油。
*   Foreign cars: similar mean price but clearly better mpg (24.8 vs 19.8).

*=== 2.5 bysort：按组分别执行命令 ===*
* bysort 组变量: 命令 —— 先按组排序，再对每组各跑一遍命令。
* 我们要干什么：国产、进口各出一张 summarize 表。
bysort foreign: summarize price mpg
* 和 tabstat, by() 的区别：bysort 输出是"每组一张表"（更详细），
* tabstat by() 是"一张表分组行"（更紧凑）。看习惯选一个即可。

*=== 2.6 egen：给每行贴上"它所在组的均值" ===*
* generate 是"每行各算各的"；egen 能算"跨行"的统计量。
* 我们要干什么：造一个变量 avg_p，国产车行填国产均价，进口车行填进口均价。
egen avg_p = mean(price), by(foreign)
label variable avg_p "本组平均价格 / group mean price"

* 看看前几行：同组的车 avg_p 完全一样 —— 这就是"组均值"变量。
list make price foreign avg_p in 1/5

* 组均值有什么用？—— 立刻能造出"组内偏贵"指示变量：
* （price 无缺失，可放心比较；若有缺失记得 & !missing() —— S2 的坑！）
generate above = price > avg_p
label variable above "价格高于本组均值 / above group mean"
count if above == 1
* 解读：21 辆车比"自己组的平均价"更贵。
* 注意"组内比较"的妙处：一辆 6000 美元的进口车和 6000 美元的国产车,
* 虽然价格相同，但相对各自组的位置可能完全不同。
tabulate foreign above
* 解读：国产 14 辆、进口 7 辆高于本组均值 —— 两组内部"偏贵车"都是少数,
* 又一次说明价格右偏：均值被拽高后，大部分车都在均值以下。

*------------------------------------------------------------------------------*
* Part 3 · 课堂练习 30 分钟 / In-class Practice (30 min)
*------------------------------------------------------------------------------*
* 先恢复干净数据 / Start from a clean copy:
sysuse auto, clear

*=== 练习 1 / Exercise 1 ===*
* 给 mpg（油耗，每加仑英里数）做一张 detail 体检表。回答：
*   (a) p25 / p50 / p75 各是多少？
*   (b) 均值和中位数谁大？由此判断 mpg 是右偏还是左偏？
*   (c) 用 Skewness 的符号验证你的判断。
* Run summarize mpg, detail; report the quartiles and judge the skew.

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
summarize mpg, detail
* (a) p25=18, p50=20, p75=25。中间一半的车油耗在 18~25 mpg。
* (b) 均值 21.30 > 中位数 20 → 右偏（少数特别省油的车拖出右尾巴）。
* (c) Skewness = 0.95 > 0，确认右偏。

*=== 练习 2 / Exercise 2 ===*
* 用 tabstat 做一张按 foreign 分组的 weight（车重，磅）统计表，
* 要求包含：均值、标准差、中位数、最小值、最大值。
* 用一句话比较国产车和进口车的重量。
* One tabstat table of weight by foreign; compare the two groups.

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
tabstat weight, statistics(mean sd p50 min max) by(foreign)
* 解读：国产车平均 3317 磅，进口车平均 2316 磅 ——
* 国产车平均比进口车重约 1000 磅，而且国产组内部差异也更大 (SD 695 vs 433)。

*=== 练习 3 / Exercise 3（弹性题，做不完可课后完成）===*
* 用 egen + generate 找出"比同组（国产/进口）平均水平更省油"的车：
*   (a) 造组均值变量 avg_mpg；
*   (b) 造 0/1 变量 better = mpg 高于本组均值；
*   (c) 数一数这样的车有多少辆。
* Use egen+gen to count cars with above-group-average mpg.

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
egen avg_mpg = mean(mpg), by(foreign)
generate better = mpg > avg_mpg
count if better == 1
* 解读：33 辆车比自己组的平均油耗更省油。
* （mpg 无缺失值，直接比较是安全的；换成 rep78 这类有缺失的变量,
*   就必须写 & !missing(rep78)，否则缺失值会被当成"最大的数"混进来。）

*==============================================================================*
* 本节小结 / Wrap-up
*   描述一组数的三句话：中心（均值/中位数）+ 离散（SD/IQR）+ 形状（偏态）。
*   连续变量 → summarize, detail / tabstat；分类变量 → tabulate。
*   分组比较 → tabstat by() / bysort；组均值变量 → egen mean(), by()。
*   下节课(S4)：走出内置数据，导入真实世界的 CSV / Excel 文件！
*   Next: importing real CSV/Excel data.
*==============================================================================*
