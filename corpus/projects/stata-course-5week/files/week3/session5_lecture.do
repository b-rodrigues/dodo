*==============================================================================*
*  Week 3 · Session 5 — 用图说话：Stata 绘图
*  Telling Stories with Graphs: histogram / scatter / line / bar
*
*  课程 / Course : Stata 数据分析 · 零基础 5 周课 / Stata for Data Analysis — from Zero
*  时长 / Length : 90 分钟 = 30' 理论 + 30' 演示 + 30' 课堂练习
*==============================================================================*

*------------------------------------------------------------------------------*
* Part 0 · 开场与目标 / Opening & Objectives
*------------------------------------------------------------------------------*
* 【运行前必做 / BEFORE RUNNING】
*   请先把 Stata 的工作目录切换到本文件所在的 week3 目录，例如：
*   cd "~/Desktop/stata-course/week3"
*   （数据用相对路径 ../data/ 读取，不 cd 会报“file not found”）
*
* 【本节学习目标 / Objectives】
*   1. 会画四种基本图：直方图、散点图、折线图、条形图
*      Four basic plots: histogram, scatter, line, bar.
*   2. 知道“什么问题配什么图”：
*      分布 → 直方图；两个连续变量的关系 → 散点图；
*      时间趋势 → 折线图；组间比较 → 条形图。
*   3. 会加标题和轴标签（title / xtitle / ytitle），会用 graph export 导出 png。
*
* 【新命令解锁 / New commands unlocked today】
*   histogram（含 frequency / bin() / discrete 选项）
*   twoway scatter, twoway line
*   graph bar (mean) ..., over()
*   title() / xtitle() / ytitle()
*   graph export

clear all
capture log close

*------------------------------------------------------------------------------*
* Part 1 · 理论 30 分钟 / Theory (30 min)
*------------------------------------------------------------------------------*

*──────────────── 统计小课堂 / STATS CORNER ────────────────*
* 一、直方图是分布的“画像” / A histogram is a portrait of a distribution
*
*   第 3 节我们用一堆数字描述一组数据：均值、中位数、标准差、p25/p75、偏态。
*   直方图把这些数字全部变成 **一个形状**，一眼看完：
*
*   直方图怎么画出来的（原理，先懂再敲命令）：
*     1) 把横轴（变量的取值范围）切成若干个等宽的小区间，叫“箱”（bin）。
*        比如账单金额 0–10 美元一箱、10–20 一箱、20–30 一箱……
*     2) 数一数每个箱里落进来多少个观测（多少张账单）。
*     3) 每个箱画一根柱子，柱子越高 = 落在这个区间的观测越多。
*
*   从形状上直接读出三件事（对应 S3 学的三组数字）：
*     · 中心 center  → 峰在哪里？（对应 均值/中位数）
*     · 离散 spread  → 图形宽还是窄？（对应 标准差）
*     · 偏态 skew    → 尾巴往哪边拖？右边拖长尾 = 右偏
*                      （对应 S3 的判别口诀：均值 > 中位数 → 右偏）
*   生活例子：全班身高的直方图近似对称的“小山”；
*             全国工资的直方图右边拖一条长尾——少数高收入者把均值拉高。
*
* 二、散点图是关系的“第一眼” / A scatter plot is the first look at a relationship
*
*   一个变量看分布（直方图），两个变量看关系（散点图）。
*   每个观测 = 平面上一个点：横坐标 x、纵坐标 y。
*     · 点云从左下往右上倾斜 → x 大时 y 也大 → 正相关的雏形
*     · 从左上往右下倾斜     → 负相关的雏形
*     · 一团乱云没有方向     → 基本没关系
*   规矩：在谈任何“相关系数”（下一节）或“回归”（下一周）之前，
*         永远【先画散点图】。数字会撒谎，形状不会。
*
* 三、什么问题配什么图 / Which question, which plot
*
*   ┌─────────────────────────────┬──────────────────┐
*   │ 你想问的问题                 │ 用什么图          │
*   ├─────────────────────────────┼──────────────────┤
*   │ 这个变量的分布长什么样？      │ histogram 直方图  │
*   │ 两个连续变量有什么关系？      │ scatter 散点图    │
*   │ 这个变量随时间怎么变？        │ line 折线图       │
*   │ 各组的平均值差多少？          │ bar 条形图        │
*   └─────────────────────────────┴──────────────────┘
*   注意：graph bar (mean) 画的是各组的 **统计量**（比如均值），
*         不是原始数据本身——这点和前三种图不一样。
*────────────────────────────────────────────────────────────*

* 【语法骨架 / Syntax skeleton】（先看懂，Part 2 再逐个上手）
*   histogram 变量                       // 默认纵轴是密度 density
*   histogram 变量, frequency            // 纵轴改成频数（更直观，本课默认用它）
*   histogram 变量, bin(20)              // 手动指定切 20 个箱
*   histogram 变量, discrete             // 离散变量：每个取值一根柱子
*   twoway scatter y变量 x变量           // 散点图：先 y 后 x！
*   twoway line    y变量 时间变量        // 折线图：画之前必须先 sort 时间变量
*   graph bar (mean) 变量, over(分组变量) // 分组均值条形图
*   通用选项：, title("主标题") xtitle("横轴") ytitle("纵轴")
*   导出：graph export "文件名.png", replace

* --- 理论环节小演示：用熟悉的 auto 数据热身 / warm-up with auto ---
sysuse auto, clear

* 第一张直方图：74 辆车的价格分布
histogram price, frequency title("My first histogram: price of 74 cars")
* ↑ 看图：峰在 4000–6000 美元附近，右边拖出长尾（少数豪车）→ 右偏。
*   这正好呼应 S3 学过的数字证据：price 的均值 6165 > 中位数 5006。

* 第一张散点图：车越重越费油吗？
twoway scatter mpg weight, title("Heavier cars, fewer miles per gallon")
* ↑ 看图：点云从左上滑向右下 → 负相关雏形：车越重，每加仑英里数越低。

*------------------------------------------------------------------------------*
* Part 2 · 演示 30 分钟 / Demo (30 min)
*------------------------------------------------------------------------------*
* 主角换成真实数据 tips.csv（S4 认识过它：244 张餐厅账单）。
* 列：total_bill 账单, tip 小费, smoker 是否吸烟桌, day 星期, time 午/晚餐, size 人数。

import delimited "../data/tips.csv", clear
describe
* ↑ 体检习惯不能丢：244 行 6 列；smoker/day/time 是字符串（str 开头），其余数值。

* ---- 演示 1：直方图 · total_bill 的分布 / Distribution of the bill ----
* 要干什么：看账单金额的分布形状。看哪里：峰的位置、尾巴的方向。

histogram total_bill
* ↑ 默认纵轴是 density（密度），柱子面积加总 = 1。初学不直观，我们换频数：

histogram total_bill, frequency
* ↑ 纵轴变成“多少张账单”。峰在 10–20 美元，右边拖长尾 → 右偏。

histogram total_bill, frequency bin(20) ///
    title("Distribution of Total Bill") ///
    xtitle("Total bill (USD)") ytitle("Number of bills")
* ↑ bin(20)：切成 20 个箱，形状更细腻。三件套标题让图“自带说明书”。
*   读图：多数账单 10–25 美元；右偏明显（均值 19.79 > 中位数 17.80，呼应 S3）。

graph export "session5_hist_totalbill.png", replace
* ↑ 把当前这张图存成 png 图片文件，存在当前工作目录（week3/）。
*   replace：文件已存在就覆盖——和 save 的 replace 一个道理。

* ---- 演示 2：散点图 · 账单越大，小费越多吗？/ Does tip rise with bill? ----
* 要干什么：看 tip 和 total_bill 两个连续变量的关系。
* 看哪里：点云整体往哪个方向倾斜。

twoway scatter tip total_bill, ///
    title("Tip vs Total Bill") ///
    xtitle("Total bill (USD)") ytitle("Tip (USD)")
* ↑ 注意语法顺序：先 y（tip）后 x（total_bill）。
*   读图：点云明显从左下伸向右上 → 账单越大小费越多（正相关雏形）。
*   点也越来越“散”：大账单的小费更难预测。
*   下一节课我们就把“正相关”变成一个精确的数字（相关系数 r）。

graph export "session5_scatter_tip_bill.png", replace

* ---- 演示 3：条形图 · 哪天客人最慷慨？/ Which day tips the most? ----
* 要干什么：比较四个星期几的平均小费。看哪里：哪根柱子最高。

graph bar (mean) tip, over(day) ///
    title("Average Tip by Day") ytitle("Mean tip (USD)")
* ↑ (mean) 告诉 Stata：每组算均值再画柱子（不是画原始 244 个点）。
*   读图：Sun 最高（约 3.26 美元），Fri 最低（约 2.73 美元）。
*   但先别下结论“周日客人更慷慨”——Fri 只有 19 张账单，样本很小。
*   “这个差异是真的还是碰巧？”——这正是下一节假设检验要回答的问题。

graph export "session5_bar_tip_day.png", replace

* 顺手再看一个分组比较：午餐 vs 晚餐的平均账单
graph bar (mean) total_bill, over(time) ///
    title("Average Bill: Lunch vs Dinner") ytitle("Mean total bill (USD)")
* ↑ Dinner 约 20.8 美元 > Lunch 约 17.2 美元。晚餐吃得更贵——符合直觉。

* ---- 演示 4：折线图 · 美国 GDP 半个世纪的走势 / Real GDP over time ----
* 换宏观数据 macrodata.csv（S4 作业用过：1959–2009 美国季度数据）。

import delimited "../data/macrodata.csv", clear
describe

* 先看一眼失业率的分布（直方图复习）：
histogram unemp, frequency ///
    title("Distribution of US Unemployment Rate, 1959-2009") ///
    xtitle("Unemployment rate (%)") ytitle("Number of quarters")
* ↑ 大多数季度失业率在 4%–8% 之间，右边拖尾到 10.7%（1982 年衰退）。

* 折线图前的两步准备（缺一不可）：
* 第 1 步：季度数据太密，我们只留每年第一季度，简化成“年度”数据。
keep if quarter == 1
count
* ↑ 剩 51 行 = 51 个年份（1959–2009）。

* 第 2 步：折线图是把点按顺序连起来——顺序错了线就会来回打结。
*          所以画 twoway line 之前必须先 sort 时间变量！
sort year

twoway line realgdp year, ///
    title("US Real GDP, 1959-2009") ///
    xtitle("Year") ytitle("Real GDP (billions of 2005 USD)")
* ↑ 读图：半个世纪 GDP 从约 2.7 万亿涨到约 1.3 万亿×10（约 4.8 倍），
*   整体一路向上，但能看到几处“平台/回落”——对应历次经济衰退。

graph export "session5_line_realgdp.png", replace

* 小结 / Recap：
*   分布 → histogram；关系 → scatter；趋势 → line（先 sort）；组间均值 → bar。
*   每张正式的图都该有 title/xtitle/ytitle，并用 graph export 存档。

*------------------------------------------------------------------------------*
* Part 3 · 课堂练习 30 分钟 / In-class Practice (30 min)
*------------------------------------------------------------------------------*
* 练习用回 tips 数据，先重新读入：

import delimited "../data/tips.csv", clear

* ============================================================
* 练习 1 / Exercise 1
* 画 size（就餐人数）的直方图。
* 提示：size 只取 1,2,3,4,5,6 这 6 个整数，是“离散”变量。
*       先画一张普通的 histogram size, frequency 看看哪里别扭，
*       再加 discrete 选项对比：histogram size, discrete frequency
*       （discrete = 每个取值单独一根柱子，不再人为切箱）
* 问题：几人桌最常见？
* ============================================================

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
histogram size, frequency ///
    title("Party Size (without discrete option)")
* ↑ 别扭之处：Stata 把 1–6 当连续变量切箱，柱子位置和整数对不齐。
histogram size, discrete frequency ///
    title("Distribution of Party Size") ///
    xtitle("Number of people at table") ytitle("Number of bills")
* ↑ discrete 后每个整数一根柱子：2 人桌最常见（150+ 张账单），
*   1 人和 5、6 人的大桌都很少见。

* ============================================================
* 练习 2 / Exercise 2
* 画 tip（纵轴）对 size（横轴）的散点图，加上主标题和两个轴标签。
* 问题：人越多的桌子，小费越多吗？点为什么排成一列一列的？
* ============================================================

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
twoway scatter tip size, ///
    title("Tip vs Party Size") ///
    xtitle("Number of people at table") ytitle("Tip (USD)")
* ↑ 整体趋势：人多的桌子小费更高（正相关雏形），但没有 tip~total_bill 那么整齐。
*   点排成竖列是因为 size 是离散变量，只有 6 个取值——
*   这也提醒我们：散点图更适合两个“连续”变量。

* ============================================================
* 练习 3 / Exercise 3（弹性题：课上来不及可回家做）
* 画“按 smoker 分组的平均小费”条形图，加标题。
* 口头回答：吸烟桌和不吸烟桌的平均小费差别大吗？
* ============================================================

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
graph bar (mean) tip, over(smoker) ///
    title("Average Tip: Smoking vs Non-smoking Tables") ///
    ytitle("Mean tip (USD)")
* ↑ 两根柱子几乎一样高：No 约 2.99 美元，Yes 约 3.01 美元，差不到 2 美分。
*   肉眼判断：基本没差别。到底“统计上”有没有差别？
*   ——这正是下节课 ttest 要正式回答的问题，敬请期待。

*==============================================================================*
* 下节预告 / Next session
*   相关系数与假设检验：p 值从零讲起——全课程最重要的 30 分钟理论课。
*   今天图上看到的“Sun 小费更高”“吸烟桌没差别”，下节课全部用数字裁决。
*==============================================================================*
