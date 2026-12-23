*==============================================================================*
*  Week 3 · Session 5 — 课后作业参考答案 / Homework Answers
*  【运行前必做】先 cd 到本文件所在的 week3 目录：
*    cd "~/Desktop/stata-course/week3"
*==============================================================================*

clear all
capture log close

* ============================================================
* 第 1 题 / Q1 · 导入与体检
* ============================================================
import delimited "../data/macrodata.csv", clear
describe
summarize
* 解读 / Interpretation:
*   a) 203 行（=203 个季度，1959Q1–2009Q3）× 14 列，全部是数值变量。
*   b) unemp 均值 ≈ 5.88%：半个世纪美国平均失业率接近 6%。
*   c) infl 最小值 ≈ -8.79%（通货紧缩的季度），最大值 ≈ 14.62%
*      （1970 年代石油危机时期的高通胀）。

* ============================================================
* 第 2 题 / Q2 · infl 直方图
* ============================================================
histogram infl, frequency bin(20) ///
    title("Distribution of US Inflation Rate, 1959-2009") ///
    xtitle("Inflation rate (%)") ytitle("Number of quarters")
graph export "session5_hw_hist_infl.png", replace

summarize infl, detail
* 解读 / Interpretation:
*   右偏 / right-skewed。证据有两条：
*   1) 图形证据：峰在 2%–4% 附近，右边拖出长尾（少数高通胀季度拖到 14%+）；
*   2) 数字证据：均值 ≈ 3.96 > 中位数(p50) ≈ 3.24——均值被右尾拉高，
*      正是 S3 学过的“均值 > 中位数 → 右偏”口诀。

* ============================================================
* 第 3 题 / Q3 · 散点图：菲利普斯曲线的第一眼
* ============================================================
twoway scatter infl unemp, ///
    title("Phillips Curve? Inflation vs Unemployment, 1959-2009") ///
    xtitle("Unemployment rate (%)") ytitle("Inflation rate (%)")
graph export "session5_hw_scatter_phillips.png", replace
* 解读 / Interpretation:
*   诚实的回答：看不到教科书上那条清晰的负相关曲线——点云相当散，
*   甚至隐约有点“右上”的味道（1970 年代高失业+高通胀的“滞胀”季度）。
*   这不是你画错了！简单的菲利普斯曲线在 1959–2009 的原始数据里
*   本来就不明显——“理论要接受数据检验”正是我们学统计的原因。
*   第 6 节我们会算出它俩的相关系数（很弱），第 7 节再正式回归。

* ============================================================
* 第 4 题 / Q4 · realcons 年度折线图
* ============================================================
keep if quarter == 1
* ↑ a) 只留每年第一季度，季度数据简化成年度（剩 51 行）。
sort year
* ↑ b) 那一步必做的准备：先按时间变量排序！否则折线来回打结。
twoway line realcons year, ///
    title("US Real Consumption, 1959-2009") ///
    xtitle("Year") ytitle("Real consumption (billions of 2005 USD)")
graph export "session5_hw_line_realcons.png", replace
* 解读 / Interpretation:
*   实际消费半个世纪几乎一路上行，从约 1.7 千（十亿美元）涨到约 9.3 千，
*   涨了 4 倍多；曲线非常平滑——消费比 GDP 更“稳”，这个现象
*   （消费平滑 consumption smoothing）是宏观经济学的重要话题。

* ============================================================
* 第 5 题 / Q5 · tips：按 day 的平均账单条形图
* ============================================================
import delimited "../data/tips.csv", clear
graph bar (mean) total_bill, over(day) ///
    title("Average Total Bill by Day") ///
    ytitle("Mean total bill (USD)")
graph export "session5_hw_bar_bill_day.png", replace
* 解读 / Interpretation:
*   周日 Sun 的平均账单最高（≈21.4 美元），周六 Sat ≈20.4 紧随其后，
*   周四 Thur ≈17.7、周五 Fri ≈17.2 较低——周末聚餐吃得更贵，符合直觉。

* ============================================================
* 第 6 题 / Q6 · 概念题答案
* ============================================================
* a) 分布长什么样 → 直方图 histogram
* b) 房价随时间怎么变 → 折线图 twoway line（画前先 sort 时间）
* c) 两个连续变量的关系 → 散点图 twoway scatter
* d) 组间均值比较 → 条形图 graph bar (mean) ..., over(性别)
* e) 柱子高度是各组的 **统计量（均值）**，不是原始数据——
*    graph bar (mean) 先把每组压缩成一个数再画柱子，
*    这一点和直方图/散点图直接画原始观测不同。

*==============================================================================*
* 自评要点 / Self-check:
*   □ 每张图都有 title + xtitle + ytitle？
*   □ 四个 png 都出现在 week3/ 目录（session5_hw_ 前缀）？
*   □ Q3 的回答是否忠于图形（而不是照抄教科书结论）？
*==============================================================================*
