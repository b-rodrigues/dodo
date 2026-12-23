*==============================================================================*
*  Week 5 · Session 9 — 课后作业参考答案
*  Homework Answers: gapminder 数据理解报告
*
*  【运行前提醒】先 cd 到本 do 文件所在的 week5 目录。
*==============================================================================*

clear all
capture log close
log using "session9_answers.log", text replace

*------------------------------------------------------------------------------*
* 第 1 题：导入与"名片信息" / Q1: Import & basic facts
*------------------------------------------------------------------------------*
* 1a. 导入并统一小写变量名
import delimited "../data/gapminder.csv", clear
rename *, lower
* 为什么要 rename *, lower？CSV 表头里是 lifeExp、gdpPercap（带大写），
* 而 Stata 变量名区分大小写——统一小写后，敲命令再也不用回忆大小写，
* 也保证同学之间、以及你和三个月后的自己写的代码互相兼容。

* 1b. 几行几列
describe        // 6 个变量（列）
count           // 1704 行（观测）
* 答: 1704 行 x 6 列。1704 = 142 个国家 x 12 个年份。

* 1c. 年份范围
summarize year          // 最小 1952，最大 2007
tabulate year           // 12 个年份：1952,1957,...,2007，每 5 年一次
* 答: 1952–2007，每 5 年一个观测，共 12 个年份；每个年份恰好 142 行，
*     说明面板"完整平衡"——没有哪个国家缺某一年。No gaps in the panel.

*------------------------------------------------------------------------------*
* 第 2 题：各大洲有多少个国家？ / Q2: Countries per continent
*------------------------------------------------------------------------------*
* 2a. 取 2007 截面
keep if year == 2007
count           // 142 行，每行 = 一个国家
* 注意：如果不先取截面就 tabulate continent，数出来的是"国家x年"行数
* （例如 Africa 是 624），会把国家数放大 12 倍——这是常见错误。

* 2b. 各大洲国家数
tabulate continent
* 答: Africa 52 国（最多）、Asia 33、Europe 30、Americas 25、
*     Oceania 2 国（最少：只有 Australia 和 New Zealand）。

*------------------------------------------------------------------------------*
* 第 3 题：2007 年分组统计表 / Q3: Group statistics for 2007
*------------------------------------------------------------------------------*
tabstat lifeexp gdppercap, by(continent) statistics(mean p50 sd n)
* 答: 平均寿命最高的洲是 Oceania（80.7 岁，但只有 2 国，样本很小），
*     其次 Europe 77.6；最低是 Africa（54.8 岁）。
*     Oceania has the highest mean life expectancy, Africa the lowest.
*     人均 GDP 的排序与寿命几乎一致（Africa 约 3089 美元 vs
*     Europe 约 25054 美元）——初步暗示"钱与寿命同进退"。

*------------------------------------------------------------------------------*
* 第 4 题：两张图 / Q4: Two graphs
*------------------------------------------------------------------------------*
* 4a. gdppercap 直方图
histogram gdppercap, ///
    title("GDP per capita across countries, 2007") ///
    xtitle("GDP per capita (USD)") ytitle("Density")
graph export "session9_hw_hist.png", replace
* 图形解读: 严重右偏——大多数国家挤在低收入区，少数富国拖出长长的右尾。
* 数字印证: summarize gdppercap, detail 里 mean(11680) >> p50(6124)。

* 4b. 散点图
twoway (scatter lifeexp gdppercap), ///
    title("Life expectancy vs GDP per capita, 2007") ///
    xtitle("GDP per capita (USD)") ytitle("Life expectancy (years)")
graph export "session9_hw_scatter.png", replace

* 4c. 相关系数
correlate lifeexp gdppercap
* r = 0.68：正相关、中等偏强。

*------------------------------------------------------------------------------*
* 第 5 题：三句观察 / Q5: Three observations
*------------------------------------------------------------------------------*
* 观察 1: 人均 GDP 严重右偏，均值(约 11680 美元)被少数富国拉高，远大于
*   中位数(约 6124 美元)；描述"典型国家"的收入时用中位数更诚实。
*   GDP per capita is heavily right-skewed: mean far exceeds median.
*
* 观察 2: ★ 散点不是直线！它先陡后平：在穷国区间，收入每增加一点，
*   寿命上升很快；到了富国区间，同样多的钱几乎买不来更多寿命——
*   钱对寿命的作用是"边际递减"的。The scatter is NOT a straight line;
*   the payoff of income diminishes as countries get richer.
*   这也提醒我们：r = 0.68 只度量"像不像直线"，弯曲关系会被它低估。
*
* 观察 3: 组间差距巨大：2007 年非洲平均寿命 54.8 岁，比大洋洲(80.7)低约
*   26 岁；寿命垫底的国家清一色在非洲。任何"GDP 与寿命"的模型都应该
*   考虑大洲差异——这正是下一节课加入大洲虚拟变量的动机。
*   Continental gaps are huge, motivating continent dummies in S10.

*------------------------------------------------------------------------------*
* 收尾 / Wrap-up
*------------------------------------------------------------------------------*
log close
display "答案运行完毕：session9_answers.log + session9_hw_hist.png + session9_hw_scatter.png"
