*==============================================================================*
*  Week 5 · Session 9 — 项目启动与探索性数据分析
*  Project Kickoff & Exploratory Data Analysis (EDA)
*
*  课程 / Course : Stata 数据分析 · 零基础 5 周课 / Stata for Data Analysis — from Zero
*  数据 / Data   : ../data/gapminder.csv（142 国 × 12 个年份 = 1704 行）
*  时长 / Length : 90 分钟 = 30' 理论 + 30' 演示 + 30' 课堂练习
*==============================================================================*

*------------------------------------------------------------------------------*
* Part 0. 开场与目标 / Opening & Objectives
*------------------------------------------------------------------------------*
* 【本节目标 / Today you will learn to】
*   1. 理解"可复现研究"：do 文件 + log 文件 = 任何人可重跑出同样结果。
*      Reproducible research: do-file + log = anyone can re-run your analysis.
*   2. 学会本周唯一新命令：log using / log close（记录全部输出）。
*      New commands this session: log using / log close.
*   3. 为真实数据提出"可回答"的研究问题；完成 gapminder 导入与体检。
*   4. 综合运用 S3/S5/S6 的武器做 EDA：分组统计、直方图、散点、相关。
*
* 【重要提醒 / IMPORTANT】运行本文件前，请先把 Stata 的工作目录切换到
*   本 do 文件所在的 week5 文件夹，例如：
*       cd "/Users/你的用户名/.../stata-course/week5"
*   （菜单 File > Change Working Directory... 也可以。）
*   数据用相对路径 ../data/gapminder.csv 读取。

clear all              // 清空内存里的数据和已存的估计结果 / start fresh
capture log close      // 如果上次有 log 没关，先关掉（capture = 出错也别停）

*==============================================================================*
* Part 1. 理论 30 分钟 / Theory (30 min)
*==============================================================================*

*──────────────────── 统计小课堂 / STATS CORNER ────────────────────*
* 主题一：可复现研究 / Reproducible Research
*
* 【可复现性危机，一句话版】近年学界发现：很多发表的论文，别人拿同样的
*   数据重跑，跑不出同样的结果（丢了代码、忘了当时点过什么菜单……）。
*   One-line replication crisis: many published results cannot be re-run.
*
* 【解药 / The cure】把每一步都写进 do 文件——do 文件就是你的实验记录本。
*   我们课程从第 1 节起坚持"一切写进 do 文件"，就是在为今天做准备。
*
* 【可复现三件套 / The reproducibility trio】
*     ① do 文件  —— 你做了什么（代码）        what you did
*     ② log 文件 —— 你看到了什么（全部输出）   what you saw
*     ③ 数据文件 —— 你用了什么（原始数据）     what you used
*   三件套放在同一个项目文件夹里，任何人（包括三个月后的你自己）
*   都能一键重现全部结果。Anyone can reproduce everything with these three.
*
* 【本周新命令 / New command this week】
*     log using "文件名.log", text replace   // 开始记录，text=纯文本格式
*     ... 中间所有命令和输出都会被抄进 log ...
*     log close                              // 停止记录（结尾必须写！）
*
* 【log 的四个注意事项 / Four things to know about logs】
*   ① log 抄录的是 Results 窗口里出现的一切：你的命令 + Stata 的输出。
*      图形不会进 log——所以图要单独 graph export 成 png。
*   ② 选项 text 让 log 存成纯文本(.log)，任何记事本都能打开；
*      不写 text 会得到 Stata 专用的 .smcl 格式，别人不装 Stata 打不开。
*   ③ 选项 replace：重跑 do 文件时覆盖旧 log——和 save/graph export
*      里的 replace 是同一个道理（可复现 = 随时可以从头重来）。
*   ④ do 文件开头写 capture log close 是安全带——万一上次运行中途
*      报错、log 没关上，重跑也不会被 "log file already open" 卡住。
*
* 主题二：探索性数据分析 EDA / Exploratory Data Analysis
*
* 建模之前必须先"看"数据。EDA 万变不离其宗，就三个问题 / EDA's 3 questions:
*     ① 分布长什么样？   What does each variable's distribution look like?
*        （工具：summarize, detail / histogram —— S3、S5 学过）
*     ② 组间差多少？     How do groups differ?
*        （工具：bysort / tabstat, by() —— S3 学过）
*     ③ 变量之间什么关系？How are variables related?
*        （工具：twoway scatter / correlate —— S5、S6 学过）
*   先看数据再建模，防止"跑黑箱"——不看数据就跑回归 = 闭着眼睛开车。
*────────────────────────────────────────────────────────────────────*

* 【研究问题怎么提 / How to pose a research question】
*   模糊的问法："寿命和钱有关吗？"  Too vague: "Is lifespan related to money?"
*   可回答的问法（我们本周的贯穿问题）：
*     ★ 人均 GDP 如何影响预期寿命？关系是直线吗（是否边际递减）？
*     ★ 控制大洲差异之后，人均 GDP 翻倍与预期寿命的关联有多大？
*   好问题的特征：变量明确（gdppercap, lifeexp）、样本明确（2007 年
*   截面）、可以用我们学过的工具回答（描述统计 → 画图 → 回归）。

* 【认识 gapminder 数据 / Meet the gapminder data】
*   来源：Gapminder 基金会（瑞典统计学家 Hans Rosling 创办）。
*   结构：142 个国家 × 12 个年份（1952–2007，每 5 年一次）= 1704 行。
*   这种"国家×年"的结构叫面板数据 (panel data)——同一批个体被反复观测。
*   面板回归是大学高年级内容；本项目先取 2007 年的横截面 (cross-section)，
*   即"每个国家只留 2007 年这一行"，142 行，回到我们熟悉的世界。
*   变量 / Variables:
*     country    国家名（字符串）        continent  大洲（字符串，5 个取值）
*     year       年份                    lifeexp    预期寿命（岁）
*     pop        人口                    gdppercap  人均 GDP（美元）

* ---- 说到做到：现在就打开本项目的 log，下面的一切都会被记录 ----
log using "session9_project.log", text replace
display "=== Session 9 project log 开始记录 / logging started ==="

*==============================================================================*
* Part 2. 演示 30 分钟 / Demo (30 min)
*==============================================================================*

*--------------------------------------------------------------*
* 2.1 导入与体检 / Import & health check
*--------------------------------------------------------------*
import delimited "../data/gapminder.csv", clear

* CSV 的原始表头是 country,continent,year,lifeExp,pop,gdpPercap ——
* 注意 lifeExp / gdpPercap 里有大写字母！Stata 变量名是区分大小写的
* (case-sensitive)：lifeExp 和 lifeexp 是两个不同的名字。
* 好习惯：导入后第一步统一转成小写，之后敲命令再也不用回忆大小写。
* Good habit: lowercase all variable names right after import.
rename *, lower       // * 是通配符：把所有变量名改成小写

* 体检四板斧（S4 的老朋友）/ The 4-step health check from S4:
describe              // 几行几列、每列什么类型 / rows, columns, types
count                 // 1704 行 = 142 国 x 12 年
list country continent year lifeexp gdppercap in 1/5   // 先看前 5 行长相
summarize             // 每个数值变量的 Obs/Mean/Min/Max 快速过一遍
tabulate continent    // 5 个大洲；非洲行最多（52 国 x 12 年 = 624 行）
tabulate year         // 12 个年份，每个正好 142 行——面板很"整齐"
misstable summarize   // 检查缺失：本数据无缺失（表是空的=干净）
duplicates report     // 检查重复行：无重复
* browse              // GUI 命令只写在注释里：想亲眼看表格时手动执行

*--------------------------------------------------------------*
* 2.2 取 2007 年横截面并保存 / Keep the 2007 cross-section & save
*--------------------------------------------------------------*
keep if year == 2007
count                 // 142 行：每个国家一行，这就是我们的分析样本
save "session9_gap2007.dta", replace   // 存成 Stata 母语格式，S10 还要用

*--------------------------------------------------------------*
* 2.3 EDA 第①问：分布长什么样？ / Q1: distributions
*--------------------------------------------------------------*
* --- 预期寿命 lifeexp ---
summarize lifeexp, detail
* 读表 / Read it: 均值 mean = 67.0 < 中位数 p50 = 71.9，
* 偏度 Skewness = -0.68 < 0 —— 左偏 (left-skewed)：
* 大多数国家已经比较长寿，少数国家（多在非洲）把左边的尾巴拖得很长。
* 注意方向：S3 我们见的工资/房价是右偏（mean > p50），这里正好相反。
histogram lifeexp, ///
    title("2007 Life Expectancy: left-skewed") ///
    xtitle("Life expectancy (years)") ytitle("Density")
graph export "session9_hist_lifeexp.png", replace

* --- 人均 GDP gdppercap ---
summarize gdppercap, detail
* 读表: 均值 11680 远大于中位数 6124，Skewness = +1.21 —— 严重右偏！
* Heavily right-skewed: a few rich countries drag the mean far above median.
histogram gdppercap, ///
    title("2007 GDP per capita: heavily right-skewed") ///
    xtitle("GDP per capita (USD)") ytitle("Density")
graph export "session9_hist_gdp.png", replace
* 【预告 / Preview】右偏这么严重的变量，下节课我们会"取对数"驯服它。

*--------------------------------------------------------------*
* 2.4 EDA 第②问：组间差多少？ / Q2: group differences
*--------------------------------------------------------------*
bysort continent: summarize lifeexp
* 一张更紧凑的定制表 / A compact custom table:
tabstat lifeexp gdppercap, by(continent) statistics(mean p50 sd n)
* 读表: 2007 年平均预期寿命 Africa 54.8 < Asia 70.7 < Americas 73.6
*       < Europe 77.6 < Oceania 80.7。非洲与大洋洲相差约 26 岁！
*       人均 GDP 的排序几乎一致——钱和寿命看起来确实"同进退"。
* 组间比较配一张条形图（S5：graph bar 画的是统计量，不是原始值）:
graph bar (mean) lifeexp, over(continent) ///
    title("Mean life expectancy by continent, 2007") ///
    ytitle("Mean life expectancy (years)")
graph export "session9_bar_continent.png", replace
* 图形解读: 五根柱子把 26 岁的洲际落差一眼画了出来——
* 报告里"表给精确数字、图给直观冲击"，两者配合使用。

*--------------------------------------------------------------*
* 2.5 EDA 第③问：变量之间什么关系？ / Q3: relationships
*--------------------------------------------------------------*
twoway (scatter lifeexp gdppercap), ///
    title("Life expectancy vs GDP per capita, 2007") ///
    xtitle("GDP per capita (USD)") ytitle("Life expectancy (years)")
graph export "session9_scatter_raw.png", replace
* ★ 关键观察 / KEY: 点云不是直线，是一条先陡后平的曲线！
*   穷国每多 1000 美元，寿命上升得很快；富国再多 1000 美元几乎没变化。
*   The cloud is BENT: steep among poor countries, flat among rich ones.
*   这叫"边际递减"——它就是下节课取对数的全部动机。

correlate lifeexp gdppercap pop
* 读表: corr(lifeexp, gdppercap) = 0.68，正相关、中等偏强；
*       corr(lifeexp, pop) = 0.05，人口多少与寿命几乎无关。
* 但注意：相关系数 r 度量的是"像不像一条直线"——图明明是弯的，
* r = 0.68 其实低估了两者关系的紧密程度。图 + 数字要一起看！

*==============================================================================*
* Part 3. 课堂练习 30 分钟 / In-class Practice (30 min)
*==============================================================================*

*--------------------------------------------------------------*
* 练习 1 / Exercise 1：1952 vs 2007 —— 世界变好了吗？
*   取 1952 年截面，算各大洲平均预期寿命，与 2007 年对比。
*   提示：重新 import 全量数据（别忘 rename *, lower），
*         keep if year == 1952，再用 tabstat。
*--------------------------------------------------------------*
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
import delimited "../data/gapminder.csv", clear
rename *, lower
keep if year == 1952
tabstat lifeexp, by(continent) statistics(mean n)
* 1952: Africa 39.1  Americas 53.3  Asia 46.3  Europe 64.4  Oceania 69.3
use "session9_gap2007.dta", clear      // 换回刚才存好的 2007 截面
tabstat lifeexp, by(continent) statistics(mean n)
* 2007: Africa 54.8  Americas 73.6  Asia 70.7  Europe 77.6  Oceania 80.7
* 解读 / Interpretation: 55 年间每个大洲都大幅进步——非洲 +15.7 岁、
* 亚洲 +24.4 岁（进步最大）、欧洲 +13.2 岁。世界确实在变好；
* 但 2007 年非洲(54.8)甚至还没达到欧洲 1952 年的水平(64.4)——差距仍在。

*--------------------------------------------------------------*
* 练习 2 / Exercise 2：2007 年寿命最高与最低的 5 个国家
*   提示：gsort -lifeexp 降序 + list in 1/5；再 sort lifeexp 升序 + list。
*--------------------------------------------------------------*
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
gsort -lifeexp                          // 降序：寿命最高的排最前
list country continent lifeexp in 1/5
* 最高 / Top 5: Japan 82.6, Hong Kong(China) 82.2, Iceland 81.8,
*               Switzerland 81.7, Australia 81.2 —— 全是高收入经济体。
sort lifeexp                            // 升序：寿命最低的排最前
list country continent lifeexp in 1/5
* 最低 / Bottom 5: Swaziland 39.6, Mozambique 42.1, Zambia 42.4,
*                  Sierra Leone 42.6, Lesotho 42.6 —— 全部在非洲。

*--------------------------------------------------------------*
* 练习 3（弹性题，超时可课后做）/ Exercise 3 (flexible):
*   2007 年有多少国家预期寿命超过 75 岁？各大洲各占几个？
*   提示：count if + tabulate ... if。
*--------------------------------------------------------------*
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
count if lifeexp > 75
tabulate continent if lifeexp > 75
* 解读: 共 44 国超过 75 岁，欧洲独占一半（22 国），非洲仅 1 国
* （Reunion 留尼汪）——又一次印证了第②问看到的组间差距。
* （小提醒：lifeexp 无缺失，这里不加 !missing() 也安全；
*   若换成有缺失的变量，记得 S2 的教训：缺失值是"最大的数"！）

*==============================================================================*
* 收尾 / Wrap-up
*==============================================================================*
* 今天我们完成了项目的前半程：提出研究问题 → 导入体检 → 2007 截面 →
* EDA 三问（左偏的寿命、严重右偏的 GDP、弯曲的散点、r=0.68）。
* 下节课(S10)：取对数把"弯的"掰直，跑 m1/m2/m3 三个回归并组装最终报告。
* Next session: log transform, three regressions, and the final report.
*
* 【下课前 3 个口头自测 / Quick oral self-check】
*   Q1 可复现三件套是哪三件？为什么 do 文件开头要 capture log close？
*      (答: do + log + 数据；防止上次没关的 log 卡住这次运行。)
*   Q2 lifeexp 左偏还是右偏？你用哪两个数字判断的？
*      (答: 左偏；mean 67.0 < p50 71.9，且 Skewness < 0。)
*   Q3 散点图是弯的，r = 0.68 会高估还是低估两者关系？
*      (答: 低估——r 只度量"像不像直线"，弯曲的紧密关系会被打折。)

log close        // ★ 结尾必须关闭 log —— 三件套之一才算完整落袋
display "Session 9 完成！do 文件旁边应多出 session9_project.log 和 4 张 png。"
* 课后小任务：用记事本/文本编辑器打开 session9_project.log 看一眼——
* 你今天的全部命令和输出都在里面，这就是"可复现"的物证。

*==============================================================================*
* 本节命令清单 / Commands used today
*   新解锁 new: log using ... , text replace   /   log close
*   复习 review: import delimited, rename *, lower, describe, count, list,
*     summarize(detail), tabulate, misstable, duplicates, keep if, save, use,
*     histogram, twoway scatter, graph export, bysort, tabstat, correlate,
*     gsort, sort
*==============================================================================*
