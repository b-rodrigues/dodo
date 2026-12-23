*==============================================================================*
*  Week 5 · Session 10 — 建模、报告与结课
*  Modeling, the Final Report & Course Wrap-up
*
*  课程 / Course : Stata 数据分析 · 零基础 5 周课 · 最后一课！ / from Zero — Final Session
*  数据 / Data   : ../data/gapminder.csv 的 2007 年横截面（142 国）
*  时长 / Length : 90 分钟 = 30' 理论 + 30' 演示 + 30' 课堂练习
*==============================================================================*

*------------------------------------------------------------------------------*
* Part 0. 开场与目标 / Opening & Objectives
*------------------------------------------------------------------------------*
* 【本节目标 / Today you will learn to】
*   1. 理解"为什么对右偏变量取对数"，会用 gen ln_x = ln(x) 做变换。
*   2. 会解读 log-x 模型的系数："GDP 每翻一倍，寿命平均 +β×0.693 年"。
*   3. 三步建模并比较：m1 直线 → m2 取对数 → m3 加大洲虚拟变量。
*   4. 组装最终可复现报告：do + log + png + 双语结论。
*
* 【运行前提醒】先 cd 到本 do 文件所在的 week5 目录：
*     cd "/Users/你的用户名/.../stata-course/week5"

clear all
capture log close

*==============================================================================*
* Part 1. 理论 30 分钟 / Theory (30 min)
*==============================================================================*

*──────────────────── 统计小课堂 / STATS CORNER ────────────────────*
* 主题：为什么取对数？ / Why take logs?
*
* 【思想实验 / Thought experiment】下面两次"涨薪"，哪次对寿命影响大？
*     A国：人均 GDP 从  1,000 涨到  2,000 美元（+1000，翻了一倍）
*     B国：人均 GDP 从 40,000 涨到 41,000 美元（+1000，只涨 2.5%）
*   直觉告诉我们：A 影响大得多——1000 美元对穷国是疫苗、干净水、粮食；
*   对富国只是九牛一毛。上节课散点图"先陡后平"的弯曲，画的就是这件事。
*
* 【结论 / The point】收入对寿命的作用是"按比例"起效的 (proportional)，
*   不是"按绝对量"起效的。可我们的直线模型 y = b0 + b1*x 偏偏假设：
*   "x 每 +1 美元，y 变化固定的 b1"——不管这 1 美元发生在穷国还是富国。
*   模型假设和数据形状打架，直线当然拟合不好。
*
* 【对数登场 / Enter the logarithm】ln() 的神奇性质：
*     等距离 = 等比例。 Equal distance in ln = equal RATIO in原变量.
*   验证一下（display 当计算器，S1 的老朋友）:
display ln(2000) - ln(1000)     // = 0.693
display ln(41000) - ln(40000)   // = 0.0247，小得多！
display ln(2)                   // 0.693 —— "翻一倍"在对数尺上永远走 0.693
*   把 x 换成 ln(x) 后，"从 1000 到 2000"和"从 20000 到 40000"
*   在横轴上走过同样的距离——"按比例起效"被直线模型接住了。
*
* 【副作用也是好事 / A happy side-effect】右偏分布取对数后更对称：
*   长长的右尾被 ln 压缩，挤成一团的左侧被拉开。一会儿画直方图验证。
*
* 【系数怎么解读 / Reading the coefficient】模型 lifeexp = b0 + b1*ln(gdp):
*     ★ 现成句式：GDP 每翻一倍，寿命平均变化 b1 × ln(2) ≈ b1 × 0.693 年。
*     例：若 b1 ≈ 7.2，则 GDP 翻倍 ≈ 寿命 +7.2×0.693 ≈ +5.0 年。
*   （为什么是 0.693？翻倍 = ln 增加 ln(2)=0.693，再乘斜率 b1。
*     记住句式即可，背后的微积分留给大学。）
*────────────────────────────────────────────────────────────────────*

* 【最终报告的骨架 / Skeleton of the final report】
*   一份合格的数据分析报告 = 五段式：
*     ① 问题 Question   研究问题一句话（S9 已提好）
*     ② 数据 Data       来源、样本（2007 年 142 国）、关键变量
*     ③ 方法 Methods    描述统计 + 图 + 三个递进的回归模型
*     ④ 结果 Results    回归表(estimates table) + 关键图 + 系数人话翻译
*     ⑤ 结论与局限 Conclusion & Limitations
*        ★ 局限必须写：相关≠因果！横截面数据不能说"GDP 导致长寿"——
*          也许是健康的人口更能发展经济（反向因果），也许有教育、制度
*          等变量同时推动两者（遗漏变量，S8 讲过）。
*
* 【本节新命令 / New this session】
*     gen ln_x = ln(x)     对数变换（ln 函数 S1 就在计算器里见过）
*     ib#.变量             回归中更换虚拟变量的基准组（演示一次）
*   除此之外没有任何新命令——今天是 S1–S9 全部武器的总决战。

* ---- 打开本节项目 log / Open today's log ----
log using "session10_project.log", text replace
display "=== Session 10 project log 开始记录 / logging started ==="

*==============================================================================*
* Part 2. 演示 30 分钟 / Demo (30 min)
*==============================================================================*

*--------------------------------------------------------------*
* 2.1 重建 2007 年分析样本 / Rebuild the 2007 sample
*     （从原始 CSV 重走一遍，体现"可复现"精神；
*       你也可以 use "session9_gap2007.dta", clear 直接接上节课。）
*--------------------------------------------------------------*
import delimited "../data/gapminder.csv", clear
rename *, lower                  // 老规矩：导入后第一步统一小写
keep if year == 2007
count                            // 142 行

*--------------------------------------------------------------*
* 2.2 模型一 m1：直线 / Model 1: the straight line
*--------------------------------------------------------------*
regress lifeexp gdppercap
estimates store m1
* 读表 / Read it:
*   斜率 = 0.00064：人均 GDP 每 +1 美元，寿命 +0.00064 年——数字没错，
*   但"每 1 美元"这个单位太小，读起来别扭；R² = 0.46。
* 画出来看看直线哪里不舒服 / See WHERE the line fails:
twoway (scatter lifeexp gdppercap) (lfit lifeexp gdppercap), ///
    title("m1: a straight line struggles") ///
    xtitle("GDP per capita (USD)") ytitle("Life expectancy (years)")
graph export "session10_fit_raw.png", replace
* 图形解读: 低收入区一大团点远在直线上下两侧（穷国区间涨得比直线陡），
* 高收入区直线又追不上点云放平的趋势——直线两头不讨好。
* The line misses the steep rise among poor countries AND the plateau
* among rich ones. 上节课就说：这关系是弯的。

*--------------------------------------------------------------*
* 2.3 取对数 / The log transform
*--------------------------------------------------------------*
gen ln_gdp = ln(gdppercap)       // ★ 本课新命令：对数变换
label variable ln_gdp "ln(GDP per capita)"

* 取对数前后的直方图对比 / Before vs after:
histogram gdppercap, ///
    title("Before: gdppercap, heavily right-skewed") ///
    xtitle("GDP per capita (USD)")
graph export "session10_hist_raw.png", replace
histogram ln_gdp, ///
    title("After: ln_gdp, roughly symmetric") ///
    xtitle("ln(GDP per capita)")
graph export "session10_hist_ln.png", replace
summarize gdppercap, detail      // Skewness = +1.21 严重右偏
summarize ln_gdp, detail         // Skewness = -0.15 几乎对称！
* 长右尾被 ln 压扁了——这就是"右偏取对数更对称"。

*--------------------------------------------------------------*
* 2.4 模型二 m2：对数模型 / Model 2: lifeexp ~ ln_gdp
*--------------------------------------------------------------*
regress lifeexp ln_gdp
estimates store m2
* 读表 / Read it:
*   斜率 b1 = 7.20（p < 0.001，95% CI [6.33, 8.08]，不含 0，显著）。
*   ★ 人话翻译（背下这个句式！）:
*     GDP 每翻一倍，预期寿命平均 +7.20 × 0.693 ≈ +5.0 年。
display 7.20 * ln(2)             // ≈ 4.99 年
*   R² 从 0.46 跳到 0.65 —— 同一个 y，同样只用一个解释变量，
*   仅仅换了个"尺子"，解释力大幅提升：形状对了，模型才对。
*   （截距 4.95 的 p = 0.20 不显著；ln_gdp=0 即人均 GDP=1 美元，
*     样本外的外推，截距本来就不必过度解读。）
* 拟合图：在 ln 尺度上，点云终于"变直"了 / The cloud straightens out:
twoway (scatter lifeexp ln_gdp) (lfit lifeexp ln_gdp), ///
    title("m2: straight at last, on the log scale") ///
    xtitle("ln(GDP per capita)") ytitle("Life expectancy (years)")
graph export "session10_fit_ln.png", replace

*--------------------------------------------------------------*
* 2.5 模型三 m3：加入大洲虚拟变量 / Model 3: + continent dummies
*--------------------------------------------------------------*
encode continent, gen(continent_n)     // 字符串 → 带标签的数值 (S8)
label list continent_n                 // Africa=1 ... 基准组默认取 1
regress lifeexp ln_gdp i.continent_n
estimates store m3
* 读表 / Read it:
*   ln_gdp 系数从 7.20 降到 4.63 —— S8 的"遗漏变量"现身说法：
*   m2 里 ln_gdp 的功劳有一部分其实是大洲差异的（富国扎堆欧洲）。
*   虚拟变量（基准组 = Africa）:
*     Asia +10.1：控制收入后，亚洲国家比非洲国家平均长寿 10.1 年；
*     Americas +11.7、Europe +11.3、Oceania +12.9，全部显著。
*   即使收入相同，非洲仍系统性落后——疾病负担(艾滋/疟疾)等收入之外
*   的因素在起作用。调整 R² = 0.76。

*--------------------------------------------------------------*
* 2.6 三模型并排比较 / Compare all three models
*--------------------------------------------------------------*
estimates table m1 m2 m3, stats(r2 r2_a N) b(%9.3f) star
* 读表: 调整 R²  m1 0.457 → m2 0.652 → m3 0.759，一步一个台阶。
* 比较模型用调整 R²（S8：它对"乱塞变量"有惩罚），本表 r2_a 一行。
* 这张表就是最终报告"结果"部分的核心表格。

*--------------------------------------------------------------*
* 2.7 报告组装示范 / Assembling the report
*--------------------------------------------------------------*
* 交付物三件套+1 / Deliverables:
*   session10_lecture.do（代码）+ session10_project.log（全部输出）
*   + 若干 png（图）+ 结论注释块（写在 do 文件末尾即可）。
* 写结论时，直接把上面读表的"人话翻译"搬进五段式模板：
*   问题→数据→方法→结果（表+图）→结论与局限（相关≠因果！）。
* 完整范文见 session10_answers.do —— 它就是一份可以直接交的项目文件。

*==============================================================================*
* Part 3. 课堂练习 30 分钟 / In-class Practice (30 min)
*==============================================================================*

*--------------------------------------------------------------*
* 练习 1 / Exercise 1：更换基准组（ib#. 试一次）
*   把 m3 重跑一遍，但让 Asia（continent_n 里编号 3）当基准组：
*     regress lifeexp ln_gdp ib3.continent_n
*   问：(a) Africa 的系数是多少？和 m3 里 Asia 的系数什么关系？
*       (b) 在原 m3（基准组 Africa）里，"Asia +10.1"这句话怎么说才准确？
*--------------------------------------------------------------*
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
regress lifeexp ln_gdp ib3.continent_n
* (a) Africa 系数 = -10.1：以亚洲为参照，控制收入后非洲平均短寿 10.1 年。
*     它恰好是 m3 里 Asia 系数(+10.1)的相反数——换基准组只是换"参照物"，
*     模型本身（R²、ln_gdp 系数 4.63）纹丝不动。
* (b) 准确说法：控制人均 GDP（对数）后，亚洲国家的预期寿命比"非洲
*     国家"平均高 10.1 年——虚拟变量系数永远是"相对基准组"的差异。
* 彩蛋观察: 以 Asia 为基准后，Americas/Europe/Oceania 的系数都不显著——
* 控制收入后，这四个洲彼此差不多，真正掉队的只有非洲。

*--------------------------------------------------------------*
* 练习 2 / Exercise 2：用调整 R² 选模型
*   对比 m2 与 m3 的调整 R²（看 2.6 的表），用一句话说明你选哪个模型。
*--------------------------------------------------------------*
* --- 你的答案（写注释即可）/ your answer as a comment ---


* 参考答案 / Answer:
* 调整 R²: m2 = 0.652，m3 = 0.759。调整 R² 已对"多塞变量"做了惩罚，
* m3 仍明显更高，说明大洲虚拟变量带来的是真解释力——选 m3。
* Adjusted R-squared rises from 0.652 to 0.759 despite the penalty,
* so the continent dummies earn their place: choose m3.

*--------------------------------------------------------------*
* 练习 3（弹性题）/ Exercise 3 (flexible):
*   在 m3 里 ln_gdp 系数是 4.63。用 display 算出：控制大洲后，
*   GDP 翻倍对应寿命平均增加几年？和 m2 的"约 5 年"比说明了什么？
*--------------------------------------------------------------*
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
display 4.63 * ln(2)     // ≈ 3.2 年
* 控制大洲后，GDP 翻倍 ≈ 寿命 +3.2 年（m2 里是 ≈5.0 年）。
* 差额正是原先被 ln_gdp "冒领"的大洲效应——控制变量让归因更干净。

*==============================================================================*
* 收尾 / Wrap-up
*==============================================================================*
log close
display "Session 10 完成！最后一次检查：log 关了吗？png 都导出了吗？"

*==============================================================================*
*  ★★★ 结课寄语 / PARTING WORDS ★★★
*==============================================================================*
* 五周前你还没写过一行代码；今天你已经独立完成了：导入清洗 → 描述统计
* → 画图 → 假设检验 → 一元/多元回归 → 一份可复现的双语分析报告。
* 你现在拥有的不是"几十条命令"，而是一套完整的实证分析思维：
*   先看数据（EDA）→ 让模型迁就数据的形状（取对数）→ 控制混杂（虚拟
*   变量）→ 诚实地说出局限（相关≠因果）。这套思维走到哪里都值钱。
*
* 【下一步的路标 / Where to go next】只指路，不展开——每一个方向
*  都建立在你已学会的 regress 之上：
*   1. 面板数据与固定效应 (xtreg)：gapminder 本来就是 142 国 x 12 年的
*      面板——不只用 2007 年，把每个国家"自己和自己比"，控制所有
*      不随时间变化的国家特征。搜索关键词: fixed effects, xtreg。
*   2. 稳健标准误 (vce(robust))：当误差的波动幅度不均匀时（计量课上叫
*      "异方差"），给标准误加一层保险。用法只是在 regress 后加个选项。
*   3. 因果推断 (causal inference)：从"相关"走向"因果"的工具箱——
*      工具变量、双重差分 (DID)、断点回归 (RDD)。这是现代经济学实证
*      研究的心脏，大学里最值得追的课。
*   4. 时间序列 (time series)：GDP、通胀这类"按时间排队"的数据有自己
*      的一套方法 (tsset, 滞后项, ARIMA)。
*   5. 论文级回归表 (esttab / outreg2)：外部命令，一行代码把
*      estimates table 变成期刊排版的表格（需联网 ssc install）。
*   6. 把 Python 当第二语言：Stata 是社科实证的瑞士军刀，Python 是
*      通用编程的世界语。有余力时不妨用 Python 分析同一份 gapminder
*      数据，对照两种工具的不同做法，你会发现思维完全相通。
*
* 记住：你与数据的每一次对话，都请留下 do 文件。祝编码愉快！
* Keep every conversation with data in a do-file. Happy coding!
*==============================================================================*

*==============================================================================*
* 本节命令清单 / Commands used today
*   新解锁 new: gen ln_x = ln(x)（对数变换）; ib#.（基准组切换，演示一次）
*   复习 review: import delimited, rename *, lower, keep if, regress,
*     estimates store/table, twoway scatter/lfit, histogram, graph export,
*     encode, i.因子, summarize(detail), label, display, log using/close
*==============================================================================*
