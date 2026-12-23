*==============================================================================*
* Week 4 · Session 8 — 多元 OLS 与虚拟变量
* Week 4 · Session 8 — Multiple OLS & Dummy Variables
*==============================================================================*
* 课程 / Course : Stata 数据分析 · 零基础 5 周课 / Stata for Data Analysis — from Zero
* 本节文件 / File: session8_lecture.do
*
* ⚠ 运行前请先 cd 到本文件所在的 week4 目录！
* ⚠ Before running, cd to the week4 folder where this file lives!
*   例如 / e.g.:  cd "~/Desktop/stata-course/week4"
*==============================================================================*

clear all
capture log close

*==============================================================================*
* Part 0 · 开场与学习目标 / Opening & Objectives
*==============================================================================*
* 上节课(S7)留了个悬念：tip ~ total_bill 的斜率是 0.105，
* Last session's cliffhanger: the slope of tip ~ total_bill is 0.105,
* 但账单高的桌子往往人也多——这 0.105 里到底有多少是"人多"的功劳？
* but big bills come from big tables — how much of that 0.105 actually
* belongs to party size?
*
* 今天的答案：把 total_bill 和 size 【一起】放进回归，让每个变量"单独结算"。
* Today's answer: put BOTH into one regression and give each variable
* its own separate bill to settle.
*
* 学习目标 / Objectives:
*   1. 理解"控制其他变量 / 其他条件不变"(ceteris paribus)的含义
*      Understand "holding other variables constant"
*   2. 会跑多元回归 regress y x1 x2 ...，并用标准句式解读系数
*      Run multiple regression and interpret with the standard sentence
*   3. 会用 i.分类变量 造虚拟变量，解读"相对基准组"的系数
*      Use i.factor dummies and read "relative to the base group"
*   4. 字符串分类变量先 encode 再进回归
*      encode string categoricals before regression
*   5. 用调整 R² 比较模型；用 estimates store/table 并排对比
*      Compare models with adjusted R²; line them up with estimates table
*   6. 初步理解"遗漏变量偏差"：为什么加了控制变量系数会变
*      First taste of omitted variable bias
*
* 本节新命令 / New commands today:
*   regress y x1 x2 ...        多元回归 / multiple regression
*   i.varname                  因子变量→自动虚拟变量 / auto dummies
*   encode strvar, gen(newv)   字符串→带标签的数值 / string to labeled numeric
*   estimates store name       暂存一套回归结果 / stash a result set
*   estimates table ...        多模型并排对比 / side-by-side comparison

*==============================================================================*
* Part 1 · 理论 30 min / Theory (30 min)
*==============================================================================*

*──────────────── 统计小课堂 / STATS CORNER ① ────────────────*
* 为什么一元回归不够 / Why one x is not enough
*
* 想象两桌客人 / Picture two tables:
*   A 桌：账单 $50，6 个人   table A: $50 bill, 6 people
*   B 桌：账单 $20，2 个人   table B: $20 bill, 2 people
* A 桌小费多，是因为账单大，还是因为人多？一元回归分不开这两件事：
* A tips more — because of the bigger bill, or the bigger party?
* 在 tip ~ total_bill 里，total_bill 的斜率偷偷"背走了"size 的部分功劳，
* In tip ~ total_bill, the slope secretly carries part of size's credit,
* 因为账单大的桌子几乎总是人更多（两个 x 互相纠缠）。
* because big bills and big parties travel together.
*
* 多元回归的魔法 / The magic of multiple regression:
*     tip = β0 + β1·total_bill + β2·size + ε
* β1 的新含义：★ 在【人数相同】的桌子之间比较，账单每多 1 美元，
* New meaning of β1: ★ comparing tables with the SAME party size,
* 小费平均多 β1 美元 ★ —— 这就是"控制 size / 其他条件不变"。
* each extra $1 of bill adds β1 to the tip — "controlling for size".
*
* 标准解读句式（背下来，终身受用）/ The standard sentence (memorize!):
*   "控制 __ 之后，x 每增加 1 单位，y 平均变化 β 单位。"
*   "Holding __ constant, a one-unit increase in x changes y by β on average."
*────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ② ────────────────*
* 遗漏变量偏差的直觉 / Omitted Variable Bias, the intuition
*
* 还记得 S6 的"冰淇淋销量与溺水人数"吗？两者高度相关，
* Remember S6's ice cream vs drownings? Highly correlated —
* 但幕后推手是【气温】：天热 → 又买冰淇淋又去游泳。
* but the hidden driver is TEMPERATURE: heat → both ice cream and swimming.
* 如果你回归 溺水 ~ 冰淇淋 而漏掉气温，冰淇淋的系数会"冒领"气温的功劳。
* Regress drownings on ice cream without temperature, and ice cream's
* coefficient steals temperature's credit.
*
* 一般规律：漏掉一个【既影响 x 又影响 y】的变量，x 的系数就会张冠李戴。
* Rule: omit a variable that affects BOTH x and y, and x's coefficient
* gets misattributed credit (or blame).
* 今天你会亲眼看到：加入 size 后，total_bill 的系数从 0.105 掉到 0.093。
* Today you'll watch it live: adding size drops total_bill's coefficient
* from 0.105 to 0.093.
*────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ③ ────────────────*
* 虚拟变量：把"类别"塞进方程 / Dummy variables: categories into equations
*
* smoker 的取值是文字 "Yes"/"No"，方程 y = β0 + β1x 里没法乘文字。
* smoker takes values "Yes"/"No" — you cannot multiply text by β.
* 解决办法：造一个 0/1 变量（虚拟变量 dummy）：吸烟桌=1，不吸烟桌=0。
* Solution: a 0/1 dummy — smoking table = 1, non-smoking = 0.
*
* 系数怎么读 / How to read its coefficient:
*   ★ 虚拟变量的系数 = 控制其他变量后，该组相对【基准组】平均高/低多少 ★
*   ★ dummy coefficient = how much higher/lower that group is ON AVERAGE
*     than the BASE group, holding other variables constant ★
*   基准组(base) = 取 0 的那一组，它被"藏"在截距里。
*   The base group (coded 0) hides inside the intercept.
*
* Stata 的贴心语法：写 i.smoker_n，它自动挑一个基准组（默认取值最小的
* Stata's shortcut: write i.smoker_n and it auto-creates dummies, using
* 那组）并为其余每组各造一个虚拟变量。想换基准组：写 ib2.smoker_n
* the lowest value as base. To change the base: ib2.smoker_n makes
* 就以第 2 组为基准（知道有这回事即可，S10 项目课会用到）。
* group 2 the base (just know it exists; we'll use it in S10).
*
* 注意：i. 只吃数值型变量。字符串要先翻译成"带标签的数字"：
* Note: i. only accepts NUMERIC variables. Strings must be translated:
*     encode smoker, gen(smoker_n)
* encode 会按字母顺序编号（No=1, Yes=2）并自动贴好取值标签（S2 的老朋友）。
* encode numbers categories alphabetically (No=1, Yes=2) and attaches
* value labels automatically (your old friend from S2).
*────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ④ ────────────────*
* R² vs 调整 R² / R-squared vs Adjusted R-squared
*
* 一个不太光彩的数学事实：往回归里【随便】多塞一个变量——哪怕是
* An awkward math fact: throw ANY extra variable into a regression —
* 你的幸运数字——R² 都绝不会下降，通常还会微涨。
* even your lucky number — and R² never falls; it usually creeps up.
* 所以"R² 更高"不能证明"模型更好"。
* So a higher R² alone proves nothing.
*
* 调整 R² (Adj R-squared)：给"塞变量"行为收罚款——每加一个变量都要
* Adjusted R²: charges a penalty per extra variable. It only rises if
* 先交"人头费"，新变量的贡献超过罚款才涨，否则反而跌。
* the newcomer contributes more than its fee; otherwise it FALLS.
*   ★ 比较变量个数不同的模型，看调整 R²，不看 R²。★
*   ★ To compare models with different numbers of variables, use Adj R². ★
*────────────────────────────────────────────────────────────────*

*==============================================================================*
* Part 2 · 演示 30 min / Demo (30 min)
*==============================================================================*

*---------------------------------------------------------------*
* 2.1 准备工作：导入 + encode 三个字符串分类变量
*     Setup: import + encode the three string categoricals
*---------------------------------------------------------------*
import delimited "../data/tips.csv", clear
describe
* smoker/day/time 的类型是 str：字符串不能直接进回归，先 encode。
* smoker/day/time are str: strings can't enter regressions — encode first.

encode smoker, gen(smoker_n)
encode day,    gen(day_n)
encode time,   gen(time_n)

* 验货：encode 造出了什么 / Inspect what encode built
tabulate smoker_n
tabulate day_n
* 屏幕上显示文字标签，内心是数字：smoker_n 里 No=1, Yes=2（字母序）；
* Labels on screen, numbers inside: smoker_n has No=1, Yes=2 (alphabetical);
* day_n 里 Fri=1, Sat=2, Sun=3, Thur=4。取值最小的组将是 i. 的默认基准组。
* day_n has Fri=1 ... Thur=4. The lowest value becomes i.'s default base.

*---------------------------------------------------------------*
* 2.2 模型一：复现 S7 的一元回归 / Model 1: last week's simple OLS
*---------------------------------------------------------------*
regress tip total_bill
* total_bill 系数 0.105。记住这个数，马上看它"掉价"。
* Coefficient 0.105. Remember it — watch it shrink in 30 seconds.
estimates store m1
* estimates store：把这套结果存进名叫 m1 的"抽屉"，稍后并排对比用。
* stash this result set in a drawer named m1 for later comparison.

*---------------------------------------------------------------*
* 2.3 模型二：第一个多元回归 / Model 2: our first multiple regression
*---------------------------------------------------------------*
regress tip total_bill size

* 逐格解读（新东西优先）/ Cell-by-cell, new things first:
*
*   total_bill | Coef. = .0927, t = 10.17, P>|t| = 0.000, CI [.075, .111]
*     ★ 标准句式："控制人数后，账单每多 1 美元，小费平均多 9.3 美分。"
*     ★ "Holding party size constant, each extra $1 of bill raises the
*        tip by ~9.3 cents on average." Still highly significant.
*     从 0.105 → 0.093：S7 的一元斜率确实"冒领"了 size 的一部分功劳，
*     From 0.105 → 0.093: the simple slope HAD stolen part of size's
*     现在遗漏变量现身，功劳重新分配——STATS CORNER ② 活了。
*     credit; the omitted variable stepped in — Corner ② came alive.
*
*   size | Coef. = .1926, t = 2.26, P>|t| = 0.025, CI [.025, .361]
*     "控制账单后，每多 1 个人，小费平均多 19 美分。" p=0.025 < 0.05，显著。
*     "Holding the bill constant, each extra person adds ~19 cents."
*     Significant at 5% (barely — CI stops just above 0).
*
*   右上角 / top-right:
*     R-squared     = 0.4679 （从 0.4566 微涨 / up slightly from 0.4566）
*     Adj R-squared = 0.4635 （罚款后仍比 m1 的 0.4544 高 → size 值得加）
*                             (beats m1's 0.4544 even after the penalty →
*                              size earns its seat)
estimates store m2

*---------------------------------------------------------------*
* 2.4 模型三：加入虚拟变量 i.smoker_n / Model 3: add the smoker dummy
*---------------------------------------------------------------*
regress tip total_bill size i.smoker_n

* 新面孔：smoker_n 那一块 / The new block in the table:
*
*   smoker_n | Yes | Coef. = -.083, t = -0.60, P>|t| = 0.546
*     只出现 "Yes" 一行——基准组是 No（编号 1），藏在截距里。
*     Only "Yes" appears — base group is No (=1), hiding in the intercept.
*     解读："控制账单和人数后，吸烟桌的小费比不吸烟桌平均低 8 美分，
*     Reading: "holding bill & size constant, smoking tables tip ~8 cents
*     但 p = 0.546 远大于 0.05 —— 这个差异完全不显著。"
*     LESS on average, but p = 0.546: utterly insignificant."
*     还记得吗？S6 的 ttest tip, by(smoker) 也说"无显著差异"——
*     Recall S6: ttest tip, by(smoker) said the same — two roads,
*     两条路，同一个结论。控制了变量之后结论依旧。
*     one conclusion, now even after controls.
*
*   Adj R-squared = 0.4620 < m2 的 0.4635：
*     smoker_n 没贡献够"人头费"，调整 R² 反而跌了——罚款机制现场演示。
*     smoker_n didn't cover its fee; Adj R² FELL — the penalty in action.
estimates store m3

*---------------------------------------------------------------*
* 2.5 哪天的客人更慷慨？多类别虚拟变量 / Which day tips best? Multi-category
*---------------------------------------------------------------*
regress tip total_bill size i.day_n

* day_n 有 4 类 → 自动生成 3 个虚拟变量（基准组 Fri 不出现）：
* 4 categories → 3 dummies (base Fri stays invisible):
*   Sat  = -.125 (p=0.632)   Sun = -.013 (p=0.960)   Thur = -.077 (p=0.773)
* 解读：控制账单和人数后，周六/周日/周四的小费与周五都没有显著差异。
* Reading: holding bill & size constant, NO day differs significantly
* "哪天客人更慷慨"的答案：哪天都一样——慷慨的是大账单，不是星期几。
* from Friday. Generosity follows the bill, not the calendar.

*---------------------------------------------------------------*
* 2.6 三模型并排：estimates table / Three models side by side
*---------------------------------------------------------------*
estimates table m1 m2 m3, stats(N r2 r2_a) b(%9.3f) star

* 怎么读这张对比表 / How to read this comparison table:
*   每列一个模型，每行一个变量；b(%9.3f) 让系数保留 3 位小数。
*   One model per column, one variable per row; coefficients to 3 decimals.
*   star 选项：* p<0.05, ** p<0.01, *** p<0.001（表底有图例）。
*   Stars mark significance (legend at the bottom).
*   底部 N / r2 / r2_a 三行：样本量、R²、调整 R²。
*   Bottom rows: sample size, R², adjusted R².
*
* 看点 / What to see at a glance:
*   1) total_bill 一行：0.105*** → 0.093*** → 0.094***（加控制后变小但仍显著）
*   2) smoker_n Yes 没有星号 → 不显著 / no star → insignificant
*   3) r2_a：0.454 → 0.463 → 0.462：m2 是三者中最优 / m2 wins on Adj R².
*
* （预告 / Preview：写论文时人们用 esttab/outreg2 输出更漂亮的表格，
*   需要联网安装外部命令，结课寄语里会指路，本课程不展开。）

*---------------------------------------------------------------*
* 2.7 宏观数据的多元回归：消费函数升级版
*     Multiple regression on macro data: consumption function 2.0
*---------------------------------------------------------------*
import delimited "../data/macrodata.csv", clear

* S7 的一元消费函数 / S7's simple consumption function
regress realcons realdpi
estimates store simple

* 加入实际利率 realint：利率高→储蓄更划算→消费应该更少？
* Add the real interest rate: higher rates → saving pays → less consumption?
regress realcons realdpi realint
estimates store multi

* 解读 / Reading:
*   realdpi = .953：控制利率后，MPC 几乎没变（收入多 1 美元消费多 95 美分）。
*     Holding rates constant, MPC ≈ 0.95 — hardly moved.
*   realint = -9.32, p = 0.000：控制收入后，实际利率每高 1 个百分点，
*     实际消费平均低约 93 亿美元（realcons 单位是十亿美元）——符号符合
*     经济学直觉：利率是"消费的价格"。
*     Holding income constant, each extra point of real interest rate cuts
*     consumption by ~$9.3 billion. Sign matches theory: rates price
*     consumption.
*   （R² 依旧 0.998 的时间序列虚高，S7 说过的警告继续有效。）
*   (R² still trend-inflated at 0.998 — S7's warning still applies.)

estimates table simple multi, stats(N r2 r2_a) b(%9.3f) star

*==============================================================================*
* Part 3 · 课堂练习 30 min / In-class Practice (30 min)
*==============================================================================*
* 读回 tips 并重建 encode 变量 / Reload tips and rebuild encoded variables
import delimited "../data/tips.csv", clear
encode smoker, gen(smoker_n)
encode day,    gen(day_n)
encode time,   gen(time_n)

*---------------------------------------------------------------*
* 练习 1 / Exercise 1
* 跑 regress tip total_bill i.time_n。
* 问：控制账单后，午餐(Lunch)和晚餐(Dinner)的小费有显著差异吗？
* Run regress tip total_bill i.time_n. Holding the bill constant,
* do Lunch and Dinner tips differ significantly?
* 提示：先想清楚基准组是谁（time_n 里谁编号 1？）。
* Hint: figure out the base group first (which value is 1 in time_n?).
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
tabulate time_n
* Dinner=1（字母序在前）→ 基准组是 Dinner / base group is Dinner.
regress tip total_bill i.time_n
* Lunch 系数 ≈ +0.007，p = 0.964：控制账单后，午餐小费只比晚餐平均高
* 0.7 美分，且毫不显著——午餐晚餐给小费的大方程度没有差异。
* Lunch coefficient ≈ +0.007, p = 0.964: holding the bill constant, lunch
* tips are a whopping 0.7 CENTS higher than dinner — no difference at all.
* （对比 S6：ttest total_bill, by(time) 显著的是"账单大小"，
*   不是"同样账单下的小费"——控制变量改变问题本身！）
* (S6 found Dinner BILLS are bigger; controlling for the bill, the
*  tipping behavior itself doesn't differ. Controls change the question!)

*---------------------------------------------------------------*
* 练习 2 / Exercise 2
* 分别跑 regress tip total_bill 和 regress tip total_bill size，
* 用注释回答：(a) total_bill 的系数怎么变了？为什么？
*             (b) 调整 R² 怎么变了？说明什么？
* Run both models; comment on (a) how and why total_bill's coefficient
* changes; (b) how Adj R² changes and what that means.
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
regress tip total_bill
regress tip total_bill size
* (a) 0.105 → 0.093。一元回归里 total_bill "冒领"了 size 的功劳：
*     人多→账单大 且 人多→小费多。放入 size 后功劳各归各家，
*     total_bill 的系数回吐了替 size 代领的那部分——遗漏变量偏差的活教材。
*     0.105 → 0.093: with size omitted, total_bill's slope carried size's
*     credit (bigger parties → bigger bills AND bigger tips). Adding size
*     returns the stolen credit — omitted variable bias, live.
* (b) 调整 R²：0.4544 → 0.4635，交完"人头费"仍然上涨，
*     说明 size 带来的解释力是真实的，值得留在模型里。
*     Adj R² rises 0.4544 → 0.4635 even after the penalty: size's
*     contribution is real; it earns its place.

*---------------------------------------------------------------*
* 练习 3（弹性题：超时可移作课后）/ Exercise 3 (flexible)
* 把练习 2 的两个模型 estimates store 成 a1、a2，
* 用一条 estimates table 并排展示（要求带 N、R²、调整 R² 和星号）。
* Store the two models as a1, a2 and show one estimates table with
* N, R², adjusted R², and stars.
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
regress tip total_bill
estimates store a1
regress tip total_bill size
estimates store a2
estimates table a1 a2, stats(N r2 r2_a) b(%9.3f) star
* 一眼看清两个模型的差异——这就是你未来论文里"回归结果表"的雏形。
* One glance shows both models — the embryo of every results table
* you'll ever put in a paper.

*==============================================================================*
* 本节小结 / Session Summary
*==============================================================================*
* 1. 多元回归给每个变量"单独结算"：系数 = 控制其他变量后 x 的净贡献。
*    解读句式："控制 __ 后，x 每 +1，y 平均变 β。"
* 2. 遗漏"既影响 x 又影响 y"的变量 → 系数张冠李戴（0.105 → 0.093 亲测）。
* 3. 分类变量进回归：字符串先 encode，再 i.变量名；
*    虚拟变量系数 = 相对基准组的平均差异（控制其他变量后）。
* 4. 比较模型看调整 R²（罚款版 R²）；estimates store/table 让模型排排站。
* 5. 你已集齐做实证分析的全部零件！下周(S9–S10)用 gapminder 真实数据
*    走完整个研究闭环：问题 → 数据 → 图表 → 回归 → 双语报告。
*    （预告：论文里常见的"稳健标准误 vce(robust)"等进阶武器，结课时指路。）
*    You now own every part needed for real empirical work! Next week:
*    the full research loop on gapminder, start to finish.
*==============================================================================*
* Session 8 lecture 结束 / End of Session 8 lecture
