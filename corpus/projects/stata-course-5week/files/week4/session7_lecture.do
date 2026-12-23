*==============================================================================*
* Week 4 · Session 7 — 一元 OLS 回归：给关系装上斜率
* Week 4 · Session 7 — Simple OLS Regression: Putting a Slope on a Relationship
*==============================================================================*
* 课程 / Course : Stata 数据分析 · 零基础 5 周课 / Stata for Data Analysis — from Zero
* 本节文件 / File: session7_lecture.do
*
* ⚠ 运行前请先 cd 到本文件所在的 week4 目录！
* ⚠ Before running, cd to the week4 folder where this file lives!
*   例如 / e.g.:  cd "~/Desktop/stata-course/week4"
*   （数据用相对路径 ../data/ 读取，cd 错了会报 "file not found"）
*==============================================================================*

clear all
capture log close

*==============================================================================*
* Part 0 · 开场与学习目标 / Opening & Objectives
*==============================================================================*
* 上节课(S6)你学会了：相关系数 r 告诉我们两个变量"有多像一条直线"。
* Last session you learned: correlation r tells us HOW MUCH two variables
* look like a straight line.
*
* 但 r 回答不了这个问题：账单每多 1 美元，小费平均多多少美分？
* But r cannot answer: for each extra dollar on the bill, how many more
* cents of tip do we expect?
*
* 今天的主角 regress 就是来回答"多多少"的。这是全课程的技术高峰。
* Today's star command `regress` answers "how much". This is the technical
* summit of the whole course.
*
* 学习目标 / Objectives:
*   1. 理解模型 y = β0 + β1·x + ε 里每个符号的含义
*      Understand every symbol in y = β0 + β1·x + ε
*   2. 理解"最小二乘"到底在最小化什么（残差平方和）
*      Understand what least squares actually minimizes
*   3. 会跑 regress y x，并把输出表的每一个格子讲清楚
*      Run `regress y x` and read EVERY cell of the output table
*   4. 会用 predict 生成拟合值和残差；会画 散点 + 回归线
*      Use `predict` for fitted values & residuals; draw scatter + fitted line
*   5. 会把回归结果翻译成一句人话（注意单位！）
*      Translate a regression into one plain sentence (mind the units!)
*
* 本节新命令 / New commands today:
*   regress y x            一元回归 / simple regression
*   predict newvar         拟合值(默认) / fitted values (default: xb)
*   predict newvar, residuals   残差 / residuals
*   twoway (scatter y x) (lfit y x)   散点 + 回归直线 / scatter + fitted line

*==============================================================================*
* Part 1 · 理论 30 min / Theory (30 min)
*==============================================================================*

*──────────────── 统计小课堂 / STATS CORNER ① ────────────────*
* 从相关到回归 / From correlation to regression
*
* S6 我们算过：tip 和 total_bill 的相关系数 r ≈ 0.68。
* In S6 we found: corr(tip, total_bill) ≈ 0.68.
*
* r 只说了三件事：方向(正)、强弱(挺强)、像不像直线(挺像)。
* r only says: direction (+), strength (fairly strong), linearity (fairly).
*
* 但老板想知道的是："客人账单每多 1 美元，我的服务员能多拿多少小费？"
* But a boss wants: "for each extra $1 on the bill, how much more tip?"
* 这需要一条具体的直线，尤其是它的【斜率】。回归 = 找这条直线。
* That needs an actual LINE — especially its SLOPE. Regression finds it.
*────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ② ────────────────*
* 线性模型 y = β0 + β1·x + ε ：逐个符号认识 / the model, symbol by symbol
*
*        tip = β0 + β1 · total_bill + ε
*
*   y  (tip)        被解释变量/因变量：我们想解释的东西
*                   dependent variable: the thing we want to explain
*   x  (total_bill) 解释变量/自变量：我们用来解释 y 的东西
*                   independent variable: what we use to explain y
*   β0 (beta-zero)  截距：x = 0 时直线的高度（不一定有现实含义！）
*                   intercept: line's height when x = 0 (may be meaningless!)
*   β1 (beta-one)   斜率：x 每 +1 单位，y 【平均】变化 β1 单位 —— 主角！
*                   slope: each +1 unit of x moves y by β1 ON AVERAGE — the star!
*   ε  (epsilon)    误差项：直线没解释到的一切（心情、服务、随机性…）
*                   error term: everything the line misses (mood, service, luck…)
*
* 重要直觉：β1 说的是【平均而言】。不是每一桌都精确如此——
* Key intuition: β1 is about the AVERAGE, not every single table —
* 就像"平均身高 175cm"不代表每个人都 175。
* just like "average height 175cm" doesn't mean everyone is 175.
*
* β0、β1 是总体的"真值"（还记得 S4 总体 vs 样本吗？），我们永远看不到它们。
* β0, β1 are unknown POPULATION truths (recall S4: population vs sample).
* 我们用 244 桌的样本去【估计】它们，估出来的记作 b0、b1（带帽子的 β）。
* We ESTIMATE them from our 244-table sample; estimates are b0, b1.
*────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ③ ────────────────*
* 残差与最小二乘 / Residuals and Least Squares
*
* 画一张散点图，再随手画一条直线穿过点群。对每一个点：
* Draw the scatter, then draw ANY line through it. For each point:
*
*     残差 = 真实值 − 预测值   （点到直线的【竖直】距离，带正负号）
*     residual = actual − predicted  (VERTICAL gap, with a sign)
*
*   点在线上方 → 残差 > 0（这桌给的小费比直线预测的多）
*   point above line → residual > 0 (this table tipped MORE than predicted)
*   点在线下方 → 残差 < 0
*   point below line → residual < 0
*
* 哪条直线"最好"？OLS 的答案：
* Which line is "best"? The OLS answer:
*
*     ★ 挑那条让【所有残差的平方之和】最小的直线 ★
*     ★ pick the line minimizing the SUM OF SQUARED residuals ★
*     这就是"最小二乘" Ordinary Least Squares 名字的由来。
*
* 为什么平方？和 S3 讲方差时一模一样的两个理由：
* Why square? Same two reasons as variance in S3:
*   1) 正负残差直接相加会互相抵消，平方后不会。
*      + and − residuals would cancel; squares don't.
*   2) 平方会重罚离线远的点，逼直线照顾所有人。
*      squaring punishes far-away points, forcing the line to fit everyone.
*
* 橡皮筋直觉：想象每个点用橡皮筋竖直连到直线上，
* Rubber-band intuition: connect each point to the line with a vertical
* 橡皮筋拉得越长越用力。OLS 直线就是所有橡皮筋"总张力"最小、
* rubber band — the further, the stronger it pulls. The OLS line is where
* 达到平衡的那条直线。
* all the bands balance out with minimum total tension.
*────────────────────────────────────────────────────────────────*

*──────────────── 课堂互动演示 / INTERACTIVE DEMO ────────────────*
* 打开网页 https://ols.pengrubin.com （浏览器直接开，不用装任何东西）：
* Open https://ols.pengrubin.com in a browser (nothing to install):
*   1) 亲手拖动直线，看 Σeᵢ（正负抵消≈0）、Σ|eᵢ|、Σeᵢ² 怎么变；
*      drag the line; watch Σeᵢ (cancels to ≈0), Σ|eᵢ| and Σeᵢ² change;
*   2) 打开"Show squares"，每个残差变成一个正方形——least SQUARES 的字面意思；
*      turn on "Show squares": each residual becomes a square — "least squares" literally;
*   3) 按"Fit OLS"，直线滑到最优，碗形曲线上的点落到谷底；
*      press "Fit OLS": the line slides to the optimum, the bowl marker hits the bottom;
*   4) "OLS best" 一栏的 b0、b1、t、R² 与下面 regress 的输出完全一致。
*      the "OLS best" column equals the regress output below.
*────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ④ ────────────────*
* 回归里的假设检验：S6 的整套逻辑原样搬进来
* Hypothesis testing inside regression: S6 logic, reused as-is
*
* 我们的 b1 是从一个样本算出来的。换一批 244 桌客人，b1 会略有不同
* Our b1 comes from ONE sample. Another 244 tables → slightly different b1
* （S4 说过：样本统计量带随机性）。所以要问 S6 的老问题：
* (S4: sample statistics wobble). So we ask the same old S6 question:
*
*   H0（原假设）: β1 = 0   —— x 和 y 之间根本没有线性关系
*   H0 (null): β1 = 0 — no linear relationship at all
*
*   t = b1 / se(b1) = 信号 / 噪音   （和 S6 的 ttest 一个配方！）
*   t = estimate / standard error = signal / noise (same recipe as ttest!)
*
*   p 值 = 如果 β1 真的是 0，我们抽到这么大 |t| 的概率
*   p-value = probability of such an extreme t IF β1 were really 0
*   p < 0.05 → 拒绝 H0 → "斜率显著" / reject H0 → "slope is significant"
*
* 95% 置信区间 / 95% confidence interval:
*   给 β1 的一个"合理取值范围"。经验规则：区间不包含 0 ⇔ p < 0.05。
*   a plausible range for β1. Rule: interval excludes 0 ⇔ p < 0.05.
*────────────────────────────────────────────────────────────────*

*──────────────── 统计小课堂 / STATS CORNER ⑤ ────────────────*
* R²：这条直线解释了多少 / R-squared: how much does the line explain?
*
*   R² = y 的总波动中，被 x（通过直线）解释掉的比例，取值 0 到 1。
*   R² = share of y's variation explained by x. Between 0 and 1.
*
*   R² = 0.46 的人话：小费的高高低低里，约 46% 可以用账单大小来解释，
*   In plain words, R² = 0.46: about 46% of tip variation is explained by
*   剩下 54% 是账单以外的因素（人数、心情、服务……都藏在 ε 里）。
*   bill size; the other 54% lives in ε (party size, mood, service…).
*
*   ★ 不要迷信高 R²：社会科学里 0.3 已经很常见、很有用。
*   ★ Don't worship high R²: 0.3 is common and useful in social science.
*   彩蛋：一元回归里 R² 恰好 = 相关系数 r 的平方！(0.68² ≈ 0.46)
*   Bonus: in simple regression R² = r²  (0.68² ≈ 0.46). We'll verify live.
*────────────────────────────────────────────────────────────────*

* regress 输出表的"地图"预览 / A preview MAP of the regress output:
*
*   ┌───────────────────────────────────────────────┐
*   │ 左上 ANOVA 块（SS/df/MS）→ 本课程只路过，不深究 │  left-top: pass by
*   │ 右上小块 → 认准两个：Number of obs 和 R-squared │  right-top: N and R²
*   │ 下方系数表 → 主角！每行一个变量：               │  bottom table: the star
*   │   Coef. | Std.err. | t | P>|t| | [95% conf. int.]│
*   └───────────────────────────────────────────────┘
* 下面 Part 2 我们对着真实输出逐格讲解。
* In Part 2 we walk through a real output cell by cell.

*==============================================================================*
* Part 2 · 演示 30 min / Demo (30 min)
*==============================================================================*

*---------------------------------------------------------------*
* 2.1 读入 tips 数据并快速体检 / Load tips and quick health check
*---------------------------------------------------------------*
import delimited "../data/tips.csv", clear
describe
summarize tip total_bill

* 先复习 S6：相关系数 / First recall S6: correlation
correlate tip total_bill
* r ≈ 0.676 —— 记住这个数，等会儿和 R² 对暗号。
* r ≈ 0.676 — remember it; we'll match it with R² soon.

*---------------------------------------------------------------*
* 2.2 第一次回归！/ Our first regression!
*---------------------------------------------------------------*
regress tip total_bill

* ⇧⇧⇧ 对着上面的输出，逐格读这张"地图" / Read the output cell by cell ⇧⇧⇧
*
* ── 右上小块 / top-right block ─────────────────────────────────
*   Number of obs = 244     样本量：244 桌 / 244 tables used
*   F(1, 242) = 203.36, Prob > F = 0.0000
*       F 检验问"整个模型有没有用"，一元回归里它和 t 检验说同一件事，
*       F asks "is the whole model useful"; in simple regression it
*       本课程知道它 p<0.05 即可。/ duplicates the t-test. Just glance.
*   R-squared = 0.4566
*       ★ 小费波动的约 45.7% 被账单大小解释。
*       ★ ~45.7% of tip variation explained by bill size.
*   Adj R-squared = 0.4544  （下节课的主角，今天先混个脸熟）
*                            (next session's star; just say hi today)
*   Root MSE = 1.022
*       残差的"典型大小"约 1.02 美元：预测一桌小费，通常误差 1 美元上下。
*       typical residual ≈ $1.02: predictions usually miss by about $1.
*
* ── 下方系数表，第一行 total_bill / coefficient table, row total_bill ──
*   Coef.     = .1050245
*       ★ 斜率 b1：账单每多 1 美元，小费【平均】多 0.105 美元 ≈ 10.5 美分。
*       ★ slope b1: each extra $1 of bill → tip higher by ~10.5 CENTS on avg.
*       （单位！y 是美元、x 是美元，所以是"美元/美元"。）
*       (Units! y in $, x in $, so it's $-per-$.)
*   Std. err. = .0073648
*       b1 的标准误：换一批样本，b1 大概会晃动 ±0.007 这个量级（S6 概念）。
*       SE of b1: resampling would wobble b1 by about this much (S6 concept).
*   t = 14.26
*       t = Coef/SE = .1050/.0074 ≈ 14.3 —— 信号是噪音的 14 倍，极强！
*       t = signal/noise ≈ 14 — extremely strong!
*   P>|t| = 0.000
*       如果账单和小费真的毫无线性关系(β1=0)，几乎不可能抽到这样的数据。
*       If β1 were truly 0, data like this would be nearly impossible.
*       p < 0.05 → 斜率显著 / slope is statistically significant.
*   [95% conf. interval] = [.0905, .1196]
*       β1 的合理范围：约 9 到 12 美分之间；区间不含 0，再次确认显著。
*       plausible range ≈ 9–12 cents; excludes 0 → significant again.
*
* ── 系数表第二行 _cons（截距 b0）/ row _cons (intercept b0) ──
*   Coef. = .9202696
*       直线在 x=0 处的高度：账单 0 美元时"预测小费" 0.92 美元。
*       line's height at x = 0: "predicted tip" $0.92 for a $0 bill.
*       现实中没有 0 元的账单——截距常常只是几何需要，别过度解读。
*       No real bill is $0 — the intercept is often just geometry. Careful.
*
* ── 一句人话总结 / The one-sentence takeaway ──
*   "账单每多 1 美元，小费平均多约 10.5 美分；这个关系高度显著，
*    账单大小解释了小费波动的约 46%。"
*   "Each extra dollar on the bill raises the tip by ~10.5 cents on average;
*    highly significant; bill size explains ~46% of tip variation."

* 对暗号时间：一元回归里 R² = r² / Secret handshake: R² = r²
display "r squared by hand: " 0.6757^2
* ≈ 0.4566，和输出表里的 R-squared 一模一样！/ matches the table exactly!

*---------------------------------------------------------------*
* 2.3 predict：把直线"落地"成两列新变量
*     predict: turn the line into two new columns
*---------------------------------------------------------------*
* 拟合值 = 直线对每一桌的预测（默认选项 xb）
* fitted value = the line's prediction for each table (default: xb)
predict tip_hat

* 残差 = 真实 − 预测 / residual = actual − predicted
predict resid, residuals

* 看前 5 桌：真实小费、预测小费、差多少 / first 5 tables side by side
list total_bill tip tip_hat resid in 1/5

* 亲手验证会计恒等式：真实 = 预测 + 残差 / verify: actual = fitted + residual
generate check = tip_hat + resid
summarize tip check
drop check

* OLS 的一个数学彩蛋：残差的均值恒为 0（正负橡皮筋完全平衡）
* An OLS math bonus: residuals always average to 0 (bands in balance)
summarize resid
* Mean ≈ 0（形如 2.3e-09 的科学计数法就是 0.0000000023，即机器精度的 0）
* Mean ≈ 0 (scientific notation like 2.3e-09 is just machine-precision zero)

* 残差最大的那桌 = 直线最"看走眼"的一桌 / biggest miss of the line
gsort -resid
list total_bill tip tip_hat resid in 1/3
* 这几桌给的小费远超直线预测——也许服务特别好？ε 里的故事。
* These tables tipped way above prediction — great service? Stories in ε.

*---------------------------------------------------------------*
* 2.4 画出这条直线 / Draw the line: scatter + lfit
*---------------------------------------------------------------*
* lfit = linear fit，把 OLS 直线叠在散点上 / overlay the OLS line
twoway (scatter tip total_bill) (lfit tip total_bill), ///
    title("小费 vs 账单：OLS 回归线 / Tip vs Bill with OLS line") ///
    xtitle("账单 total_bill (USD)") ytitle("小费 tip (USD)")
graph export "session7_tips_lfit.png", replace
* 看图说话：直线从左下奔右上（正斜率），点围着线散开（那就是残差）。
* Read the picture: line runs up-right (positive slope); dots scatter
* around it (those vertical gaps ARE the residuals).

*---------------------------------------------------------------*
* 2.5 换宏观数据：你的第一堂经济学课 —— 消费函数
*     Macro data: your first economics lesson — the consumption function
*---------------------------------------------------------------*
import delimited "../data/macrodata.csv", clear
* 美国 1959–2009 季度数据 / US quarterly data, 1959–2009
* realcons = 实际消费支出, realdpi = 实际可支配收入（单位都是十亿美元）
* realcons = real consumption, realdpi = real disposable income ($ billions)

regress realcons realdpi

* 逐格快读 / quick cell-by-cell:
*   Coef.(realdpi) ≈ 0.954 —— 这就是【边际消费倾向 MPC】：
*   ★ 可支配收入每多 1 美元，美国人平均花掉约 95 美分，存下约 5 美分。
*   ★ Marginal Propensity to Consume: each extra $1 of income → ~95 cents
*     consumed, ~5 cents saved. (Keynes would be proud of you.)
*   t ≈ 332, P>|t| = 0.000 —— 极其显著 / massively significant
*   _cons ≈ -239：收入=0 时的"预测消费"是负数？现实中收入不会是 0，
*   截距又一次没有直接的现实含义。/ intercept meaningless again (no x=0).
*
*   R-squared = 0.998 —— 等等，这么高?!
*   ⚠ 注意：这是【时间序列】。50 年里消费和收入都在一路上涨，
*   ⚠ Careful: this is TIME SERIES data. Over 50 years both lines trend up
*   两条一起涨的线，R² 天然会"虚高"。大学计量课会教你怎么处理趋势；
*   together, so R² is inflated by the common trend. University courses
*   今天我们只认真解读斜率（MPC≈0.95），不吹嘘这个 R²。
*   will teach de-trending; today trust the slope, don't brag about R².

twoway (scatter realcons realdpi) (lfit realcons realdpi), ///
    title("消费函数 / US Consumption Function 1959-2009") ///
    xtitle("实际可支配收入 realdpi") ytitle("实际消费 realcons")
graph export "session7_consumption.png", replace

*==============================================================================*
* Part 3 · 课堂练习 30 min / In-class Practice (30 min)
*==============================================================================*
* 先把 tips 数据读回来 / Load tips back first
import delimited "../data/tips.csv", clear

*---------------------------------------------------------------*
* 练习 1 / Exercise 1
* 跑 regress tip size（用人数解释小费）。
* Run regress tip size (explain tips by party size).
* 然后各用一句话写出：斜率含义、p 值结论、R² 含义（写成注释）。
* Then write ONE sentence each (as comments): slope, p-value, R².
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
regress tip size
* 斜率 / slope ≈ 0.712：每桌每多 1 个人，小费平均多约 0.71 美元。
*   Each extra person at the table → tip higher by ~$0.71 on average.
* p 值 / p-value = 0.000 < 0.05：拒绝"人数与小费无关"，斜率高度显著。
*   Reject H0 (no relation); the slope is highly significant.
* R² ≈ 0.239：人数解释了小费波动的约 24%——比账单(46%)的解释力弱。
*   Party size explains ~24% of tip variation — weaker than bill (46%).

*---------------------------------------------------------------*
* 练习 2 / Exercise 2
* 画 tip ~ size 的散点图 + 回归线，加标题，导出 session7_ex2.png。
* Scatter of tip vs size with fitted line, titled, export session7_ex2.png.
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
twoway (scatter tip size) (lfit tip size), ///
    title("小费 vs 就餐人数 / Tip vs Party Size") ///
    xtitle("人数 size") ytitle("小费 tip (USD)")
graph export "session7_ex2.png", replace
* 观察：size 只取 1–6 几个整数值，散点排成"竖条"——离散变量的典型长相。
* Note: size takes integers 1–6, so dots stack in columns — typical for
* a discrete x. The OLS line still works fine.

*---------------------------------------------------------------*
* 练习 3（概念题，弹性：超时可作课后思考）/ Exercise 3 (concept; flexible)
* regress tip size 的截距 ≈ 1.17。它有现实含义吗？
* The intercept of regress tip size is ≈ 1.17. Does it mean anything?
* 提示：截距 = size 为几时的预测值？现实中存在这样的桌子吗？
* Hint: the intercept predicts tip when size = ? Do such tables exist?
*---------------------------------------------------------------*

* --- 你的思考写在注释里 / write your thoughts as comments ---



* 参考答案 / Answer:
* 截距是 size = 0（0 个人的桌子！）时的"预测小费"= 1.17 美元。
* The intercept predicts the tip of a ZERO-person table: $1.17.
* 现实中不存在 0 人的桌子（数据里 size 最小是 1），
* No zero-person table exists (min size in data is 1),
* 所以这个截距只是直线延长到 x=0 的几何交点，没有现实含义。
* so it's just where the line happens to cross x = 0 — pure geometry.
* ★ 一般规则：只有当 x=0 在数据范围内且有实际意义时，才解读截距。
* ★ Rule: only interpret the intercept if x = 0 is realistic AND in range.

*==============================================================================*
* 本节小结 / Session Summary
*==============================================================================*
* 1. y = β0 + β1x + ε；b1 = "x 每 +1，y 平均变多少"（永远带上单位说话）。
* 2. OLS = 让残差平方和最小的直线；残差 = 真实 − 预测，均值恒为 0。
* 3. 输出表主角：Coef.(多少) → Std.err.(晃动) → t(信噪比) → p(显著吗)
*    → CI(合理范围)；右上角看 N 和 R²(解释了多少)。
* 4. predict 拿到拟合值和残差；scatter + lfit 把直线画出来。
* 5. 下节课(S8)：一次放多个 x 进回归——"控制其他条件"的魔法，
*    以及为什么加了 size 之后 total_bill 的系数会变小。敬请期待！
*    Next: multiple regression — the magic of "holding others constant",
*    and why total_bill's coefficient SHRINKS once size joins. Stay tuned!
*==============================================================================*
* Session 7 lecture 结束 / End of Session 7 lecture
