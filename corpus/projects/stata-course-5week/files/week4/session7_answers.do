*==============================================================================*
* Week 4 · Session 7 — 课后作业参考答案 / Homework Answers: The Phillips Curve
*==============================================================================*
* ⚠ 运行前请先 cd 到本文件所在的 week4 目录！
* ⚠ Before running, cd to the week4 folder where this file lives!
* 本文件从头到尾可一键运行 / This file runs top-to-bottom with zero errors.
*==============================================================================*

clear all
capture log close

*---------------------------------------------------------------*
* 第 1 题 / Q1 — 导入与体检 / Import & health check
*---------------------------------------------------------------*
import delimited "../data/macrodata.csv", clear
describe
* describe 第一行就写着：203 obs（行）× 14 vars（列）。
* describe's header: 203 observations × 14 variables.

summarize infl unemp
* 解读 / Interpretation:
*   infl : 均值约 3.96%，最低 -8.79%（通货紧缩！），最高 14.62%（大通胀）。
*          mean ≈ 3.96%; min -8.79% (deflation!); max 14.62% (great inflation).
*   unemp: 均值约 5.88%，范围 3.4% 到 10.7%。
*   ★ 一句话：这 50 年美国失业率在约 3.4%–10.7% 之间波动。
*   ★ One line: US unemployment ranged roughly 3.4%–10.7% over these 50 years.

*---------------------------------------------------------------*
* 第 2 题 / Q2 — 先看图 / Look before you regress
*---------------------------------------------------------------*
twoway scatter infl unemp, ///
    title("通胀 vs 失业：菲利普斯曲线？/ Inflation vs Unemployment") ///
    xtitle("失业率 unemp (%)") ytitle("通胀率 infl (%)")
* 解读：点云相当"散"，看不出教科书说的清晰负相关——
* Interpretation: the cloud is very diffuse; no clear negative slope
* 甚至隐约有点向右上。带着这个疑问进入回归。
* as the textbook predicts — if anything, faintly upward. Keep this in mind.

*---------------------------------------------------------------*
* 第 3 题 / Q3 — 跑回归 / Run the regression
*---------------------------------------------------------------*
regress infl unemp

* a) 斜率 / slope ≈ +0.145：失业率每高 1 个百分点，通胀【平均】高约
*    0.15 个百分点——符号是【正】的，和教科书菲利普斯曲线预期的
*    负相关方向相反！
*    Slope ≈ +0.145: each extra point of unemployment comes with ~0.15
*    points MORE inflation on average — the sign is POSITIVE, opposite
*    to the textbook's negative Phillips curve!
* b) p 值 = 0.357 > 0.05：不能拒绝 H0(β1=0)。这个正斜率在统计上
*    不显著——数据既不支持负相关，也没有可靠证据支持正相关。
*    p = 0.357 > 0.05: cannot reject H0. The positive slope is NOT
*    significant — no reliable evidence of any linear relation.
* c) R² ≈ 0.004：失业率只解释了通胀波动的约 0.4%，几乎什么都没解释。
*    R² ≈ 0.004: unemployment explains ~0.4% of inflation variation —
*    essentially nothing.
*
* ★ 教学点 / Teaching point:
*   和教科书预期的负相关不同！这正是真实数据的样子。50 年间通胀预期、
*   石油危机等供给冲击、货币政策都在变，把所有年份混在一起，
*   简单二变量回归"看不见"这些因素——这也正是为什么我们需要
*   多元回归（下节课！）和更好的模型。
*   Unlike the textbook! This is what REAL data look like. Over 50 years,
*   inflation expectations, oil-shock supply disruptions, and monetary
*   policy all shifted; pooling every year into one two-variable
*   regression hides all of that — exactly why we need multiple
*   regression (next session!) and better models.

*---------------------------------------------------------------*
* 第 4 题 / Q4 — 散点 + 回归线并导出 / Scatter + fitted line, export
*---------------------------------------------------------------*
twoway (scatter infl unemp) (lfit infl unemp), ///
    title("菲利普斯曲线？US 1959-2009 / Phillips Curve?") ///
    xtitle("失业率 unemp (%)") ytitle("通胀率 infl (%)")
graph export "session7_hw_phillips.png", replace
* 图里的回归线几乎是平的、略向上——正是"斜率不显著"的长相。
* The fitted line is nearly flat, tilting slightly up — exactly what an
* insignificant slope looks like.

*---------------------------------------------------------------*
* 第 5 题 / Q5 — 残差体检 / Residual check
*---------------------------------------------------------------*
predict infl_hat
predict infl_res, residuals
summarize infl_res
* Mean 形如 -4.4e-10，即 -0.00000000044 ≈ 0：OLS 残差均值恒为 0，验证通过。
* Mean like -4.4e-10 is machine-precision zero: OLS residuals always
* average to 0. Check passed.

* 追加问 / Bonus: 找残差最大的季度 / find the largest residual
gsort -infl_res
list year quarter infl unemp infl_hat infl_res in 1/3
* 最大残差 ≈ +10.7，出现在 1979 年第 4 季度：实际通胀 14.62%，
* 直线只预测约 4%。那是第二次石油危机的大通胀年代——
* 模型漏掉的"供给冲击"全被扔进了残差。
* Max residual ≈ +10.7 in 1979Q4: actual inflation 14.62% vs predicted ~4%.
* That's the second oil-crisis inflation era — the omitted supply shock
* ends up in the residual.
* （反向彩蛋：最小残差 ≈ -12.9 在 2008Q4，金融危机的通缩季度。）
* (Flip side: min residual ≈ -12.9 in 2008Q4, the crisis deflation quarter.)

*---------------------------------------------------------------*
* 第 6 题 / Q6 — 概念题 / Concept question
*---------------------------------------------------------------*
* 正确答案：C / Correct answer: C
*
* 理由 / Why:
*   C 是科学的态度：简单回归可能遗漏了同时影响失业与通胀的重要变量
*   （通胀预期、油价冲击、政策变化），且 50 年间关系本身可能移动。
*   "结果不合预期"是深入研究的起点，不是删数据的借口。
*   C is the scientific attitude: the simple regression omits variables
*   that move both series (expectations, oil shocks, policy), and the
*   relationship itself may shift over 50 years. A surprising result is
*   the START of research, not an excuse to torture the data.
*
*   A 是学术不端（为结论删数据）/ A is data manipulation — misconduct.
*   B 太武断：一个简单回归推翻不了一个理论，只说明这个"版本"太简陋。
*     B overreaches: one crude regression can't kill a theory.
*   D 错误：样本量变大只让估计更精确，不会把真实关系"变"成负的。
*     D is wrong: more data sharpens the estimate; it doesn't flip reality.

*==============================================================================*
* 参考答案结束 / End of answers
*==============================================================================*
