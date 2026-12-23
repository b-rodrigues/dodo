*==============================================================================*
* Week 4 · Session 8 — 综合小项目参考答案（A 轨 tips 完整示范）
* Homework Answers — Mini Project (full Track-A walkthrough on tips)
*==============================================================================*
* ⚠ 运行前请先 cd 到本文件所在的 week4 目录！
* ⚠ Before running, cd to the week4 folder where this file lives!
* 本文件从头到尾可一键运行 / Runs top-to-bottom with zero errors.
* （B 轨 macrodata 版要点见文件末尾注释 / Track-B key points at the end.）
*==============================================================================*

clear all
capture log close

*---------------------------------------------------------------*
* 第 1 步 / Step 1 — 导入与体检 / Import & health check
*---------------------------------------------------------------*
import delimited "../data/tips.csv", clear
describe
summarize
tabulate day
misstable summarize
* 体检记录 / Health-check notes:
*   244 行 × 6 列；total_bill/tip/size 数值型，smoker/day/time 字符串。
*   misstable 无输出 = 全部变量零缺失，数据很干净，无需删补。
*   244 rows x 6 cols; no missing values at all (misstable silent = clean);
*   three string categoricals will need encode before regression.

*---------------------------------------------------------------*
* 第 2 步 / Step 2 — 清洗与造变量 / Clean & create variables
*---------------------------------------------------------------*
* a) 新变量：小费率（小费占账单的百分比）——比小费金额更能衡量"大方程度"
*    New variable: tip rate (%) — generosity measured better than raw dollars
generate tip_pct = tip / total_bill * 100
label variable tip_pct "小费率 tip as % of bill"
summarize tip_pct
* 平均小费率约 16%，符合美国餐馆 15–20% 的习俗。
* Mean tip rate ~16%, matching the US 15-20% custom.

* b) encode 三个字符串分类变量 / encode the string categoricals
encode smoker, gen(smoker_n)
encode day,    gen(day_n)
encode time,   gen(time_n)
tabulate smoker_n
* No=1（基准组候选）, Yes=2；day_n: Fri=1, Sat=2, Sun=3, Thur=4；
* time_n: Dinner=1, Lunch=2。（encode 按字母顺序编号。）

*---------------------------------------------------------------*
* 第 3 步 / Step 3 — 一张图 / One graph
*---------------------------------------------------------------*
graph bar (mean) tip_pct, over(day) ///
    title("各天平均小费率 / Mean Tip Rate by Day") ///
    ytitle("平均小费率 mean tip_pct (%)")
graph export "session8_hw_plot.png", replace
* 图说 / What it says: 四天的平均小费率都在 16% 上下，肉眼看差异很小——
* 预示后面 day 虚拟变量大概率不显著。
* All four days hover near 16%; tiny visual differences — foreshadowing
* insignificant day dummies later.

*---------------------------------------------------------------*
* 第 4 步 / Step 4 — 一元 OLS / Simple OLS
*---------------------------------------------------------------*
regress tip total_bill
* 三句解读 / Three-sentence reading:
*   ① 斜率 0.105：账单每多 1 美元，小费平均多约 10.5 美分。
*      Slope 0.105: each extra $1 of bill → ~10.5 more cents of tip on avg.
*   ② p = 0.000 < 0.05：拒绝"账单与小费无线性关系"，斜率高度显著
*      （95% CI [0.091, 0.120] 不含 0）。
*      Highly significant; the CI excludes zero.
*   ③ R² = 0.457：账单大小解释了小费波动的约 46%。
*      Bill size explains ~46% of tip variation.
estimates store m1

*---------------------------------------------------------------*
* 第 5 步 / Step 5 — 多元 OLS（含 i. 虚拟变量）/ Multiple OLS with i.dummy
*---------------------------------------------------------------*
* 先加 size 作中间模型 / intermediate model: add size first
regress tip total_bill size
estimates store m2
*   total_bill = 0.093***："控制人数后，账单每多 1 美元，小费平均多 9.3 美分。"
*     从一元的 0.105 下降——size 被遗漏时它冒领的功劳被还了回去。
*     Down from 0.105 — the credit stolen while size was omitted is returned.
*   size = 0.193 (p = 0.025)："控制账单后，每多 1 人，小费平均多 19 美分。"显著。
*     Holding the bill constant, each extra person adds ~19 cents. Significant.

* 完整模型：加入吸烟者虚拟变量 / full model: add the smoker dummy
regress tip total_bill size i.smoker_n
estimates store m3
* 逐个系数 / coefficient by coefficient:
*   total_bill = 0.094, p = 0.000：控制人数与是否吸烟后，账单每多 1 美元，
*     小费平均多 9.4 美分，仍高度显著。
*     Holding size & smoking constant: +$1 bill → +9.4 cents. Significant.
*   size = 0.180, p = 0.041：控制账单与是否吸烟后，每多 1 人小费平均多
*     18 美分，在 5% 水平显著（刚过线）。
*     +1 person → +18 cents; significant at 5% (just).
*   smoker_n=Yes 系数 = -0.083, p = 0.546：控制账单和人数后，吸烟桌
*     比不吸烟桌（基准组）小费平均低 8 美分，但完全不显著——
*     没有证据表明吸烟者更小气或更大方。
*     Smoking tables tip ~8 cents less than non-smoking (base) on average,
*     p = 0.546: no evidence smokers tip differently.

*---------------------------------------------------------------*
* 第 6 步 / Step 6 — 模型对比表 / Model comparison table
*---------------------------------------------------------------*
estimates table m1 m2 m3, stats(N r2 r2_a) b(%9.3f) star
* 按调整 R² 选模型 / picking by adjusted R²:
*   m1 = 0.454, m2 = 0.463, m3 = 0.462。
*   m2 最高：size 交完"人头费"仍有净贡献；smoker_n 没交够，m3 反降。
*   ★ 选 m2（total_bill + size）。
*   m2 wins: size pays its way, smoker_n doesn't. Choose m2.

*---------------------------------------------------------------*
* 第 7 步 / Step 7 — 双语结论 / Bilingual conclusions
*---------------------------------------------------------------*
* 1. 账单大小是小费最重要的预测因素：控制人数后，账单每多 1 美元，
*    小费平均多约 9.3 美分（p<0.001）。
*    Bill size is the strongest predictor: holding party size constant,
*    each extra $1 of bill raises the tip by ~9.3 cents (p<0.001).
* 2. 就餐人数也有独立贡献：控制账单后，每多 1 人小费平均多约 19 美分
*    （p=0.025）。
*    Party size matters on its own: +1 person → ~19 more cents,
*    holding the bill constant (p=0.025).
* 3. 一元回归高估了账单的作用（0.105 vs 0.093）：遗漏 size 时，
*    账单系数替人数"代领"了功劳——遗漏变量偏差的实例。
*    Simple OLS overstated the bill effect (0.105 vs 0.093): omitted
*    variable bias in action.
* 4. 控制账单与人数后，吸烟桌与不吸烟桌的小费无显著差异
*    （系数 -0.08，p=0.55），与 S6 的 t 检验结论一致。
*    Smoking vs non-smoking tables do not differ significantly
*    (coef -0.08, p=0.55), echoing the S6 t-test.
* 5. 按调整 R² 比较，首选"账单+人数"模型（0.463），它优于一元模型
*    （0.454）；加入吸烟变量反而拉低调整 R²（0.462）。
*    By adjusted R², the bill+size model wins (0.463 > 0.454); adding
*    smoker lowers it (0.462).
* 6. 即便最优模型也只解释了小费波动的约 46%：服务质量、顾客心情等
*    未观测因素仍藏在误差项里。
*    Even the best model explains only ~46%: service quality, mood, and
*    other unobservables remain in the error term.
* 7. 局限：这是观察数据的相关关系，不是因果——我们不能说"把账单做大
*    就会导致小费变多"，也可能存在其他遗漏变量（如服务质量）。
*    Limitation: these are correlations in observational data, not
*    causation; further omitted variables (e.g. service quality) may bias
*    the coefficients.

*==============================================================================*
* B 轨 macrodata 版要点（仅注释，供选 B 轨的自评参照）
* Track-B key points (comments only, for self-grading Track B)
*==============================================================================*
* Step 1  import delimited "../data/macrodata.csv", clear
*         203 行 × 14 列，全数值、无缺失、无字符串。
* Step 2  造变量示例 / example variables:
*           generate save_rate = (realdpi - realcons) / realdpi * 100
*           generate high_unemp = unemp >= 6
*         （本数据无缺失，故 unemp>=6 无缺失值陷阱；若数据有缺失，
*           必须写 unemp >= 6 & !missing(unemp)—— S2 的老规矩。）
* Step 3  图示例：twoway line realcons year（先 keep if quarter==1 更清爽），
*         或 twoway scatter realcons realdpi；导出 session8_hw_plot.png。
* Step 4  regress realcons realdpi：
*           斜率 ≈ 0.954 = 边际消费倾向 MPC：可支配收入每多 1（十亿）美元，
*           消费平均多约 0.95（十亿）美元；p=0.000 高度显著；
*           R² = 0.998 —— 时间序列共同趋势导致的虚高，解读要克制
*           （两条一起涨的线 R² 会虚高，大学里会学怎么处理，这里只看斜率）。
* Step 5  regress realcons realdpi realint i.high_unemp：
*           realdpi 系数仍 ≈ 0.95（MPC 很稳）；realint 系数为负且显著
*           ——控制收入后，实际利率越高消费越低，符合"利率是消费的价格"；
*           high_unemp 虚拟变量解读句式："控制收入和利率后，高失业季度的
*           消费比低失业季度平均高/低 __（单位：十亿美元）"，并报告 p 值。
* Step 6  estimates store s1 s2 + estimates table s1 s2,
*           stats(N r2 r2_a) b(%9.3f) star；按 r2_a 选模型（差异很小）。
* Step 7  结论必须包含：MPC 的经济含义、利率符号、虚拟变量一句、
*           调整 R² 一句，以及"时间序列 R² 虚高 + 相关≠因果"的局限声明。
*==============================================================================*
* 参考答案结束 / End of answers
*==============================================================================*
