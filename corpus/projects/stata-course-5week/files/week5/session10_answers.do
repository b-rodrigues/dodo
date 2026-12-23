*==============================================================================*
*  Week 5 · Session 10 — 结课项目参考答案（可直接提交的范文）
*  FINAL PROJECT — Model Answer: a submission-ready reproducible do-file
*
*  标题 / Title : 人均 GDP 与预期寿命：来自 2007 年 142 国的证据
*                 GDP per Capita and Life Expectancy: Evidence from
*                 142 Countries in 2007
*  作者 / Author: PENG
*  数据 / Data  : ../data/gapminder.csv（Gapminder 基金会）
*  产出 / Output: session10_answers.log + 3 张 png
*
*  【运行前提醒】先 cd 到本 do 文件所在的 week5 目录。
*==============================================================================*

clear all
capture log close
log using "session10_answers.log", text replace

*------------------------------------------------------------------------------*
* 第 0 步：研究问题 / Step 0: Research question
*------------------------------------------------------------------------------*
* 人均 GDP 如何影响预期寿命？关系是否边际递减（因而应取对数）？
* 控制大洲差异后，"GDP 翻倍"与预期寿命的关联有多大？
* How is GDP per capita associated with life expectancy? Is the payoff
* diminishing (calling for a log transform)? How large is the "doubling
* effect" once continent differences are controlled for?

*------------------------------------------------------------------------------*
* 第 1 步：导入与清洗 / Step 1: Import & clean
*------------------------------------------------------------------------------*
import delimited "../data/gapminder.csv", clear
rename *, lower              // 表头含 lifeExp/gdpPercap，统一小写省心

* 体检 / Health check:
describe                     // 1704 行 x 6 列（142 国 x 12 年，1952–2007）
count
misstable summarize          // 无缺失 / no missing values
duplicates report            // 无重复行 / no duplicates

* 取 2007 年横截面 / Keep the 2007 cross-section:
keep if year == 2007
count                        // 142 行，每行 = 一个国家
save "session10_answers_gap2007.dta", replace

*------------------------------------------------------------------------------*
* 第 2 步：EDA / Step 2: Exploratory data analysis
*------------------------------------------------------------------------------*
* ① 分布 / Distributions
summarize lifeexp, detail    // mean 67.0 < p50 71.9，左偏
summarize gdppercap, detail  // mean 11680 >> p50 6124，严重右偏
histogram gdppercap, ///
    title("GDP per capita, 2007: heavily right-skewed") ///
    xtitle("GDP per capita (USD)") ytitle("Density")
graph export "session10_ans_hist.png", replace

* ② 组间 / Group differences
tabstat lifeexp gdppercap, by(continent) statistics(mean p50 sd n)
* Africa 平均 54.8 岁、约 3089 美元；Europe 77.6 岁、约 25054 美元。

* ③ 关系 / Relationship
twoway (scatter lifeexp gdppercap), ///
    title("Life expectancy vs GDP per capita, 2007") ///
    xtitle("GDP per capita (USD)") ytitle("Life expectancy (years)")
graph export "session10_ans_scatter.png", replace
correlate lifeexp gdppercap  // r = 0.68
* 关键观察: 散点不是直线——先陡后平，收入的作用边际递减 → 该取对数。

*------------------------------------------------------------------------------*
* 第 3 步：三个递进模型 / Step 3: Three nested models
*------------------------------------------------------------------------------*
* m1 直线 / straight line
regress lifeexp gdppercap
estimates store m1
* 斜率 0.00064（每 1 美元），R² = 0.46；上图已示直线两头拟合都差。

* m2 对数 / log model
gen ln_gdp = ln(gdppercap)
label variable ln_gdp "ln(GDP per capita)"
regress lifeexp ln_gdp
estimates store m2
* 斜率 7.20 (p<0.001)；R² = 0.65。GDP 翻倍 ≈ +7.20x0.693 ≈ +5.0 年:
display "m2 doubling effect = " 7.20 * ln(2)

* m3 对数 + 大洲虚拟变量 / + continent dummies
encode continent, gen(continent_n)      // 基准组 = Africa（编号 1）
regress lifeexp ln_gdp i.continent_n
estimates store m3
* ln_gdp 降至 4.63（大洲效应被剥离）；Asia +10.1、Europe +11.3（相对
* 非洲，控制收入后）；调整 R² = 0.76。
display "m3 doubling effect = " 4.63 * ln(2)

*------------------------------------------------------------------------------*
* 第 4 步：模型比较表与拟合图 / Step 4: Comparison table & fit graph
*------------------------------------------------------------------------------*
estimates table m1 m2 m3, stats(r2 r2_a N) b(%9.3f) star

twoway (scatter lifeexp ln_gdp) (lfit lifeexp ln_gdp), ///
    title("On the log scale the relation is linear (m2)") ///
    xtitle("ln(GDP per capita)") ytitle("Life expectancy (years)")
graph export "session10_ans_fit.png", replace

*------------------------------------------------------------------------------*
* 第 5 步：结论与局限 / Step 5: Conclusions & limitations（双语，7 句）
*------------------------------------------------------------------------------*
* 1. 2007 年 142 国的横截面数据显示，人均 GDP 与预期寿命高度正相关
*    (r = 0.68)，但散点呈"先陡后平"的曲线——收入的作用边际递减。
*    Income and life expectancy are strongly positively related, but
*    with clearly diminishing returns.
* 2.【对数系数解读】在对数模型 m2 中，ln_gdp 系数为 7.20 (p < 0.001)：
*    人均 GDP 每翻一倍，预期寿命平均增加约 7.20 x 0.693 ≈ 5.0 年。
*    Each doubling of GDP per capita is associated with about 5 more
*    years of life expectancy.
* 3. 取对数让模型贴合数据形状：仅一个解释变量不变，R² 就从 m1 的
*    0.46 升到 m2 的 0.65——对右偏且按比例起效的变量，对数是正确的尺子。
* 4.【虚拟变量解读】m3 中 Asia 的系数为 +10.1 (p < 0.001)：在人均 GDP
*    （对数）相同的条件下，亚洲国家的预期寿命比基准组非洲国家平均高
*    约 10.1 年；美洲(+11.7)、欧洲(+11.3)、大洋洲(+12.9)同样显著为正，
*    说明即使收入相同，非洲仍系统性落后（疾病负担等收入外因素）。
*    Holding income constant, Asian countries live ~10.1 years longer
*    than African countries on average.
* 5.【调整 R² 比较】调整 R² 从 m1 的 0.457 → m2 的 0.652 → m3 的 0.759，
*    每一步都有实质提升；调整 R² 已惩罚变量数量，故选 m3 为首选模型。
*    Adjusted R-squared favors m3.
* 6. 加入大洲后 ln_gdp 系数由 7.20 降至 4.63，提示 m2 高估了收入的
*    作用——部分"功劳"其实属于与收入相关的大洲差异（遗漏变量的教训）。
* 7.【局限：相关≠因果】本分析基于 2007 年横截面，只能说明"关联"，
*    不能证明"GDP 导致长寿"：可能存在反向因果（更健康的人口更能发展
*    经济），也可能有教育、公共卫生、制度等遗漏变量同时推动两者。
*    Correlation is not causation: reverse causality and omitted
*    variables (education, health systems) may drive the association.

*------------------------------------------------------------------------------*
* 第 6 步：收尾 / Step 6: Wrap up
*------------------------------------------------------------------------------*
log close
display "范文运行完毕：session10_answers.log + 3 张 png，三件套齐活。"
