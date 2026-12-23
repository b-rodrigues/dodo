*==============================================================================*
* Week 4 · Session 7 — 课后作业：菲利普斯曲线 / Homework: The Phillips Curve
*==============================================================================*
* 姓名 / Name: ______        预计用时 / Est. time: ~45 min
*
* ⚠ 运行前请先 cd 到本文件所在的 week4 目录！
* ⚠ Before running, cd to the week4 folder where this file lives!
*
* 背景 / Background:
*   经济学教科书里的"菲利普斯曲线"说：失业率越低，通货膨胀往往越高
*   The textbook "Phillips curve" claims: lower unemployment tends to come
*   （二者【负】相关）。S5 作业里你画过 unemp vs infl 的散点图，
*   with higher inflation (a NEGATIVE relation). In the S5 homework you
*   今天我们用回归给这条曲线"装上斜率"，看看 1959–2009 年的美国数据
*   already drew this scatter. Today we put a slope on it and see whether
*   到底站不站教科书这边。
*   1959–2009 US data actually agrees with the textbook.
*
* 规则 / Rules:
*   只允许使用 S1–S7 已解锁的命令 / Only commands unlocked through S7.
*   每题在 "your code here" 区域作答；文字结论写成注释。
*   Answer in the "your code here" areas; write conclusions as comments.
*==============================================================================*

clear all
capture log close

*---------------------------------------------------------------*
* 第 1 题 / Q1 — 导入与体检 / Import & health check
* 导入 ../data/macrodata.csv，然后：
*   a) 报告数据有几行几列（哪个命令一眼看出？）
*   b) 用 summarize 查看 infl（通胀率）和 unemp（失业率）的均值、最小、最大
*   c) 用一句注释回答：这 50 年间美国失业率的范围大约是多少？
* Import macrodata.csv; report rows/cols; summarize infl & unemp;
* one comment: what is the range of US unemployment over these 50 years?
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 2 题 / Q2 — 先看图（回归前必修课）/ Look before you regress
* 画 infl（纵轴 y）对 unemp（横轴 x）的散点图，加中文或双语标题。
* Scatter infl (y) against unemp (x) with a proper title.
* 用一句注释描述：你能看出明显的负相关吗？
* One comment: can you SEE a clear negative relationship?
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 3 题 / Q3 — 跑回归 / Run the regression
* 跑 regress infl unemp，然后用三句注释回答：
*   a) 斜率是多少？符号和教科书菲利普斯曲线的预期一致吗？
*   b) p 值是多少？在 5% 水平上斜率显著吗？
*   c) R² 是多少？失业率解释了通胀波动的多大比例？
* Run regress infl unemp. Three comments: (a) slope & its sign vs the
* textbook prediction; (b) p-value & significance at 5%; (c) R².
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 4 题 / Q4 — 散点 + 回归线并导出 / Scatter + fitted line, export
* 在散点图上叠加 lfit 回归线，加标题，导出为 session7_hw_phillips.png。
* Overlay the lfit line, add a title, export as session7_hw_phillips.png.
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 5 题 / Q5 — 残差体检 / Residual check
* 用 predict 生成拟合值 infl_hat 和残差 infl_res，
* 然后 summarize infl_res，验证"残差均值 ≈ 0"。
* predict fitted values (infl_hat) and residuals (infl_res);
* summarize the residuals and confirm the mean is ≈ 0.
* 追加一问（注释作答）：残差的最大值约是多少？它代表什么样的季度？
* Bonus comment: what is the max residual, and what kind of quarter is that?
*---------------------------------------------------------------*

* --- 你的代码 / your code here ---




*---------------------------------------------------------------*
* 第 6 题 / Q6 — 概念题（只写注释）/ Concept question (comments only)
* 你的回归结果多半和教科书"唱反调"。下面哪个说法是对结果的正确态度？
* Your result likely CONTRADICTS the textbook. Which attitude is correct?
*
*   A. 数据错了，删掉不符合教科书的观测，直到出现负斜率。
*      The data are wrong; delete observations until the slope turns negative.
*   B. 回归没有显著负斜率，说明菲利普斯曲线这个概念毫无价值。
*      No significant negative slope means the Phillips curve idea is worthless.
*   C. 简单二变量回归可能遗漏了重要因素（如通胀预期、供给冲击），
*      50 年混在一起关系也可能变化——这正是需要更复杂模型的原因。
*      A two-variable regression may omit key factors (expectations, supply
*      shocks), and the relation may shift across 50 years — exactly why
*      richer models are needed.
*   D. 只要把样本量加大，负斜率一定会出现。
*      A bigger sample would surely produce the negative slope.
*
* 你的选择和一两句理由 / Your choice + one or two sentences why:

* --- 你的答案 / your answer here ---




*==============================================================================*
* 作业结束。完成后运行整个文件确认无报错，再对照 session7_answers.do 自评。
* Done! Run the whole file to confirm zero errors, then self-grade
* against session7_answers.do.
*==============================================================================*
