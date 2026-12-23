*==============================================================================*
* Week 1 · Session 2 —— 课后作业 参考答案 / Homework Answers
* 完整可运行 + 每题结果解读 / Fully runnable, with interpretations
* 数据集: lifeexp
*
* ★ 运行前先 cd 到本文件所在的 week1 目录 ★
*==============================================================================*
clear all
capture log close
set more off

sysuse lifeexp, clear


* 题 1 / Q1  造"人均GNP(千美元)"变量
gen gnppc_k = gnppc/1000
label variable gnppc_k "人均GNP(千美元) / GNP per capita in $1000"
summarize gnppc_k
* ↑ Mean 约 8.67(即 8674 美元 ÷ 1000)。注意 Obs=63 而不是 68 ——
*   因为 gnppc 有 5 个缺失值，造出来的 gnppc_k 也跟着缺 5 个。

* 题 2 / Q2  造带标签的"高寿命国家"0/1 变量
gen high_lexp = lexp >= 75
label define hl 0 "否/No" 1 "是/Yes"
label values high_lexp hl
label variable high_lexp "高寿命国家(lexp>=75)"
list country lexp high_lexp in 1/5
* ↑ high_lexp 现在显示"是/否"。lexp 无缺失，所以无需处理缺失值。

* 题 3 / Q3  列出所有高寿命国家
list country lexp if high_lexp==1
* ↑ 列出的都是预期寿命 >=75 岁的国家(多为欧洲/北美发达国家)。

* 题 4 / Q4  排序找最高/最低
sort lexp
list country lexp in 1/3
* ↑ 升序后最前面 3 个 = 预期寿命最低的国家(约 54~60 岁)。
gsort -lexp
list country lexp in 1/3
* ↑ 降序后最前面 3 个 = 预期寿命最高的国家(约 79 岁)。

* 题 5 / Q5  缺失值陷阱·改错
* (a) 错误写法:
count if gnppc > 20000
* ↑ 这个数字偏大 —— 因为 5 个缺失的 gnppc 被当成 +∞，全被误算进"大于20000"。
* (b) 正确写法:
count if gnppc > 20000 & !missing(gnppc)
* ↑ 排除缺失后才是真正"人均GNP>20000"的国家数。
* (c) 结论: 两者相差正好 5，就是那 5 个缺失值被误纳入的结果。
*     正确的是 (b)。凡是对可能缺失的变量做 > 或 >= 筛选，都要加 & !missing()。
display "错误计数 vs 正确计数相差就是缺失个数 = 5"

*==============================================================================*
* 小结 / Recap:
*   造变量(generate) → 造标签(label) → 筛选(if) → 排序(sort/gsort)，
*   全程牢记缺失值这个"最大的数"陷阱。这是数据清洗的基本功。
*==============================================================================*
capture log close
* End of session2_answers.do
