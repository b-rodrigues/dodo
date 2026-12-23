*==============================================================================*
* Week 1 · Session 2 —— 课后作业 / Homework  (约 45 分钟 / ~45 min)
* 题面文件 / Question file  —— 数据集: lifeexp (1998 年各国预期寿命)
*
* 玩法 / How to use:
*   · 每题是注释，请在下方"你的代码"空白区作答。
*   · 整个文件现在直接运行不报错(只加载了数据)。写完对照 session2_answers.do。
*
* ★ 运行前先 cd 到本文件所在的 week1 目录 ★
*==============================================================================*
clear all
capture log close
set more off

* 加载数据(已备好，直接在下面答题):
sysuse lifeexp, clear
* 变量提示 / Variables: region country popgrowth lexp gnppc safewater
*   lexp  = 预期寿命(岁)    gnppc = 人均GNP(美元, 注意有缺失!)
*   region= 地区(分类)      safewater = 安全饮用水普及率(%)


* 题 1 / Q1  【造变量】
*   造一个"人均GNP(千美元)"变量 gnppc_k = gnppc/1000，
*   并贴上变量标签"人均GNP(千美元)"。之后 summarize 看一眼。
* --- 你的代码 / your code here ---


* 题 2 / Q2  【造带标签的 0/1 变量】
*   造一个"高寿命国家"变量 high_lexp: lexp>=75 得 1，否则 0。
*   用 label define + label values 给它贴上 0="否" 1="是" 的取值标签。
*   (提示: lexp 没有缺失值，可以不加 !missing)
* --- 你的代码 / your code here ---


* 题 3 / Q3  【筛选并列出】
*   用 list 列出所有"高寿命国家"(high_lexp==1)的 country 和 lexp。
* --- 你的代码 / your code here ---


* 题 4 / Q4  【排序找之最】
*   按 lexp 升序排序，列出预期寿命最低的 3 个国家(country, lexp)；
*   再按 lexp 降序(gsort)排序，列出预期寿命最高的 3 个国家。
* --- 你的代码 / your code here ---


* 题 5 / Q5  【缺失值陷阱·改错题 ★重点】
*   小明想数一数"富裕国家"(人均GNP大于20000美元)有几个，他写了:
*         count if gnppc > 20000
*   但 gnppc 有 5 个缺失值! 请你:
*     (a) 先按小明的错误写法数一次;
*     (b) 再用正确写法(加 & !missing(gnppc))数一次;
*     (c) 想一想: 两个数字为什么不同？哪个才对？
* --- 你的代码 / your code here ---


*==============================================================================*
* 交作业前自查 / Before you submit:
*   [ ] 造变量用 generate、改变量用 replace，没用错？
*   [ ] 涉及 gnppc 的筛选都记得处理缺失值了吗？
*   [ ] 能说出"均值 vs 中位数"谁更怕极端值？
*==============================================================================*
* End of session2_homework.do
