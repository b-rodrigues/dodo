*==============================================================================*
* Stata 数据分析课程 / Stata for Data Analysis
* Week 1 · Session 2 —— 数据管理核心：造变量、筛观测、贴标签
*                       Core Data Management: create, filter, label
* 讲义文件 / Lecture file   （从头到尾可一键运行 / runs top-to-bottom with no error）
*==============================================================================*

*------------------------------------------------------------------------------*
* Part 0 · 开场与目标 / Warm-up & Objectives
*------------------------------------------------------------------------------*
* 上节课我们学会了"看"数据。这节课学"动手改"数据 —— 这是数据分析
* 里花时间最多的一步：真实数据从来不是拿来就能用的。
* Last time we *looked* at data; today we *reshape* it — the biggest part of real work.
*
* 本节学习目标 / Objectives:
*   1. 用 generate / replace 创建和修改变量。
*   2. 用 if 条件(==, !=, >, <, >=, <=, & 与, | 或)筛选观测。
*   3. 用 keep / drop 删行删列；rename 改名；sort / gsort 排序。
*   4. 给变量和取值贴标签(label variable / label define / label values)。
*   5. 认识缺失值 . 以及"缺失值是最大的数"这个大坑。
*
* ★ 运行前请先 cd 到本文件所在的 week1 目录 ★
*   本节仍全部使用内置数据(sysuse)，无外部文件依赖。
*
* 三板斧开场 / Opening three lines:
clear all
capture log close
set more off


*==============================================================================*
* Part 1 · 理论 (30 min) / Theory
*==============================================================================*
*
* 【1-1】generate：造一个新变量 / create a new variable
*   语法: generate 新变量名 = 表达式
*   关键理解: 这个表达式是"逐行各算各的"。写 gen price_k = price/1000，
*   Stata 会对第 1 行、第 2 行……每一行分别用那一行的 price 去除以 1000。
*   generate can be abbreviated as gen. It computes the formula row by row.
*
* 【1-2】replace：修改一个已存在的变量 / modify an existing variable
*   语法: replace 已有变量 = 新表达式  (常配 if 条件，只改一部分行)
*   造新变量必须用 generate；改老变量必须用 replace —— 用错会报错，这是故意的
*   设计，防止你手滑覆盖数据。
*
* 【1-3】if 条件与逻辑运算符 / conditions & logical operators
*   比较运算符:  ==(等于)  !=(不等于)  >  <  >=  <=
*   逻辑运算符:  &(并且 and)   |(或者 or)
*   例:  keep if mpg>=25 & foreign==0   → 省油"并且"国产
*        list if mpg>=35 | price<4000   → 很省油"或"很便宜
*   ★ 判断是否相等用两个等号 == ，一个等号 = 是"赋值"，别搞混。
*   if 几乎能挂在任何命令后面，是 Stata 最通用的"筛选开关"。
*
* 【1-4】keep / drop：同名两用，靠语法区分 / same word, two jobs
*   删"列"(变量):  keep make price      drop trunk headroom   ← 后面跟变量名
*   删"行"(观测):  keep if foreign==1   drop if price>10000   ← 后面跟 if 条件
*   记忆法: 后面直接跟变量名 = 对列动刀; 后面跟 if = 对行动刀。
*
* 【1-5】rename 改名; sort / gsort 排序
*   rename 旧名 新名          —— 给变量改个好记的名字。
*   sort  var                 —— 按 var 升序(从小到大)排列所有行。
*   gsort -var                —— 变量名前加减号 = 降序(从大到小)。gsort 才支持减号。
*
* 【1-6】标签三件套 / three kinds of labels
*   (1) 变量标签: label variable price "汽车售价(美元)"   —— 给"这一列"起中文说明。
*   (2) 定义取值标签: label define yesno 0 "否" 1 "是"     —— 先做一张"码表"。
*   (3) 挂接取值标签: label values good_mpg yesno          —— 把码表贴到某变量上。
*   之后 good_mpg 显示的是"是/否"而底层仍是 1/0。分类变量就是这样又好看又好算。
*
* *──────────────────────── 统计小课堂 / STATS CORNER ───────────────────────*
* * 【均值 vs 中位数 / Mean vs Median】
* *   均值(mean): 把所有数加起来除以个数 —— "全班总分 ÷ 人数"。
* *   中位数(median): 把数从小到大排好队，站正中间的那个人。
* *   为什么要两个？因为均值怕"极端值":
* *       马云走进一家小酒吧，屋里 10 个人瞬间"人均身家上亿" —— 这就是均值被
* *       一个超大值带偏了。而中位数(排中间那位)几乎纹丝不动，更"稳健"(robust)。
* *   经验法则: 收入、房价、车价这类"右边拖着长尾巴"的数据，
* *             均值 > 中位数，报告时中位数往往更能代表"典型水平"。
* *   今天我们先用 summarize 看均值，再手工排序找中间值感受一下；
* *   算中位数的专用选项(summarize, detail)留到第 3 周。
* *
* * 【缺失值为什么危险 / Why missing values are a trap】
* *   缺失值在 Stata 里写作一个点  . （比如某辆车的维修记录没填）。
* *   ★ 致命设定: Stata 把缺失值 . 当成"比任何数都大"，接近正无穷 +∞。★
* *   后果: 你写 rep78 > 3 想选"维修记录好的车"，结果连那 5 辆"没填记录"的车
* *         也被选进来了 —— 因为在 Stata 眼里 . > 3 成立！
* *   正确写法: 加一句"并且不是缺失":
* *         rep78 > 3 & !missing(rep78)
* *   其中 missing(x) 判断 x 是否缺失; ! 是"取反(非)"。这条纪律请刻进 DNA。
* *───────────────────────────────────────────────────────────────────────────*


*==============================================================================*
* Part 2 · 演示 (30 min) / Demo —— 在 auto 数据上练全套动作
*==============================================================================*

sysuse auto, clear
* ↑ 老朋友 auto 数据: 74 辆车。我们要在它身上造变量、贴标签、筛选、排序。

* 【2-1】generate 造一个新变量 / create price in thousands
gen price_k = price/1000
* ↑ 造"以千美元为单位的价格"。逐行计算: 6165 → 6.165，等等。
label variable price_k "售价(千美元) / Price in $1000"
summarize price price_k
* ↑ 看 Results: price_k 的 Mean 约 6.165，正好是 price 均值 6165 的千分之一，说明造对了。

* 【2-2】造一个 0/1 "指示变量"，并当场踩缺失值的坑 / meet the missing-value trap
*   先造一个"贵不贵"的变量。price 没有缺失值，所以这里很干净:
gen expensive = price > 10000
* ↑ price>10000 成立时得 1(是), 否则得 0(否)。这类 0/1 变量叫"哑变量/指示变量"。
count if expensive==1
* ↑ 数一数"贵车"有几辆(约 8 辆)。price 无缺失，结果可信。

*   现在换到 rep78(维修记录)来演示缺失值陷阱 —— 它正好有 5 个缺失:
count if missing(rep78)
* ↑ 结果 5：确实有 5 辆车没填维修记录。
gen good_rep_WRONG = rep78 > 3
count if good_rep_WRONG==1
* ↑ 错误做法! 这里把 rep78>3 当成"维修记录好"。但因为缺失 . 被当成 +∞，
*   那 5 辆"没记录"的车也被算成 good=1 了 —— 数字偏多，是错的。
gen good_rep = rep78 > 3 & !missing(rep78)
count if good_rep==1
* ↑ 正确做法! 加上 & !missing(rep78) 把缺失排除。
*   对比两次 count: WRONG 的比 good 的多出正好 5 —— 那 5 个缺失就是被误纳入的。
*   这就是统计小课堂讲的坑，眼见为实。

* 【2-3】看已有的取值标签 / inspect an existing value label
label list origin
* ↑ foreign 变量底层是 0/1，但贴着一张叫 origin 的码表: 0=Domestic, 1=Foreign。
*   这就是"数字编码 + 取值标签"的分类变量。看 Results 里的对照表。

* 【2-4】自己造一个带标签的分类变量 / build a labeled categorical variable
gen good_mpg = mpg >= 25
* ↑ 省油(mpg>=25)得 1，否则 0。mpg 无缺失，放心用。
label define yesno 0 "费油/No" 1 "省油/Yes"
* ↑ 先定义一张码表 yesno。
label values good_mpg yesno
* ↑ 把码表贴到 good_mpg 上。
label variable good_mpg "是否省油(mpg>=25)"
list make mpg good_mpg in 1/6
* ↑ 看 Results: good_mpg 那列现在显示"省油/费油"而不是 1/0，既好看又能算。

* 【2-5】rename 改名 / rename for clarity
rename good_mpg fuel_saver
* ↑ 把 good_mpg 改成更直白的 fuel_saver。改完老名字就不存在了。

* 【2-6】均值 vs 中位数: 亲手找中位数 / mean vs median by hand
summarize price
* ↑ 记住这里的 Mean = 6165.257。
sort price
* ↑ 按价格升序排好队。74 是偶数，中位数 = 第 37、38 名的平均。
list price in 37/38
* ↑ 看这两行的 price(约 5006 附近)。它们的平均就是中位数 ≈ 5006。
*   ★ 关键观察: 均值 6165 明显大于中位数约 5006 —— 这正是"右偏"信号，
*     说明少数很贵的车把均值"拽高"了(呼应统计小课堂马云的例子)。
*     专门算中位数的 summarize price, detail 留到第 3 周。

* 【2-7】keep / drop 删列删行 / drop columns and rows
*   为了不影响后面，我们先在一个"临时视角"里演示，然后重新加载干净数据。
keep make price mpg foreign
* ↑ 只保留这 4 列，其余列被删除(删"列")。describe 一下确认:
describe
drop if foreign==1
* ↑ 删掉所有进口车这些行(删"行")。删完只剩国产车。
count
* ↑ 应剩 52 辆(国产车)。
*   演示完毕，重新加载完整数据，方便下面练习:
sysuse auto, clear

* 【2-8】gsort 降序找"之最" / sort descending to find extremes
gsort -price
* ↑ 按 price 降序: 最贵的车排最前面。
list make price in 1/3
* ↑ 看 Results: 最贵的 3 辆车。改成 sort price 再看就是最便宜的 3 辆。


*==============================================================================*
* Part 3 · 课堂练习 (30 min) / In-class Practice
* 每题: 先在"你的代码"区自己写，再对照紧随其后的参考答案。
*==============================================================================*
sysuse auto, clear

* ---------------------------------------------------------------------------
* 练习 1 / Exercise 1  —— 造变量 + 贴标签
* 造一个变量 weight_ton = weight/2000（把磅换算成"吨"），
* 并给它贴上中文变量标签"车重(吨)"。最后 summarize 看一眼。
* ---------------------------------------------------------------------------
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
gen weight_ton = weight/2000
label variable weight_ton "车重(吨) / Weight in tons"
summarize weight_ton
* ↑ Mean 约 1.51，说明平均车重约 1.5 吨(3019 磅 ÷ 2000)，换算正确。

* ---------------------------------------------------------------------------
* 练习 2 / Exercise 2  —— if 多条件筛选
* 用 list 列出"省油且国产"的车: 条件是 mpg>=25 且 foreign==0。
* 只显示 make、mpg、foreign 三列。
* ---------------------------------------------------------------------------
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
list make mpg foreign if mpg>=25 & foreign==0
* ↑ & 表示"并且"。列出的都是既省油又国产的车(数量不多)。
*   mpg 和 foreign 都没有缺失值，所以这里不必额外加 !missing()。

* ---------------------------------------------------------------------------
* 练习 3 / Exercise 3（弹性题，可课后完成）
* 按 mpg 降序排序，列出最省油的 3 辆车(make 和 mpg)。
* ---------------------------------------------------------------------------
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
gsort -mpg
list make mpg in 1/3
* ↑ gsort -mpg 让最省油的车排最前。前 3 辆就是全场油耗最高(最省油)的车。


*==============================================================================*
* 本节小结 / Recap
*   · generate 造新变量 / replace 改老变量(逐行计算)。
*   · if + 比较(==,!=,>,<,>=,<=) + 逻辑(&,|) = 万能筛选开关。
*   · keep/drop: 跟变量名=删列, 跟 if=删行。rename 改名; sort 升序 / gsort -var 降序。
*   · 标签三件套: label variable / label define / label values。
*   · 统计: 均值怕极端值、中位数稳健; 缺失值是最大的数 → 记得 & !missing()。
* 下节预告 / Next: 方差、标准差、分位数, 以及 summarize,detail / tabulate / tabstat。
*==============================================================================*
capture log close
* End of session2_lecture.do
