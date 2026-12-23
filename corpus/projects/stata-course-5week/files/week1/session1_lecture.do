*==============================================================================*
* Stata 数据分析课程 / Stata for Data Analysis
* Week 1 · Session 1 —— 你的第一条 Stata 命令：界面、语法与第一份数据
*                       Your First Stata Command: Interface, Syntax & First Data
* 讲义文件 / Lecture file   （从头到尾可一键运行 / runs top-to-bottom with no error）
*==============================================================================*

*------------------------------------------------------------------------------*
* Part 0 · 开场与目标 / Warm-up & Objectives
*------------------------------------------------------------------------------*
* 欢迎！这是你的第一节 Stata 课。今天我们不急着"分析"，
* 先学会和 Stata 说话，并给数据做第一次"体检"。
* Welcome! Today we learn to *talk* to Stata and give data a first check-up.
*
* 本节学习目标 / Objectives:
*   1. 认识命令的通用语法骨架：  命令 变量, 选项   (command varlist, options)
*   2. 会用 display 当计算器；会用 help 自助查文档（help 只在注释里演示）。
*   3. 加载内置数据 sysuse auto，用 describe / list / summarize / count 体检数据。
*
* ★ 运行前请先把工作目录 cd 到本文件所在的 week1 目录 ★
*   Before running: cd into the folder that holds THIS file (the week1 folder).
*   在 Command 窗口输入（把路径换成你电脑上的真实路径）:
*     cd "/Users/你的用户名/.../stata-course/week1"
*   本节全部用内置数据（sysuse），不读取任何外部文件，所以即使没 cd 也能跑；
*   但从下一节起会读 ../data/ 里的文件，请从今天起养成先 cd 的习惯。
*
* 三板斧开场 / The three opening lines (每个 do 文件都这样开头):
clear all
capture log close
set more off
* 解释 / Why:
*   clear all        —— 清空内存里的旧数据和设置，从干净状态开始。Start clean.
*   capture log close —— 如果之前开着日志就关掉；capture = "就算出错也别停"。
*   set more off      —— 结果太长时不要分页停顿，一口气跑完。Don't pause on long output.


*==============================================================================*
* Part 1 · 理论 (30 min) / Theory
*==============================================================================*
*
* 【1-1】Stata 是什么？为什么经济/社科研究都用它？
*   Stata 是一款做数据分析和统计的软件。经济学、社会学论文里到处是它，因为：
*     · 命令简短好读（一行就是一句话）;
*     · 结果表格式规范，适合写进论文;
*     · 一切都能写进 do 文件 = 可复现的"实验记录本"。
*   Stata is a stats package loved in economics/social science: short commands,
*   publication-ready tables, and fully reproducible do-files.
*
* 【1-2】Command 窗口 vs do 文件
*   Command 窗口：敲一句跑一句，像草稿纸，关掉就没了。
*   do 文件（我们的主战场）：把命令按顺序写下来存成 .do，随时可重跑、可修改、可交给别人。
*   本课程铁律 / Rule of the course: 一切写进 do 文件 = 可复现研究。
*   Write EVERYTHING in a do-file so anyone can re-run and get the same results.
*
* 【1-3】命令的语法骨架 / The syntax skeleton
*   几乎每条 Stata 命令都长这样:
*        命令   变量列表 ,  选项
*        command varlist  , options
*   例如  summarize price mpg , detail
*         └命令─┘ └─变量─┘  └选项┘
*   逗号左边是"对谁做"，逗号右边是"怎么做"。不写变量 = 对所有变量做。
*
* 【1-4】注释怎么写 / How to write comments (这些是给人看的，Stata 会忽略):
*     * 整行注释：以星号开头                     (whole-line comment)
*     命令 // 行尾注释：命令后面加两个斜杠         (end-of-line comment)
*     /* 块注释：可以跨多行 */                    (block comment)
*   注释是写给未来的自己和队友的，请勤写。
*
* *──────────────────────── 统计小课堂 / STATS CORNER ───────────────────────*
* * 【什么是"数据"？What is data?】
* *   数据就是一张表格 / Data is just a table:
* *       · 每一行 = 一个"观测" (observation): 一辆车、一个人、一个国家。
* *       · 每一列 = 一个"变量" (variable):   价格、体重、身高、寿命。
* *   等下你会看到 auto 数据有 74 行 12 列 —— 就是 74 辆车、每辆车 12 项资料。
* *
* * 【变量的两大家族 / Two families of variables】
* *   (1) 数值型 numeric —— 能加减、算平均:
* *         · 连续 continuous: 价格、体重（可以是任意数）。
* *         · 离散计数 discrete count: 维修次数（只能是 0,1,2,...）。
* *   (2) 分类型 categorical —— 表示"属于哪一类":
* *         · 国产 / 进口、男 / 女。
* *       Stata 里常用"数字编码 + 取值标签(value label)"来存分类变量:
* *       比如 foreign 存的是 0/1，但贴了标签显示成 Domestic/Foreign。
* *   记住一句话: 算平均只对数值型有意义，"国产的平均值"是没意义的。
* *
* * 【为什么要先"体检"再分析？Why inspect first?】
* *   不了解数据就直接跑模型 = 闭着眼睛开车。
* *   先问四件事: 有几行几列？每列是什么类型？有没有缺失？数值范围合不合理？
* *───────────────────────────────────────────────────────────────────────────*
*
* 【1-5】display —— 把 Stata 当计算器 / display = a calculator
*   display（可简写 di）会把算式的结果打印到 Results 窗口。
*   下面是真代码，会真的运行并打印结果:
display (100-80)/80*100
* ↑ 看 Results：结果 25。含义：从 80 涨到 100，增长了 25%。
*   算式 (新-旧)/旧*100 就是"百分比变化"，本课程会反复用到。

display sqrt(2)
* ↑ sqrt() 是开平方，结果约 1.4142。

display ln(100)
* ↑ ln() 是自然对数，结果约 4.6052。对数在第 5 周会大用，今天先混个脸熟。

* 【1-6】help —— 遇到不懂的命令自己查 / help = built-in manual
*   help 会弹出一个"帮助 Viewer"窗口（属于图形界面），所以我们
*   ★ 不在 do 文件里真的运行它 ★（批处理会因为没有窗口而出问题）。
*   请你自己在 Command 窗口试着输入下面这句（去掉前面的星号）:
*       help summarize
*   帮助页从上到下读三块:
*       Syntax   语法：命令怎么拼、哪些是可选的（[方括号]里的是可选）。
*       Options  选项：逗号后面能写什么。
*       Examples 例子：照着例子改最快。
*   学会查 help，你就不需要背下所有命令了。


*==============================================================================*
* Part 2 · 演示 (30 min) / Demo —— 给 auto 数据做第一次体检
*==============================================================================*
*
* 我们要干什么: 加载 Stata 自带的 auto 数据（74 辆 1978 年的汽车），
*               然后依次用 4 条命令看清它长什么样。
*
* 【2-1】加载数据 / Load the data
sysuse auto, clear
* ↑ sysuse = "system use"，加载 Stata 内置数据集。
*   , clear 表示"清掉内存里的旧数据再装新的"，几乎每次加载都带它。
*   看 Results 会显示 (1978 automobile data)。
*
* 小贴士: 想亲眼看看这张表长什么样，可以在 Command 窗口输入
*         browse
*   会弹出一个数据浏览器窗口（GUI 命令，所以只写在注释里，不进 do 文件）。

* 【2-2】describe —— 看"骨架": 几行几列、每列什么类型
describe
* ↑ 看 Results:
*     Observations: 74   → 74 个观测（74 辆车）。
*     Variables:    12   → 12 个变量（12 列）。
*   下面的表逐列告诉你: 变量名、存储类型(int/float/str...)、显示格式、标签。
*   注意 make 是 str18（字符串，车名），price 是 int（整数，价格），
*        foreign 带一个叫 origin 的 value label（这就是"数字编码的分类变量"）。

* 【2-3】list —— 亲眼看几行真实数据 / eyeball a few rows
list make price in 1/5
* ↑ in 1/5 表示"只看第 1 到第 5 行"。
*   看 Results: 前 5 辆车的车名和价格。in 是"按行号选"的最简用法，
*   今天先会用这一处，if 条件筛选留到下一节细讲。

* 【2-4】summarize —— 数值变量的"初步汇总" / quick numeric summary
summarize
* ↑ 不写变量名 = 对所有数值变量各来一行。看这几列:
*     Obs   有效观测数（注意 rep78 只有 69，比别人少 5 个 —— 有缺失！下节课细说）
*     Mean  平均值（price 的 Mean = 6165.257，平均车价约 6165 美元）
*     Min / Max  最小 / 最大值（price 从 3291 到 15906）
*   make 那行 Obs=0，因为它是字符串，没法算平均 —— 呼应统计小课堂那句话。
*
*   顺便预告一个选项（今天不运行，第 3 周才正式学）:
*       summarize price, detail
*   加了 , detail 会给出中位数、分位数、偏态等更细的表。今天只让你知道有这回事。

* 【2-5】count —— 数一数有多少行 / count rows
count
* ↑ 没加条件 = 数据总行数，结果 74。

count if foreign==1
* ↑ 加 if 条件 = 只数满足条件的行。foreign==1 表示"进口车"。
*   看 Results: 22。也就是 74 辆里有 22 辆进口车。
*   注意是两个等号 ==（"是否等于"的判断），不是一个等号。if 的完整玩法下节课讲。

* 【2-6】"看红字不慌" —— 故意打错命令 / on purpose: read an error calmly
capture summarise
* ↑ 我们故意把 summarize 拼成了英式的 summarise（少见的错拼）。
*   这里用 capture 把它"包住"，所以批处理不会中断。
*   ★ 请你自己在 Command 窗口输入没有 capture 的版本:  summarise
*     你会看到一行红字和  r(199);  —— 这是"命令无法识别"。
*   报错不可怕! 红字里的 r(数字) 是错误代码，照着它查 help 或检查拼写即可。
display "上一条命令的返回码 return code = " _rc
* ↑ _rc 存着上一条命令的返回码：0=成功，非0=出错。这里应显示 199。


*==============================================================================*
* Part 3 · 课堂练习 (30 min) / In-class Practice
* 每题: 先自己在"你的代码"区写，再对照紧随其后的参考答案。
*==============================================================================*

* ---------------------------------------------------------------------------
* 练习 1 / Exercise 1  ——  display 当计算器
* 某国 GDP 三年间从 90 万亿涨到 121 万亿，用 display 算总增长率（百分比）。
* 再用 display 算 sqrt(50)。
* ---------------------------------------------------------------------------
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
display (121-90)/90*100
* ↑ 结果约 34.44 —— 三年总增长约 34.4%。
display sqrt(50)
* ↑ 结果约 7.071。

* ---------------------------------------------------------------------------
* 练习 2 / Exercise 2  ——  换一份数据体检
* 加载内置数据 lifeexp（1998 年各国预期寿命），做三件事:
*   (a) describe 看几行几列;  (b) list 出前 8 行的 country 和 lexp;
*   (c) summarize lexp，回答：平均预期寿命是多少？最低的是多少？
* ---------------------------------------------------------------------------
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
sysuse lifeexp, clear
describe
* ↑ 68 个观测（国家）、6 个变量: region country popgrowth lexp gnppc safewater。
list country lexp in 1/8
* ↑ 前 8 个国家及其预期寿命。
summarize lexp
* ↑ 看 Results: Mean = 72.28，Min = 54。
*   → 平均预期寿命约 72.3 岁；最低的国家只有 54 岁。

* ---------------------------------------------------------------------------
* 练习 3 / Exercise 3（弹性题，做不完可课后完成）
* 还在 lifeexp 数据上: 用 count 数一数总共有多少个国家；
* 再用 count if 数一数 lexp 大于等于 75 的"长寿国家"有几个。
* ---------------------------------------------------------------------------
* --- 你的代码 / your code here ---


* 参考答案 / Answer:
count
* ↑ 68 个国家。
count if lexp >= 75
* ↑ 满足 lexp>=75 的国家数（约 25 个）。这就是 if 条件的威力，下节课全面展开。


*==============================================================================*
* 本节小结 / Recap
*   · 语法骨架: 命令 变量, 选项。一切写进 do 文件。
*   · display 当计算器; help 自助查文档。
*   · 体检四件套: describe(骨架) → list(眼见) → summarize(汇总) → count(计数)。
*   · 数据 = 观测(行) × 变量(列); 数值型 vs 分类型。
* 下节预告 / Next: 造变量、筛观测、贴标签，以及"缺失值"这个大坑。
*==============================================================================*
capture log close
* End of session1_lecture.do
