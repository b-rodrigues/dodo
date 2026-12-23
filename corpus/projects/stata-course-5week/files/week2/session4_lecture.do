*==============================================================================*
*  Week 2 · Session 4 — 导入真实数据与清洗
*  Week 2 · Session 4 — Importing & Cleaning Real Data
*
*  课程 / Course : Stata 数据分析 · 零基础 5 周课 / Stata for Data Analysis — from Zero
*  时长 / Length : 90 分钟 = 30' 理论 + 30' 演示 + 30' 练习
*==============================================================================*

*------------------------------------------------------------------------------*
* Part 0 · 开场与学习目标 / Opening & Objectives
*------------------------------------------------------------------------------*
* 【运行前提醒 / Before you run —— 本节尤其重要！】
*   本节要读写文件，工作目录必须正确！请先把工作目录切换到本文件所在的
*   week2 目录：File > Change Working Directory... 选 .../stata-course/week2
*   （或在命令窗口用今天新学的 cd 命令。）数据都在 ../data/ 里。
*   This session reads/writes files: cd to the week2 folder FIRST.
*
* 【本节学习目标 / Objectives】
*   1. 理解 总体 vs 样本 —— 我们手里的数据几乎永远只是样本。
*      Population vs sample: our data is (almost) always a sample.
*   2. 会用 import delimited 读 CSV（含无表头文件）、import excel 读 Excel。
*   3. 会用 save / use 存取 Stata 母语格式 .dta；export delimited 导出 CSV。
*   4. 建立"导入后必体检"流程：describe → summarize → tabulate → misstable。
*   5. 会用 misstable 盘点缺失、duplicates 查重，知道删/留/填怎么取舍。
*   6. 第一次见到贯穿后半课程的主角数据：tips.csv（餐厅小费）！

clear all
capture log close

*------------------------------------------------------------------------------*
* Part 1 · 理论 30 分钟 / Theory (30 min)
*------------------------------------------------------------------------------*

*──────────────── 统计小课堂 / STATS CORNER ① 总体与样本 ────────────────*
* 【问题 / Question】想知道全国 14 亿人的平均身高，怎么办？
*   把 14 亿人都量一遍？不可能。现实做法：抽 1 万人来量。
*   - 总体 (Population)：你真正关心的全部对象（14 亿人）。
*   - 样本 (Sample)：你实际拿到手的那一小撮（1 万人）。
*   - 总体参数：总体的真实均值 —— 它存在，但我们永远不知道确切值。
*   - 样本统计量：用样本算出的均值 —— 我们算得出，但它带着随机性。
*   Population parameter = the (unknown) truth;
*   sample statistic = our estimate, which carries randomness.
*
* 【样本会"骗人"吗？/ Does the sample lie?】
*   今天抽 1 万人，平均身高 168.3 cm；明天重新抽 1 万人，可能是 168.1，
*   后天 168.6…… 每抽一次，答案都略有不同 —— 这叫【抽样波动】。
*   Each new sample gives a slightly different mean: sampling variation.
*   样本不"撒谎"，但它"手抖"。第 6 节我们会给这个"手抖的幅度"起个
*   正式名字：标准误 (standard error) —— 这里先埋下伏笔。
*
* 【和今天的关系 / Why now?】
*   今天起我们告别 sysuse 内置玩具，导入真实调查数据。
*   tips.csv 是某餐厅服务员记录的 244 桌 —— 它只是一个样本：
*   我们真正想了解的是"顾客的小费行为"这个总体。
*   记住：算出来的每个均值，都只是对总体真值的一次带噪声的估计。
*───────────────────────────────────────────────────────────────────────*

* 【理论 A：工作目录与路径 / Working directory & paths】
*   Stata 读写文件时，"没写全名的文件"都相对于【工作目录】查找。
*   - pwd 显示当前工作目录（和 cd 同一个帮助文件：help cd）
*   - cd "某个文件夹路径" 切换工作目录
*   - 相对路径 ../data/tips.csv 的意思：从当前目录退上一层(..)，
*     再进 data 文件夹 —— 所以必须先站在 week2 里，这条路径才通。
*   Relative path ../data/ = go UP one level, then into data/.

* 演示：看看我们现在站在哪 / Where are we now?
pwd
* 输出应以 week2 结尾。如果不是，请立刻 File > Change Working Directory。
* 示例（只看不跑，路径因人而异 / example only, path varies by machine）：
*   cd "/Users/你的用户名/Desktop/stata-course/week2"

* 【理论 B：三种文件格式 / Three file formats】
*   .csv  逗号分隔的纯文本，万能通用格式 → import delimited 读入
*   .xlsx Excel 工作簿                    → import excel 读入
*   .dta  Stata 的母语格式：保存变量类型、标签、一切设置,
*         读写最快 → save 保存 / use 打开
*   工作流：外来数据(csv/xlsx) → 导入体检清洗 → save 成 .dta 反复使用。
*
* 【理论 C：导入后必做的"体检四板斧" / The 4-step checkup】
*   ① describe   几行几列？每列什么类型（数值还是字符串）？
*   ② summarize  数值变量的范围合理吗？（身高 300cm？年龄 -5 岁？）
*   ③ tabulate   分类变量都取哪些值？（"Male/male/M" 混着写？）
*   ④ misstable summarize  哪些变量缺、缺多少？
*   不体检就分析 = 闭着眼睛开车（S1 的老话，永远适用）。
*
* 【理论 D：缺失值的三种处理策略 / Three ways to handle missing】
*   ① 删 (drop if missing(x))：缺得少且大致随机时最省事；
*      但缺得多、或"缺失本身有规律"（如高收入者拒答收入）时会引入偏差。
*   ② 留：只是描述统计时，Stata 本来就会自动排除缺失，可以先留着。
*   ③ 填 (如用均值填补)：本课程不教填补 —— 填补做错比不填更危险。
*   原则：先用 misstable 搞清"缺多少、缺在哪"，再决定；删之前先 count。
*
* 【理论 E：重复观测 / Duplicates】
*   同一桌数据录了两遍？duplicates report 先报告，
*   确认是录入错误后再 duplicates drop 删除 —— 先报告，后动手。
*   Report first, drop only when you are sure they are errors.

*------------------------------------------------------------------------------*
* Part 2 · 演示 30 分钟 / Demo (30 min)
*------------------------------------------------------------------------------*

*=== 2.1 读一个有表头的 CSV：ex1.csv ===*
* ex1.csv 长这样（5 列小文件，第一行是变量名 a,b,c,d,message）：
*   a,b,c,d,message
*   1,2,3,4,hello
*   ...
* 我们要干什么：把它读进来，验证 Stata 自动认出了表头。
import delimited "../data/ex1.csv", clear
describe
list
* 解读：3 行 5 列；a~d 是数值，message 是字符串(str5)——
* import delimited 自动识别了第一行表头和每列类型。

*=== 2.2 读一个没有表头的 CSV：ex2.csv ===*
* ex2.csv 内容和 ex1 一样，但第一行直接就是数据，没有变量名！
* 如果直接读，第一行数据会被当成变量名吃掉 —— 必须告诉 Stata "没表头"：
import delimited "../data/ex2.csv", clear varnames(nonames)
describe
* 解读：Stata 自动起名 v1~v5，3 行数据一行不少。
* 然后用 S2 学过的 rename 换成有意义的名字：
rename v1 a
rename v2 b
rename v3 c
rename v4 d
rename v5 message
list
* 现在和 ex1 读进来的结果一模一样了。

*=== 2.3 读 Excel：ex1.xlsx ===*
* Excel 文件用 import excel；firstrow 选项 = "第一行是变量名"。
import excel "../data/ex1.xlsx", firstrow clear
describe
list
* 解读：内容与 ex1.csv 相同。注意：不写 firstrow 的话,
* 变量会被命名为 A B C D E，表头行变成第一行数据 —— 别忘了它。

*=== 2.4 主角登场：tips.csv 餐厅小费数据 ===*
* 背景：一位服务员记录了 244 桌客人：账单、小费、是否吸烟区、
* 星期几、午餐/晚餐、人数。这份数据将陪我们走完剩下的课程。
import delimited "../data/tips.csv", clear

* ── 体检第①斧：describe ──
describe
* 解读：244 行 × 6 列。total_bill / tip 是数值(double)，size 是整数,
* smoker / day / time 是字符串(str)——字符串第一次大量出现！

* ── 体检第②斧：summarize（数值变量范围合理吗？）──
summarize total_bill tip size
* 解读：账单 3.07~50.81 美元，均值 19.79；小费 1~10 美元，均值 3.00；
* 人数 1~6。没有负数、没有离谱的天文数字 —— 范围合理。
* （字符串变量 summarize 不了，所以只列了三个数值变量。）

* ── 体检第③斧：tabulate（分类变量取值干净吗？）──
tabulate day
tabulate time
tabulate smoker
* 解读：day 只有 Thur/Fri/Sat/Sun 四种写法，没有大小写混乱；
* 周六最多(87 桌)、周五最少(19 桌)；晚餐 176 桌远多于午餐 68 桌；
* 不吸烟区 151 桌。取值干净 —— 真实数据里这算幸运的。
* 注意：字符串变量用 if 筛选时要加双引号，如 if day == "Sun"。
count if day == "Sun"

* ── 体检第④斧：misstable summarize（缺失盘点）──
misstable summarize
* 解读：输出说 "(variables nonmissing or string)" ——
* 数值变量一个缺失都没有！这就是"干净数据"的样子。记住这个画面,
* 等会儿再看看"有缺失"的报告长什么样，对比记忆。

* ── 查重：duplicates ──
duplicates report
* 解读：242 个观测无重复；有 2 个观测互为完全相同的副本(Surplus=1)。
* 是录入错误，还是碰巧两桌客人消费完全一样？—— 数据本身无法告诉我们。
* 处理原则：没有证据表明是录错时，不要轻易删。我们选择保留全部 244 行。
* 如果确认要删，命令是（这里只演示写法，不执行）：
*   duplicates drop

*=== 2.5 存成 Stata 母语格式 .dta ===*
* 体检合格，把它存到当前目录(week2/)，以后秒开：
* replace 选项 = 已存在同名文件就覆盖（保证本 do 文件可反复运行）。
save "session4_tips.dta", replace

* 验证 save/use 闭环：先清空内存，再用 use 打开刚存的文件。
clear
use "session4_tips.dta", clear
count
* 解读：244 行原样回来了 —— .dta 存取闭环成功。

*=== 2.6 有缺失的数据长什么样：auto 的 rep78 ===*
* 我们要干什么：对比"干净"与"有缺失"的 misstable 报告。
sysuse auto, clear
misstable summarize
* 解读：rep78 一行 Obs=. 显示 5 —— 74 辆车里 5 辆维修记录缺失,
* 有效观测 69。这就是缺失报告的样子，和 tips 的"全干净"形成对比。

* 策略①"删"的正确姿势：删之前先数一遍，删完再数一遍。
count
drop if missing(rep78)
count
* 解读：74 → 69，删掉 5 行。代价：这 5 辆车的价格、油耗等其他信息
* 也一起丢了 —— 删行是"整行处决"，缺得多时要三思。

*=== 2.7 导出 CSV：export delimited ===*
* 把数据导出成 CSV 给别人（比如用 Excel/Python 的同学）：
* 先回到 tips 数据，再导出一份副本到当前目录。
use "session4_tips.dta", clear
export delimited "session4_tips_copy.csv", replace
* 解读：week2 文件夹里多了 session4_tips_copy.csv，
* 用记事本/Excel 打开就能看 —— CSV 是数据世界的普通话。

*------------------------------------------------------------------------------*
* Part 3 · 课堂练习 30 分钟 / In-class Practice (30 min)
*------------------------------------------------------------------------------*

*=== 练习 1 / Exercise 1 ===*
* 自己完整走一遍导入+体检：重新从 ../data/tips.csv 导入（不要用 dta），
* 然后回答：
*   (a) 一共多少行？(b) tip 的均值和最大值？
*   (c) day 的取值分布 —— 哪天的桌数最多？
* Re-import tips.csv and report rows, tip mean/max, day distribution.

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
import delimited "../data/tips.csv", clear
count
summarize tip
tabulate day
* (a) 244 行；(b) tip 均值 3.00 美元，最大 10 美元；
* (c) 周六最多，87 桌。

*=== 练习 2 / Exercise 2 ===*
* 筛出晚餐(Dinner)子集并导出：
*   (a) 只保留 time 为 "Dinner" 的观测（注意字符串要加双引号）；
*   (b) 数一数剩多少行；
*   (c) 导出为当前目录下的 session4_dinner.csv（记得 replace）。
* Keep Dinner rows only and export them to session4_dinner.csv.

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
keep if time == "Dinner"
count
export delimited "session4_dinner.csv", replace
* 解读：176 行晚餐数据导出成功。注意 keep if 已经改变了内存中的数据,
* 想再用全部 244 行，必须重新 import 或 use。

*=== 练习 3 / Exercise 3（弹性题，做不完可课后完成）===*
* 缺失值处理演练：载入 sysuse auto，
*   (a) 用 misstable summarize 确认哪个变量缺、缺几个；
*   (b) 用 count 记录删除前的行数；
*   (c) 删掉 rep78 缺失的行，再 count 验证；
*   (d) 用一句注释说明"删"策略在这里是否合理。
* Practice the drop-missing workflow on auto's rep78.

* --- 你的代码 / your code here ---



* 参考答案 / Answer:
sysuse auto, clear
misstable summarize
count
drop if missing(rep78)
count
* (d) 74 行只缺 5 行(6.8%)，缺失比例小，删掉对整体影响有限,
*     "删"在这里是可接受的；若像 lifeexp 的 safewater 缺 28/68,
*     一删就丢将近一半样本，那就要慎重了。

*==============================================================================*
* 本节小结 / Wrap-up
*   总体是真相，样本是管中窥豹 —— 每个统计量都带着抽样波动。
*   万能工作流：import → 体检四板斧 → 清洗(缺失/重复) → save .dta。
*   路径心法：先 cd 到 week2，数据在 ../data/，产出存当前目录。
*   下节课(S5)：给数据画像 —— 直方图、散点图登场,
*   我们今天存的 session4_tips.dta 只是演示，下周会重新 import 练手。
*   Next: graphs! Histograms and scatter plots.
*==============================================================================*
