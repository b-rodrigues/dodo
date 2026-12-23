# Stata 安装与使用指南 / Stata Setup & Usage Guide

> 第一节课之前照着本文完成安装并跑通"验证环境"一节。装不上没关系，第 1 节课预留了排障时间，但请至少完成下载。

---

## 1. 安装 Stata / Installing Stata

本课程按 **Stata 17 及以上** 编写（在 StataNow/MP 19.5 下逐文件验证通过；Stata 14–16 也能运行绝大多数内容）。

1. **获取安装包与许可证**：Stata 是商业软件，请通过学校提供的正版渠道或官网 <https://www.stata.com> 购买的许可证安装（老师会协助）。版本档次 BE/SE/MP 任意一档都够用——本课程数据最大只有 1704 行。
2. **macOS**：下载 `.dmg` → 拖入 Applications → 首次打开输入序列号/激活信息。
3. **Windows**：运行安装程序 → 按提示激活。
4. 打开后看到四个窗口即安装成功。

> 没有许可证怎么办？可以先用官方 30 天试用（StataNow evaluation），5 周课程期间请尽早解决正式授权。

---

## 2. 认识界面：四个窗口 + Do-file 编辑器 / The Interface

| 窗口 | 作用 |
|---|---|
| **Command**（下方输入框） | 敲一条命令回车立即执行——适合临时试验 |
| **Results**（中间大窗口） | 显示所有命令和输出结果（报错也在这里，红字） |
| **Variables**（右上） | 当前数据里有哪些变量 |
| **Properties**（右下） | 选中变量的详细属性（类型、标签） |

**Do-file 编辑器**（菜单 Window > Do-file Editor，或工具栏铅笔图标）是本课程的主战场：
- do 文件 = 一个存着一串 Stata 命令的文本文件（后缀 `.do`）。
- **为什么用它而不是 Command 窗口？** 命令窗口敲完就没了；do 文件是你的 **实验记录本**——半年后重新打开，一键重跑，结果分毫不差。这叫"可复现"，是本课程从第 1 节贯彻到第 10 节的核心习惯。

**运行 do 文件里的代码：**
- 选中若干行 → 点工具栏 **Execute (do)** 按钮，或快捷键 **Mac: Cmd+Shift+D / Windows: Ctrl+D**。
- 不选中直接按 = 运行整个文件。

---

## 3. 工作目录与课程文件 / Working Directory & Course Files

课程文件夹长这样：

```
stata-course/
├── data/        # 所有数据文件（CSV/Excel）
├── week1/       # 第 1 周的 do 文件
├── ...
└── week5/
```

Do 文件里用 **相对路径** `../data/tips.csv` 读数据——意思是"从当前目录往上一层，再进 data 文件夹"。所以运行前必须先把 Stata 的"当前目录"切到 do 文件所在的 weekN 文件夹：

```stata
* 查看当前目录 / show current directory
pwd

* 切换目录（把路径换成你电脑上的实际位置）/ change directory
* macOS 示例:
cd "/Users/你的用户名/Desktop/stata-course/week1"
* Windows 示例:
cd "C:\Users\你的用户名\Desktop\stata-course\week1"
```

> 偷懒技巧：每个 lecture do 文件开头都有一行注释提醒你 cd；macOS 上也可以直接把文件夹从访达拖进 Command 窗口，路径会自动补全。

---

## 4. 验证环境 / Verify Your Setup

在 Command 窗口依次输入以下三行（每行回车）：

```stata
sysuse auto
describe
summarize
```

- 第一行加载 Stata 自带的 1978 年汽车数据（不需要任何文件）。
- 如果 `describe` 显示 74 obs / 12 vars，`summarize` 显示一张统计表 → **环境 OK，可以上课了。**

再验证课程数据（先 cd 到 week1 目录）：

```stata
import delimited "../data/tips.csv", clear
describe
```

看到 244 obs / 6 vars 即数据就位。

---

## 5. 常见问题排障 / Troubleshooting

| 症状 | 原因与解法 |
|---|---|
| `file ../data/tips.csv not found` | 当前目录不对。`pwd` 查看，`cd` 到 weekN 目录再试 |
| 红字 `command xxx is unrecognized  r(199)` | 命令拼错了（如 `summarise`）。Stata 命令是美式拼写、全小写 |
| 红字 `no; dataset in memory has changed since last saved  r(4)` | 内存里的数据改过还没存，Stata 拒绝覆盖。确认不需要就在命令后加 `, clear`（如 `sysuse auto, clear`） |
| 红字 `variable xxx not found  r(111)` | 变量名打错，或数据没加载。看右上 Variables 窗口核对 |
| 中文注释显示乱码 | 老版本 Stata（<14）不支持 UTF-8；本课程要求 Stata 17+，正常不会遇到 |
| do 文件双击打开的是别的软件 | 右键 → 打开方式 → 选择 Stata 的 Do-file Editor |
| 图形窗口没弹出来 | 图形在单独的 Graph 窗口，可能被主窗口挡住；菜单 Window > Graph 找回 |

---

## 6. 三个从第一天就要养成的习惯 / Three Habits from Day One

1. **一切写进 do 文件**：Command 窗口只用来临时试验；试对了的命令马上粘回 do 文件。
2. **文件开头三板斧**：`clear all`（清空内存）+ `capture log close`（关掉可能忘关的日志）+ `cd` 到工作目录——课程所有 do 文件都是这个开头。
3. **不懂就 `help`**：`help summarize` 弹出官方文档，拉到最底下的 Examples 直接抄——这是 Stata 用户的第一自学技能。
