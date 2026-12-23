# Stata 数据分析课程（零基础）/ Stata for Data Analysis — A Course from Zero

[![Release](https://img.shields.io/github/v/release/pengrubin/stata-course?include_prereleases&label=release&color=orange)](https://github.com/pengrubin/stata-course/releases) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) ![Stata](https://img.shields.io/badge/Stata-17%2B-1a5276.svg) ![Language](https://img.shields.io/badge/language-bilingual%20%E4%B8%AD%E8%8B%B1-brightgreen.svg)

> 面向 **编程零基础 + 统计学零基础** 初学者的 5 周 Stata 课程，终点是 **能独立做数据管理 + 理解并跑 OLS 回归 + 完成一份真实数据可复现分析报告**。
> A 5-week Stata course for beginners with **zero coding and zero statistics background**, ending at **data management + OLS regressions + a reproducible real-world report**.
>
> **作者 / Author:** PENG
>
> **当前版本 / Version:** [`v0.9` 预发布草稿 / pre-release draft](https://github.com/pengrubin/stata-course/releases/tag/v0.9)（待课堂验证与 debug）— 全部版本见 [Releases](https://github.com/pengrubin/stata-course/releases)

---

## 课程概览 / Overview

- **对象 / Audience:** 编程与统计学双零基础的初学者 / beginners with no coding and no statistics
- **时长 / Duration:** 5 周 · 10 节 · 每节 90 分钟（每周 2 节）/ 5 weeks, 10 sessions, 90 min each (2 per week)
- **每节结构 / Per session:** 30 分钟理论（含"统计小课堂"从零讲原理）+ 30 分钟演示 + 30 分钟课堂练习
- **课后 / After class:** 每节一份约 45 分钟作业，附答案 / one ~45-min homework per session, with answers
- **语言 / Language:** 中英双语对照（中文为主）/ bilingual, Chinese-first
- **环境 / Environment:** Stata 17+（Do-file 编辑器），见 `SETUP_GUIDE.md`

**本课程的特别之处：** 面向没有统计学基础的读者，所以每个统计工具（均值方差、p 值、OLS……）在代码出现之前，都先在 `*── 统计小课堂 / STATS CORNER ──*` 板块里用生活化例子把原理从零讲清楚。学的是"这行命令在算什么"，不是"这行命令怎么打"。

---

## 进度表 / Schedule

| 周 Week | 节 Session | 主题 / Topic | Do 文件 |
|:--:|:--:|---|---|
| 1 | 1 | 认识 Stata：界面、语法与第一份数据 / First commands & first dataset | [week1/session1_lecture.do](week1/session1_lecture.do) |
| 1 | 2 | 数据管理核心：造变量、筛观测、贴标签 / Core data management | [week1/session2_lecture.do](week1/session2_lecture.do) |
| 2 | 3 | 描述统计：方差、分位数与分布 / Descriptive statistics | [week2/session3_lecture.do](week2/session3_lecture.do) |
| 2 | 4 | 导入真实数据与清洗 / Importing & cleaning real data | [week2/session4_lecture.do](week2/session4_lecture.do) |
| 3 | 5 | 用图说话：Stata 绘图 / Graphs | [week3/session5_lecture.do](week3/session5_lecture.do) |
| 3 | 6 | 相关与假设检验：p 值从零讲起 / Correlation & hypothesis testing | [week3/session6_lecture.do](week3/session6_lecture.do) |
| 4 | 7 | 一元 OLS：给关系装上斜率 / Simple OLS | [week4/session7_lecture.do](week4/session7_lecture.do) · [互动演示 / demo](https://ols.pengrubin.com) |
| 4 | 8 | 多元 OLS 与虚拟变量 / Multiple OLS & dummies | [week4/session8_lecture.do](week4/session8_lecture.do) |
| 5 | 9 | 项目启动与探索性分析 / Project kickoff & EDA | [week5/session9_lecture.do](week5/session9_lecture.do) |
| 5 | 10 | 建模、可复现报告与结课 / Modeling, report & wrap-up | [week5/session10_lecture.do](week5/session10_lecture.do) |

> 第 5 周是 **真实数据实战周**：用 gapminder（全球各国 1952–2007 预期寿命/人口/人均 GDP）完成完整的可复现分析项目。
> 详细逐节计划（含每节的统计小课堂主题与命令解锁表）见 [SYLLABUS.md](SYLLABUS.md)。

---

## 互动演示 / Interactive demo

第 7 节讲 OLS 原理时配套一个网页演示：**<https://ols.pengrubin.com>**（无需安装，浏览器直接打开）。学生亲手拖动一条直线，看残差平方和 Σe² 怎么变；按「Fit OLS」看直线滑到最优位置——这就是"最小二乘"。网页上「OLS best」一栏的数字与 `regress tip total_bill` 的输出一致。
/ Session 7 comes with an interactive page, **<https://ols.pengrubin.com>**: drag a line, watch Σe² change, press "Fit OLS" and see the line slide to the optimum. Its "OLS best" column matches `regress tip total_bill`.

## 目录结构 / Project Structure

```
stata-course/
├── README.md            # 本文件 / this file
├── SYLLABUS.md          # 详细课程大纲（逐节计划）/ detailed syllabus
├── SETUP_GUIDE.md       # Stata 安装与使用指南 / setup & usage guide
├── data/                # 课程数据集 / datasets (tips.csv, macrodata.csv, gapminder.csv, ex1/ex2, ex1.xlsx)
├── week1/ … week5/      # 每节 3 个 do 文件 / 3 do-files per session
│   ├── sessionN_lecture.do    # 理论(统计小课堂) + 演示 + 课堂练习（练习答案附文件末尾）
│   ├── sessionN_homework.do   # 课后作业题面（题目为注释，留空待填）
│   └── sessionN_answers.do    # 课后作业答案（完整可运行，含解读）
```

每个 `lecture` do 文件内部分四段：**Part 0 开场 → Part 1 理论/统计小课堂 → Part 2 演示 → Part 3 课堂练习（含参考答案）**。

---

## 使用建议 / How to Use

1. **先装环境**：照着 [SETUP_GUIDE.md](SETUP_GUIDE.md) 安装 Stata，认识四个窗口和 Do-file 编辑器。
2. **课前**：用 Do-file 编辑器打开当节的 `sessionN_lecture.do`，**先 `cd` 到该文件所在的 weekN 目录**（文件开头有提示），跟着老师一段一段选中运行（Mac: Cmd+Shift+D / Win: Ctrl+D）。
3. **课堂练习**：Part 3 自己动手写，卡住了再看紧跟其后的参考答案。
4. **课后**：独立完成 `sessionN_homework.do`（约 45 分钟），**先自己做**，再对照 `sessionN_answers.do` 检查。
5. **第 4 周**：第 8 节作业是综合小项目，独立走完"导入→清洗→画图→回归→解读"。
6. **第 5 周**：用真实的 gapminder 数据做完整 **可复现项目**，结课作业是独立产出 do + log + 图 + 双语结论；讲义最后指明了后续可学方向（面板数据、因果推断、Python 等）。

> 运行方式：打开 Stata → File > Open 选中 do 文件 → 在 Do-file 编辑器里选中若干行 → 点"Execute (do)"。
> Do 文件用相对路径 `../data/...` 读数据，所以请务必先 `cd` 到对应的 weekN 目录。

---

## 结课目标 / Learning Outcome

完成后，你应能独立：导入/清洗/管理数据，做描述统计并画图，跑一元与多元 OLS（含虚拟变量），并 **用自己的话** 正确解释均值/标准差、p 值、系数、置信区间、R² 的含义——这也是大学计量经济学课程的最好起跑线。
By the end, you can independently manage data, produce descriptive statistics and graphs, run simple & multiple OLS (with dummies) in Stata, and explain — in your own words — what SDs, p-values, coefficients, CIs, and R² mean.

---

## 许可证 / License

本项目采用 **MIT License** 授权，版权所有 © 2026 PENG。你可以自由使用、修改、分发本课程材料（包括用于教学），只需保留原始版权声明。完整条款见 [LICENSE](LICENSE)。

Licensed under the **MIT License**, Copyright © 2026 PENG. You are free to use, modify, and distribute these course materials (including for teaching) provided the original copyright notice is retained. See [LICENSE](LICENSE) for the full text.
