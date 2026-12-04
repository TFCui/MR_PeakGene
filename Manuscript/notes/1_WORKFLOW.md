# 1_WORKFLOW：论文怎么改、怎么润色

路径相对 `Manuscript/`。规则入口和红线见 `AGENTS.md`；统一表达和全文地图见 `2_BOARD.md`；数字、图表、投稿、同步见 `3_LEDGER.md`；审稿意见见 `4_REVISION.md`。不新建其他笔记。

## 1. 分工

- **作者**：决定架构、段落顺序、解释和结论；看过改动，合格就留下。
- **Claude Code**：润色英文（流畅、地道、准确、学术），并联系全文提醒每段该写 / 不该写什么；按作者定的架构实施，再更新 2_BOARD 第 2 节。
- **CodeX**：投稿前做一次独立审阅（第 5 节）。
- 科学事实以 `../Scripts/Pipeline.md` 和代码为准，数字以 `../Results/` 和 3_LEDGER 第 1 节为准。

## 2. 每轮的固定步骤

1. 在项目根目录跑 `bash tmp/overleaf_sync.sh status`；Overleaf 有新提交先告诉作者，`pull` 后再改。改动期间作者不要在 Overleaf 上改同一文件（同步是整文件覆盖）。
2. 把要改的文件按原路径复制到 `../tmp/ms_rounds/<日期>_<内容>/`（如 `sections/results.tex`、`notes/2_BOARD.md`）。
3. 改完检查：
   - `python3 tools/ms_check.py invariants --snapshot <快照目录>`：数字、cite、label 只能有计划内的差异；`placeholders`。
   - 改了缩写时：`python3 ../tmp/Manuscript_tables/abbrev_check.py`。
   - `bash -l ../tmp/build_ms.sh`：9 步全 0（main、supplementary、revision），main.log 和 supplementary.log 无 undefined。
4. 汇报：改动清单、检查结果、diff 命令（`git diff --no-index ../tmp/ms_rounds/<…>/sections sections`）。不 commit、不 push。
5. 记录：
   - **审稿意见轮**：`4_REVISION.md` 记 C-n（位置 / Comment / 修改一两句 / 状态），`revision.tex` 加对应的英文条目（不写状态）；`2_BOARD` 2.2、2.3 同步段号；`3_LEDGER` 第 5 节只记一行短句（C 编号 + 一句话 + 检查是否通过）。
   - **润色轮**：见第 3 节。
   - commit 和 Overleaf push 由作者提出后再做，也在 3_LEDGER 第 5 节记一行。

## 3. 润色轮（W1 → W2 → W3，一个小节一轮）

- **W1 审读**（不改 .tex）：在 2_BOARD 第 4 节对应部分下写工作卡：
  - A 变动提示（Overleaf 改动、新图、新数字）；
  - B 段落地图（段 / 现在说什么 / 保留·合并·移动的建议）；
  - C 逐段的全文联系提醒（依据 2_BOARD 1.3、2.3、2.4）；
  - D scMultiMap 对应的写法（4.3，附页码）；
  - E 问题，每个写 `建议：` 和 `作者：` 两行；
  - F 语言上最主要的 2–4 个问题；卡末留 `补充：`。
- **作者回答**：在 `作者：` 后写一句，结构上的想法写在 `补充：`。
- **W2 润色**：快照 → 实施作者的决定 → 按第 4 节逐句润色 → 检查 → 汇报时另给 3–5 处“原句 → 新句 → 为什么”和 4.4 自检结果；新问题追加为 Q(n+1)【新】。同一小节最多两轮，第二轮只改指出的问题。
- **W3 收卡**：删工作卡，“已定”只留以后仍约束写作的决定；更新 2_BOARD 2.2、2.3；3_LEDGER 记一行。

## 4. 润色规范

### 4.1 原则

读者是 PLOS Genetics 的读者：懂遗传学，不一定懂 MR 或单细胞 multiome。意思不变，作者的限定语保留，清楚的句子不动；作者自己重写过的句子只查拼写和语法。

### 4.2 句子、段落、时态

- 一句一个主要意思，超过约 35 词就拆；已知信息在前、新信息在后；主语和谓语靠近；少用名词化。
- 同一概念全文只用一个词（2_BOARD 1.1），不为避免重复换同义词。
- 先说发现再给数字；限定语与证据强度对应；没有检验支撑不写 significantly / robust / novel；不把 suggest 改成 demonstrate。
- 必改：冠词和单复数、错误搭配、口语化评论（surprisingly、which is reasonable）、指代不清、没有依据的 Therefore / This demonstrates。
- 少用：Notably / Interestingly / Moreover / Furthermore 每节一两次；破折号和嵌套括号能拆就拆；delve / leverage / underscore / pivotal 能换平实的词就换。
- 段落：首句给论点 → 证据 → 作者的解释或过渡；段与段之间有承接；解释和结论句只来自作者。
- 时态：用 we、主动语态；Results 中做了什么用过去时，图在说明什么和一般事实用现在时；Methods 中操作用过去时、数学用现在时。

### 4.3 参照 scMultiMap（Su et al. 2025, Nat Commun）

`../paper_reference/Su et al. - 2025 - scMultiMap ….pdf`（只读），用 `/sw/eb/sw/poppler/24.04.0-GCC-13.2.0/bin/pdftotext <pdf> -` 读到 stdout。只学写法（句子、段落的展开顺序、什么位置写什么），不学架构、观点和结论强度（措辞按 2_BOARD 1.3，不写 outperform / most consistent）。

| 本文位置 | scMultiMap 页码 | 可借鉴的写法 |
|---|---|---|
| R1 框架概述 | Overview（p2–3） | 输入 → 模型 → 每个设计选择的理由 → "More details … in the Methods" |
| R2 发现数、方向 | benchmark、reproducibility（p3–5） | "To evaluate X, we …" → 为什么能检验 X → "Fig. 1a shows that …" → "In comparison, …" |
| R2 例子、R4 位点例子 | PICALM（p7） | 已知位点 → 变异和数字 → 方法补充了什么 → "This implies that … may …"（我们没有做共定位） |
| R2 GO、R3 外部参考和 GRN | GO（p4–6）、一致性和 SCENIC+（p4） | 先说用了哪些外部数据再写结果；显著性放括号；只写 fold / OR，不排名 |
| R4 S-LDSC | p5 | 预期 → 适用范围 → 结果（我们只有 nominal 证据） |
| Methods 对照方法、外部参考、预处理 | p9–10 | 输入、版本、参数；每个数据集一句（用哪部分、阈值及出处）；工具带版本号 |

通用写法：分析开头写目的和做法并跟 "(see Methods)"；正文只留关键的效应量和 P 值；衔接用 First / We then / We next / Finally；Methods 按 目的 → 输入 → 步骤 → 理由 → 参数 的顺序写，推导放 S1 Text，软件写成 "R package X (v1.14.0)"。

### 4.4 自检清单（W2 结束前在聊天里报告）

- [ ] 每段首句给论点，段与段之间有承接
- [ ] 术语、定义与 2_BOARD 1.1、1.2 一致；数字与 3_LEDGER 第 1 节一致
- [ ] 说法不超过 2_BOARD 1.3；没有新增作者没给过的解释或结论
- [ ] invariants 无计划外差异；编译通过，无 undefined
- [ ] 拼写、美式拼写、基因符号斜体、图表引用格式正确

## 5. 补充规则和固定 prompt

- AGENTS.md 红线之外：不凭记忆添加参考文献，新文献的 PMID / DOI 用 PubMed 或 Crossref 核对。

**局部检查**

```
Check only spelling and grammar in lines <a>-<b> of sections/<file>.tex. Do not change wording,
word order, terms, numbers or citations.
```

**P-CodeX（投稿前一次）**

```
(CodeX) You get only: git diff <base> -- Manuscript/sections. List every change that alters meaning:
numbers, citations, claim strength, terminology, "causal" wording, added or removed qualifiers,
negations, method details. Problems only, with file:line and before/after.
```
