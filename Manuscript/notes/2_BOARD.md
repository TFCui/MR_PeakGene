# 2_BOARD：论文修改看板

记录统一表达、全文地图、已定的写法和遗留问题。流程见 `1_WORKFLOW.md`，数字见 `3_LEDGER.md` 第 1 节，审稿意见见 `4_REVISION.md`。路径相对 `Manuscript/`。

- 每次会话读第 1、2 节，再读要改的部分（第 4 节）。第 1 节定下的不再讨论，有新决定就追加。
- 工作卡（1_WORKFLOW 第 3 节）只出现在正在做的部分下面，收卡后删掉。

## 1. 统一表达

### 1.1 术语与写法

| 项 | 写法 |
|---|---|
| 细胞类型 | 首次出现写 naive B cells (Bn cells)、naive CD4⁺ T cells (CD4 T cells)、naive CD8⁺ T cells (CD8 T cells)，之后写 Bn cells / CD4 T cells / CD8 T cells；作定语用单数（"CD4 T cell links"）。不单独写 "Bn"、"CD4"；CIMA 原始标签只在 Methods 的 Data sources 部分出现 |
| 方法名 | 正文：causal IVW、causal Egger（不写 causal MR-Egger）、causal SMR、causal joint、marginal multiomics、marginal pseudobulk。Methods 小节标题用一般名（C-8）。图表标签不改（Causal IVW … Marginal Pseudobulk） |
| 类别名 | "the causal methods"（四个 MR 检验）/ "the marginal methods"（两个相关方法），Methods Terminology 和 Results 开头各定义一次。不写 "our causal methods"（方法不是本文提出的）；贡献落在框架上（"an MR framework for peak-gene linking"），框架不起短名字 |
| 显著性 | $P_{\mathrm{adj}}$ = 每个 gene 内部、每个方法分别做 BH 后的 P 值，用宏 `\q`，全文写 `$\q<0.1$`；名义 P 写斜体 *P*。不写 p.adj、FDR、q；DAVID 的写 "DAVID FDR" |
| peak / enhancer | 生物学概念和小节标题写 "enhancer-gene"；被检验的单位写 "peak-gene pair"，显著的写 "link"；首次出现写 "chromatin accessibility peak" |
| pair / link | marginal 方法估计的量写 "peak-gene association"；eRegulon 沿用 "region-gene pair"。不写 linkage（易与 genetic linkage / LD 混淆）、edge、causal link |
| GWAS | 只报告 7 个疾病（AS、CD、IBD、RA、SLE、MS、T1D），统称 "immune-mediated diseases"；S-LDSC 实际跑了 9 个，asthma 和 PBC 不报告 |
| GO | 只写 DAVID 过表示分析 |
| 时态 | 默认一般现在时；我们做过的操作、得到的结果、前人研究用过去时 |
| 格式 | 基因符号斜体；科学计数写 `$6.1\times10^{-4}$`；美式拼写；图写 `Fig~\ref{fig:links}A`（无句点），表写 `Table~\ref{tab:motif}`，补充条目写 `\nameref{S1_Fig}` |
| 缩写 | 只用一次的不定义；每个缩写只在首次使用时定义一次。正文按 Intro → Results → Discussion → Methods 的顺序算，图注和 S 条目跟随正文；Abstract 和 supplementary.pdf 各自独立定义（C-9 / C-10）。检查：`python3 ../tmp/Manuscript_tables/abbrev_check.py` |
| 连字符 | 一律用单连字符 `-`（peak-gene、Benjamini-Hochberg、315-619、S1-S8），不写 `--` 和 en dash；句内分隔用 em dash（—）。代码参数和 TikZ 路径除外（C-6） |
| 参考文献 | PLOS 数字编号；正文不写作者名和年份，引用跟在论断 / 工具名 / 研究名后（`Signac \cite{…}`、`the TRIPOD study \cite{…}`）；只有 S4 Table 来源列写 "Author et al.~\cite{…}"；缺的地方写 `[CITE: 论断]` |

### 1.2 定义与阈值（主定义在 Methods M6 末尾的 Terminology；Results 开头用一两句再说一次）

| 名称 | 定义 | 用在 |
|---|---|---|
| MR-only link | causal IVW / Egger / SMR 中至少一个 $\q<0.1$，且两个 marginal 方法都 $\q\ge0.1$；causal joint 不参与 | GO、S-LDSC、Fig 3B、S5 Fig；3 个细胞类型合并 |
| MR-only peaks | MR-only link 的 peak，3 个细胞类型取并集（R3-P1 定义） | Fig 3B、S5 Fig、S-LDSC |
| MR-specific motif | 前景是每个方法各自 $\q<0.1$ 的 peak；motif 层面 $P_{\mathrm{adj}}<0.05$ 且 fold > 1；IVW / Egger / SMR 中至少一个富集，两个 marginal 方法都不富集 | Table 1 |
| GRN overlap | 每个方法各自的显著 pair，阈值 $\q<0.05$（比别处严格） | Fig 3C、S8 Fig |

### 1.3 说法边界

| 主题 | 可以写 | 不能写 |
|---|---|---|
| causal | "MR estimates causal effects under the instrumental-variable assumptions, whereas correlation-based methods estimate associations"；"MR-supported link"；"putative causal effect" | identify / confirm causal links；true causal effect；prove；marginal 方法“错了” |
| 多个方法一致 | "consistent evidence across methods with different assumptions" | independent evidence（工具变量和数据都相同） |
| 新颖性 | "Unlike existing peak-gene linking methods, which rely on correlations …, we estimate …" | "the first"；novel |
| 比较结果 | MR 的 OR / fold 更高；causal methods 找到的 link 更少 | MR 优于 marginal 方法；outperform；validate / confirm |
| 外部参考和 GRN | "overlap"、"were enriched for"；fold 是描述性的 | 金标准；验证了因果关系；fold 的差异显著（方法之间没做检验） |
| S-LDSC | 点估计更高；nominal / suggestive evidence（P < 0.1） | 显著富集；MR-only 比全部 peak “更富集”（两组之间没做检验） |
| GWAS 位点例子 | 提示候选靶基因和细胞类型 | 变异通过这个 peak 调控该基因；该基因是致病基因（没有做共定位） |
| motif | 只在 MR 方法中富集；如实写出 6 个都由 Egger 选出、其中 4 个只由 Egger 选出 | TF 结合这些 peak；marginal 方法“看不到”这些机制 |
| GO | 富集项（背景是全基因组，fold 小：正文的 term 为 1.26–1.69） | MR-only 基因有“MR 特有的功能” |
| Egger 截距、多效性 | — | "no pleiotropy"（结果表里没有 Egger 截距） |
| 样本重叠诊断 | 相关的数值很小 | 没有相关；证明了独立；证明了 MR 的校准 |

### 1.4 内容取舍（已定）

- 不放进论文：ROC-AUC、旧的 BP GSEA、旧的两张主文计数表。
- GRN 只报 OR（Fig 3C；Bn 和 CD8 T cells 在 S8 Fig）；全文只报告 7 个 GWAS。
- S2 Fig 中“flip 前后差别大”的例子选 SNP 数多的 pair（PIGX、PDE4DIP、KLRC3）。
- Table 1 放正文：每个细胞类型 2 个 motif，每个 motif 引一篇人类研究；注释不加 "exploratory" 这类限定语。S1 / S2 Table 的方法名与图一致。

## 2. 全文地图（架构由作者决定，Claude 记录和维护）

### 2.1 主线

作者的一句话论点：（待作者写）

### 2.2 各节一览

**Abstract**（198 词）：背景 → 现有方法靠相关 → MR 框架和四个检验 → CIMA 三个细胞类型、两种对照方法 → link 数量和方向 → eRegulon OR、6 个外部参考 → MR-only peak 与 HiChIP 3.28 倍、7 个疾病的遗传力点估计 → GWAS 位点例子（*ERAP1*、*ERBB3*、*THBS3*）→ 结论句。

**Introduction**（7 段）：P1 背景（调控元件、GWAS 非编码变异）→ P2 现有 peak-gene linking 方法（跨细胞 / metacell、跨个体的相关）→ P3 marginal association 的问题（Xie 2023 *Stim2*、TRIPOD、scMultiMap、GRaNIE；“correlation does not imply causation”）→ P4 MR、分子性状、CIMA → P5 三个难点（工具变量少且相关、多效性、单一方法的假设）→ P6 本文框架 → P7 应用与结果（定性，不放数字）。

**Author Summary**：空（150–200 词，非技术性，第一人称，最后写）。

**Results**（`sections/results.tex`）

| 小节 | 段 | 每段一句话 → 引用 |
|---|---|---|
| R1 A Mendelian randomization framework for causal enhancer-gene inference | P1 | marginal 关联的混杂、IV 理由、记号 → Fig 1 |
| | P2 | causal IVW / Egger（模型式、InSIDE、等位方向、GLS、φ、NOME 与强工具变量）→ S1 Fig |
| | P3 | causal SMR / joint |
| | P4 | 两种 marginal 方法的思路、CIMA 数据 → Fig 1 |
| R2 Concordance and discordance between causal effects and marginal associations | P1 | 候选 pair 数；CD4 各方法 link 数；multiomics 多（回扣 S1 Text Section 1）；MR-only 定义与 4,749；870 组合；S4 Fig 共享比例 → Fig 2A、S3 Fig、S4 Fig |
| | P2 | 1,259 个 link 的方向：MR 之间一致，不一致集中在 metacell 相关（25.7% vs 2.9%）→ Fig 2B、S3 Fig |
| | P3 | 全部 pair 上 IVW 与 pseudobulk r 0.24–0.30、与 multiomics 0.03–0.04 → S6 Fig |
| | P4 | *SIDT2* / *RPL11* / *ERAP2* / *ARPC1B* 四个例子（只描述）→ Fig 2C |
| | P5 | 全基因组结果（只描述）→ Fig 3A、S7 Fig |
| | P6 | 机制：跨细胞类型 / donor 的共同变异、混杂掩盖（*ARPC1B*）；MR 补充 marginal 漏掉的 link → Fig 2B、2C |
| | P7 | GO：转录调控、RNA 加工（*SRSF7* / *DDX5*）、泛素化（*UBE2N*）+ 全基因组背景的限定 → Fig 2D |
| R3 Orthogonal regulatory evidence for MR-inferred enhancer-gene links | P1 | 6 个外部参考：各方法都富集（S1 Table）、SMR fold 17/18 最大、multiomics 18/18 最小（S2 Table）；MR-only peaks 一句做法 + HiChIP 3.28 倍，其余参考相似 → Fig 3B、S5 Fig |
| | P2 | CIMA eRegulon OR（$\q<0.05$，Fisher）→ Fig 2A、Fig 3C、S3 Fig、S8 Fig |
| | P3 | 47 个 MR-specific motif，Table 1 全部由 Egger 选出；MNT、ATF3、FOSL2::JUND；R3 收尾句 → Table 1 |
| R4 Heritability enrichment and candidate target genes for immune-mediated diseases | P1 | S-LDSC：全部 peak 富集（AS 除外）；MR-only peaks 点估计更高，4 个 P < 0.1 → Fig 3D、S4 Table |
| | P2 | 选例一句 → Fig 3E；*ERAP1*（Bn）详写：位点 → 功能和文献 → EnhancerAtlas + HiChIP + RegulomeDB → MR β、$\q$、marginal 不显著 → 含义；*ERBB3*（CD4）、*THBS3*（CD8）各一句 |

**Discussion**（4 段）：D1 研究概述和核心发现 → D2 验证结果总结（含 GO、S-LDSC、三个位点例子）→ D3 局限（样本重叠与 NOME 等）→ D4 展望（导师 12-03 新增）。

**Methods**（`sections/methods.tex`，M6 在 `data_preprocessing.tex`）

| 小节（label） | 内容 |
|---|---|
| M1 MR with correlated instruments（`sec:gls-ivw`、`sec:gls-egger`） | LD → GLS；记号、Σ 只含 Γ̂ 的误差；截断；推断，φ̂ 只放大 SE；Egger：加截距、等位对齐、InSIDE、对测量误差更敏感 |
| M2 Summary-data-based MR（`sec:smr`） | 基本 SMR（比值、T_SMR，假设两样本独立，不能区分多效性）→ 本研究：lead SNP、由 P 反推 z、χ²₁ |
| M3 Combining the causal tests（`sec:cct`） | Cauchy 组合；相关 P 值下仍有效 |
| M4 Pseudobulk correlation across individuals（`sec:pseudobulk-correlations`） | 个体过滤 → ln(1 + CPM) → Spearman，无协变量 |
| M5 Metacell correlation from single-cell multiomics（`sec:wnn-correlations`） | 外部 10x PBMC（TRIPOD 版本，80 个 WNN metacell）→ 重新计数 → Spearman |
| M6 Data sources and pre-processing（`sec:data-sources` 等 4 个 label） | CIMA 数据 → 候选 pair 与工具变量 → 等位、去重、LD → marginal 方法的数据 → 过滤与 BH → Terminology（`sec:terminology`） |
| M7 Enrichment for external regulatory references（`sec:hyper`） | 6 个参考 + 阈值一句；计数、pooled 超几何（phyper）、按 K/N 分 8 组 + bootstrap CI |
| M8 GO enrichment analysis（`sec:go`） | DAVID 输入、类别、作图规则 |
| M9 Overlap with CIMA eRegulons（`sec:grn`） | 两套 eRegulon；2×2 Fisher 检验 |
| M10 Heritability enrichment analysis（`sec:sldsc`） | 注释构造、参数；7 个 GWAS 的来源 |
| M11 Motif enrichment analysis（`sec:motif`） | 前景、背景、motif 集、检验和阈值 |

**S1 Text**（`sections/s1_text.tex`，"Statistical framework of the MR analysis"，正文引用手写 "(S1 Text, Section k)"）：1 Marginal association and causal effect（Fig A）→ 2 MR model（IV 假设、Fig B）→ 3 Assumptions: NOME and InSIDE → 4 Sample overlap（含 Empirical estimate 段，C-14）→ 5 Inverse-variance weighted method → 6 MR-Egger regression（含 Allele orientation 段，C-13）→ 7 Correlated variants → 8 Multiplicative random effects → 9 Stabilizing GLS estimation via eigenvalue truncation。

### 2.3 信息在哪里

**定义和关键数字**（首次给出的位置 → 其他出现的位置）：

- 类别名、$\q$、MR-only：M6 Terminology → R2-P1（MR-only 短版定义和 4,749）。MR-only peaks：R3-P1 → R4-P1、M10。MR-specific motif：M11 → R3-P3。GRN 阈值 0.05：M9 → R3-P2、Fig 3C 图注。
- 候选 pair 数 40,087 / 85,527 / 50,931：R2-P1、S3 Table。pseudobulk 335 / 372 / 346 人：M4、S3 Table。80 个 metacell：R1-P4、M5。
- caQTL $P<10^{-8}$、clumping 参数：M6；$P<10^{-8}$ 也在 R1、S1 Text Section 4、Discussion。$\hat\phi\le10$：M1、M6、S1 Text Section 8。
- sample overlap：不写人数（R1、S1 Text Section 4、Discussion、S3 Table 脚注）；全局 ρ̂ 0.0035 / 0.0060 / 0.0053 只在 S1 Fig 图注。

**图表引用**（`\TODO` 里的提及不算）

| 条目 | 被引用的位置 |
|---|---|
| Fig 1 | R1-P1、R1-P4 |
| Fig 2A / 2B / 2C / 2D | R2-P1、R3-P2 / R2-P2、R2-P6 / R2-P4、R2-P6 / R2-P7、M8 |
| Fig 3A / 3B / 3C / 3D / 3E | R2-P5 / R3-P1、M7 / R3-P2、M9 / R4-P1 / R4-P2 |
| Table 1 | R3-P3、M11 |
| S1 Fig | R1-P2、Discussion 局限段、S1 Text Section 4 |
| S2 Fig | M1（Egger 段）、S1 Text Section 6 |
| S3 Fig | R2-P1、R2-P2、R3-P2；Fig 2 图注（对应 A 和 B） |
| S4 Fig | R2-P1 |
| S5 Fig | R3-P1、M7、Fig 3B 图注 |
| S6 Fig | R2-P3 |
| S7 Fig | R2-P5、Fig 3A 图注 |
| S8 Fig | R3-P2、M9、Fig 3C 图注 |
| S1 / S2 Table | R3-P1 |
| S3 Table | R2-P1、S1 Text Section 2 |
| S4 Table | R4-P1、M10 |
| S1 Text | Introduction、R1（多处）、R2-P1、R2-P6、M1–M5、Discussion 局限段 |

### 2.4 每一部分该写什么、不该写什么

- **Abstract**：只概括 Results 和 Discussion 中已定的内容；不引文献；< 300 词；说法强度不超过 Results。
- **Introduction**：背景 → 现有方法（相关，估计的是 association）→ MR 能补充什么 → 本文做了什么。不写结果细节。
- **Results**：每段一个发现：先说做了什么（一句话，"see Methods"），再写发现和数字，然后引图；定义只引用不重写（R1 短版除外）；解释和意义留给 Discussion，参数和软件留在 Methods。
- **Discussion**：主要发现 → 与已有工作的关系 → 局限 → 今后工作；不重复 Results 的数字。
- **Methods**：目的 → 输入 → 步骤 → 理由 → 参数；推导放 S1 Text；阈值和定义与 1.2 一致。
- **S1 Text**：放 Methods 没写的推导和假设说明；不写 Results。

## 3. 全文层面的问题（作者以后统一处理）

- **标题**：导师 12-03 的新标题含 "Linkage"，正文已不用 linkage；由作者和导师定。`\ShortTitle` 还没用上。
- **参考文献**：部分 bib 条目以 "others" 结尾，投稿前按 PLOS（前 6 位作者 + et al.）补全。
- **软件版本**（3_LEDGER 1.8）：放进 S1 Text 的软件表，还是写在正文各处。M5 重新计数用的 Signac 版本没写；M8 的 DAVID 知识库版本待确认。
- **S3 Table 表注**：CIMA 全队列数字（428 人、73 个 L4 类型、±1 Mb、5,051,397 个变异）待作者核对。
- **Introduction P4**："few studies have applied MR to transcriptional regulation …" 没有引文，强度由作者定。
- **投稿相关**：选哪个 section（Integrative Omics / Gene Expression and Regulation / Methods，选 Methods 需要模拟）；STROBE-MR 核对表；AI 使用披露；Table 1 的 motif logo（PLOS 不允许表格放图）；代码存档 DOI；投稿系统字段（3_LEDGER 第 3 节）。
- **稿件以外**：`Scripts/Pipeline.md:82` “pseudobulk 未按个体细胞数过滤” 易误读，要改写；从原始 h5ad 重新验证 pseudobulk（不影响正文）。

## 4. 已定的写法和遗留问题

### Abstract / Introduction

- 已定：
  - Abstract 不写 identify causal / pleiotropic、differ substantially、validate、significant heritability enrichment，不写 428 individuals；细胞类型写全称，方法写通用名（inverse-variance weighted、MR-Egger、summary-data-based MR、joint test）。数字只留 3.28、six references、seven diseases，Results 改动时同步。
  - Introduction 主旨是 correlation does not imply causation；不与 scMultiMap / TRIPOD / FusioMR 的 Introduction 雷同（改动时保持）；最后一段只写定性结论。

### Results

- 已定：
  - R1：公式只留 IVW / Egger 模型式和 SMR 比值；R1、Methods、S1 Text 之间可以重复，但要换说法；sample overlap 不写人数。
  - R2：S4 Fig 中 multiomics 的 91% 只报数字不解释；MR 方法之间一致写 "consistent across different MR methods"，不写 "differ substantially"；Fig 2C 不解释 *RPL11* 的表达范围和 *ERAP2* 的双峰，pseudobulk 不显著只回扣 S1 Text Section 1；Fig 3A 只描述；GO 段末保留全基因组背景的限定。
  - R3：S1 Table 的 P 值不说 MR 更显著（multiomics link 最多，P 最小），只说 S2 Table 的 fold 更大；Fig 3C 用 "generally"（Egger 在 S8 Fig 的 Bn HQ、CD8 HQ 有例外，不单独点出）；Table 1 如实写 6 个都由 Egger 选出、4 个只由 Egger 选出。
  - R4：例子只详写 *ERAP1*（C-19：MR-only 最干净、MR 信号最强、有 EnhancerAtlas 和 HiChIP 两种支持）；β 来自结果表（3_LEDGER 1.5）。
- 遗留：
  - *ERAP1* 的 peak 同时连 *ERAP2*（β +2.28，更强且方向相反），5q15 的 CD 信号文献中常归到 *ERAP2*（Open Targets coloc：ERAP2 0.96，ERAP1 0.65）；*ERBB3* 的 peak 同时连 *RPS26*（β −1.23）和 *SUOX*。审稿人可能质疑 LD / 多效性；作者 11-22 决定暂不处理，写局限时再定。
  - ⏳ M14：Methods 已没有 GWAS 例子的筛选小节（11-18 删去，作者 12-04 决定暂不恢复）。原筛选：causal 任一 $\q<0.001$、两个 marginal $\q\ge0.05$、peak 内有 GWAS $P<5\times10^{-8}$ 的 SNP，共 24 个 link（3_LEDGER 1.5）；Fig 3E 红线阈值 $\q<0.05$。其中 5 个的 marginal $\q$ 在 0.05–0.1 之间，包括 Fig 3E 的 *THBS3*（multiomics 0.067），按 Terminology 的 MR-only 定义不算 MR-only；R4-P2 已不写它的 $\q$，但 Fig 3E 上可见。可选：写明 0.05 阈值、改称呼、或按 0.1 重选（要重跑 Valid6_GWAS / Plot10）。

### Discussion

- 写或改局限段时可选的话题（作者暂未采用）：反向因果（没做 Steiger）；SMR 没做 HEIDI；工具变量数和 EAS LD 参考；相邻 peak 共享 caQTL 变异；WNN 是外部、跨细胞类型的数据；pseudobulk 无协变量；S-LDSC 证据弱且祖先不匹配；GWAS 例子没有共定位；只做了 3 个细胞类型和 cis；BH 只在 gene 内做。

### Methods

- 已定：表示估计值的粗体向量带 hat，数学下标用 IVW / Egger；M2 按 Zhu 2016 Online Methods 写，不写 Var、P 值下限和 "does not rely on NOME"；阈值统一为 $\q<0.1$（与代码一致），BH 只写一遍；不写 CIMA QTL 的协变量（PEER / PC），作者核对后再定。
- 遗留：gene 内做 BH 的理由由作者给；$\hat\phi\le10$ 的理由按作者原意写（约为 10 时 GLS 拟合失败，多因离群的工具变量或 LD 矩阵接近奇异）。

### S1 Text

- 已定：理论按同一样本 N 推导，开头说明实际样本因 QC 略有不同、同一样本是 overlap 偏倚最大的情况；overlap 只通过违反 NOME 产生偏倚，定性解释，定量结论引 Burgess 2016；第 2、5、6 节开头说明 standard IVW / MR-Egger 与 causal 版（Section 7 的 GLS 推广）的关系；符号：工具变量 G、Fig A 结构误差 ξ、估计值带 hat、权重 v_j；S1 内部用 `\label{s1sec:*}`。
- 遗留：Section 7 中 causal IVW 的极限式（β + γᵀΨα / γᵀΨγ）是 Claude 推导的（Burgess & Thompson 2017 附录 A.4 只给了 Egger 的），请作者核对。
