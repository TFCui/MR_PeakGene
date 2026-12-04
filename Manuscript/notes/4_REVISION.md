# 4_REVISION — 审阅意见与修改记录

记录导师 / 合作者审阅后的每一轮修改。一轮一个 `##` 小节，按日期倒序排列；小节内按文件分 `###`。
- 审阅人在 Overleaf 上直接改的 suggestion 默认接受，不逐条记录。
- 每条 comment 记为 `C-n`（一轮内编号唯一），下面写四项：**位置**（审阅人给了具体位置就照记，如文件 + 小节 + 被高亮的原句；没给就只写文件）、**Comment**（原文照录）、**修改**（只写最重要的改法，一两句话；改动文字时写原句 → 新句）、**状态**（⏳ 待讨论 / ✅ 已改 / ➖ 不改，并写明理由）。
- 改完正文后，在 `3_LEDGER.md` 第 5 节记一行，详细内容留在这里。
- 每条 comment 同时在 `../revision.tex`（给导师的英文版，编译为 revision.pdf，随 Overleaf 同步）写英文条目：每轮一个 `\section{YYYYMMDD}`（如 20261203），每条写位置 / Comment / Change，不写状态；只对导师有用的状态信息（如不采纳、待导师修改）写进 Change。

---

## 2026-12-03 导师审阅（Yuchao Jiang，Overleaf c13e230）

导师的 suggestion 已默认接受，并已 pull 到 `Manuscript/`。

### main.tex

**C-1**
- **位置**：main.tex
- **Comment**：For each section and subsection, the second paragraph and on need to be indented. See existing PLOS Genetics papers; this is also the formatting style for most of the other journals and scientific writing in general.
- **修改**：去掉 parskip 和段首 `\noindent`，正文和补充材料都改为第 2 段起缩进。
- **状态**：✅

**C-2**
- **位置**：main.tex
- **Comment**：Also need a section on "Author Contributions." Come up with a version yourself and I will edit it.
- **修改**：在 Acknowledgments 后新增 Author contributions 一段（`sections/author_contributions.tex`）：
  > Tengfei Cui collected and preprocessed the data, developed the MR framework and its software implementation, performed all analyses and validation, prepared the figures, and wrote the original draft of the manuscript. Yang Ni and Yuchao Jiang conceived the study, guided the theoretical development of the framework, reviewed all analyses, supervised the project, and reviewed and edited the manuscript. Yuchao Jiang acquired the funding. All authors read and approved the final manuscript.
- **状态**：✅ 草稿，待导师修改

**C-3**
- **位置**：main.tex，`\input{sections/supporting_info}`
- **Comment**：Include the full captions here including the sub panels.
- **修改**：Supporting information 中每个 S Fig / S Table 条目写入完整 caption（含各 panel 说明和表注），与补充材料一致。
- **状态**：✅

**C-4**
- **位置**：main.tex，`\end{document}`
- **Comment**：Put the Figures and Tables in the very end of the document. Figures first and Tables last. Also captions for Figure 3 are currently split into two pages and there is a table in between. Reduce the size of Figure 3 if needed.
- **修改**：Fig 1–4 移到文末（Supporting information 之后，一图一页），Table 1 放最后；Fig 3 缩小，caption 合并到同一页；文末图的 caption 改单倍行距。
- **状态**：✅

### sections/title_page.tex

### sections/abstract.tex

**C-5**
- **位置**：sections/abstract.tex
- **Comment**：Only use abbreviations if they are going to be reused in the Abstract. I've removed unnecessary ones.
- **修改**：导师已直接删去不复用的缩写；现存的 MR、QTLs 在摘要内均有复用，无需再改。
- **状态**：✅ 导师已改

**C-6**
- **位置**：sections/abstract.tex，“pinpointed peak--gene”（要求适用于正文和补充材料全文）
- **Comment**：Change all double hyphens to single hyphen throughout the main and supplements. Currently, they are both used. Double hyphens are generally used as a separator within a sentence (e.g., I did not go to school today -- the weather is terrible).
- **修改**：正文和补充材料中的 `--` 和 Unicode en dash 全部改为 `-`，共 173 处（包括复合词如 peak-gene、人名并列如 Benjamini-Hochberg、数字 / 坐标 / panel 范围）；PLINK/LDSC 参数和 TikZ 路径保留。
- **状态**：✅

### sections/introduction.tex

### sections/results.tex

**C-15**
- **位置**：results.tex，`\section{Results}`
- **Comment**：As I was reading the draft, I feel we should reorganize the figures a bit without changing the specifics. Figure1 will just be the current 1A. You do not need the "A." Figure 2 will be: current Figure 1B, Figure 1C, Figure2 (just combine A,B,C,D as one panel), and Figure 3B. Figure 3 will be the current Figure 3A, Figure 3C+D, and Figure 4A+B. Table 1 will be kept as is.
- **修改**：主图由 Fig 1–4 重组为 Fig 1 框架图、Fig 2（A UpSet、B 环形图、C 4 个例子合为一个 panel、D GO）、Fig 3（A Manhattan、B HiChIP、C GRN、D S-LDSC、E GWAS 例子），图的内容不变，新图在 `Results/Figures/Figures_20261203/`。caption 随 panel 搬动，label 改为 `fig:framework` / `fig:links` / `fig:validation`，正文、Methods 和补充材料里的图号同步改；例子段原来逐行引用的 A–D 删去，改在 caption 中写明行顺序。12-04 复查：Fig 3A 图注改为只指 CD4 T cells 的三个例子，Fig 2 图注的 S3 Fig 改为对应 A 和 B。
- **状态**：✅（Fig 2 约 10.8 in 高，超过 PLOS 的 8.75 in；作者选择保留 2C 的行高，投稿时整图缩放）

**C-16**
- **位置**：results.tex，R1 “(Fig.~1A)”
- **Comment**：You used both "Fig." and "Fig" -- make them consistent.
- **修改**：C-15 重组时已全部改为 `Fig~\ref{}`，正文、caption 和补充材料编译后都写 “Fig 2A”（无句点），本条无需再改；“S1 Fig.” 只用在 PLOS 规定的条目标题中，保留。
- **状态**：✅

**C-17**
- **位置**：results.tex，“Pooling MR-only links across Bn cells, CD4 T cells, and CD8 T cells”（整段）
- **Comment**：Move this paragraph to the end of the concordance and discordance section.
- **修改**：GO 段原文移到 Concordance and discordance 小节末尾（“Together, these examples …” 之后）。
- **状态**：✅

**C-18**
- **位置**：results.tex，“We next evaluated whether significant links were enriched for” 和 “We then examined whether MR-only links were enriched in these” 两段
- **Comment**：Combine these two paragraphs and reduce the length.
- **修改**：两段合为一段（约 260 → 180 词）：“pooled hypergeometric test” 改为 “In a hypergeometric test” 后直接写结果，MR-only 部分只留一句做法，两处用 “see Methods” 指向细节（作者意见）。
- **状态**：✅

**C-19**
- **位置**：results.tex，`\subsection{Heritability enrichment and candidate target genes for immune-mediated diseases}`
- **Comment**：This section is way too long. Reduce it down to one paragraph or two max. Also incorporate this with the previous section, which is on external validation.
- **修改**：5 段压成 2 段（约 870 → 450 词）。S-LDSC 段删去 annotation 大小的解释和收尾句；选例只留一句；例子只详写 *ERAP1*，*ERBB3* 和 *THBS3* 各一句（作者意见）。
- **状态**：✅ 压缩；➖ 不并入上一节（作者决定保留小节标题）。FAVOR 和 zhang2025thbs3 两条参考文献随之删去，TSS 的定义移到 Data sources and pre-processing

### sections/discussion.tex

### sections/methods.tex

**C-7**
- **位置**：methods.tex，`\subsection{Data sources}`
- **Comment**：Introduce the methods first. Put the subsections "Data sources" and "Analysis settings" later. You do not want these technical details to steal the thunder. Also combine these two sections into one named "Data sources and pre-processing". The current presentation is intertwined (you talk about caQTLs, eQTLs, jump to marginal based data, and then move back to caQTL and eQTL processing).
- **修改**：两节合并为 “Data sources and pre-processing”（`data_preprocessing.tex`，4 个 label 保留），移到 Marginal multiomics 之后、下游分析之前；段落顺序改为 QTL 数据 → 候选 pair 与工具变量 → 等位 / LD → marginal 方法的数据 → 过滤与 BH → 术语。PBMC 改在 Marginal multiomics 中定义。
- **状态**：✅（待作者确认：Marginal pseudobulk 的 “quality control described in Data sources and pre-processing” 在该小节里没有对应的个体 QC 描述）

**C-8**
- **位置**：methods.tex，`\subsection{Causal IVW}`
- **Comment**：Combine "Causal IVW" and "Causal Egger" into one subsection. Also the (sub)section names can general...（原文截断）
- **修改**：两节合并为 “MR with correlated instruments”（`sec:gls-ivw`、`sec:gls-egger` 都保留）；方法小节都改用一般名：Summary-data-based MR、Combining the causal tests、Pseudobulk correlation across individuals、Metacell correlation from single-cell multiomics。正文的方法名不变。
- **状态**：✅

**C-9**
- **位置**：methods.tex，“The Cauchy combination test (CCT)”
- **Comment**：All abbreviations need to be consolidated throughput the manuscript. If an abbreviation is only used only (e.g., CCT in this case), you do not need to introduce it. Also do not introduce abbreviations twice (e.g., MR is introduced multiple times, as well as caQTL and eQTL etc.). An abbreviation should also be introduced only the first time it is used.
- **修改**：正文（Intro → Methods，图注随正文）每个缩写只在首次使用时定义：删去 MR、SNP、LD、CIMA、eQTL/caQTL、eRegulon、NOME、InSIDE、WNN、GLS、CPM、7 个疾病、S-LDSC 的重复定义；只用一次的 BMI、LIML、CCT、TF-IDF、ALT 不再定义；BH、TSS、SLE 的定义挪到首次使用处，补定义 MAF、FDR。补充材料作为独立文件，在首次使用处定义一次（MR、IVW、SMR、LD、GLS、TF、caQTL/eQTL、CIMA、BH、GWAS、S-LDSC、eRegulon），只用一次的 PCHi-C、PBMC、WNN 写全称。Abstract 不动；检查脚本 `tmp/Manuscript_tables/abbrev_check.py`。
- **状态**：✅（QTL 未单独定义，沿用 eQTL / caQTL 的定义；S4 Table 各行的疾病缩写保留）

**C-10**
- **位置**：methods.tex，“The Cauchy combination test (CCT)”（与 C-9 同一处）
- **Comment**：Abbreviations need to be consolidated throughout the manuscript. 1. If an abbreviation is only used once, such as CCT in this case, it does not need to be introduced. 2. Abbreviations should be introduced once. MR is introduced multiple times throughput the manuscript, as well as caQTL, eQTL, etc. 3. Abbreviations should also be introduced only the first time they are used.
- **修改**：同 C-9。
- **状态**：✅

**C-11**
- **位置**：methods.tex，Marginal pseudobulk correlations 和 Marginal multiomics 的公式
- **Comment**：You do not need this equation or the notation of A1 and E1. You do not need this equation or the notation of A2 and E2.
- **修改**：删去两个 Spearman 公式和 A1/E1、A2/E2 的说明句，各改为一句文字说明（“we calculated Spearman's rank correlation between … across individuals / across all 80 metacells”）。
- **状态**：✅

**C-12**
- **位置**：methods.tex，`\subsection{Enrichment for external regulatory references}`
- **Comment**：This section needs to be significantly reduced to one or two paragraphs max. It's only for validation.
- **修改**：3 段压成 2 段（约 560 → 300 词）：6 个参考数据集只列名字和引用，处理阈值（HiChIP $Q<0.1$、PCHi-C CHiCAGO $\geq5$、GTEx $P<0.05$、liftOver）压成一句；检验段保留全部公式和 `phyper` 代码，只合并句子。
- **状态**：✅

**C-13**
- **位置**：methods.tex，`\subsection{Allele orientation}`
- **Comment**：Put this section in the supplementary text.
- **修改**：整节并入 S1 Text Section 6（MR-Egger）原有的取向段，作为 “Allele orientation” 段，补上 $\boldsymbol R$ 行列翻转和 176,545 pairs / S2 Fig；正文 3 处 `\nameref{sec:orientation}` 改为 (S1 Text, Section 6)，Methods Egger 段同时引 S2 Fig。
- **状态**：✅（`sec:orientation` label 随节删除）

**C-14**
- **位置**：methods.tex，`\subsection{Error correlation due to sample overlap}`
- **Comment**：Put this section in the supplementary text.
- **修改**：第 1 段（动机、1/F̄、χ² > 32.8）与 S1 Text Section 4 已有内容重复，删去；第 2–3 段（null SNP 的 LD pruning、两种估计）并入 S1 Text Section 4，作为 “Empirical estimate” 段；正文 2 处 `\nameref{sec:overlap}` 改为 (S1 Text, Section 4)，S1 Fig 图注删去 “as described in the Methods”。
- **状态**：✅（`sec:overlap` label 随节删除；S1 Text 节号不变）

### sections/data_preprocessing.tex

### sections/s1_text.tex

### supplementary.tex / tables / figures
