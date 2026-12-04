# 3_LEDGER：台账（数字、图表、投稿、同步、更新记录）

润色时需要数字就查第 1 节，其余需要时再读。路径相对项目根 `Claude_project/`。正文数字以本节和 `Results/` 为准；发现不一致只报告，不改。

## 1. 已核对的数字

阈值都指 $P_{\mathrm{adj}}$（每个 gene 内部、每个方法分别做 BH）。数字已对照结果表或代码核对（2026-11-01 起，之后随新图补充）。

### 1.1 数据与候选 pair

| 项 | Bn | CD4 | CD8 | 来源 |
|---|---|---|---|---|
| 候选 pair（最终分析集） | 40,087 | 85,527 | 50,931 | `Results/MR/<CT>_AllPairs_results.tsv.gz` |
| 任一方法 $P_{\mathrm{adj}}<0.1$ | 22,766 | 50,704 | 31,480 | 同上 |
| pseudobulk 个体数（两个模态都通过 QC） | 335 | 372 | 346 | `Data/.../QC_pseudobulk/` |
| 工具变量数 J ≤ 5 的 pair | 11.0% | 10.2% | 12.7% | `ivw_n_snp` |
| J ≤ 10 的 pair（全部 / MR 任一显著的 link） | 26.5% / 15.0% | 25.9% / 14.2% | 28.7% / 16.3% | 同上 |

- J 的中位数 22（IQR 约 10–40）。3 个细胞类型都检验过的 pair：14,890（S4 Fig）。
- CIMA：428 名健康中国成年人；RNA 6,484,974 个细胞 × 36,326 个基因，ATAC 3,762,242 个细胞 × 338,036 个 peak；pseudobulk 个体过滤：细胞数 ≥ 100 且 ≤ median + 3·MAD。
- 工具变量：caQTL 名义 $P<10^{-8}$；逐 pair clumping，$r^2$ 0.99，窗口 20,000 kb；至少 3 个共享变异。
- LD 参考：1000 Genomes GRCh38 的 EAS 子集，n = 585；PLINK v1.90b7.2。GLS 截断：保留 99.9% 方差、至少 5 个方向、相对特征值阈值 $10^{-10}$；只保留 $\hat\phi_{\mathrm{IVW}}\le10$ 的 pair。
- marginal multiomics：外部 PBMC multiome 的 80 个 WNN metacell（`wsnn_res.15`），在 338,036 个 CIMA peak 上重新计数；3 个细胞类型共用一个矩阵。

### 1.2 link 数、重叠和方向（Fig 2A–B、S3 Fig、S4 Fig、S6 Fig、Fig 3A）

| $P_{\mathrm{adj}}<0.1$ | IVW | Egger | SMR | joint | multiomics | pseudobulk |
|---|---|---|---|---|---|---|
| Bn | 3,977 | 3,361 | 3,534 | 4,406 | 18,179 | 4,924 |
| CD4 | 9,569 | 7,265 | 8,627 | 10,597 | 37,181 | 17,181 |
| CD8 | 5,722 | 4,538 | 5,220 | 6,451 | 24,114 | 9,618 |

- 六个方法都显著：469 / 1,259 / 759；三个 MR 方法同号：469/469、1,258/1,259、758/759。
- 方向（按 IVW 符号，2026-11-22 重算）：与 multiomics / pseudobulk 不一致 Bn 24.1% / 1.1%（113、5 / 469），CD4 25.7% / 2.9%（324、37 / 1,259），CD8 24.8% / 2.1%（188、16 / 759）。CD4 环形图扇区：都一致 918 / 只与 multiomics 不一致 304 / 只与 pseudobulk 不一致 17 / 都不一致 20。
- MR-only link：Bn 2,262 / CD4 4,749 / CD8 2,886。CD4 UpSet 中只含 causal 方法的最大组合 870 = SMR + IVW + joint。
- S4 Fig（`Figure_S4_counts.tsv`，14,890 个共有 pair，三个细胞类型都显著 / 并集）：SMR 22.1%、IVW 14.9%、Egger 8.8%、joint 16.4%、multiomics 91.5%、pseudobulk 12.5%。
- S6 Fig（`Figure_S6_cor.tsv`，effect 的 Spearman r，Bn / CD4 / CD8）：IVW–pseudobulk 0.30 / 0.24 / 0.27；IVW–multiomics 0.034 / 0.042 / 0.041；multiomics–pseudobulk 0.038 / 0.065 / 0.048；IVW–SMR 0.86 / 0.87 / 0.87；IVW–Egger 0.56 / 0.56 / 0.55。
- Fig 3A（CD4）：causal joint 最小 P 8.2e-190；multiomics 最小 P 8.4e-32。

### 1.3 Fig 2C 四个例子（`Scripts/Visualization/Example_pairs.tsv`）

| 例子 | peak | IVW β（$P_{\mathrm{adj}}$） | Egger / SMR β | multiomics ρ（$P_{\mathrm{adj}}$） | pseudobulk ρ（$P_{\mathrm{adj}}$） |
|---|---|---|---|---|---|
| *SIDT2*（Bn） | chr11:117185715-117186216 | 1.024（1.6e-171），194 个 SNP | 1.026 / 1.013 | 0.586 | 0.792（2.0e-72） |
| *RPL11*（CD4） | chr1:23691494-23691995 | 1.127（6.0e-11） | — | 0.400（3.9e-4） | 0.010（0.92） |
| *ERAP2*（CD4） | chr5:96885894-96886395 | −1.525（4.2e-133） | −1.510 / −1.470 | +0.375（1.5e-3） | −0.641（9.9e-44） |
| *ARPC1B*（CD4） | chr7:99376204-99376705 | 0.740（1.8e-47） | 0.719 / 0.784 | −0.149（0.37） | 0.016（0.79） |

结果表里没有 Egger 截距。

### 1.4 GO、外部参考、GRN（Fig 2D、Fig 3B–C、S1 / S2 Table、S5 Fig、S8 Fig）

- **GO（DAVID，2026-10-19）**：MR-only 基因 4,509 个（3 个细胞类型合并，`Results/Validation/Valid7_GO/DAVID_input/MROnly_genes_all.txt`），背景是 DAVID 默认全基因组。正文的 P 值是 Benjamini 列（BH）：DNA-templated transcription 689 个基因、fold 1.36、5.20e-18。*SRSF7*、*DDX5* 在 RNA splicing / RNA binding / mRNA binding 中，*UBE2N* 在 protein ubiquitination 和 ubiquitin-protein transferase activity 中。
- **超几何（S1 / S2 Table）**：所有方法 × 参考 × 细胞类型都富集，P ≤ 3.6e-17，fold 1.68–6.18。causal SMR 在 17 / 18 个组合中 fold 最大（例外：CD4 PCHi-C，IVW 2.61 vs SMR 2.55）；marginal multiomics 在 18 个组合中都最小。
- **MR-only 与参考（S5 Fig、Fig 3B）**：pooled fold GTEx 2.17、EnhancerAtlas 2.35、FANTOM5 2.84、4DGenome 2.87、HiChIP 3.28、PCHi-C 1.89；HiChIP 8 组 k/n 全部高于 K/N（第 1 组 0.087 vs 0.014，第 8 组 0.584 vs 0.264）；约 55% 的 gene 只有 1 个 MR-only peak；95% CI 为按 gene 的 bootstrap（B = 2,000）。数值见 FIG `Figure_S5_summary.tsv`、`Figure_S5_bins.tsv`。
- **GRN（Fig 3C、S8 Fig）**：CIMA SCENIC+ 1.0.1，237 个 high-quality eRegulon；被检验的 pair：cell-type eRegulon 864 / 2,520 / 1,364，high-quality 817 / 458 / 382。阈值 $P_{\mathrm{adj}}<0.05$，Fisher 检验，所有 P < 1e-30。OR：

| | SMR | IVW | joint | Egger | pseudobulk | multiomics |
|---|---|---|---|---|---|---|
| Bn cell-type | 9.60 | 7.33 | 7.27 | 5.11 | 5.09 | 2.30 |
| CD4 cell-type | 7.21 | 5.83 | 6.13 | 4.86 | 3.15 | 2.77 |
| CD8 cell-type | 7.48 | 5.61 | 6.01 | 4.23 | 3.35 | 3.57 |
| Bn HQ | 9.52 | 7.18 | 7.13 | 5.04 | 5.12 | 2.30 |
| CD4 HQ | 10.75 | 8.28 | 9.19 | 6.70 | 4.79 | 5.24 |
| CD8 HQ | 11.60 | 7.83 | 8.74 | 5.46 | 4.74 | 6.51 |

### 1.5 S-LDSC 与 GWAS 位点例子（Fig 3D–E）

- **S-LDSC**：MR-only peak 3,777 个（hg19）；对照为全部候选 peak 并集（hg19 316,798 个）；覆盖 SNP 比例 MR-only 0.25%、全部 peak 15.1%；baselineLD v2.2（97 个注释），EUR LD 参考。enrichment（MR-only vs 全部 peak）：AS 17.7 vs 3.05，CD 20.0 vs 6.36，IBD 18.0 vs 5.12，RA 10.1 vs 5.73，SLE 14.0 vs 6.49，MS 50.8 vs 26.0，T1D 19.7 vs 4.64。MR-only 的 P：CD 0.084，IBD 0.050，MS 0.069，T1D 0.060（AS 0.30，RA 0.25，SLE 0.25）；全部 peak 的 P 除 AS（0.20）外都 < 1e-7。
- **GWAS 候选**：strong MR-only link（causal 任一 $P_{\mathrm{adj}}<0.001$、两个 marginal ≥ 0.05）且 peak 内有 GWAS P < 5e-8 的 SNP：24 个 link（Bn 7 / CD4 7 / CD8 10；18 个基因、12 个 peak；CD / IBD / RA / T1D），来源 `tmp/Valid6_GWAS/annot/GWAS_example_candidates.tsv`（`in_old_strict`）。选例清单：`Results/Validation/Valid6_GWAS/GWAS_Fig4B_examples.tsv`。
- **Fig 3E 三个例子**（β 和 $P_{\mathrm{adj}}$ 来自 `Results/MR/*_AllPairs_results.tsv.gz`）：

| | *ERAP1*（Bn） | *ERBB3*（CD4） | *THBS3*（CD8） |
|---|---|---|---|
| peak（hg38） | chr5:96896259-96896760 | chr12:56041553-56042054 | chr1:155227359-155227860 |
| lead 变异，GWAS P | rs2549785，CD 4.8e-11 | rs705704，T1D 1.5e-62 | rs2990245，IBD 7.2e-9 |
| β：IVW（Egger / SMR） | −0.359（−0.327 / −0.434） | +0.242（0.203 / 0.255） | −0.303（−0.225 / −0.506） |
| $P_{\mathrm{adj}}$：SMR / IVW / Egger | 2.6e-5 / 8.0e-6 / 4.8e-4 | IVW 1.4e-4 | 1.3e-4 / 2.8e-4 / 0.023 |
| $P_{\mathrm{adj}}$：multiomics / pseudobulk | 0.19 / 0.96 | 0.44 / 0.12 | 0.067 / 0.45 |
| 外部证据 | EnhancerAtlas 预测靶基因；naive B HiChIP raw 44、Q 8.4e-3（hg19 bin chr5:96230000-96235000）；RegulomeDB 1f | — | GTEx whole blood P 5.2e-33（`gtex.rda` 的 `meta.pval`）；naive CD8 HiChIP raw 1,300、Q 1.9e-48（hg19 bin chr1:155195000-155200000） |
| 同一 peak 的其他基因 | *ERAP2* β +2.28（1.6e-38） | *RPS26* β −1.23（9.6e-46）、*SUOX* +0.39（2.3e-9） | — |

HiChIP 读自 Chandra 2021 Supp Table 3（hg19 5 kb bin，liftOver 后含 peak）。

### 1.6 motif（Table 1）

- JASPAR2020 CORE vertebrates 非冗余集，746 个 motif；背景是 50,000 个按 GC 和可及性匹配的 peak。
- MR-specific motif 47 个（Bn 23、CD4 14、CD8 10）。Table 1 的 6 个都在 Egger 中富集，FOSL2::JUND、MNT、POU3F1、TEF 只由 Egger 选出。
- Egger $P_{\mathrm{adj}}$ 和 fold：MNT（CD4）2.9e-3、1.34（5.07% vs 3.79%）；FOSL2::JUND（Bn）1.1e-3、1.57；ATF3（Bn）1.5e-4、1.75（multiomics 0.072、pseudobulk 0.056）；CENPB（CD4）3.6e-3、1.55；POU3F1（CD8）6.3e-3、1.38；TEF（CD8）0.010、1.74。

### 1.7 QC（S1 Fig、S2 Fig）

- **样本重叠诊断（S1 Fig，`Results/QC/1_OneSampleMR/`）**：null SNP 为两侧 P > 0.05 的变异；全局 ρ：Bn 0.0035、CD4 0.0060、CD8 0.0053（P 2.3e-48、1.8e-262、5.6e-134）；观测数 17,074,938 / 33,263,695 / 21,537,822（观测不独立）；pair 数 547,452 / 1,051,953 / 686,829。
- **等位方向扫描（S2 Fig，`Results/QC/2_FlipPoints/`）**：176,545 个 pair；不 flip 时 $P_{\mathrm{adj}}<0.05$、flip 后 ≥ 0.1 的 700 / 1,763 / 1,056 个（SNP ≥ 50 的 187 / 507 / 305 个）；例 *PIGX*（Bn，136 个 SNP，P 1.3e-11 → 0.175）。

### 1.8 软件版本（2026-11-01 读自服务器当前安装，不一定是运行时版本）

R 4.4.2；PLINK v1.90b7.2；Signac 1.14.0；JASPAR2020 0.99.10；TFBSTools 1.44.0；motifmatchr 1.28.0；BSgenome.Hsapiens.UCSC.hg38 1.4.5；rtracklayer 1.66.0；LDSC v1.0.1；Seurat 5.1.0；data.table 1.16.2；GenomicRanges 1.58.0；EnsDb.Hsapiens.v86 2.99.0；ieugwasr 1.1.0；TwoSampleMR 0.7.1；scanpy 1.10.4（pseudobulk 聚合）；SCENIC+ 1.0.1（CIMA）。

## 2. 图表台账

**FIG** = `Results/Figures/Figures_20261203/`（C-15 主图重组后的版本）。hash 为 SHA-256 前 12 位（`sha256sum Manuscript/figures/*.pdf`）。Fig 1–3 与 FIG 同名文件逐字节一致；S3 / S7 / S8 在 FIG 中是重跑版本，渲染相同，论文沿用旧文件。图只出 PDF；图中细胞类型标签用 `Scripts/Visualization/00_common.R` 的 `CELL_LAB`。

| 条目 | 论文内文件 / label | 来源与脚本 | hash | 备注 |
|---|---|---|---|---|
| Fig 1 | `figures/Figure_1.pdf` / `fig:framework` | `Figures_20261102/Fig0_Schematics.pdf` 原样复制（作者手绘框架图） | `0a14b65d63f0` | 不写 panel 字母 |
| Fig 2 | `figures/Figure_2.pdf` / `fig:links` | `Plot16_MainFigures.sh` + `.tex` 拼图：A–B `Plot1_MRresults.R`；C `Plot2_examples_v2.R`（`Example_pairs.tsv`）；D `Plot9_GO_GRN.R` | `fd6fee01e5c6` | 约 10.85 in 高，超过 PLOS 8.75 in；作者选择保留 C 的行高，投稿时整图缩放 |
| Fig 3 | `figures/Figure_3.pdf` / `fig:validation` | 同上拼图：A Plot15 → Plot9；B Plot13 → Plot9；C Plot9（`Valid5_GRN/`）；D、E `Plot10_Combined.R`（`Valid2_SLDSC/SLDSC_all.tsv`、`tmp/Valid6_GWAS/annot/GWAS_example_candidates_snps.tsv`） | `b2398f8e1b0f` | D 中 `*` = P < 0.1；E 红线阈值 0.05 |
| Table 1 | `tables/motif.tex` + `figures/motif_logos/*.png` / `tab:motif` | `Valid3_Motif/Motif_MR_specific.tsv` + `Motif_table_main.tsv` → `tmp/Manuscript_tables/make_motif_table.py`（4 行解释由 `BRIEF_OVERRIDE` 覆盖为人类研究）；xlsx 在 FIG `Table_1.xlsx` | — | PLOS 不允许表格放图，投稿前处理 logo |
| Fig A / Fig B in S1 Text | TikZ，写在 `sections/s1_text.tex` 内（不占 S 图编号） | Fig A 依据作者推导图 `paper_reference/image.png` 重画 | — | |
| S1 Fig | `Figure_S1.pdf` / `S1_Fig`、`fig:supp-qc` | `Plot11_OneSampleMR.R`（上游 `Scripts/QC/QC1_*`） | `c0aa5df5b020` | |
| S2 Fig | `Figure_S2.pdf` / `S2_Fig`、`fig:supp-flip` | `Scripts/QC/QC2_2_FlipPoints_plot.R` | `21cbfe159813` | |
| S3 Fig | `Figure_S3.pdf` / `S3_Fig`、`fig:supp-bn-cd8` | `Plot1_MRresults.R` | `c8ba628007de` | |
| S4 Fig | `Figure_S4.pdf` / `S4_Fig`、`fig:supp-venn` | `Plot12_Venn.R` | `52cae9934182` | |
| S5 Fig | `Figure_S5.pdf` / `S5_Fig`、`fig:supp-mronly-ref` | `Valid1_Hyper_MROnly.R` → `Plot13_MROnly_ObsExp.R` | `a3de0f3043c4` | caption 写死了 “Fig 3B”；caption 引用表格用 `\ref{tab:supp-hyper-*}` |
| S6 Fig | `Figure_S6.pdf`（3 页 = A / B / C）/ `S6_Fig`、`fig:supp-method-cor` | `Plot14_MethodCorr.R` | `48801737085b` | 共用 legend 页 + 第 2–3 页 `\ContinuedFloat` 续页 caption |
| S7 Fig | `Figure_S7.pdf`（3 页 = A / B / C）/ `S7_Fig`、`fig:supp-manhattan` | `Plot15_Manhattan.R` | `72f0ca82a903` | 同 S6 的版式；caption 写死了 “Fig 2C” |
| S8 Fig | `Figure_S8.pdf` / `S8_Fig`、`fig:supp-grn` | `Plot9_GO_GRN.R` | `8541635dc9d0` | caption 写死了 “Fig 3C” |
| S1 / S2 Table | `tables/supplementary_hyper_{p,fold}.tex` / `S1_Table`、`S2_Table` | `Valid1_Hyper.R` → `Plot3_Hyper.R` → FIG `Table_S1_S2.xlsx`，逐格转写 | — | |
| S3 Table | `tables/supplementary_data_overview.tex` / `S3_Table` | `Table4_DataOverview.R` → `tmp/Manuscript_tables/make_data_table.py` | — | 表注中的 CIMA 全队列数字待作者核对 |
| S4 Table | `tables/supplementary_gwas.tex` / `S4_Table` | `Table5_GWASTraits.R` → `tmp/Manuscript_tables/make_gwas_table.py` | — | caption 和表注写死了 “Fig 3D / 3E” |

- 补充条目在 `supplementary.tex`；正文用 `\nameref{S1_Fig}`，这类 label 定义在 `sections/supporting_info.tex`（写完整 caption，C-3）；补充 PDF 另用 `fig:supp-*` label。新增、重排或改补充 caption 时，这几处一起改；补充材料里写死的主图图号也要一起改。
- `figures/Figure_1A.pdf`、`Figure_1B_C.pdf`、`Figure_4.pdf` 已于 2026-12-03 删除（C-15）：下次 Overleaf push 要带 `DELETE=1`。
- 画图脚本编号（`Scripts/Visualization.md` 的 PlotN）≠ 论文图号，以上表“来源”一列为准。

## 3. 投稿（PLOS Genetics，Research Article）

- **模板**：`Manuscript/template_reference/` 里的 PLOS LaTeX v3.8；`plos2025.bst` 不改。双倍行距，连续行号，最多三级标题，不用脚注。
- **长度**：全标题 ≤ 200 字符，短标题 ≤ 70 字符；Abstract < 300 词，不含引用；Author Summary 150–200 词，非技术性，第一人称。
- **章节顺序**：Abstract → Author Summary → Introduction → Results → Discussion → Methods → Acknowledgments → References → Supporting Information。
- **投稿版改造**（草稿期不做）：合成单个 `.tex`，内联各 section 和参考文献；去掉 TODO 和占位；补充条目只留 caption；Fig 1–3 现在放在文末（导师审阅用），投稿时图不嵌入，caption 移回正文首次引用处，Table 1 放回正文；出版用图另备 TIFF / EPS；表格不能有 `\multirow` 和图片。
- **必须提交**：STROBE-MR 核对表（还没有）；Methods 里的 AI 使用披露（工具、用法、怎么评估输出、影响了哪些内容；素材见第 5 节）；Data Availability Statement。
- **投稿系统字段**（都还是 TODO，不能推断或编造）：Data Availability；CRediT 作者贡献（照 `sections/author_contributions.tex`，待导师修改）；Funding；Competing Interests；作者信息和 ORCID；至少 4 位建议审稿人；投稿 section。
- **参考文献**：Vancouver 编号；前 6 位作者后加 et al.；软件、资源和 GWAS 都要引用。
- 官方指南：https://journals.plos.org/plosgenetics/s/submission-guidelines 、https://journals.plos.org/plosgenetics/s/latex

## 4. Overleaf 同步

`push` 会改动用户的 Overleaf 项目，**只在用户明确要求时执行**。

- 项目 https://www.overleaf.com/project/6ae4b2115cc5cee7da165450；git 地址 https://git.overleaf.com/6ae4b2115cc5cee7da165450（用户名 git，密码 = token）。克隆在 `tmp/overleaf_draft/my_paper/`（不要在克隆里直接改文件）；rsync 只同步白名单：main.tex supplementary.tex references.bib plos2025.bst sections/ figures/ tables/。
- **命令**（在项目根目录）：`bash tmp/overleaf_sync.sh status`（dry-run）/ `pull` / `push`（先自动 pull）。按内容比较（rsync `-c`）；默认不同步删除，要删时先 `DELETE=1 … status` 预览，再 `DELETE=1 … push`。
- **token** 在 `tmp/.overleaf_token`（权限 600），由 `tmp/overleaf_askpass.sh` 通过 `GIT_ASKPASS` 提供。**不要读出、打印或提交 token。** 更换：Overleaf → Account Settings → Git Integration 重新生成，`printf '%s' '新token' > tmp/.overleaf_token; chmod 600 tmp/.overleaf_token`。
- **pull 之前**先 `git status --short Manuscript`；服务器上有没 commit 的改动时先和用户商量。pull 之后用 `git diff` 汇报改动，再编译。
- **冲突**：不 force。fast-forward 失败或 push 被拒时，把克隆的 `git log --oneline --all` 和 `git status` 报给用户，一起决定以哪边为准；两边改了同一文件时，先把 `Manuscript/` 里的文件备份到 `tmp/`，pull，再手工合并。
- Overleaf 一次只编译一个根文档；看补充材料要在 Menu → Main document 切换到 `supplementary.tex`。
- **从零重建**（`tmp/` 不进 git，所以脚本全文存在这里，脚本改了要同步）：(1) `umask 077; printf '%s' '<token>' > tmp/.overleaf_token`；(2) 新建 `tmp/overleaf_askpass.sh`（`chmod 700`）；(3) `GIT_ASKPASS=$PWD/tmp/overleaf_askpass.sh GIT_TERMINAL_PROMPT=0 git clone https://git.overleaf.com/6ae4b2115cc5cee7da165450 tmp/overleaf_draft/my_paper`，在克隆里设 `git config user.name "Tengfei Cui"`、`git config user.email "tfcui2025@tamu.edu"`；(4) 把下面的脚本存为 `tmp/overleaf_sync.sh`（`chmod +x`），先 `status` 再 `pull`。

`tmp/overleaf_askpass.sh`：

```bash
#!/bin/bash
# GIT_ASKPASS helper for Overleaf: username "git", password = token file
case "$1" in
  Username*) echo git ;;
  Password*) cat "$(dirname "$(readlink -f "$0")")/.overleaf_token" ;;
esac
```

`tmp/overleaf_sync.sh`：

```bash
#!/bin/bash
# Overleaf <-> Manuscript/ 同步
#   bash tmp/overleaf_sync.sh status   # 对比两边（dry-run，不改任何东西）
#   bash tmp/overleaf_sync.sh pull     # Overleaf -> Manuscript/
#   bash tmp/overleaf_sync.sh push     # Manuscript/ -> Overleaf（先自动 pull 检查）
# 加 DELETE=1 才会同步删除（先用 status 看 dry-run）。
set -euo pipefail

PROJ=/scratch/user/tfcui2025/CIMA/Claude_project
MS=$PROJ/Manuscript
CLONE=$PROJ/tmp/overleaf_draft/my_paper
ITEMS=(main.tex supplementary.tex revision.tex revision.pdf references.bib plos2025.bst sections figures tables)

export GIT_ASKPASS=$PROJ/tmp/overleaf_askpass.sh
export GIT_TERMINAL_PROMPT=0

RSYNC_OPTS=(-rcv --exclude='*.before' --exclude='.DS_Store')
[ "${DELETE:-0}" = 1 ] && RSYNC_OPTS+=(--delete)

# rsync 白名单：每一项 src -> dst
sync_items() {  # $1=src root  $2=dst root  $3...=额外 rsync 参数
  local src=$1 dst=$2; shift 2
  for it in "${ITEMS[@]}"; do
    [ -e "$src/$it" ] || continue   # 源端没有的项跳过
    if [ -d "$src/$it" ]; then
      rsync "${RSYNC_OPTS[@]}" "$@" "$src/$it/" "$dst/$it/"
    else
      rsync "${RSYNC_OPTS[@]}" "$@" "$src/$it" "$dst/$it"
    fi
  done
}

git_pull_clone() {
  git -C "$CLONE" diff --quiet && git -C "$CLONE" diff --cached --quiet \
    || { echo "克隆目录有未提交改动，请先处理：$CLONE"; exit 1; }
  git -C "$CLONE" pull --ff-only
}

case "${1:-}" in
  status)
    git -C "$CLONE" fetch origin
    echo "== Overleaf 上有、本地克隆没有的提交："; git -C "$CLONE" log --oneline HEAD..origin/main
    echo "== Manuscript/ -> 克隆 的差异（dry-run，即 push 会改的内容）："
    sync_items "$MS" "$CLONE" -n -i | grep -E '^[<>c*][fLDS]' || echo "(无)"
    ;;
  pull)
    git_pull_clone
    sync_items "$CLONE" "$MS" -i | grep -E '^[<>c*][fLDS]' || echo "(Manuscript/ 已是最新)"
    ;;
  push)
    git_pull_clone
    sync_items "$MS" "$CLONE"  > /dev/null
    if [ -z "$(git -C "$CLONE" status --porcelain)" ]; then
      echo "nothing to sync"; exit 0
    fi
    git -C "$CLONE" status --short
    git -C "$CLONE" add -A
    git -C "$CLONE" commit -q -m "Sync from server $(date +%F\ %H:%M)"
    git -C "$CLONE" push origin HEAD:main
    echo "pushed: $(git -C "$CLONE" log --oneline -1)"
    ;;
  *)
    sed -n '2,6p' "$0"; exit 1 ;;
esac
```

## 5. 更新记录（只追加，一行一件事：日期 | 工具和模型 | 改了什么 | 怎么核对）

- 每轮润色、图表、格式、commit 和 Overleaf push 都记一行，写短句。**审稿意见轮只写 C 编号和一句话，细节在 `4_REVISION.md`。**
- 这里也是 AI 使用披露的素材（用了哪些工具和模型、做了什么）。2026-12-04 之前的记录已压缩为里程碑；逐条原文见快照 `tmp/ms_rounds/20261204_notes_slim/notes/3_LEDGER.md` 和 git 历史。

- 2026-10-15 ~ 10-20 | CodeX；Overleaf 导入；Claude Code | CodeX 写初稿（PLOS 模板 + 旧图，可从提交 7cf0b1a 恢复），并按代码写 SMR / pseudobulk / WNN 三个 Methods 小节；`Manuscript_MR_v2` 替换初稿；补充图表拆为 `supplementary.tex`
- 2026-10-23 ~ 10-29 | Claude Code | 主图和 S1–S3 重画；细胞类型名称全文统一；`Figures_20261102` 一轮（motif 表进正文为 Table 1）
- 2026-11-01 ~ 11-02 | Claude Code (claude-opus-5-5、claude-sonnet-5-5) | 建立 Overleaf 同步；Methods 与代码对照审计、Results 证据卡（数字从 `Results/MR` 重算）；Methods 重排，推导移入 S1 Text；Methods 各小节润色；Table 1 改为 Brief interpretation | invariants + build；文献元数据经 PubMed 核对
- 2026-11-04 ~ 11-06 | Claude Code (claude-opus-5-5、claude-sonnet-5-5) | 新增 S4–S8 Fig、S4 Table；Fig 3 / Fig 4 多轮改版；Table 1 文献换为人类研究；笔记重组为 `notes/1–3` | caption 数字对照脚本输出；图 hash 与 FIG 一致
- 2026-11-09 ~ 11-11 | Claude Code (claude-opus-5-5、claude-sonnet-5-5) | Methods 补外部数据来源和超几何细节（事实取自 TRIPOD 全文和代码）；GWAS 例子筛选和 R4 例子段三版（HiChIP 读自 Chandra 2021 补充表，GTEx 读自 `gtex.rda`） | 文献经 PubMed 核对；invariants + build
- 2026-11-18 | Claude Code (claude-opus-5-5、claude-fable-5-2) | pull 作者大改；Introduction 改写并新增 marginal association 段（与 scMultiMap / TRIPOD / FusioMR 去雷同）；Abstract 按全文重写；两轮补引用（bib 约 +30） | n-gram 雷同比对；PubMed / Crossref 核对；build 无 undefined
- 2026-11-20 ~ 11-22 | Claude Code (claude-opus-5-5) | S1 Text 新增 Marginal 一节和 Fig A，sample overlap + NOME 统一论述；R1 扩写、R2–R4 审读润色；Discussion 润色；全文时态和称谓统一 | 快照 + invariants + build
- 2026-11-06 ~ 11-22 | Claude Code (claude-opus-5-5) | commit / push（作者要求）：GitHub 496efc8、22ae473；Overleaf push 81c4dc5、10f2aa3、e81840c、4da17fe、2436a76、54e135e | push 前 status 无 Overleaf 新提交
- 2026-12-03 | Claude Code (claude-opus-5-5) | pull 导师审阅稿（c13e230）；导师 C-1 – C-15（见 4_REVISION）：缩进、Author contributions、完整 S caption、图移到文末、单连字符、Methods 重组和精简、缩写统一、两节移入 S1 Text、主图重组为 Fig 1–3 | 每条快照在 `tmp/ms_rounds/20261203_*`；invariants + abbrev_check + build 无 undefined
- 2026-12-04 | Claude Code (claude-opus-5-5) | 导师 C-16 – C-19（见 4_REVISION）：图引用复查，GO 段移到 R2 末，R3 外部参考两段合并，R4 压成两段（作者决定保留 R4 小节） | 快照 `tmp/ms_rounds/20261204_*`；invariants 只有删除项；build 无 undefined
- 2026-12-04 | Claude Code (claude-opus-5-5) | 笔记精简：1_WORKFLOW、2_BOARD、3_LEDGER 删去过时记录和重复内容；2_BOARD 的 Methods 按实际顺序重编为 M1–M11，S1 Text 节号按现稿改正，已解决的待办删除 | 快照 `tmp/ms_rounds/20261204_notes_slim/`；遗留问题逐条对照正文核对
- 2026-12-04 | Claude Code (claude-opus-5-5) | 新增 `revision.tex`（4_REVISION C-1 – C-19 的英文版，给导师，不含状态）；build 加一步，Overleaf 白名单加 revision.tex / revision.pdf | 快照 `tmp/ms_rounds/20261204_revision_letter`；build 9 步全 0
- 2026-12-04 | Claude Code (claude-opus-5-5) | Overleaf push 07a7b8c（导师 12-03 审阅后的全部改动 + revision.tex / revision.pdf）、615dcaf（DELETE=1 删去 Figure_1A、Figure_1B_C、Figure_4 三个旧图）；GitHub commit “备份：导师 12-03 审阅意见 C-1 – C-19 修改…” 并 push | push 前 status / dry-run 核对，Overleaf 新提交均为空提交
