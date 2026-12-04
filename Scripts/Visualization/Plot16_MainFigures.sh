#!/bin/bash
# Plot16: 拼论文主图 (2026-12-03, 导师 C-15 主图重组), 登录节点几秒
#   Figure_1.pdf = 框架示意图 Figures_20261102/Fig0_Schematics.pdf 原样复制 (不带字母)
#   Figure_2.pdf / Figure_3.pdf = Plot16_MainFigures.tex 用 tmp/Plot16_MainFigures/panels/*.pdf 拼图
#   panel 的来源: fig2_AB (Plot1), fig2_C (Plot2), fig2_D / fig3_A / fig3_B / fig3_C (Plot9; 其中 3A 来自 Plot15 的 rds, 3B 来自 Plot13 的 rds), fig3_D / fig3_E (Plot10)
# 运行: bash Scripts/Visualization/Plot16_MainFigures.sh
set -e
P=/scratch/user/tfcui2025/CIMA/Claude_project
OUT=$P/Results/Figures/Figures_20261203
WK=$P/tmp/Plot16_MainFigures
mkdir -p $OUT $WK
module purge; module load GCC/13.2.0 texlive/20230313
export TEXMFHOME=$P/tmp/texmf-home TEXMFVAR=$P/tmp/texmf-var TEXMFCONFIG=$P/tmp/texmf-config
cp $P/Scripts/Visualization/Plot16_MainFigures.tex $WK/
cd $WK
for f in 2 3; do
  for p in panels/fig${f}_*.pdf; do [ -s "$p" ] || { echo "缺少 panel: $p"; exit 1; }; done
  pdflatex -interaction=nonstopmode -halt-on-error -jobname=Figure_$f "\def\FIG{$f}\input{Plot16_MainFigures.tex}" > Figure_$f.stdout || { tail -30 Figure_$f.log; exit 1; }
  cp Figure_$f.pdf $OUT/Figure_$f.pdf; echo "Saved: $OUT/Figure_$f.pdf"
done
cp $P/Results/Figures/Figures_20261102/Fig0_Schematics.pdf $OUT/Figure_1.pdf; echo "Saved: $OUT/Figure_1.pdf"
