# 2026 APMCM A题：第一问六页正文（官方模板）

## 文件说明

- `main.tex`：本次**独立的第一问正文预览入口**，使用原始 `apmcmthesis.cls`、`apmcmthesis.cfg`，不更改官方模板的 12pt、行距和页边距。编译输出 `main.pdf` **严格六页**，这六页**不包含整篇论文的摘要、目录、承诺书、参考文献和其余四问**。
- `sections/problem1.tex`：可以直接整合至 A题整篇英文论文的第一问正文。建议放在问题分析、统一符号及数据说明之后，按主论文节编号调整即可。主要行文参照用户提供的成品论文 **Problem 1** 的论证顺序（数据和预处理→Otsu/RF/U-Net→指标与实验→面积误差→主要影响因素→结论），**没有复制其文字、图像及数值**。
- `figures/Q1_Fig02...`等六个 PDF：直接来自用户 MATLAB 运行并上传的 `SEND_BACK_TO_CHATGPT.zip`，不采用AI生成的替代图片。正文使用 Fig.02、03、04、05；Fig.01 (space split)、Fig.06 (importance) 保留为 Supplementary Fig. S1/S2。
- `data/`：原始实验 CSV/MAT 表，供图表与数据审查。
- `matlab/`：重新绘制六张图的 MATLAB 脚本与一键打包入口。
- `python_reference/`：已运行过的参考实验脚本（依赖完整Stage 8工程及原始附件，参见原工程README）。
- `docs/对比与审查.md`：与参考论文的可比性说明、主要优势和未完成证据。
- `Figure_SHA256.json`：每张用户导出的 PDF 图文件哈希。

## 编译步骤

1. 解压文件并保留 `main.tex`, `apmcmthesis.cls`, `apmcmthesis.cfg`, `sections/`, `figures/` 的相对目录。
2. 推荐在主目录依次运行 `pdflatex main.tex` 两次（或在 TeXstudio 选择 `pdfLaTeX`）。
3. 将 `main.tex` 中的 `XXXXXXX` 改为最终报名号。生成的 PDF 应为**六页**。
4. 若要合入五问完整论文，请只复制 `sections/problem1.tex` 和 `figures/`，主文档仍使用你提供的官方 `apmcmthesis.cls` 和 `apmcmthesis.cfg`；不要再加一个第二套 `\documentclass`。

## 科学证据和使用范围

- 主 RF 消融的固定训练预算为 551训练图块 × 每图块192抽样像元、16树、最大深度12、最小叶10；开发区域110图块。与早期冻模型和 U-Net 12轮实验**不是同一训练预算**，已在正文明确区分。
- 指标为开发数据上的 micro IoU/F1，面积误差按每图块计算后平均，绝不能称为新的外部独立盲测。
- 尚未可靠核实附件标签1是否严格表示“新增淹没”、光学第4样本是否为NIR，以及逐像元地物类别参考。论文已经公开这些限制；正式提交前须核对原始数据来源并完善必要证据。
- 第五问等其他内容并不包含在当前六页 PDF 中。
- 竞赛使用需核对正式规则并对 AI 辅助范围作适当披露；请参赛者独立复核公式、数字、代码和结论。
