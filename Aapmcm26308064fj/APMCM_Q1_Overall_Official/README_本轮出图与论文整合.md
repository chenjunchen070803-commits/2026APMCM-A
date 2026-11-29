# 第一问最新出图与论文

Python建模、MATLAB绘图。请优先打开Q1_Figures_Integrated.pdf；它与main.pdf一致。

- 第一问正文6页，补充转移结果、特征重要性与参考文献1页，共7页。
- 6幅主图由本机MATLAB R2024a运行生成，均有PDF、400dpi PNG及可编辑FIG，位于figures/matlab_output。
- 迁移补充图也已生成；提交论文采用S1表展示同样的转移结果，避免重复占页。
- MATLAB绘图入口：matlab/RUN_Q1_NATURE_FIGURES.m；补图入口：RUN_Q1_CROSS_REGION_SUPPLEMENT.m。
- 一键重绘并编译：在此文件夹的PowerShell运行 .\BUILD_Q1.ps1。
- 只编译现有图：.\BUILD_Q1.ps1 -SkipMatlab。
- 所有图只读取现有CSV/MAT，不拟合模型，不修改数据，不选择阈值。
- 新版图2统一采用base而非legacy。图3采用base/增强RF的小面积误差及FP/FN面积、按样本量归一化的RGB外观FPR/FNR。
- 最新LaTeX优先引用figures/matlab_output中的PDF。备份在backups/before_figure_sync_*。
- class/cfg及数据文件保持不变。正文精简为六页，新增RAE列与定义，补充表和三条方法引用已接入。
- texdeps提供本机缺失的fontaxes/figureversions官方依赖源与生成样式；BUILD_Q1.ps1仅为当前进程设置搜索路径，不改系统LaTeX配置。

旧README、preview.jpg、SEND_BACK_TO_CHATGPT.zip是此前版本，不作为本轮最终结果；请使用本轮命名的PDF/ZIP。

## 第一问仍需补齐的实质证据

1. 空间三折验证目前仅有汇总表，需补Stage7代码、逐折训练/评价/缓冲ID和逐图结果。当前69.40%只按原表呈现，未独立重训验证。
2. U-Net表中43.05%/0.1510的对应权重、训练协议和逐图输出未在本包提供。需找回材料，或正式定稿时移除这项对照。图表完成不代表该结果已复现。
3. RGB代理分组已补错误率和像元样本量，但没有独立地物真值；不能直接声称农田/林地/建成区的精度已验证。无需人工填48图。

附件正类与第四通道语义的限制已保留，不把历史测试集改称未见盲测。恢复Python参考文件并非必要：直接读字节确认9个文件完整，且与此前ZIP完全一致；先前目录格式化输出造成的1字节判断已纠正。源代码中的旧工程路径依赖仍待后续复现整理。
