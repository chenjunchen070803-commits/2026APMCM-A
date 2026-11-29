# 第三问专项修订（2026-11-29）

本目录为隔离工程，原 Q3、Q2 模型及 Q4/Q5 未覆盖。阅读入口为 output/Q3_Revised_Section.pdf；完整可替换英文内容为 paper/q3_replacement.tex，采用 Specific Analysis、Model Preparation、Model Establishment、Model Solution 四部分。output/Q3_Technical_Evidence.pdf 保存数值附表和差异图。reading_preview/output/APMCM_A_Improved_Main.pdf 是只替换第三问、追加两条文献的25页全文阅读预览；摘要、结论等尚未同步本轮新增解释，不能称为全篇重新终审的提交稿。

## 结论与范围

九项面积与集合关系通过实际掩膜核对。保留原主配置作为参考：99.9620 km²共同支持，20 m，EPSG:32649，CDF–HH、三成分GMM、原冻结融合，核心1.2220 km²，未解决0.3884 km²。四成分BIC更低但无本地标签证明水体分类更准；不按最终面积偏好选择方案。1.2220是条件性模型—规则交集，非独立证实的真实洪水面积。

新增6月27日、7月4日Sentinel-1 RTC原生VV/VH窗口和7月1/3日光学复核。7月4日覆盖原核心全部数值支持，其中算法水体支持0.0024 km²，缓解长基准的灾前可观测性问题；并不验证7月7日确有新增洪水。7月12/13日源产品核验后的光学水体支持仍只有0.0012/0.0024 km²。没有补造人工标签、IoU或已确认受灾人口。

## 编译与绘图

在本目录 PowerShell 运行 `./BUILD_Q3.ps1` 和 `./BUILD_Q3.ps1 -Supplement`。需要 XeLaTeX（含官方模板要求的字体及TeX发行版）；本机已三遍编译。模板 cls/cfg/ControlSheet 与原模板逐字节一致。完整阅读预览运行 `python scripts/04_prepare_reading_preview.py` 后 `./reading_preview/BUILD.ps1`。

MATLAB R2024a：`addpath('matlab'); plot_q3_observations; plot_q3_change_ledger; plot_q3_evidence_comparison; plot_q3_spatial_scenarios`。输入来自 ledger/ledger_plot_data.mat、publication_data/comparison_plot_data.mat、model_study/FINAL_PLOT_BUNDLE.mat 和 near_event/*comparison_arrays.mat。PDF、PNG、可编辑FIG在figures。图注在英文正文/技术附证。

Python实验命令、参数和原始记录分别见 model_study/README.md、near_event/README.md、sensor_geometry/METHOD_AND_FINDINGS.md。原始3个大ZIP留在父目录，哈希与内部文件关系见 baseline/BASELINE.json、baseline/reproducibility_manifest.json。再次执行00脚本会重新创建快照；审阅交付无需重跑00。新下载小窗在near_event/downloads，scene/item/XML和URL在near_event/metadata。读取COG浮点压缩时本轮隔离安装imagecodecs==2023.9.18，未更改全局numpy；runtime二进制不打包，可按near_event/README重建。

## 掩膜编码：不能混用

ledger/central_change_class.tif **仅用于本轮绘图**：0=其他干地，1=持续水体，2=共识核心，3=未解决，4=退水，255=支持域外NoData。

原Q4接口 APMCM_Q3_Official/results/final/q3_change_class.tif：0=未解决，1=其他干地，2=持续水体，3=共识核心，4=退水（域外另看ROI）。本轮未替换它。下游使用原official接口或canonical布尔掩膜，不能把绘图码图直接接入Q4。

ledger/central_reason_corrected.tif：0=无中央未解决原因，1=原始新增未过局地筛选，2=局地筛选未过模型，255=支持域外。修正原原因图把宽松rawnew=3.0908 km²混入中央raw=1.6104 km²的问题。Q4原本在class==0内再按reason拆分，相关面积/人口精确相同；其all_reason_area_km2辅助字段若采用新原因层则需更新定义。详见docs/LINKED_UPDATES.md。

## 证据状态

主输入与规则共享数据，二者相交不是两套独立观测验证。新增卫星获取独立于主输入，但仍为回溯算法指标，没有同期20 m洪水真值。所有编码、混合数、单位与位移情景分别保存，未取情景范围冒称置信区间。日期图的NA表示有效分母为零。

报名编号已按用户提供填写为apmcm26308064；未代填学校、姓名或学号。新增资料和计算由AI工具协助，人工独立复核记录未补造。
