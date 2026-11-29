# Q3模型专项：当前已完成的实算发现

本研究不替换baseline，不宣称独立精度；新掩膜均为结构/门限情景。主协议SHA为9067623c…d919a；原始源数据、模型权重和阈值未修改。

## 可立即使用的主结果

|GMM k|BIC（同100,000拟合样本）|post km²|central raw km²|local km²|冻结CDF-HH融合交集 km²|
|---:|---:|---:|---:|---:|---:|
|2|429099.576225|6.9412|5.3028|4.4412|1.1860|
|3|426331.360713|2.9932|1.6104|1.3804|1.2220|
|4|417608.928666|3.2288|1.6948|1.5212|1.4116|

同一批抽样、seed20261128、n_init3/fullcov/reg1e−5/maxiter300全部实际重跑，k3与原后验/九面积掩膜精确复现。k4的BIC最低，因此不能写k3由BIC最优选出；它是保持不变的原基线。空间相关像元没有变成独立验证样本。

canonical raw严格为central post&~pre，等于1.6104km²。旧change_arrays.rawnew=3.0908km²对应posterior≥.5、slope≤15的宽松诊断，不能混入central账本。

## 冻结模型和编码

三种pre-optical编码的RF/areaNN/fused已经真实重新推理；12patch输出和旧mosaic的最大差均0。输入/编码/checkpoint哈希逐一通过，q=RF+(2/7)(NN−RF)=(5RF+2NN)/7，融合阈值保持>.5166666667。三编码的k3 local交集：

|编码|RF km²|areaNN km²|fused km²|
|---|---:|---:|---:|
|CDF-HH|1.2336|1.1500|1.2220|
|linear-HH|0.1268|0.2880|0.1164|
|CDF-HV|1.2452|1.2064|1.2436|

编码极敏感。这是来源模型与本地候选的一致/分歧，不能称本地准确率。CDF可给出label-free的字节域/边缘分布适配和原时相角色一致性，但这些由算法构造保证的性质不证明辐射、联合纹理或标签语义迁移；源附件极化也不能仅由当前说明确认为HH。CDF-HH只能保留为固定参照，不能按交集面积声称优越。

对原输入字节直方图的描述性核算显示，CDF四通道对训练CDF的最大差为0.0123–0.0306，linear-HH为0.2695–0.4552；前者更接近是适配算法的构造性质，不是外部精度验证。CDF-HH/HV的SAR边缘分布几乎相同（总变差9.60e−5，非逐bin完全相等），但空间排序/纹理不同且融合positive为20.9172/23.8852km²，说明仅匹配边缘分布不足。CDF SAR达到255的比例为2.1836%，并非完美无损匹配；详见encoding_marginal_diagnostics.csv及encoding_SAR_histograms.csv。

## 模块与单因素情景

- 不用Q2筛选时为local1.3804km²；屏蔽了其中0.1584km²。此分歧中参考built-code7为0.0916km²，已有WorldPop模型约161.71人落在这些格内；这属于数据支持内的上下游关联，非受灾人口真值。
- 上述全部0.1584km²分歧对应已有模型人口约175.32，其中人口栅格覆盖面积0.11553km²、未支持面积0.04287km²；未支持处不等于真实无人。difference_population_support.csv单列这一限制。
- 去buffer、去坡度、去小分量过滤时，core分别为1.3228、1.4372、1.2892km²；去clear-land C24门限为1.2264km²。保留其他门限时，单独去pre减集不变，因为buffer与C24门限已排斥pre；这是门限冗余，不是pre无意义。
- 去掉SAR membership筛选将core放大到9.7024km²，说明谱/几何门限本身不能替代本地SAR分支；这不是一项误检率估计。
- 单因素core：buffer40/80/120m为1.2680/1.2220/1.2044；posterior .7/.8/.9为1.4320/1.2220/.9620；slope5/10/15度为1.1712/1.2220/1.2772km²。
- 原25个位移只移动Jan pre/C24/valid门限，SAR与Q2预测保持固定，且在同域共同支持比较。core范围1.2160–1.4260km²。这是baseline-gate-only stress，不能写成全链路迁移错位重放或位置置信区间。

## DN约定的coupled结构情景

已与sensor_geometry交叉核对原04脚本存入change_arrays.hh的是3×3后字段，故新CDF也用3×3后的10log(meanDN)字段，不误改平滑因素。baseline DN²平滑场和全部12patch CDF编码均bitwise复现，新local mask也与sensor_geometry精确一致。

|局地/冻结模型screen|core km²|
|---|---:|
|旧local×旧screen|1.2220|
|新local×旧screen：仅local改变|1.7988|
|旧local×新encoding screen：仅迁移改变|1.2356|
|新local×新encoding screen：coupled|1.8868|

新encoding下RF/NN/fused与新local交集为1.9656/1.7580/1.8868km²。这里没有按面积择优，也不证明强度解释更正确。某次推理后的metadata finalize因Windows默认GBK读UTF8失败，已保留attempt01脚本/说明；模型推理本身成功，修复解码后核对输入哈希复用其结果，无数值断言失败。

## 数据/绘图接口

`FINAL_PLOT_BUNDLE.mat`是MATLAB可直接load的新聚合图包（变量名用0p7替代0.7）。主字段：common/pre/canonical_core、gmm_k2/3/4_post/raw/local/core、water_posterior_k2/3/4、pre_cdf_hh/pre_linear_hh/pre_cdf_hv_p_rf/p_nn/p_fused、onefactor_*_core、drop_*_core、x/y/lon/lat/lulc、Janwater_distance_m/built_distance_m/population。`coupled_`前缀给四格结构情景、新local/post/后验和新RF/NN/fused场。字段映射另存FINAL_MAT_FIELD_MAP.csv。

`gmm_components.csv`/`gmm_models.json`含完整分量mean/covariance/weight、水分量选择与BIC；posterior_k*.npz含所有分量后验。gmm_scenarios、encoding_branch_ablation、module_ablation、one_factor_sensitivity、paired_support_shift可直接画表；difference_context/locations和scenario_geotiffs保留差异位置。地类除既有Q4明确code5crop/code7built外按数字代码报告，避免自造类别名。

## 单独事后登记的四方向20m全链路stress

FULLCHAIN_SHIFT_PROTOCOL.json在这4例执行前登记；此前GMM/模块/DN结构结果已经看过。每例实际移动Jan四通道及valid，重新构造C24/pre/buffer，基线和移位分支在完全相同的交集支持上分别做CDF-HH编码与冻结模型推理，共8次12patch推理。SAR/GMM/阈值保持不变；不是只移动筛选门限。

|方向|共同支持 km²|同域zero core km²|shift core km²|加入/移除 km²|
|---|---:|---:|---:|---:|
|东20m|99.7164|1.2220|1.2192|0.0204/0.0232|
|西20m|99.7164|1.2212|1.2236|0.0292/0.0268|
|北20m|99.7948|1.2184|1.2140|0.0172/0.0216|
|南20m|99.7948|1.2232|1.2288|0.0224/0.0168|

同域zero也在各自paired support重算CDF，所以不能统一拿全域1.2220作分母。结果只说明这4个固定20m错位情景的响应，不能覆盖25个gate-only更大位移，也不构成配准误差置信界限。没有择优校正或改变基线。

单独MAT在fullchain_shift/FULLCHAIN_SHIFT_BUNDLE.mat：east20/west20/north20/south20各有*_zero_core、*_shift_core、*_zero_local、*_shift_local、*_paired_support、两组fused场；CSV在paired_fullchain_shift.csv。原FINAL_PLOT_BUNDLE.mat保持不动，以免父任务读图时被覆盖。
