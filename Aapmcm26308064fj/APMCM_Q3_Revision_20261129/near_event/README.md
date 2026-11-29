# Near-event baseline study

本目录只交付回溯诊断和独立面积情景。原九面积、1.2220 km²主core、Q4/Q5接口均未修改。`SCIENTIFIC_FINDINGS.md`为513词英文科学发现；`final_evidence_status.csv/.mat`为主索引，`delivery_manifest.json`为真实来源/结果SHA及恒等式核验。

## 优先可用结论

- Jul1 Landsat及Jul3 Sentinel-2只支持部分替换：core分别可见0.1708、0.4080 km²，水支持均0，未知分别1.0512、0.8140 km²。不能把不可见部分记成干。
- Jul4/Jun27 Sentinel-1 RTC的正有限数值支持均覆盖99.9620 km²及全部1.2220 core。预定GMM指标在core水样仅0.0024/0.0016 km²；同一指标在全AOI的水样面积3.6864/3.5084 km²。terrain slope<=5情景使core未知0.0484 km²。数值有效不等于完整layover/shadow或绝对配准质量已核实。
- 固定P、替换为Jul4/Jun27 GMM近pre指标时，raw-new分别1.8684/1.8824、retreat2.5616/2.3976、net−0.6932/−0.5152 km²；这不是筛选模型全链重跑或主结果更新。所有相同support恒等式通过。
- Jul3 C1三个波段在全部共同有效原生像元精确比legacy多1000 DN；Jul12/13也一致，少量例外全为legacy截到DN1。产品XML给scale1/10000、offset−1000 DN。因此所检查C1数据按(DN−1000)/10000处理，legacy以DN/10000基本等效；旧legacy再−0.1是双减。C1直接复算的Jul12/13核心水谱支持仍只有0.0012/0.0024 km²。历史0.0168/0.0076保留为已排除编码解释，不再称同等未决物理分支。

## 文件定义

`final_evidence_status.csv`每行一个日期/指标/terrain规则，共29行。字段`date`与`acquisition_utc`分别为日期/原catalog采集时间；`delta_calendar_days_from_jul07`为日历天差，不是虚构的精确GF3时差。`role`全为回溯诊断，`evidence_status`区分源支持C1解释与已排除历史双偏移。`aoi/raw/local/core_*`分别列该固定目标内的有效数值/QA面积、water_support、observed_nonwater、unknown和water_fraction_visible；0分母比例为空/NaN。对SAR，visible只是正有限RTC support；对光学，为固定QA/数值支撑。

`all_indicator_support.csv`把29指标×7个原mask展开为203行，保留原面积和完整分母。`all_candidate_seasonal_partition.csv`对原raw/local/core分为近pre已水支持(情景排除)、近pre观察非水支持(情景保留)、未知三类；三类精确和回原面积。前两类是算法条件解释，不是当地真实水/干标签。

`all_january_near_common_support.csv`严格在每指标同一V内给JanB/近preW、交集、Jan-only、near-only、neither及外部未知。季节、传感器/算法和几何差异均可导致不一致，不能归因纯季节效应。

`all_replacement_baseline_scenarios.csv`的near_event及january_matched两行共用S=common∩有效V。new=P∩~W∩S，persistent=P∩W∩S，retreat=~P∩W∩S，net=|P∩S|−|W∩S|；旧B替代W得到相同support原基准。未知不外推，全区数值和部分区数值不可直接相减。没有重新训练/推理Q2、重算80m边界筛选或修改主core。

`optical_comparison_arrays.mat`及`sar_comparison_arrays.mat`含原九mask、x/y(EPSG32649 m)、lon/lat、每指标`*_water`及`*_valid`。SAR另含每scene VV/VH dB与GMM低均值membership（非校准概率）。`final_evidence_status.mat`为CSV同字段列数组，MATLAB可直接load。每个新二值TIF需要同时读取其valid伴随层；0水且valid0是unknown。

## 来源、参数与冻结次序

- `PROTOCOL.md`先于本轮计算固定，`freeze.json`记录实际UTC/SHA。新规则GMM在浮点解码成功之前另存`SAR_GMM_ADDENDUM.md`；它是预先固定的探索分支，不被追称独立盲测。
- Landsat C2 SR=DN*0.0000275−0.2。QA_PIXEL排除bits0..5和confidence>=2（依字段medium/reserved/high），40m轴向bad buffer，water bit7。谱规则还要求QA_RADSAT0、有效DN/正分母。T2、30m原生格保留。
- S2 clear=SCL4/5/6+40m轴向bad buffer；water=SCL6；固定谱MNDWI>0、NDWI>−.05、NIR<.15。SWIR20m，G/NIR10m，不能把重采样格当真值精度。新C1/XML偏移审计按原始数值判定，与candidate面积无关；旧双分支均未删除。
- PC RTC collection描述gamma-naught标定强度；`metadata/official_rtc_example.ipynb`的官方例程明确10*log10(x)为dB转换。先线性强度average到20m，再10log。已取得两个scene各VV/VH，共4个原生10m窗口；单asset传输8.1–9.3MB，SAR合计34.54MB，未下载整scene。名义range20m/azimuth22m见item。正有限/nodata筛选与DEM slope<=5情景保留，源产品没有额外交付可独立核验的完整本地layover/shadow mask。
- GMM为一维VV两成分，full covariance、seed20261129、n_init5、max_iter300、reg_covar1e−6、tol1e−3，最多100000固定seed样本，低均值posterior>=.9；每景均converged，参数见sar_comparison_audit。固定VV−17/VH−24 dB为分析者经验筛选阈值，无本地标签标定，只作单独敏感性参照。没有依据core调参或选优。
- 原始GRD目录标记requester_pays、uint16 DN，没有原始DN直接取log冒称dB，也未做GB整包下载。实际匿名RTC取数先遇predictor3缺依赖，初始失败保存在`acquisition_manifest_initial_failures.json`；隔离runtime装imagecodecs2023.9.18后成功，不升级全局numpy。
- `s2_c1_legacy_dn_check.json`为Jul3逐像元DN审计；`followup_c1_dn_check.json`含Jul12/13逐像元统计、截断例外及XML baseline/quantification/offset。`metadata/*product*.xml`、item和所有小窗SHA均保存。

## 复现命令

Python `C:/Users/34009/AppData/Local/Programs/Python/Python310/python.exe`。本地依赖补丁可按`pip install --target near_event/runtime --no-deps imagecodecs==2023.9.18`恢复。无需账户/用户密码，所有请求禁用继承代理，不保存临时SAS签名。

依次运行绝对路径下`scripts/NEAR_01_acquire.py`、`NEAR_03_c1_offset_check.py`、`NEAR_05_followup_offsets.py`（下载与源编码核查），然后`NEAR_02_compare.py`、`NEAR_04_sar_compare.py`、`NEAR_06_delivery.py`。有缓存时仅复算，原源文件不写入。NEAR_FETCH_UTIL为本隔离工程使用的bounded-range helper。

## 官方依据

- [USGS Landsat SR比例与偏置](https://www.usgs.gov/faqs/how-do-i-use-a-scale-factor-landsat-level-2-science-products)、[QA定义](https://www.usgs.gov/landsat-missions/landsat-collection-2-quality-assessment-bands)。
- [Microsoft RTC collection规格](https://planetarycomputer.microsoft.com/api/stac/v1/collections/sentinel-1-rtc)、[官方gamma0示例](https://github.com/microsoft/PlanetaryComputerExamples/blob/main/datasets/sentinel-1-rtc/sentinel-1-rtc-example.ipynb)。
- [Element84原目录偏移问题#71](https://github.com/Element84/earth-search/issues/71)。本轮转换结论依据所检查同日C1/XML与原生DN差，非凭issue或传感器相似猜测。只覆盖实际核查的Jul3/12/13与三个波段。

没有原始同期地面洪水标签；盲审表仍未填写。新近pre观测改善季节参照支持，但不自动解决Jul7新增淹没真实性或绝对几何核验问题。
