# 第三问：横州真实影像—改进模型迁移—共识候选—下游接口

本目录独立于冻结的 Q1。Python 完成真实影像处理、冻结 Q2 推理与核验；MATLAB 生成正式图；英文正文沿用原 `apmcmthesis.cls/.cfg`，按 **Specific Analysis / Model Preparation / Model Establishment / Model Solution** 四部分组织。原始 ZIP、Q1、Q2 模型和 Q4 数据均只读。

## 先看哪些文件

- `main.pdf`：已经实际编译的英文 Q3 篇章。
- `sections/problem3.tex`：可并入总论文的四部分正文；同时并入自动生成的 `q3_numbers.tex`、`q3_transfer_table.tex`。
- `figures/`：5 组 MATLAB 正式图，每组 PDF/PNG/FIG/SVG，PNG 为 400 dpi；第5组为临近事件 Sentinel-2 额外观测核查。
- `results/final/primary_core.tif`：下游主掩膜，等同 `q3_newwater_main.tif`，当前 1.2220 km²。
- `results/final/metadata.json`：格网、时点、语义、源模型与各 TIFF 的 SHA256。
- `results/final/verification.json`：已经执行通过的集合/面积/同格网/阈值核验。
- `docs/Q3_METHOD_AND_FIGURE_AUDIT.md`：完整来源与图表审计。

## 已经真正做了什么

1. 安全检查并展开用户提供的 GF3B 原包，未修改原 ZIP。实际成像为 **2026-07-07**，HH/HV 两极化，Level2A GEC；原始采样 5 m，XML 名义分辨率 10 m。
2. 按 SAR TIFF 的真实自定义横轴墨卡托与椭球参数重投影。没有给原始 SAR 强行贴 EPSG32649。XML 有效成像四角反投到原格网，与产品边界最大超出 0.45 m，属于元数据一致性检查。
3. MUX 原始 TIFF 没有可用地图 CRS；本轮确实通过 **原 RPC + DEM 逐目标像元定位并双线性采样**，形成共同 20 m UTM49 格网。没有用四角线性插值冒充正射。
4. 使用 Jan8 影像构建较早水体候选，使用 Jul7 SAR 双通道局部混合模型及坡度/连通性/边界缓冲构建本地新增观测候选。
5. 确实以 Jan8 灾前光学 + Jul7 灾后 SAR 运行冻结 Q2 的 RF、面积 U-Net 和融合。Q2 入口校验模型 SHA256；输入显式编码到附件 uint8，未训练、未调融合阈值、未重新标定区域面积。保留三种编码的完整分歧结果。
6. 主结果为 **灾前 CDF-HH 编码下的 Q2 正类支持 ∩ 本地物理核心**。本地中央候选 1.3804 km²，交集主核心 1.2220 km²；模型分歧 0.1584 km²。

## 结果必须怎样解释

共同研究框为 109.22–109.30°E、22.88–22.99°N，20 m 格网 614 行 × 418 列；像元中心落入 AOI 的支持面积 99.9620 km²。它是选定研究框，不是洪水面，也不是横州全行政区。

主共识采用 **Jan8 灾前光学 + Jul7 灾后 SAR**，保持 Q1/Q2 的输入时序角色。Jul13 光学只用于跟踪对照与另存的时序角色错配压力测试；主推理不依赖它。当前 Q4/Q5 选择 Jul14 作为回溯规划日。Jan→Jul 仍有季节差。

冻结 Q2 的正类是附件参考类别，**不是天然等于总水体**。三种灾前编码的融合正类面积为 CDF-HH 20.9172、Linear-HH 1.1020、CDF-HV 23.8852 km²。编码敏感性意味着直接量化迁移不稳；交集约束也不自动成为当地真值。文中把模型与水体的交集 IoU 称为“证据重叠诊断”，不称当地识别精度。

局部 SAR 量使用 `10log10(mean(DN²))` 的场景相对量，**没有冒充校准 sigma0 dB**。XML 虽有 QualifyValue 和 CalibrationConst，但本地 L2 幅度归一化约定缺少专门原规范。两种常数分母仅引起整体平移、场景相对标准化保持不变；不以此补造绝对定标。

MUX 的标准 B/G/R/NIR 存储次序是明示假设，传感器具备四谱段有 INPE 主源支持；本地 TIFF 并未逐槽给物理标签。因此 `(DN2-DN4)/(DN2+DN4)` 统一写 C24 数字量对比，不写已大气校正的反射率 NDWI。

## 面积账与场景

| 项目 | km² | 含义 |
|---|---:|---|
| Jan8 前水体候选 | 3.6292 | 固定 C24>0、5像元连通域 |
| Jul7 中央后水体候选 | 2.9932 | 本地 SAR 中央参数 |
| 中央原始空间新增 | 1.6104 | 后水体集合减前水体集合，尚未做核心缓冲 |
| 持续水体 | 1.3828 | 两期候选交集 |
| 观测退水 | 2.2464 | 前期有、后期未选中 |
| 净变化 | -0.6360 | 2.9932−3.6292 = 1.6104−2.2464 |
| 本地中央核心 | 1.3804 | 中央原始空间新增再扣 0.2300 核心边界/清晰陆地筛除 |
| 主共识核心 | 1.2220 | 再扣 0.1584 模型分歧 |
| 严格共识 | 0.9132 | 严格本地参数与同一模型支持的交集 |
| 本地严格/中央/宽松 | 0.9820 / 1.3804 / 2.8084 | 固定3混合分量下的假设场景 |

3.0908 km²对应**宽松方案尚未缓冲的新增集合**，不是中央原始新增；所有正式图和表已明确区分。不得把 1.2220 或 1.3804 代入原始水体集合面积恒等式替换 1.6104。

场景范围是条件假设范围，非置信区间；2/4 混合分量、阈值、C24±0.03、相对位移、编码适配均有表和正式图，未隐藏更不利的结构结果。主3分量并非 BIC 最优；4分量 BIC 更低，中央核心 1.5212 km²；2分量则为 4.4412 km²。

## 下游接口

全部 `results/final/*.tif` 均 EPSG32649、20 m、同原点同形状。

- `primary_core.tif` / `q3_newwater_main.tif`：1=主共识候选，0=未选中；不能把0统一当已证实干地。
- `q3_newwater_local_lower/central/upper.tif`：保留本地三场景。
- `q3_newwater_consensus_lower.tif`：嵌套严格共识。
- `q3_change_class.tif`：0分类未决/排除、1干地候选、2持续水、3主共识、4退水。
- `q3_valid_local.tif`：本地 Jan光学/Jul7 SAR 数值与几何支持；99.9620 km²。
- `q3_valid_model.tif`：Jan8 光学 / Jul7 SAR 主输入支持，99.9620 km²；Jul13 辅助压力测试另用 97.4640 km²。
- `q3_uncertainty_reason.tif`：1核心边界/地形筛除，2源模型分歧，3主模型输入不可用（当前灾前主输入支持完整，此类面积为0）；其余0。
- `q3_*membership.tif`：局部未校准隶属度，不是当地经验校准的洪水概率。

分类未决与观测无效分层保存。Q4/Q5可把主共识作为主规划，把 local_central 作为本地证据压力情景；水深/受灾人数/实地救援绩效不能仅由此掩膜推定。

## 一键执行与依赖

```powershell
# 校验现有完成结果、MATLAB重绘、原模板英文稿编译
./BUILD_Q3.ps1
# 只校验与编译
./BUILD_Q3.ps1 -SkipMatlab
# 从已提供原始源重放整链（保护既有冻结推理，检查输入hash一致）
./BUILD_Q3.ps1 -Reprocess
```

公共 Python3.10：`C:/Users/34009/AppData/Local/Programs/Python/Python310/python.exe`；numpy1.24.3、SciPy1.11、rasterio1.4.4/GDAL3.10.3、pyproj3.6.1、geopandas0.14.4、OpenCV。Q2 推理使用其独立 `.venv` 和原冻结模型（Python3.12）；MATLAB `D:/matlab/bin/matlab.exe`；LaTeX 使用本机 pdflatex 与复制的原类和 texdeps。

相邻项目只读依赖：`APMCM_A/data/hengzhou/mux_pair_20261128` 中的真实 MUX；`APMCM_Q4_Official/data` 中已核 GIS/DEM；`APMCM_Q2_Official` 中原模型、CDF 与推理入口；根目录原3个ZIP。搬到另一台机器时需同时保留这些源和相对目录，或在代码中显式更新路径。`reproducibility_manifest.json` 记录原包、代码、环境与结果来源；不复制原始大影像到小交付包。

## 作者核对重点

已经完成可追溯真实处理和冻结模型应用；未取得独立当地像元真值。观测时点、季节差、局部模型结构及跨传感器编码仍限制解释。原数据保留，主结果外的候选和不利迁移结果也保留，便于人工核验和后续接入临近事件的额外独立观测。

## v2 时序修复与强度输出

当前接口版本为 `Q3_REAL_PREOPT_CONSENSUS_v2`。旧 Jul13 after-optical 三编码保存为 role-shift stress；旧主 1.1576 / 严格 0.8580 版备份在 `results/archive_v1_afteropt/`。`optical_role_comparison.csv` 给出新旧主分支对照。

当前主核心 3055 像元，占 99.962 km² 支持的 1.222465%；原始新增占比 1.611012%、本地核心占比 1.380925%、净变化比例 −0.636242%。`code/11_intensity_diagnostics.py` 直接读取 Q2 冻结阈值，输出 `intensity_diagnostics.csv` 和英文表。严格/主/本地中央均为面积类别 III、比例类别 I、联合 III；宽松为面积 IV、比例 II、联合 IV。阈值源自训练 chip，作用到更大 AOI 会产生面积/比例冲突，故保留两分项及尺度标记。这是相对程度筛查，不是水深或官方灾情等级。

上述 III–IV 仅覆盖表中固定主编码的物理筛选场景。灾前 Linear-HH 编码与同一本地核心的交集只有 0.1164 km²，联合等级为 II；CDF-HV 为 1.2436 km²、联合 III。编码敏感性也影响分级，完整 CSV 保留这些压力情景。

## 临近事件 Sentinel-2 额外观测核查

共享源 `../shared_external/sentinel2/` 保存 EarthSearch STAC响应、原资产URL、AOI真实影像窗口及两期数据。生成脚本为 `../root_review/fetch_sentinel_evidence.py`，其搜索与云筛选脚本同目录；不以自己的处理图冒充外部真值。`code/13_near_event_support.py` 复核共享数组中的main与当前冻结GeoTIFF逐像元一致，并生成 `results/near_event/` 表和来源hash；`Q3_PLOT_NEAR_EVENT.m` 生成第5图。

July3严格清晰AOI49.1144 km²、清晰主core0.4080（33.39%）；July13为70.4136和0.6540（53.52%）。两期清晰主core内SCL6水类均为0；July13两种光谱offset解释只支持0.0024/0.0076 km²。该后期观测未给主core提供充分水类佐证，已经在英文开头及正式结果中明确。六天时间差、短时积水、SAR误检与位置误差均需保留；这里不计算当地准确率，也不把SCL非水直接当作7月7日干地。

第5图采用两期一致NIR/red/green假彩色和共享1–99%显示拉伸，未去云。SCL4/5/6并在坏像元周边排除40m构成严格清晰支持；主水类用SCL6，因此不依赖EarthSearch中item已应用offset标记与asset offset=-0.1的冲突。光谱两种解释保留。不同日期有不同清晰区域，不能把各自水类总面积直接相减当新增。**主掩膜1.2220及Q4/Q5接口未因该核查改动。**

## 来源清单与交付压缩包

本项目根目录 `reproducibility_manifest.json` 已实际生成，工作区根另有 `Q3_reproducibility_manifest.json` 同内容副本。清单逐文件记录原3个ZIP的相邻路径/大小/SHA256、选用的Jan8/Jul13 MUX产品与RPC/XML、Jul7 SAR产品、Q2冻结权重与选择文件、全部final GeoTIFF、S2资产/元数据/数组和生成脚本路径。原始大文件保留在相邻原包与源目录。

`../Q3_Source.zip` 保留本项目正文、5组图、最终栅格、必要绘图MAT、主结果核验NPZ、灾前主迁移预测/编码NPZ、当前CSV/JSON/派生TIFF、代码及小型源元数据；另保留S2 AOI数据、根MUX恢复脚本和S2生成脚本，按工作区相对路径组织。它排除了原始SAR大TIFF/压缩归档、虚拟环境、cache目录、旧v1目录和灾后光学压力分支临时NPZ；压力分支数值仍见CSV和来源JSON。解压到工作区根可还原这些相对位置，Q2模型/GIS原数据仍是相邻只读依赖。

若选用MUX产品尚未展开，先运行工作区根 `PREPARE_RAW_MUX.py --extract`，或使用根 `REBUILD_ALL.ps1 -ReprocessEvent`；恢复脚本按固定产品码安全展开并校验四通道/RPC。包内 `Q3_PACKAGE_CONTENTS.json` 提供每个成员的大小与SHA256。包生成后执行 `ZipFile.testzip()`，外部结果见 `docs/package_verification.json`，整包SHA256见 `../Q3_Source.zip.sha256`。`code/14_delivery_package.py` 可重新生成清单和交付包，不改科学结果。

PDF字体兼容性已修复：`sample_export.m` 使用临时全画布白色锚框与 `exportgraphics(...,'ContentType','vector')`，在PDF临时对象中将默认Helvetica注释映射Arial，随后恢复对象供原SVG/PNG流程使用。`Q3_REEXPORT_PDFS.m` 可从现有5个FIG直接重导PDF。临时画布点尺寸约束消除了exportgraphics的整点向上取整差，5张PDF与旧版尺寸完全相同；原PNG/FIG/SVG的15个SHA256均未变化。`code/15_pdf_font_audit.py` 核查全部字体嵌入、文字零越界、pdffonts/pdftoppm零stderr，报告见 `docs/font_embedding/verification.json`。
