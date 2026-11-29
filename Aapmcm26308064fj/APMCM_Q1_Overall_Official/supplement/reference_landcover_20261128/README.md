# 独立参考地类补充：WorldCover 2021 v200

本目录只补充原RF22在110张development图上的参考地类条件误差，不改原Q1正文、RGB代理、旧结果、模型或旧8页replay稿。没有训练、调阈值、人工标注或读取historical157。2021是参考地图年份，数据于2022年10月28日发布；附件影像实际日期未独立确定，因此不称同期地物真值或因果验证。

## 已实跑结果

两个原分辨率裁剪由官方公开COG的64KB HTTP206分块真实读取，实际接收2,359,296字节；成功取图、110图核对和分层统计共87.969秒。早期证书链/大文件读取失败或中止日志均保留；采用可信certifi证书包，没有关闭TLS验证。全局5MB GeoJSON/完整PDF文档下载超时后未硬等，官方数据访问HTML已完整保存；瓦片归属依据官方PUM3.1的3°左下角命名规则，并用实际COG的EPSG:4326、PixelIsArea、36000×36000、1/12000°像元及原生extent逐一验证。

| 官方瓦片 | 原生范围（west,south,east,north） | 本地裁剪 |
|---|---|---|
| N27E114 | 114,27,117,30 | crops/east_N27E114_crop.tif |
| N27E111 | 111,27,114,30 | crops/west_N27E111_crop.tif |

110图SAR原TIFF矩阵与冻结spatial_split边界逐一相符（<1e-10°）；光学/标签四角像元中心最大偏移0.4712/0.2739 SAR像元，均如实记录。参照地类按原SAR像元中心最近邻赋值，保留原评估中的按索引对齐约定，不宣称实地绝对配准精度。原RF缓存的RGB、SAR、label、valid与原TIFF逐图逐像元完全一致；RF阈值保持score>0.5。

有效支持7,177,136像元、538.4061566 km²，地类未分类0像元。按地类加总恢复原RF22的FP9.3608410/FN9.7623070 km²、IoU49.01314%、MAE0.07040754 km²。农田净误差−1.816551、水体+1.946125 km²相互抵消。仅保留3×3邻域同类内部后还有5,755,560像元（80.19%）；农田−1.606078、水体+1.842119方向不变。树木近零净误差由+0.058777变−0.011319，必须保留其边界敏感性。完整数据有树木、草地、农田、建设、裸/稀疏植被、永久水体、草本湿地七类；灌丛/冰雪/红树林/苔藓地衣零支持，CSV仍保留全部11类及NoData。

## 复现与文件

使用现有系统Python3.10 GIS环境（NumPy、pandas、rasterio、tifffile、SciPy、affine、certifi）。路径默认项目目录；成功的原生crop与RF缓存存在时，无需重新下载：

```powershell
python run_reference_landcover.py --fast-source-evidence
python audit_reference_landcover.py
```

第一次获取也使用`--fast-source-evidence`，优先保存官方访问页、按已核实的官方瓦片命名规则获取COG范围；`--phase analyze`仅重算现有crop和缓存。默认不加fast会额外尝试下载完整官方grid/PUM/GitHub文档，在当前网络可能超时。所有文件均写本目录。原始附件及约97MB验证缓存是外部依赖，不复制进本补充包。

- `crops/*crop.tif/json`：真正下载得到的原网格地类裁剪；JSON记录源URL、原生地理标签/维度、窗口、响应头/ETag、每次range和crop SHA256。原整瓦片未下载，ETag不冒充整文件SHA256。
- `sources/official_data_access.html`、`source_urls.json`、`class_legend.csv`：原官方访问页、来源/下载状态、完整官方类别代码表。
- `results/georeference_audit.csv`：330个SAR/光学/label矩阵及偏移记录。
- `results/per_tile_reference_class.csv`、`reference_class_summary.csv`：逐图/逐类/逐region/完整与内部两口径的支持、TP/FP/FN/TN、面积、FPR/FNR与净误差。
- `results/reference_classes_on_sar_grid.npz`：110ID对应的实际地类格网与内部掩膜。
- `results/COMPLETE.json`、`INDEPENDENT_AUDIT.json`：缓存与原图核对、基线恢复、75个独立最近邻取样核对及内部子集检查。
- `PLOT_REFERENCE_LANDCOVER.m`：MATLAB原生四面板图。普通源字号≥10.5pt，父对象先设置避免隐藏标题/图例自动缩小；PDF临时白色canvas边框后exportgraphics嵌入字体，再删除边框保存PNG/FIG。FPR横轴0–10%、FNR0–100%，不改变统计值。
- `results/Reference_Landcover_20261128.pdf/png/fig`：最终图；`sections/reference_landcover.tex`：可直接include的英文正文；`references.tex`：key=`q1worldcover`的完整官方dataset引用。

MATLAB入口从本目录加入路径后执行`PLOT_REFERENCE_LANDCOVER`。独立两页预览可用原Q1 class/texdeps编译`reference_landcover_main.tex`；未编译或覆盖原Q1main。root负责全篇纳入与编号。

## 核实来源与署名

- 官方访问与许可：https://esa-worldcover.org/en/data-access
- 官方PUM v2.0，3.1命名、3.3类别、3.4格网：https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/docs/WorldCover_PUM_V2.0.pdf
- 数据发布记录、16作者和2022-10-28发布日期：https://zenodo.org/records/7254221
- DOI：https://doi.org/10.5281/zenodo.7254221
- CC BY4.0 attribution: © ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data (2021) processed by ESA WorldCover consortium.

图中面积使用原WGS84像元权重；FPR/FNR用条件有效支持上的原附件正负标签计数。内部筛选只依赖参考地类，不依赖RF好坏；它检验边界敏感性，不修复地图分类误差、年际变化或附件标签语义。
