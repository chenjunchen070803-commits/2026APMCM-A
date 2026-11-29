# 第二问独立工程

本目录包含6页英文独立章、四组MATLAB科研图、Python建模与统计入口、冻结模型与结果证据。
正文可单独编译，也可将 `sections/problem2.tex` 合入全文；图名和label/cite均采用Q2/q2前缀。
使用原Q1的cls/cfg，未改模板字体或页边距。没有全篇摘要。

## 本轮实际改进

| 口径 | 22F RF | 改进地图 | 另行校准的面积总量 |
|---|---:|---:|---:|
| 开发110图面积MAE (km²) | 0.07040754 | 0.06272619 | 0.06189797 |
| 开发IoU | 49.01314% | 51.85930% | 不改变地图 |
| 历史157图面积MAE (km²) | 0.08437584 | 0.07812839 | 0.07217660 |
| 历史IoU | 43.12762% | 45.23958% | 不改变地图 |

开发地图MAE下降10.91%，计入总量校准后总降12.09%；历史集分别下降7.40%和14.46%。
比较的是新版22F RF，不是更弱的旧RF。网格搜索+面积网络小权重融合获选，DE没有获胜。
单独网络和等权融合的不利结果完整保留。没有重新训练RF或网络。

114校准图按地理列分成57 fusion-fit与57 residual-only，具体ID和块名见
`data/calibration_roles.csv`。前57拟合候选/总量校准，后57提供有符号残差。
110开发图用于选型；157集合是已在历史工作中看过的空间复核，不能称为新盲测。

## 面积与分级怎么解释

地图硬面积、概率求和面积、L1校准总量分列。总量校准不会改变边界，不能把它当作新的IoU。
面积校准按支持面积S缩放截距；附件两个地理簇的系数不直接赋给横州。
未见新地域时，`TRANSFER_INTERFACE.json` 给出单独的pooled fallback候选，其当地有效性仍待核验。

四级采用训练551图的面积/比例四分位边界，等级取两条规则的较高者。
这是附件评价尺度下的相对范围分类，不是水深或国家标准；固定面积图块内A和A/S高度相关。
具体阈值与边界等号规则在 `data/EXPERIMENT_PROTOCOL.json`，不可将绝对面积阈值硬移至乡镇。

误差传播保留残差符号，每次抽空间列块，再抽块内残差；只抽A，随后同步计算r=A/S。
输出经验区间、四级频率、模态等级、稳定度及临界标志。
实际区间覆盖开发86.36%、历史79.62%；约73–75%图块被标需复核，LevelIV没有参考样本。
开发点等级73.64%低于RF点等级76.36%，残差模态78.18%；历史等级68.79%提高到75.16%。
这些事实保留在正文和CSV，不以降低面积MAE代替分级可靠性评价。

## 文件入口

- `Q2_Chapter.pdf` / `main.pdf`：6页已编译英文章。
- `sections/problem2.tex`：四部分英文正文，无documentclass/begin/end document。
- `figures/Q2_Fig01–04_*`：4组最终MATLAB PDF/PNG/FIG。
- `python/run_q2.py`：概率缓存、同预算搜索、面积校准、联合分级、历史复核与验证。
- `python/predict_q2_npz.py`：给问题3的冻结域迁移推理接口。
- `python/export_transfer_reference.py`：551训练图输入字节CDF/分位数与pooled fallback。
- `python/build_q2_tables.py`：源数据TeX表和分级/依赖审计。
- `models/`：独立复制的22F RF和两份既有Python网络权重，哈希与源文件一致。
- `data/`：逐图结果、搜索历史、校准角色、阈值、概率和分级、误差传播与敏感性。
- `cache/`：114/110/157的原始概率/输入/有效掩膜和联合抽样，可直接复核。
- `results/FROZEN_SELECTION.json`：参数冻结；`VERIFICATION.json`：实际检查通过记录。
- `logs/`：安装、推理、搜索、复核、绘图和编译全过程日志。

## 快速复现（保护已有结果）

本工程自带隔离Python3.12环境，原3.10地理环境没有更改：

```powershell
& .\.venv\Scripts\python.exe python\run_q2.py --phase all
& .\.venv\Scripts\python.exe python\build_q2_tables.py
.\BUILD_Q2.ps1 -VerifyPython
```

第一条已实际重跑：保护既有cache/冻结参数/历史结果，重新核验，不重复选型。
仅编译可用 `BUILD_Q2.ps1 -SkipMatlab`；仅审计用 `--phase verify`。
如从头重算，应复制源码、models、data/spatial_split.csv、Q1基线引用表到新独立目录，
不复制cache/results完成标志；以 `--dataset-root` 指向原始附件解压根目录，再运行 `--phase all`。
本机默认原始目录是 `../APMCM_A/data/attachment1_local`。

新机器需Python3.12与requirements.lock.txt。使用用户域uv时可：

```powershell
uv venv --python 3.12 .venv
uv pip install --python .venv\Scripts\python.exe -r requirements.lock.txt
```

MATLAB最终图需要桌面R2024a或兼容版本；图只读Python生成的CSV，不进行模型拟合。
LaTeX使用本目录texdeps，BUILD脚本临时设置TEXINPUTS并在结束后恢复。

## 给问题3的输入约定

输入npz：`inputs` 为uint8[N,256,256,4]，前三通道是显式适配后的光学存储类输入，
第四为单独适配的SAR字节强度；`valid` 为bool[N,256,256]，可附ids。
不能把原uint16直接除255喂给网络。

```powershell
& .\.venv\Scripts\python.exe python\predict_q2_npz.py `
 --input patches.npz --output predictions.npz --encoding-json encoding.json
```

encoding.json必须声明编码适配、共同网格、光学/SAR变换、源日期/传感器、本地验证状态。
`common_grid_verified=true`只证明网格一致；另用 `absolute_coregistration_status` 表示GCP/绝对配准状态。
输出RF/网络/融合概率、固定阈值掩膜、分支分歧与完整来源哈希；不应用区域面积校准。
训练输入CDF与分位数在data/training_input_cdf.csv、training_input_quantiles.csv。
接口已在2个本域patch上实跑；真实横州域的可靠性由Q3单独报告，编码映射不等于物理校准。

## 已检查及实用边界

Q1开发基线精确复现；六组搜索各128预算；fit/residual地理块不重叠；
模型哈希保持；逐图FP−FN面积恒等式误差约1e-15；联合等级概率和为1；面积/比例一致；
四组图均为MATLAB原生出图，完整章已渲染逐页检查。
57个残差样本和有限空间块提供经验误差场，不构成跨事件覆盖保证。
标签1的新增淹没语义与原影像物理编码仍待来源核实。

## 分问源码压缩包

`python PACKAGE_Q2.py` 重新生成 `Q2_Complete_Source.zip` 和逐文件SHA256清单。
本分问包保留代码、模型、结果、图和LaTeX，概率缓存不重复打入；总交付的
`APMCM_A_Complete_Source.zip` 包含114/110/157图的完整缓存，可直接运行核验。
独立分问包若要重建缓存，需同时保留原始Attachment1并指定 `--dataset-root`。
