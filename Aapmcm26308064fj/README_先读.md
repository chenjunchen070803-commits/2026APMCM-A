# A题支撑材料

报名编号 apmcm26308064。本包对应现有总计25页论文，保留五问实际Python源程序、MATLAB绘图程序、冻结权重、参数、主要结果表、当前图及可追溯记录。

## 文件用途

`Aapmcm26308064fj.zip`为主要代码支撑包。命名按题号、参赛编号和fj组合，依据组委会[2026参赛规则](https://m.saikr.com/contest/notice_detail/49353)第5页。该规则允许zip/rar支撑材料，并要求不重复打包赛题原始数据。本次保留处理后的样例和掩膜，没有重复打入完整训练影像、官方三份原始影像ZIP、虚拟环境或软件安装包。

`apmcm26308064_复现数据补充.zip`保存较大的概率缓存、MATLAB绘图数组、对齐中间栅格、GMM后验、空间差异和新获取的辅助影像AOI窗口。需要重算或重画时，将两个ZIP解压到同一根目录，保留各模块的同级目录关系。只核对代码、模型、逐图结果和下述归档检查不需要大数据包。

AI使用详情是独立于25页论文的材料。`AI_Usage/AI工具使用详情.pdf`及可编辑Word为现存记录填写稿；人工核验栏标明拟核验事项和未确认的完成状态，不能当作已签字人工核验记录。完整早期聊天、具体型号及消息时分没有凭空补写。

## 最快核查

安装Python3.10以上，在解压根目录运行 `python VERIFY_SUPPORT.py`。只用标准库，检查文件哈希、Python语法、五问入口与冻结模型、九面积恒等式及24组配对仿真汇总。它不导入训练脚本，不运行网络训练或全部救援仿真，不等于重新验证所有科学结论。`PACKAGE_AUDIT.json`保留本次实际输出。

加入数据补充后，运行 `python RESTORE_BASELINE_LAYOUT.py`，从同包的原字节来源恢复第三问旧快照所需的相对路径；不会更改已有不同哈希的文件。历史JSON中的原机器绝对路径仅作来源记录，新工作入口以这里的相对目录为准。

## 各问入口

1. 第一问：`APMCM_A/scripts/stage6_q1_features.py`为RF22历史训练源；`APMCM_Q1_Overall_Official/python_reference`留存原文件及训练来源说明。`supplement/replayed_cv_20261128/run_cv.py`是论文采用的另行重放的缓冲空间CV，不能与早期三种子重复或旧Stage7表混称。最终图入口是`matlab/RUN_Q1_NATURE_FIGURES.m`及两个补充目录下的PLOT脚本。完整训练需另有原始附件1影像，按照`python_reference/TRAINING_SOURCE_README.md`布置路径；打包时未重新训练。
2. 第二问：`APMCM_Q2_Official/python/run_q2.py`含等预算优化器比较、融合、面积校正和分级；`predict_q2_npz.py`是第三问调用的冻结推理。权重在`models`，Python3.12冻结推理环境见该模块`requirements.lock.txt`。加入补充缓存后可使用该环境运行`python python/run_q2.py --phase verify`核查既有结果。当前论文的额外面积平衡研究在`APMCM_Improvement_20261129/Q2`，包含固定平均方案的历史代价，未隐藏不利结果。
3. 第三问：`APMCM_Q3_Official/code/01...11`为原始摄取、投影、规则、迁移和接口程序；本轮复核在`APMCM_Q3_Revision_20261129/scripts`，相应CSV、协议、元数据和结果分别在ledger/model_study/sensor_geometry/near_event。冻结融合、GMM结构、DN解释和位移的情景单列，不能把情景看作独立精度。最新三幅正文图的MATLAB入口为`plot_q3_observations`、`plot_q3_change_ledger`、`plot_q3_evidence_comparison`。
4. 第四问：`APMCM_Q4_Official/python/prepare_gis.py`、`prepare_assessment.py`、`assess_flood.py`依次准备GIS、人口守恒叠加及117单元评估。世界人口AOI与OSM资料在shared_external；投影道路/区域矢量在该问data/vectors。最终图入口`matlab/RUN_Q4_FIGURES.m`。
5. 第五问：`APMCM_Q5_Official/python/prepare_network.py`准备交通网络，`controller.py`是LP控制器，`run_rescue.py`是需求、反馈、运输和配对仿真。最终图入口`matlab/RUN_Q5_FIGURES.m`。`--smoke`和完整仿真会写结果，必须在副本中运行；本次打包没有重新执行全部353次仿真。

Python3.10地理环境与Python3.12冻结推理环境分开使用，具体依赖见各问requirements及`verification/HOST_PYTHON_PACKAGES.json`、`Q2_INFERENCE_PACKAGES.json`。MATLAB绘图使用R2024a。不要把两个环境的版本锁合并安装。

## 数据与下游接口

原主核心1.2220 km²及未解决0.3884 km²未变，原Q4/Q5输入未替换。`APMCM_Q3_Official/results/final/q3_change_class.tif`是现有下游分类接口。新`ledger/central_change_class.tif`只是绘图码，不能直接替换旧类码；新central_reason_corrected将原因限制到中央未解决范围，原Q4在该范围内的拆分不变。替代GMM、编码或近灾前基准的掩膜均未采纳；采用它们需另重算人口和需求。

原始数据位置和哈希、辅助数据来源、精确日期及存储含义保存在manifest、SOURCE_MAP、各问协议和第三问元数据中。官方原始影像需要由已有题目附件另行提供。重新进行原始SAR单位处理还需要原产品XML及影像；缓存复算不能冒充重新获取原观测。

`paper_reference`记录当前25页稿的正文来源和参考文献，`paper_figures`只收录当前稿实际使用的图。旧模块README是过程档案，可能描述当时的中间版；当前版本范围以本文件、ENTRYPOINTS.csv和总文件清单为准。原始工程及此前交付没有被覆盖。
