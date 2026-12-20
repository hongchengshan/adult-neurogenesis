# 鸟类神经发生分析脚本

本目录包括 30 个 R 文件、11 个 Python 文件和 5 份数据或基因表。请在本目录启动命令，保留子目录结构。不同分析依赖各自的外部输入对象。

## 从新增的整合脚本开始

1. 若缺喜鹊的亚群对象，先按“其他入口和已有对象”中喜鹊一行的前三步处理原始数据，再执行 `Rscript magpie_annotation/pica_serica_anno.R --local --integration-inputs`。这一路径按原 `anno_level_1` 选择式导出喜鹊亚群，暂时跳过依赖四状态的回填。已有喜鹊亚群 RDS 时可直接进入下一步。
2. 按需要分别运行下表各行。已具备最终整合对象时直接运行原注释脚本即可。新建对象重跑聚类后，先核对原群号是否仍对应同一群细胞。下列入口依赖原始 RDS，随附的 DEG 或模块 CSV 无法替代。
3. 确认四个状态 RDS 和相应条码后，再运行 `Rscript magpie_annotation/pica_serica_anno.R --local`。两次运行使用相同的输出路径。为避免覆盖历史结果，请在独立工作副本中运行。

| 输入类别 | 整合命令 | 注释与限制 |
|---|---|---|
| OL 候选群 | `Rscript neurogenesis_annotation/integrate_OL.R` | 写出 `/data/work/three_species_OL_obj_individual.rds`，供 `anno_OL.R` 读取。NB 为第 4、5 群并集。 |
| 兴奋性候选群 | `Rscript neurogenesis_annotation/integrate_Ex.R` | 写出 `/data/work/three_species_ex_obj_individual.rds`，供 `anno_ex.R` 读取。原聚类参数拼写为 `resexution = 0.5`，可能被忽略或引发错误。脚本保留原参数并告警。 |
| 星形胶质及室管膜候选群 | `Rscript neurogenesis_annotation/integrate_ast.R` | 喜鹊输入默认来自原存档。上一阶段本地导出时追加 `--local`。本步骤写出 `/data/work/three_species_ast_obj_individual.rds`。原 `anno_ast.R` 的查询对象另有来源，未自动换用这个输出。 |
| 发育期鸡参考 | `Rscript neurogenesis_annotation/anno_ast.R --prepare` 后运行 `Rscript neurogenesis_annotation/Dev_Ast_recluster_20261214.R` | 与原 `Dev_Ast_recluster.R` 的分析调用一致，写同一份 `dev_ast_unannotated.rds`，两者只运行一份。之后运行 `Rscript neurogenesis_annotation/anno_ast.R --local`，仍需原查询对象。 |

**样本范围**　作者已确认 PG1、PG2 未进入最终分析。两者出现于 Ast 和 OL 的中间输出，原代码没有在所有导出前排除，复现时应核验最终对象。代码逻辑和参数未改。见[本轮记录](../记录/代码/本轮代码核对.md)。

**喜鹊命名。** 文本用 *Pica serica*，代码用 `pica_serica`。读取时优先匹配新名称，旧服务器路径和旧聚类字段由 `magpie_annotation/magpie_io.R` 兼容。个体 ID `pica_adult`、`pica_juvenile` 保留。若新生成的细胞名称带有完整的两段前缀，旧的回填规则只去除首段，须检查条码交集后再解释细胞数。

## 其他入口和已有对象

| 目标 | 运行顺序与前提 |
|---|---|
| 图 4E、S10D 的鸡热图和图 4F 箱线图 | 有随附 TSV 和作图包即可分别运行 `Rscript plot.R`、`Rscript plot_boxplot.R`。先查原服务器 /data/work/scenic/ 下的同名文件，找不到再用脚本旁的副本。以控制台打印的路径为准。 |
| NB 和 IMN | 从既有整合对象分别运行 `Rscript neurogenesis_annotation/anno_OL.R` 与 `Rscript neurogenesis_annotation/anno_ex.R`。NB 合并 4、5 群，IMN 合并 6、11、27 群。 |
| NSC 和 aNSC | 已有预测对象用 `Rscript neurogenesis_annotation/anno_ast.R --predicted`。从发育期总对象开始则依次运行同一脚本的 `--prepare`、`Rscript neurogenesis_annotation/Dev_Ast_recluster.R`、前一脚本的 `--local`。三种输入路线见[已有脚本说明](../记录/代码/已有脚本整理.md)。 |
| 喜鹊 | 在 magpie_annotation 下依次使用 data_prepare.R 的 `--raw-only`、doubletfinder.R、Pica_serica_Tele_recluster-Copy1.R、pica_serica_anno.R 的 `--local`。第四步依赖 NB、IMN、NSC 和 aNSC 四个状态对象。按文库汇总的计数见 magpie_counts_by_library.csv，对应补充表 S1f。 |
| 虎皮鹦鹉 | `Rscript "budgerigar_annotation/budgerigar (1).R"`，依赖九库表达矩阵和两个鸡参考对象。 |
| 跨物种轨迹和共表达 | 已有三鸟整合 RDS 后，在 trajectory_analysis 下先用 cytotrace2.R 再用 plot_cytotrace.R。hdWGCNA 里的四个文件各从同一整合输入启动，分开工作目录保存结果。 |
| 图 4A–C | 下方命令依次导出 RNA 伪时间、生成 ATAC 图与差异峰热图。已有子集即可用 `Rscript atac.R dar` 独立做峰分析。缺子集时先按转换记录选择原注释和元数据运行 build。 |
| 图 4D | 进入覆盖图所需环境，按 atac/ 的 01、02、03 顺序执行。03 接受基因参数。此目录使用 /public/work/，与根目录的 atac.R 各自使用独立输入。 |
| 空间评分 | `python3 spatial_analysis/spatial_niche.py --part scores`。已有 RCTD 两张权重表时可另用 `--part rctd`。 |
| 图 4 候选网络 | 详见 [SCENIC+ 的输入和步骤](scenic/SCENIC_README.md)。正式结果为空时默认停止。手工候选分支须显式选择，不影响随附分数。 |
| 图 6 | 联合嵌入用 `Rscript human_chicken_NSC-2_1.R cached` 读现有 RDS 或用 `cca` 从双物种对象开始。另用 `python3 samap-NSC_Ex_HS_GG.py` 做 SAMap，`Rscript human_chicken_NSC-2_1.R pearson` 做两张表达相关图。三项可以分别执行。 |
| 图 S10C | `python3 samap-NSC_OL_HS_GG.py` 使用 OL 专用 H5AD 和双向蛋白映射。 |

图 4A–C 的先后顺序如下。先记下脚本目录，再切换到原 CSV 输出位置，命令结束后自动回到脚本目录。

```bash
code_root="$PWD"
(cd /data/work/scenic/hecker && Rscript "$code_root/trajectory_analysis/monocle_NSC.R")
Rscript atac.R analysis
```

## 运行前确认

- 对于根目录四个 R 脚本，可将 `help` 作为首个参数查看选项。已有分析脚本仍按原服务器路径读写。重跑时同名文件可能覆盖历史输出，尤其是 atac/01 的压缩片段与索引、四个状态 RDS 以及图表。请用独立工作副本。不要对所有脚本批量执行。
- 热图需要 pheatmap。箱线图需要 ggplot2、dplyr、data.table、ggpubr 和 patchwork。原图标签 AUC、z-score 是历史绘图用语，不应用于推断算法。原 TSV 文件名中的 flitered3 沿用原拼写。
- 人鸡 CCA 原调用写作 `resexution = 0.5`，与旧缓存 `integrated_snn_res.0.8` 无法互证。保留参数原文并告警，安排在不依赖该聚类的两张图输出之后。若版本拒绝该参数，聚类及缓存保存可能失败。没有把猜测的分辨率写入分析。
- 本轮提供分支整合代码，尚缺四状态合并为下游总对象的脚本、scANVI 训练记录、全部数据库及服务器环境。本地仅核对了语法、关键调用、选定输入和可复算数据。正式建模仍依赖原始对象、版本和计算资源。

## 命令与修订记录

[新增 4 份笔记本与兼容设置](../记录/代码/本轮代码核对.md) · [已有脚本整理](../记录/代码/已有脚本整理.md) · [上轮 6 份笔记本的运行分支](../记录/代码/笔记本转换.md) · [校验值清单](../记录/代码/代码文件清单.csv) · [本轮逐行差异](../记录/代码/本轮代码修改.diff)
