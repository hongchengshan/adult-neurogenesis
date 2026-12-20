# 鸡 SCENIC+ 分析的运行顺序

在 `代码` 目录运行。三个 Python 入口沿用原脚本的绝对路径，需要提供原始 RNA、ATAC、注释和数据库，并使用可导入 `scenicplus.wrappers` 的配套环境。

## 分步执行

```bash
python3 scenic/pycisTopic_NSC.py
python3 scenic/scenicplus_hecker-NSC.py --prepare-only
python3 scenic/run_scenic_NSC.py
```

- 第一步读取 `/data/work/scenic/atac/adata_atac_backup.h5ad` 与 `/data/work/scenic/celltype_final.csv`，写出 `cistopic_hecker_NSC.pkl`。保留 NSC、aNSC、neuroblast、EXC_GLU-8，筛选检出核数大于 50 的峰。拟合 20、30、40 个主题，迭代 500 次，8 个 CPU，按原设置选择 `models[1]`。
- 第二步读取原始 RNA H5AD、cisTopic 对象、GRCg6a 注释、两个 feather 数据库和鸡 motif 表。先在 `/data/work/scenic/scenicplus_hecker_NSC` 生成 `menr_rebuilt.pkl` 和 `scplus_obj.pkl`。`--prepare-only` 只运行到这里。无此选项时保留原脚本的额外 wrapper 调用，显式写出的对象名为 `wrapper_scplus_obj.pkl`。
- 第三步从第二步的 `scplus_obj.pkl` 开始。正式 `build_grn` 产生的集合为空时，默认原样报错停止。非空时，按原顺序运行 wrapper、保存 `final_scplus_obj.pkl`，再执行原有手工网络和六套探索分数。正式结果与手工网络须分别解释。

## 单独运行手工候选网络

```bash
python3 scenic/run_scenic_NSC.py --exploratory
```

这一入口同样从第二步的对象开始，保留 TF→基因、区域→基因及 `build_grn` 调用并打印正式结果数量。只在明确指定该入口时，跳过依赖正式非空结果的检查及后续 wrapper，转入原手工候选分支。运行依然需要有效的 motif、TF2G 和正相关 R2G 记录。没有放宽阈值或用候选集合替代正式输出。该分支的显式结果写在 `/data/work/scenic/scenicplus_results/exploratory/`。根目录绘图脚本不会自动读取这个目录。

- 图 4 对应的导出路径由 `filtered_AUCell_top_0_1` 分支产生。名称中的 AUC 是历史命名，代码计算候选基因在集合内部达到前 10% 秩截点的比例。此值容易受到并列秩影响，不能解读成标准 AUCell 活性。
- 保留六个探索分支及内部键 `notebook_scoring_alternatives`。旧代码导出的 `mean_by_celltype_chicken_OL.tsv` 使用本脚本的 NSC 对象，不能据文件名认定为独立 OL 分析。
- 依赖 `scenic_runtime.py`、`chicken_human_TF_list.py` 和 `chicken_tfs.txt`，请保持相邻位置。若 `/data/work/scenic/chicken_tfs.txt` 不存在，原辅助程序复制同目录附带的 TF 表。`chicken_human_TF_list.py` 单独执行会另行生成 TF 表并写入原目标，日常运行无需执行。
- `Rscript scenic/gtf_galGal6.R` 独立将 GTF 的基因行写到当前目录的 `chicken_gene_annotation.csv`，可供根目录 `atac.R` 的 CSV 注释入口使用。
