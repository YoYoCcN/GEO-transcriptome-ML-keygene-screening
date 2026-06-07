# Mech.Learn_中文详细注释版 使用说明

这个文件是在原始 Mech.Learn.R 基础上增加中文新手注释后的版本。

## 重要说明

- 原始 R 代码行没有被修改。
- 新增内容均为以 `#` 开头的中文注释。
- 因此该文件可以像原始脚本一样直接运行。

## 运行前准备

1. 安装 R 和 RStudio。
2. 将 `Mech.Learn_中文详细注释版.R` 与候选基因文件放在同一文件夹。
3. 候选基因文件推荐命名为：
   - `Networkgenes.txt`
   - 或 `NetworkToxicology_intersection_genes.txt`
4. 候选基因文件格式为一列基因名，无表头。

## 运行方式

在 RStudio 中打开 `Mech.Learn_中文详细注释版.R`，点击 Source 运行。

第一次运行会自动安装部分 R 包，可能需要较长时间。

## 结果位置

结果会输出到脚本中 `OUTPUT_DIR` 指定的文件夹：

`GEO_FH_baseline_GSE6054_GSE192709_external_GSE11393_ML_results`

## 解释提醒

该脚本适合用于候选关键基因筛选和机器学习优先级排序。由于 GEO 数据集样本量较小，模型 AUC 和关键基因结果需要结合外部验证、机制实验和生物学证据谨慎解释。
