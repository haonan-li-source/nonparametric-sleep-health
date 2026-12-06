[English](README.md) | [简体中文](README.zh-CN.md)

# 睡眠、压力与生活方式的非参数分析

[阅读英文原始报告](https://haonan-li-source.github.io/lihaonan.github.io/assets/papers/sleep-health-course-report.pdf)

该两人课程项目使用分布无关方法分析睡眠时长、压力、身体活动、睡眠障碍及相关生活方式变量。项目结合正式检验、效应估计、校正后的事后比较、秩相关、核密度估计和非参数平滑。

![不同睡眠障碍状态下的压力水平](figures/stress_by_disorder.png)

## 数据与方法

样本包含 374 条观测，其中女性 185 人、男性 189 人。

- 中位数假设的精确双侧符号检验。
- Mann-Whitney 检验与 Hodges-Lehmann 位置差估计。
- Kruskal-Wallis 检验及 Holm 校正的 Dunn 比较。
- Spearman 秩相关。
- 分类变量关联的 Fisher 精确检验。
- Gaussian 核密度估计。
- Nadaraya-Watson 平滑。

![身体活动与压力的 Nadaraya-Watson 平滑结果](figures/nw_activity_stress.png)

该平滑结果仅用于探索潜在的非线性关系，不被解释为因果关系或严格单调效应；这一边界对有序结局与横截面数据尤其重要。

## 主要结果

- **睡眠时长中位数为 7.2 小时**；精确符号检验 `p = 0.0011`。
- 有无睡眠障碍两组的压力水平存在差异（`p = 0.0025`），**Hodges-Lehmann 位置差估计为 +1 个压力等级**。
- 三类睡眠障碍状态的睡眠时长存在差异（**Kruskal-Wallis `H = 248.39`，`p < 0.001`**）。
- 高压力与睡眠障碍状态相关（**Fisher 比值比 6.01，`p < 0.001`**）。
- 睡眠时长与压力呈**较强负秩相关（Spearman `ρ = -0.811`）**。

![Spearman 秩相关矩阵](figures/spearman_heatmap.png)

**结果显示，在该观察性样本中，较短睡眠和已诊断睡眠障碍与更高压力相关；**项目不把这些关联解释为因果关系。

## 项目材料

- [最终演示文稿](presentation/slides.pptx)
- [演示文稿预览图](presentation/contact-sheet.png)

| 路径 | 内容 |
|---|---|
| `analysis.py` | 重新生成清洗数据、统计结果和图表的可复现分析脚本 |
| `figures/` | 主要探索性与推断性图表 |
| `results/` | 机器可读的 JSON 与 CSV 结果表 |
| `report/` | 完整 17 页项目报告 |
| `presentation/` | 最终演示文稿与预览图 |
| `data/` | 第三方源数据的下载地址、文件名与许可说明 |

## 复现

1. 按 [`data/README.md`](data/README.md) 获取源 CSV。
2. 保存为 `data/raw/sleep_health_lifestyle.csv`。
3. 运行：

```bash
python -m pip install -r requirements.txt
python analysis.py
```

脚本使用仓库相对路径重新生成清洗后的分析表、结果文件和图表。

## 团队署名

本项目由两人协作完成，原始报告与演示文稿保留完整作者署名；仓库将分析呈现为团队成果，不把每项结果单独归于某一成员。

## 数据范围

分析使用 [`data/README.md`](data/README.md) 中链接的第三方数据，并注明所需文件名与本地目录结构。

