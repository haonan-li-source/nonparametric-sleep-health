[English](README.md) | [简体中文](README.zh-CN.md)

# Nonparametric Analysis of Sleep, Stress, and Lifestyle

This two-person course project uses distribution-free methods to examine sleep duration, stress, physical activity, sleep disorders, and related lifestyle measures. It combines formal tests with effect estimates, adjusted post-hoc comparisons, rank correlations, kernel density estimation, and nonparametric smoothing.

![Stress level by sleep-duration category](figures/stress_by_sleep_category.png)

## Data and methods

The analysis contains 374 observations: 185 female and 189 male participants.

- Exact two-sided sign test for a median hypothesis.
- Mann-Whitney comparison with a Hodges-Lehmann location-shift estimate.
- Kruskal-Wallis test followed by Dunn comparisons with Holm adjustment.
- Spearman rank correlations.
- Fisher exact test for categorical association.
- Gaussian kernel density estimation.
- Nadaraya-Watson smoothing.

The results indicate that shorter sleep and diagnosed sleep disorders are associated with higher stress in this observational sample. The project does not interpret these associations as causal effects.

## Repository guide

```text
analysis.py    reproducible analysis
figures/       selected exploratory and inferential figures
results/       JSON and CSV result tables
report/        17-page project report
presentation/  final slides and contact sheet
data/          download and licensing notes
```

## Reproduce the analysis

1. Obtain the source CSV using [`data/README.md`](data/README.md).
2. Save it as `data/raw/sleep_health_lifestyle.csv`.
3. Run:

```bash
python -m pip install -r requirements.txt
python analysis.py
```

The script regenerates the cleaned analysis table, result files, and figures using repository-relative paths.

## Team attribution

The report is co-authored by Zhuofan Zhan and Haonan Li. The course archive does not contain an agreed task-by-task attribution, so the repository presents the work as a team project rather than assigning every analysis to one author.

## Data scope

The source dataset is hosted by a third party and is not redistributed because its reuse license is unclear. The repository includes access instructions instead.

