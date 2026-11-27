from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# ============================================================
# 1. File paths
# ============================================================

ROOT = Path(__file__).resolve().parent

DATA = ROOT / "data" / "raw" / "sleep_health_lifestyle.csv"
FIGURES = ROOT / "figures"
OUTPUT = ROOT / "results"

FIGURES.mkdir(parents=True, exist_ok=True)
OUTPUT.mkdir(parents=True, exist_ok=True)

Z_975 = 1.959963984540054


# ============================================================
# 2. Helper functions
# ============================================================

def normal_two_sided_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def format_p(p_value: float) -> str:
    if p_value < 0.001:
        return "<0.001"
    return f"{p_value:.4f}"


def group_label(name: str) -> str:
    return {
        "Short (<7h)": "Short sleep",
        "Recommended (7-8h)": "Recommended sleep",
        "Long (>8h)": "Long sleep",
    }.get(name, name)


def binom_pmf(n: int, k: int, p: float = 0.5) -> float:
    return math.comb(n, k) * (p ** k) * ((1 - p) ** (n - k))


def sign_test_two_sided(values: pd.Series, median0: float) -> dict:
    diffs = values.dropna() - median0
    positives = int((diffs > 0).sum())
    negatives = int((diffs < 0).sum())
    n = positives + negatives
    smaller = min(positives, negatives)

    p_value = min(
        1.0,
        2.0 * sum(binom_pmf(n, k, 0.5) for k in range(smaller + 1))
    )

    return {
        "n_non_ties": n,
        "positive": positives,
        "negative": negatives,
        "test_statistic": smaller,
        "p_value": p_value,
        "sample_median": float(values.median()),
        "null_median": median0,
    }


def mann_whitney(x: pd.Series, y: pd.Series) -> dict:
    x = pd.Series(x.dropna().to_numpy(dtype=float))
    y = pd.Series(y.dropna().to_numpy(dtype=float))

    n1, n2 = len(x), len(y)
    pooled = pd.concat([x, y], ignore_index=True)
    ranks = pooled.rank(method="average")

    rank_y = float(ranks.iloc[n1:].sum())
    u_y = rank_y - n2 * (n2 + 1) / 2

    mean_u = n1 * n2 / 2
    tie_counts = pooled.value_counts().to_numpy()
    tie_sum = float(np.sum(tie_counts ** 3 - tie_counts))
    n = n1 + n2

    var_u = n1 * n2 / 12 * ((n + 1) - tie_sum / (n * (n - 1)))
    z = (u_y - mean_u) / math.sqrt(var_u)

    pair_diffs = np.sort((y.to_numpy()[:, None] - x.to_numpy()[None, :]).ravel())
    hl = float(np.median(pair_diffs))

    m = len(pair_diffs)
    half_width = Z_975 * math.sqrt(var_u)
    low_idx = int(max(0, math.floor(m / 2 - half_width)))
    high_idx = int(min(m - 1, math.ceil(m / 2 + half_width)))

    return {
        "n_x": n1,
        "n_y": n2,
        "u_y": float(u_y),
        "z": float(z),
        "p_value": normal_two_sided_p(z),
        "median_x": float(x.median()),
        "median_y": float(y.median()),
        "hodges_lehmann_y_minus_x": hl,
        "hl_ci_low": float(pair_diffs[low_idx]),
        "hl_ci_high": float(pair_diffs[high_idx]),
        "hl_ci_level": 0.95,
        "u_variance_tie_corrected": float(var_u),
    }


def kruskal_wallis(groups: dict[str, pd.Series]) -> dict:
    clean_groups = {
        k: pd.Series(v.dropna().to_numpy(dtype=float))
        for k, v in groups.items()
    }

    values = pd.concat(clean_groups.values(), ignore_index=True)
    ranks = values.rank(method="average")

    ns = [len(v) for v in clean_groups.values()]
    rank_sums = {}
    start = 0
    h_terms = 0.0

    for (name, group), n_i in zip(clean_groups.items(), ns):
        r_sum = float(ranks.iloc[start:start + n_i].sum())
        rank_sums[name] = r_sum
        h_terms += r_sum ** 2 / n_i
        start += n_i

    n = int(sum(ns))
    h = 12 / (n * (n + 1)) * h_terms - 3 * (n + 1)

    tie_counts = values.value_counts().to_numpy()
    tie_correction = 1.0 - float(np.sum(tie_counts ** 3 - tie_counts)) / (n ** 3 - n)
    h_corrected = h / tie_correction

    df = len(clean_groups) - 1

    if df == 2:
        p_value = math.exp(-h_corrected / 2)
    else:
        z = ((h_corrected / df) ** (1 / 3) - (1 - 2 / (9 * df))) / math.sqrt(2 / (9 * df))
        p_value = 0.5 * math.erfc(z / math.sqrt(2))

    return {
        "groups": list(clean_groups.keys()),
        "n_by_group": {k: int(len(v)) for k, v in clean_groups.items()},
        "rank_sums": rank_sums,
        "h": float(h_corrected),
        "df": int(df),
        "p_value": float(p_value),
        "medians": {k: float(v.median()) for k, v in clean_groups.items()},
        "tie_correction": float(tie_correction),
    }


def holm_adjust(p_values: list[float]) -> list[float]:
    order = sorted(range(len(p_values)), key=lambda i: p_values[i])
    adjusted = [1.0] * len(p_values)
    running_max = 0.0
    m = len(p_values)

    for rank, idx in enumerate(order):
        value = min(1.0, p_values[idx] * (m - rank))
        running_max = max(running_max, value)
        adjusted[idx] = running_max

    return adjusted


def dunn_posthoc(groups: dict[str, pd.Series]) -> dict:
    clean_groups = {
        k: pd.Series(v.dropna().to_numpy(dtype=float))
        for k, v in groups.items()
    }

    values = pd.concat(clean_groups.values(), ignore_index=True)
    ranks = values.rank(method="average").to_numpy(dtype=float)

    n_total = len(values)
    tie_counts = values.value_counts().to_numpy()
    tie_correction = 1.0 - float(np.sum(tie_counts ** 3 - tie_counts)) / (n_total ** 3 - n_total)

    mean_ranks = {}
    start = 0

    for name, group in clean_groups.items():
        n_i = len(group)
        mean_ranks[name] = float(ranks[start:start + n_i].mean())
        start += n_i

    names = list(clean_groups.keys())
    comparisons = []
    p_values = []

    variance_factor = n_total * (n_total + 1) / 12 * tie_correction

    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            se = math.sqrt(
                variance_factor * (1 / len(clean_groups[a]) + 1 / len(clean_groups[b]))
            )
            z = (mean_ranks[a] - mean_ranks[b]) / se
            p_value = normal_two_sided_p(z)

            p_values.append(p_value)
            comparisons.append(
                {
                    "group_1": a,
                    "group_2": b,
                    "n_1": int(len(clean_groups[a])),
                    "n_2": int(len(clean_groups[b])),
                    "median_1": float(clean_groups[a].median()),
                    "median_2": float(clean_groups[b].median()),
                    "mean_rank_1": mean_ranks[a],
                    "mean_rank_2": mean_ranks[b],
                    "z": float(z),
                    "p_value": float(p_value),
                }
            )

    adjusted = holm_adjust(p_values)

    for row, p_adj in zip(comparisons, adjusted):
        row["holm_p_value"] = float(p_adj)

    return {
        "method": "Dunn pairwise rank comparisons with Holm adjustment",
        "tie_correction": float(tie_correction),
        "comparisons": comparisons,
    }


def spearman(x: pd.Series, y: pd.Series) -> dict:
    paired = pd.DataFrame({"x": x, "y": y}).dropna()

    rx = paired["x"].rank(method="average").to_numpy(dtype=float)
    ry = paired["y"].rank(method="average").to_numpy(dtype=float)

    rho = float(np.corrcoef(rx, ry)[0, 1])
    z = rho * math.sqrt(len(paired) - 1)

    return {
        "n": int(len(paired)),
        "rho": rho,
        "z_approx": float(z),
        "p_value": normal_two_sided_p(z),
    }


def fisher_exact_2x2(table: np.ndarray) -> dict:
    a, b = int(table[0, 0]), int(table[0, 1])
    c, d = int(table[1, 0]), int(table[1, 1])

    row1, row2 = a + b, c + d
    col1, col2 = a + c, b + d
    n = row1 + row2

    def prob(x: int) -> float:
        return math.comb(col1, x) * math.comb(col2, row1 - x) / math.comb(n, row1)

    lower = max(0, row1 - col2)
    upper = min(row1, col1)

    p_obs = prob(a)
    p_two = sum(
        prob(x)
        for x in range(lower, upper + 1)
        if prob(x) <= p_obs + 1e-15
    )

    odds_ratio = math.inf if b * c == 0 else (a * d) / (b * c)

    return {
        "table": [[a, b], [c, d]],
        "p_value": float(min(1.0, p_two)),
        "odds_ratio": float(odds_ratio),
    }


def gaussian_kde(values: np.ndarray, grid: np.ndarray) -> tuple[np.ndarray, float]:
    values = values[np.isfinite(values)]

    h = 1.06 * values.std(ddof=1) * (len(values) ** (-1 / 5))
    h = max(h, 1e-6)

    z = (grid[:, None] - values[None, :]) / h
    density = np.exp(-0.5 * z ** 2).sum(axis=1) / (
        len(values) * h * math.sqrt(2 * math.pi)
    )

    return density, h


def nw_smoother(x: np.ndarray, y: np.ndarray, grid: np.ndarray) -> tuple[np.ndarray, float]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    h = 1.06 * x.std(ddof=1) * (len(x) ** (-1 / 5))
    h = max(h, 1e-6)

    z = (grid[:, None] - x[None, :]) / h
    weights = np.exp(-0.5 * z ** 2)

    smooth = (weights @ y) / weights.sum(axis=1)

    return smooth, h


def make_figures(df: pd.DataFrame) -> tuple[dict[str, str], dict[str, float | str]]:
    fig_paths = {}
    bandwidths: dict[str, float | str] = {
        "rule": "Silverman's rule of thumb: h = 1.06 * sample standard deviation * n^(-1/5)"
    }

    plt.rcParams.update(
        {
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    numeric_cols = [
        ("Sleep Duration", "Sleep duration (hours)"),
        ("Stress Level", "Stress level (1-10)"),
        ("Physical Activity Level", "Physical activity level"),
        ("Daily Steps", "Daily steps"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(8.4, 5.8))

    for ax, (col, label) in zip(axes.flat, numeric_cols):
        ax.hist(df[col], bins=12, edgecolor="white")
        ax.set_title(label)
        ax.set_ylabel("Count")

    fig.tight_layout()
    path = FIGURES / "eda_histograms.png"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    fig_paths["eda_histograms"] = path.relative_to(ROOT).as_posix()

    ordered = ["Short (<7h)", "Recommended (7-8h)", "Long (>8h)"]
    data = [df.loc[df["sleep_category"] == cat, "Stress Level"] for cat in ordered]

    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    ax.boxplot(data, labels=["Short", "Recommended", "Long"], patch_artist=True)
    ax.set_ylabel("Stress level")
    ax.set_title("Stress level by sleep duration category")
    ax.grid(axis="y", alpha=0.25)

    path = FIGURES / "stress_by_sleep_category.png"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    fig_paths["stress_by_sleep_category"] = path.relative_to(ROOT).as_posix()

    disorder_order = ["No diagnosed disorder", "Insomnia", "Sleep Apnea"]
    data = [df.loc[df["sleep_disorder_clean"] == cat, "Stress Level"] for cat in disorder_order]

    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    ax.boxplot(data, labels=["None", "Insomnia", "Sleep apnea"], patch_artist=True)
    ax.set_ylabel("Stress level")
    ax.set_title("Stress level by sleep disorder status")
    ax.grid(axis="y", alpha=0.25)

    path = FIGURES / "stress_by_disorder.png"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    fig_paths["stress_by_disorder"] = path.relative_to(ROOT).as_posix()

    grid = np.linspace(
        df["Sleep Duration"].min() - 0.2,
        df["Sleep Duration"].max() + 0.2,
        240
    )

    density, h = gaussian_kde(df["Sleep Duration"].to_numpy(dtype=float), grid)
    bandwidths["kde_sleep_duration"] = float(h)

    fig, ax = plt.subplots(figsize=(7.5, 4.3))
    ax.hist(df["Sleep Duration"], bins=16, density=True, alpha=0.35, edgecolor="white")
    ax.plot(grid, density, linewidth=2.5)
    ax.set_xlabel("Sleep duration (hours)")
    ax.set_ylabel("Density")
    ax.set_title(f"Kernel density estimate of sleep duration, Gaussian h={h:.2f}")

    path = FIGURES / "kde_sleep_duration.png"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    fig_paths["kde_sleep_duration"] = path.relative_to(ROOT).as_posix()

    x = df["Physical Activity Level"].to_numpy(dtype=float)
    y = df["Stress Level"].to_numpy(dtype=float)
    grid = np.linspace(x.min(), x.max(), 240)

    smooth, h = nw_smoother(x, y, grid)
    bandwidths["nw_activity_stress"] = float(h)

    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    ax.scatter(x, y, alpha=0.4, s=22, edgecolor="none")
    ax.plot(grid, smooth, linewidth=2.8)
    ax.set_xlabel("Physical activity level")
    ax.set_ylabel("Stress level")
    ax.set_title(f"Nadaraya-Watson smoother: activity vs. stress, h={h:.2f}")
    ax.grid(alpha=0.22)

    path = FIGURES / "nw_activity_stress.png"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    fig_paths["nw_activity_stress"] = path.relative_to(ROOT).as_posix()

    corr_vars = [
        "Sleep Duration",
        "Quality of Sleep",
        "Physical Activity Level",
        "Stress Level",
        "Heart Rate",
        "Daily Steps",
    ]

    corr = pd.DataFrame(index=corr_vars, columns=corr_vars, dtype=float)

    for a in corr_vars:
        for b in corr_vars:
            corr.loc[a, b] = spearman(df[a], df[b])["rho"]

    fig, ax = plt.subplots(figsize=(7.2, 5.8))
    im = ax.imshow(corr.to_numpy(dtype=float), vmin=-1, vmax=1)

    ax.set_xticks(
        range(len(corr_vars)),
        labels=["Sleep", "Quality", "Activity", "Stress", "Heart", "Steps"],
        rotation=40,
        ha="right",
    )
    ax.set_yticks(
        range(len(corr_vars)),
        labels=["Sleep", "Quality", "Activity", "Stress", "Heart", "Steps"],
    )

    for i in range(len(corr_vars)):
        for j in range(len(corr_vars)):
            ax.text(j, i, f"{corr.iloc[i, j]:.2f}", ha="center", va="center", fontsize=8)

    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Spearman rho")
    ax.set_title("Rank correlation matrix")
    fig.tight_layout()

    path = FIGURES / "spearman_heatmap.png"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    fig_paths["spearman_heatmap"] = path.relative_to(ROOT).as_posix()

    return fig_paths, bandwidths


def write_csv_table(path: Path, rows: list[list[str]], header: list[str]) -> None:
    df_table = pd.DataFrame(rows, columns=header)
    df_table.to_csv(path, index=False, encoding="utf-8-sig")


# ============================================================
# 3. Main analysis
# ============================================================

df = pd.read_csv(DATA, keep_default_na=False)

df["sleep_disorder_clean"] = df["Sleep Disorder"].replace(
    {"None": "No diagnosed disorder", "": "No diagnosed disorder"}
)

df["has_sleep_disorder"] = df["sleep_disorder_clean"] != "No diagnosed disorder"

df["BMI Category"] = df["BMI Category"].replace({"Normal Weight": "Normal"})

df["sleep_category"] = pd.cut(
    df["Sleep Duration"],
    bins=[0, 7, 8, 24],
    labels=["Short (<7h)", "Recommended (7-8h)", "Long (>8h)"],
    right=False,
).astype(str)

df["high_stress"] = df["Stress Level"] >= 7

bp = df["Blood Pressure"].str.split("/", expand=True).astype(int)
df["Systolic BP"] = bp[0]
df["Diastolic BP"] = bp[1]

df.to_csv(OUTPUT / "cleaned_sleep_health_lifestyle.csv", index=False, encoding="utf-8-sig")


summary = {
    "n": int(len(df)),
    "age_min": int(df["Age"].min()),
    "age_max": int(df["Age"].max()),
    "female_n": int((df["Gender"] == "Female").sum()),
    "male_n": int((df["Gender"] == "Male").sum()),
    "sleep_median": float(df["Sleep Duration"].median()),
    "stress_median": float(df["Stress Level"].median()),
    "quality_median": float(df["Quality of Sleep"].median()),
}


desc_rows = []

for col in [
    "Sleep Duration",
    "Quality of Sleep",
    "Physical Activity Level",
    "Stress Level",
    "Heart Rate",
    "Daily Steps",
]:
    desc_rows.append(
        [
            col,
            f"{df[col].median():.2f}",
            f"{df[col].quantile(0.25):.2f}",
            f"{df[col].quantile(0.75):.2f}",
            f"{df[col].min():.2f}",
            f"{df[col].max():.2f}",
        ]
    )

write_csv_table(
    OUTPUT / "descriptive_table.csv",
    desc_rows,
    ["Variable", "Median", "Q1", "Q3", "Min", "Max"],
)


sign = sign_test_two_sided(df["Sleep Duration"], 7.0)

mw = mann_whitney(
    df.loc[~df["has_sleep_disorder"], "Stress Level"],
    df.loc[df["has_sleep_disorder"], "Stress Level"],
)

sleep_stress_groups = {
    cat: df.loc[df["sleep_category"] == cat, "Stress Level"]
    for cat in ["Short (<7h)", "Recommended (7-8h)", "Long (>8h)"]
}

kw = kruskal_wallis(sleep_stress_groups)
posthoc = dunn_posthoc(sleep_stress_groups)

corr_pairs = {
    "Sleep duration vs. stress": spearman(df["Sleep Duration"], df["Stress Level"]),
    "Sleep duration vs. quality": spearman(df["Sleep Duration"], df["Quality of Sleep"]),
    "Physical activity vs. stress": spearman(df["Physical Activity Level"], df["Stress Level"]),
    "Daily steps vs. stress": spearman(df["Daily Steps"], df["Stress Level"]),
    "Heart rate vs. stress": spearman(df["Heart Rate"], df["Stress Level"]),
}

fisher_table = pd.crosstab(
    df["has_sleep_disorder"],
    df["high_stress"]
).reindex(
    index=[True, False],
    columns=[True, False],
    fill_value=0,
)

fisher = fisher_exact_2x2(fisher_table.to_numpy())


method_rows = [
    [
        "Sign test",
        "Median sleep duration = 7h",
        f"S={sign['test_statistic']} ({sign['positive']} above, {sign['negative']} below)",
        format_p(sign["p_value"]),
        "Median differs from 7h" if sign["p_value"] < 0.05 else "No strong median shift",
    ],
    [
        "Wilcoxon rank-sum",
        "Stress: any sleep disorder vs. none",
        (
            f"U={mw['u_y']:.1f}, z={mw['z']:.2f}, "
            f"HL={mw['hodges_lehmann_y_minus_x']:.2f} "
            f"[{mw['hl_ci_low']:.2f}, {mw['hl_ci_high']:.2f}]"
        ),
        format_p(mw["p_value"]),
        (
            "Stress is higher with a sleep disorder"
            if mw["p_value"] < 0.05 and mw["hodges_lehmann_y_minus_x"] > 0
            else "No clear group difference"
        ),
    ],
    [
        "Kruskal-Wallis",
        "Stress across sleep-duration groups",
        f"H={kw['h']:.2f}, df={kw['df']}",
        format_p(kw["p_value"]),
        "At least one sleep group differs" if kw["p_value"] < 0.05 else "No clear group difference",
    ],
    [
        "Fisher exact",
        "High stress vs. sleep disorder",
        f"OR={fisher['odds_ratio']:.2f}",
        format_p(fisher["p_value"]),
        "Variables are associated" if fisher["p_value"] < 0.05 else "No clear association",
    ],
]

write_csv_table(
    OUTPUT / "statistical_results.csv",
    method_rows,
    ["Method", "Question", "Statistic", "p-value", "Plain conclusion"],
)


posthoc_rows = []

for row in posthoc["comparisons"]:
    direction_group = row["group_1"] if row["mean_rank_1"] > row["mean_rank_2"] else row["group_2"]
    direction = f"{group_label(direction_group)} higher"

    posthoc_rows.append(
        [
            f"{group_label(row['group_1'])} vs. {group_label(row['group_2'])}",
            f"{row['median_1']:.1f} vs. {row['median_2']:.1f}",
            f"{row['z']:.2f}",
            format_p(row["holm_p_value"]),
            direction,
        ]
    )

write_csv_table(
    OUTPUT / "posthoc_sleep_table.csv",
    posthoc_rows,
    ["Comparison", "Median stress", "z", "Holm p-value", "Rank direction"],
)


corr_rows = []

for name, result in corr_pairs.items():
    corr_rows.append(
        [
            name,
            f"{result['rho']:.3f}",
            f"{result['z_approx']:.2f}",
            format_p(result["p_value"]),
        ]
    )

write_csv_table(
    OUTPUT / "correlation_table.csv",
    corr_rows,
    ["Pair", "Spearman rho", "z approx.", "p-value"],
)


sleep_group_rows = []

for cat in ["Short (<7h)", "Recommended (7-8h)", "Long (>8h)"]:
    g = df[df["sleep_category"] == cat]

    sleep_group_rows.append(
        [
            group_label(cat),
            str(len(g)),
            f"{g['Stress Level'].median():.2f}",
            f"{g['Quality of Sleep'].median():.2f}",
        ]
    )

write_csv_table(
    OUTPUT / "sleep_group_table.csv",
    sleep_group_rows,
    ["Sleep group", "n", "Median stress", "Median quality"],
)


figures, bandwidths = make_figures(df)


tie_summary = {}

for col in ["Stress Level", "Sleep Duration", "Physical Activity Level", "Daily Steps"]:
    counts = df[col].value_counts()

    tie_summary[col] = {
        "distinct_values": int(len(counts)),
        "observations_in_tied_values": int(counts[counts > 1].sum()),
        "largest_tie_count": int(counts.max()),
    }


results = {
    "source_url": "https://github.com/Muhanad-husn/Sleep-Health-and-Lifestyle/blob/main/data.csv",
    "summary": summary,
    "sign_test": sign,
    "mann_whitney": mw,
    "kruskal_wallis": kw,
    "posthoc_sleep_groups": posthoc,
    "spearman": corr_pairs,
    "fisher_exact": fisher,
    "figures": figures,
    "bandwidths": bandwidths,
    "tie_summary": tie_summary,
    "category_counts": {
        "sleep_category": df["sleep_category"].value_counts().to_dict(),
        "sleep_disorder": df["sleep_disorder_clean"].value_counts().to_dict(),
        "bmi": df["BMI Category"].value_counts().to_dict(),
    },
}

with open(OUTPUT / "results.json", "w", encoding="utf-8") as f:
    json.dump(results, f, indent=2, ensure_ascii=False)


# ============================================================
# 4. Print main results
# ============================================================

print("Analysis completed successfully.")
print()
print("Data file:")
print(DATA)
print()
print("Output folder:")
print(OUTPUT)
print()
print("Figures folder:")
print(FIGURES)
print()
print("Summary:")
print(json.dumps(summary, indent=2, ensure_ascii=False))
print()
print("Main statistical results:")
print(pd.DataFrame(method_rows, columns=["Method", "Question", "Statistic", "p-value", "Plain conclusion"]))
print()
print("Post-hoc comparisons:")
print(pd.DataFrame(posthoc_rows, columns=["Comparison", "Median stress", "z", "Holm p-value", "Rank direction"]))
print()
print("Spearman correlations:")
print(pd.DataFrame(corr_rows, columns=["Pair", "Spearman rho", "z approx.", "p-value"]))
