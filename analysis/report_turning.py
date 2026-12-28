import csv
from decimal import ROUND_HALF_UP
from decimal import Decimal as D
from pathlib import Path
from statistics import mean, median, stdev


def fmt(value, places=1):
    if value.is_infinite():
        return r"$\infty$"
    return str(value.quantize(D("0.1") ** places, rounding=ROUND_HALF_UP))


with Path("data/profile_turning.csv").open() as stream:
    rows = list(csv.DictReader(stream))
assert len(rows) == 14 * 24
table = [
    r"""\begin{table}[!htbp]
\tblcaption{Nominal 95\% intervals for $\theta$ near a turning point and with little information from the remaining variants. We used 24 new architectures, 1000 paired draws per retained set and 200 independent controls per draw to estimate $\rho=0.5$. The leading variant carries the indicated percentage of $\Psi$ and has absolute standardized strength $t$. Here $r$ is the ratio of the second root to the first at the true slope. A dash denotes the original effects.}{%
\begin{minipage}{\linewidth}\centering
\fontsize{10}{11.5}\selectfont\setlength{\tabcolsep}{1.5pt}%
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rrr*{9}{r}@{}}
\multicolumn{12}{@{}l}{\textit{A. Varying the separation of the two roots}}\\
\toprule
& & & \multicolumn{4}{c}{Coverage (\%)} & & \multicolumn{2}{c}{Median width} & \multicolumn{2}{c}{Width (95th)}\\
\cmidrule(lr){4-7}\cmidrule(lr){9-10}\cmidrule(l){11-12}
Share (\%) & $t$ & $r$ & Hybrid & Central & Orig. & Ref. & SE & Orig. & Ref. & Orig. & Ref.\\
\midrule"""
]
for i in range(1, 15):
    rr = [r for r in rows if int(r["scenario"]) == i]
    assert len(rr) == 24 and {int(r["background"]) for r in rr} == set(range(1, 25))
    assert all(
        r["nrep"] == "1000" and r["profile_used"] == "1" and r["rho"] == "0.5"
        for r in rr
    )
    assert all(r["noisy"] == ("TRUE" if i > 10 else "FALSE") for r in rr)

    def values(k, records=rr):
        return [D(r[k]) for r in records]

    def pct(k, n=1):
        return fmt(100 * mean(values(k)), n)

    def widths(k):
        return [
            fmt(median(values(k + "_width_" + name)), 3)
            for name in ("profile", "refined")
        ]

    for row in rr:
        assert abs(
            D(row["refined"])
            - D(row["profile"])
            - D(row["refined_gain"])
            + D(row["refined_loss"])
        ) < D("1e-10")
        assert D(row["profile_unbounded"]) >= D(row["refined_unbounded"])
        if row["ratio"] != "NA":
            assert abs(
                abs(D(row["ratio"]) - 1) * D(row["strength"]) - D(row["root_gap"])
            ) < D("1e-9")
    diffs = [(a - b) * 100 for a, b in zip(values("refined"), values("profile"))]
    se = fmt(stdev(diffs) / D(24).sqrt(), 2)
    t = rr[0]["strength"]
    r = rr[0]["ratio"].replace("NA", "---")
    share = fmt(mean(values("share")) * 100, 1).removesuffix(".0")
    if i == 11:
        table.append(r"""\bottomrule
\end{tabular*}
\par\medskip
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rr*{10}{r}@{}}
\multicolumn{12}{@{}l}{\textit{B. Less precise remaining denominator at a 99.5\% share}}\\
\toprule
& & \multicolumn{3}{c}{Coverage (\%)} & & \multicolumn{2}{c}{Median width} & \multicolumn{2}{c}{Width (95th)} &\multicolumn{2}{c}{Unbounded (\%)}\\
\cmidrule(lr){3-5}\cmidrule(lr){7-8}\cmidrule(lr){9-10}\cmidrule(l){11-12}
$t$ & $r$ & Orig. & Total & Ref. & SE & Orig. & Ref. & Orig. & Ref. & Orig. & Ref.\\
\midrule""")
    if i in (5, 9, 13):
        table.append(r"\addlinespace")
    if i <= 10:
        assert max(values("profile_unbounded")) == 0
        line = (
            [share, t, r]
            + [pct(name) for name in ("hybrid", "central", "profile", "refined")]
            + [se]
        )
    else:
        line = (
            [t, r] + [pct(name) for name in ("profile", "total_only", "refined")] + [se]
        )
    line += widths("median") + widths("p95")
    if i > 10:
        line += [pct(k + "_unbounded", 2) for k in ("profile", "refined")]
    assert len(line) == 12
    table.append(" & ".join(line) + r"\\")
    print(
        i,
        "change",
        fmt(mean(diffs), 2),
        "SE",
        se,
        "wider by >10%, >25% on paired finite draws",
        *(
            fmt(100 * sum(values(k)) / sum(values("jointly_bounded")), 2)
            for k in ("wider10", "wider25")
        ),
    )
table.append(r"""\bottomrule
\end{tabular*}
\par\smallskip\raggedright\fontsize{9}{11}\selectfont
Orig. and Ref. denote the original and refined profile intervals. Central fixes the exposure tail probabilities (Table S9B). Total changes only the denominator check. SE is the standard error of the paired coverage difference (Ref. minus Orig.) in percentage points across architectures. Coverage and unbounded percentages are means. Widths summarize the median or 95th percentile within each architecture. We report the median across architectures and count unbounded intervals as infinite. All profile intervals in A were bounded. In B we increased outcome precision for 16 null variants, leaving the population projection and information unchanged.
\end{minipage}}
\end{table}""")
Path("table-turning.tex").write_text("\n".join(table) + "\n")
