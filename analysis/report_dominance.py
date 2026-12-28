import csv
import math
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path
from statistics import mean, median, stdev


def load(name):
    with Path("data", name + ".csv").open() as file:
        return list(csv.DictReader(file))


def fmt(x, digits=1):
    if math.isinf(x):
        return r"$\infty$"
    return str(
        Decimal(f"{x:.10f}").quantize(
            Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP
        )
    )


def flagged(d):
    [r] = [
        row
        for row in d
        if (row["architecture"], row["log_sd"], row["selection"], row["rho"])
        == ("43", "0.85", "fixed", "0.5")
    ]
    return r


def fraction(x):
    if 0 < x < 0.0005:
        return r"$<0.05$"
    if 0.9995 < x < 1:
        return r"$>99.95$"
    return fmt(100 * x)


def line(values):
    table.append(" & ".join(values) + r"\\")


prior = load("dominance_replay")
assert len(prior) == 48 * 8
old = flagged(prior)
old_f = flagged(load("finite_overlap"))
assert old_f["rms"] == old["rms"] == "0.794"
assert old_f["rms_unbounded"] == old["rms_unbounded"] == "1"
assert old["nrep"] == old_f["nrep"] == "1000"
[rep] = load("dominance_fixed")
assert rep["nrep"] == "10000" and rep["selected"] == "317"
assert abs(float(old_f["largest_share"]) - float(rep["share"])) < 1e-12
grid = load("dominance_grid")
assert len(grid) == 24 * 8
for r in prior + [rep] + grid:
    assert (
        abs(float(r["hybrid"]) - float(r["rms"]) - float(r["gain"]) + float(r["loss"]))
        < 1e-10
    )
for r in [rep] + grid:
    assert float(r["finite"]) == 1
    for method in ("hybrid", "finite", "rms", "brivw", "plain", "no_gate"):
        assert float(r["p95_width_" + method]) >= float(r["median_width_" + method]) > 0

table = [
    r"""\begin{table}[!htbp]
\tblcaption{When one variant dominates. Panel A compares nominal 95\% intervals for the same fixed projection on the original and new draws. Panels B and C use 24 new architectures with 1000 draws each per setting. Share is the percentage of $\Psi$ carried by the designated variant and $t=|\gamma_k|/\sigma_{Xk}$. All methods use the same draws. Widths are medians in A and medians of the 24 within-architecture medians in C. Unbounded sets have infinite width.}{%
\begin{minipage}{\linewidth}\centering
\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{@{}l*{6}{r}@{}}
\multicolumn{7}{@{}l}{\textit{A. Original retained set (90.6\% share, $t=14.15$, $\rho=0.5$)}}\\
\toprule
&\multicolumn{3}{c}{Original 1000 draws}&\multicolumn{3}{c}{New 10\,000 draws}\\
\cmidrule(lr){2-4}\cmidrule(l){5-7}
Method & Cover (\%) & Unbd (\%) & Width & Cover (\%) & Unbd (\%) & Width\\
\midrule"""
]
for key, label in (
    ("brivw", "BRIVW Wald"),
    ("rms", "RMS"),
    ("plain", r"Moment$^\dagger$"),
    ("no_gate", r"RMS$^\dagger$"),
    ("hybrid", "Hybrid"),
    ("finite", "Finite"),
):
    src = old_f if key == "finite" else old
    ub = float(src[key + "_unbounded"])
    original = [
        fraction(float(src[key])),
        fraction(ub),
        fmt(float(src["median_width_" + key]), 3),
    ]
    line(
        [label]
        + original
        + [
            fraction(float(rep[key])),
            fraction(float(rep["unbounded_" + key])),
            fmt(float(rep["median_width_" + key]), 3),
        ]
    )

table.append(r"""\bottomrule
\end{tabular}
\par\medskip
\begin{tabular}{@{}rrr*{6}{r}@{}}
\multicolumn{9}{@{}l}{\textit{B. Mean coverage (\%) across architectures}}\\
\toprule
Share & $t$ & $\rho$ & BRIVW & RMS & Moment$^\dagger$ & RMS$^\dagger$ & Hybrid & SE\\
\midrule""")
for panel in ("coverage", "width"):
    if panel == "width":
        table.append(r"""\bottomrule
\end{tabular}
\par\medskip
\begin{tabular}{@{}rrr*{7}{r}@{}}
\multicolumn{10}{@{}l}{\textit{C. Width and frequency of unbounded sets}}\\
\toprule
& & & \multicolumn{5}{c}{Width} & \multicolumn{2}{c}{Unbounded (\%)}\\
\cmidrule(lr){4-8}\cmidrule(l){9-10}
Share & $t$ & $\rho$ & BRIVW & Moment$^\dagger$ & RMS$^\dagger$ & Hybrid & Finite & RMS & Hybrid\\
\midrule""")
    for i in (1, 2, 3, 4, 5, 6, 7, 8):
        cells = [r for r in grid if int(r["scenario"]) == i]
        assert {int(r["background"]) for r in cells} == set(range(1, 25)) and len(
            cells
        ) == 24
        assert all(int(r["nrep"]) == 1000 for r in cells)
        for k in ("share", "strength", "rho"):
            assert (
                max(float(r[k]) for r in cells) - min(float(r[k]) for r in cells)
                < 1e-10
            )
        first = cells[0]
        design = [
            fmt(100 * float(first["share"]), 0),
            fmt(float(first["strength"]), 0),
            "$" + first["rho"] + "$",
        ]

        def values(k, records=cells):
            return [float(r[k]) for r in records]

        if i in (5, 7):
            table.append(r"\addlinespace")
        if panel == "coverage":
            line(
                design
                + [
                    fraction(mean(values(k)))
                    for k in ("brivw", "rms", "plain", "no_gate", "hybrid")
                ]
                + [fmt(100 * stdev(values("hybrid")) / math.sqrt(len(cells)), 2)]
            )
        else:
            assert math.isinf(median(values("median_width_rms")))
            line(
                design
                + [
                    fmt(median(values("median_width_" + k)), 3)
                    for k in ("brivw", "plain", "no_gate", "hybrid", "finite")
                ]
                + [fraction(mean(values("unbounded_" + k))) for k in ("rms", "hybrid")]
            )
table.append(r"""\bottomrule
\end{tabular}
\par\smallskip\raggedright
$^\dagger$ The two diagnostic intervals omit the bounded-score requirement and keep all other checks. Unbd denotes unbounded. SE is the standard error of mean hybrid coverage in percentage points across architectures. Finite uses a 99\% correlation range and covered every projection. The median width of RMS was infinite in every row of C.
\end{minipage}}
\end{table}""")


full = "\n".join(table) + "\n"
details = Path("output") / "details"
details.mkdir(parents=True, exist_ok=True)
(details / "dominance-grid.tex").write_text(full)
start = full.index(r"\begin{tabular}")
end = full.index(r"\end{tabular}", start) + len(r"\end{tabular}")
panel = full[start:end]
panel = panel.replace(
    r"\begin{tabular}{@{}", r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}"
)
panel = panel.replace(r"\end{tabular}", r"\end{tabular*}")
panel = panel.replace("Cover (", "Coverage (").replace("Unbd (", "Unbounded (")
Path("table-dominance.tex").write_text(panel + "\n")
