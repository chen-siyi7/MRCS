import csv
from decimal import ROUND_HALF_UP, Decimal
from math import isinf, sqrt
from pathlib import Path
from statistics import mean, median, stdev


def read(name):
    with Path("data", name + ".csv").open() as source:
        return list(csv.DictReader(source))


def fmt(v, n=1):
    if isinf(v):
        return r"$\infty$"
    return str(
        Decimal(f"{v:.10f}").quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP)
    )


def cell(d, i):
    rows = [r for r in d if int(r["scenario"]) == i]
    assert len(rows) == 24 and {int(r["background"]) for r in rows} == set(range(1, 25))
    assert all(r["nrep"] == "1000" for r in rows)
    return rows


def series(d, k):
    return [float(r[k]) for r in d]


def pct(d, k):
    return fmt(100 * mean(series(d, k)))


def width(d, k):
    return fmt(median(series(d, "median_width_" + k)), 3)


def unbounded(d, k):
    key = k + "_unbounded" if k in ("central", "profile") else "unbounded_" + k
    return fmt(100 * mean(series(d, key)), 2)


def line(x):
    table.append(" & ".join(x) + r"\\")


original, new = read("profile_replay"), read("profile_new")
assert len(original) == 192 and len(new) == 264
for row in original + new:
    assert (
        abs(
            float(row["profile"])
            - float(row["hybrid"])
            - float(row["profile_gain"])
            + float(row["profile_loss"])
        )
        < 1e-10
    )
    assert (
        float(row["median_width_profile"]) <= float(row["median_width_central"]) + 1e-9
    )
d0, d1 = cell(original, 5), cell(new, 3)
for row in d0 + d1:
    assert float(row["profile_used"]) == 1
    assert abs(float(row["share"]) - 0.9) < 1e-10
    assert abs(float(row["strength"]) - 3) < 1e-10
    assert float(row["rho"]) == 0.5
table = [
    r"""\begin{table}[!htbp]
\tblcaption{Coverage and width when one variant dominates. Panel A uses the original 24 architectures from Table S9A and 24 new ones. The leading variant carries 90\% of $\Psi$, its exposure association is three standard errors from zero and $\rho=0.5$. Each comparison uses 1000 paired draws per fixed set. We estimated $\rho$ from 200 independent null variants in each draw. Coverage of $\theta$ and the percentage of unbounded sets are averages across architectures. Width is the median of the 24 within-architecture medians, counting unbounded sets as infinite.}{%
\begin{minipage}{\linewidth}\centering
\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{@{}l*{6}{r}@{}}
\multicolumn{7}{@{}l}{\textit{A. Nominal 95\% intervals with a weak leading association}}\\
\toprule
&\multicolumn{3}{c}{Original architectures}&\multicolumn{3}{c}{New architectures}\\
\cmidrule(lr){2-4}\cmidrule(l){5-7}
Method & Cover (\%) & Unbd (\%) & Width & Cover (\%) & Unbd (\%) & Width\\
\midrule"""
]
for k, label in [
    ("brivw", "BRIVW Wald"),
    ("rms", "RMS"),
    ("plain", r"Moment$^\dagger$"),
    ("no_gate", r"RMS$^\dagger$"),
    ("hybrid", "Hybrid"),
    ("central", "Central"),
    ("profile", "Profile"),
    ("finite", "Finite"),
]:
    vals = [label]
    for d in (d0, d1):
        vals.extend([pct(d, k), unbounded(d, k), width(d, k)])
    line(vals)
table.append(r"""\bottomrule
\end{tabular}
\par\medskip
\begin{tabular}{@{}rrr*{7}{r}@{}}
\multicolumn{10}{@{}l}{\textit{B. Varying strength, share and correlation on the new architectures}}\\
\toprule
& & &\multicolumn{3}{c}{Coverage (\%)} & &\multicolumn{3}{c}{Width}\\
\cmidrule(lr){4-6}\cmidrule(l){8-10}
Share & $t$ & $\rho$ & Hybrid & Central & Profile & SE & Hybrid & Central & Profile\\
\midrule""")
for i in range(1, 12):
    if i in (8, 10):
        table.append(r"\addlinespace")
    d = cell(new, i)
    assert all(float(r["profile_unbounded"]) == 0 for r in d)
    for k in ("share", "strength", "rho"):
        assert max(series(d, k)) - min(series(d, k)) < 1e-10
    head = [
        fmt(100 * float(d[0]["share"]), 0),
        fmt(float(d[0]["strength"]), 0),
        "$" + d[0]["rho"] + "$",
    ]
    methods = ("hybrid", "central", "profile")
    line(
        head
        + [pct(d, k) for k in methods]
        + [fmt(100 * stdev(series(d, "profile")) / sqrt(24), 2)]
        + [width(d, k) for k in methods]
    )
table.append(r"""\bottomrule
\end{tabular}
\par\smallskip\raggedright
$^\dagger$ These intervals relax the bounded-score requirement as in Table S9A. Central uses $p(u)=a/2$. Profile accounts for two strengths giving the same slope (Section S1). Both retain the hybrid unless $|S|\ge3$ and $w_k\sigma_{Xk}^2>\sum_{j\ne k}w_j\sigma_{Xj}^2$ for some $k$. Finite uses the independent correlation range. Unbd denotes unbounded. In B, share is the percentage of $\Psi$, $t=|\gamma_k|/\sigma_{Xk}$ for the designated variant and SE is the standard error of mean profile coverage across architectures in percentage points. At $t=14$ both rules retained the hybrid in 12 of 24 architectures. All profile intervals in B were bounded.
\end{minipage}}
\end{table}""")


full = "\n".join(table) + "\n"
details = Path("output") / "details"
details.mkdir(parents=True, exist_ok=True)
(details / "profile-grid.tex").write_text(full)
start = full.index(r"\begin{tabular}")
end = full.index(r"\end{tabular}", start) + len(r"\end{tabular}")
panel = full[start:end]
panel = panel.replace(
    "A. Nominal 95\\% intervals with a weak leading association",
    r"B. Weak association (90\% share, $t=3$, $\rho=0.5$)",
)
panel = panel.replace(
    r"\begin{tabular}{@{}", r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}"
)
panel = panel.replace(r"\end{tabular}", r"\end{tabular*}")
panel = panel.replace("Cover (", "Coverage (").replace("Unbd (", "Unbounded (")
Path("table-profile.tex").write_text(panel + "\n")
for label, d in [("original", d0), ("new", d1)]:
    gain = [100 * (p - h) for p, h in zip(series(d, "profile"), series(d, "hybrid"))]
    print(label, "paired gain in points", mean(gain), "SE", stdev(gain) / sqrt(24))
