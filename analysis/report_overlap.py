import csv
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path
from statistics import mean, median, stdev


def read(name):
    with Path("data", name + ".csv").open() as f:
        return list(csv.DictReader(f))


def show(value, digits=1):
    return str(
        Decimal(f"{value:.10f}").quantize(
            Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP
        )
    )


def sub(data, h, s, r):
    z = [
        a
        for a in data
        if float(a["log_sd"]) == h and a["selection"] == s and float(a["rho"]) == r
    ]
    assert len(z) == 48 and {int(a["nrep"]) for a in z} == {1000}
    return z


def line(names, cells, fields, widths, se=False):
    def percent(k):
        p = 100 * mean(float(a[k]) for a in cells)
        if 99.95 <= p < 100:
            return r"$>99.9$"
        if 0 < p < 0.05:
            return r"$<0.1$"
        return show(p)

    values = [percent(k) for k in fields.split()]
    if se:
        values.append(
            show(
                100
                * stdev(float(a["estimated_rms"]) for a in cells)
                / len(cells) ** 0.5,
                2,
            )
        )
    values.extend(
        show(median(float(a["median_width_" + k]) for a in cells), 3)
        for k in widths.split()
    )
    out.append(" & ".join(names + values) + r"\\")


a, b, c = read("overlap_checks"), read("joint_confirmation"), read("finite_overlap")
assert len(a) == 8 and all(z["nrep"] == "5000" for z in a)
assert len(b) == 384 and len(c) == 192
out = [
    r"""\begin{table}[!htbp]
\tblcaption{Nominal 95\% inference with correlated errors. Entries are coverage (\%) of $\theta$ unless labeled otherwise. Raw is the ordinary moment procedure ignoring overlap. BRIVW uses its published Wald variance with the same estimated correlation. Known and Plug use RMS with the true correlation or the estimate treated as fixed. Adjusted Moment and RMS account for calibration uncertainty. Panel A uses 5000 draws per row and $\pi$ is the fraction of nonnull variants with direct effects. Panels B and C use 48 architectures with 1000 draws each. Widths are medians in A and medians of the architecture medians in B and C, with unbounded sets counted as infinite.}{%
\begin{minipage}{\linewidth}\centering
\fontsize{10}{11.5}\selectfont\setlength{\tabcolsep}{1.5pt}%
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l*{10}{r}@{}}
\multicolumn{11}{@{}l}{\textit{A. Overlap and direct effects}}\\
\toprule
& & & \multicolumn{5}{c}{Coverage of $\theta$ (\%)} & $\beta^\star$ (\%) & \multicolumn{2}{c}{Median width}\\
\cmidrule(lr){4-8}\cmidrule(lr){9-9}\cmidrule(l){10-11}
Design & $\rho$ & $\pi$ & Raw & BRIVW & Known & Plug & RMS & RMS & BRIVW & RMS\\
\midrule"""
]
for i, z in enumerate(a):
    if i == 4:
        out.append(r"\addlinespace")
    line(
        [z["design"], z["rho"], z["invalid_fraction"]],
        [z],
        "raw brivw_estimated known_rms plugin_rms estimated_rms estimated_rms_causal",
        "brivw_estimated estimated_rms",
    )
out.append(r"""\bottomrule
\end{tabular*}
\par\medskip
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l*{10}{r}@{}}
\multicolumn{11}{@{}l}{\textit{B. Unequal precision at $N_Y/N_X=4$ with log standard deviation $h$}}\\
\toprule
& & & \multicolumn{5}{c}{Coverage of $\theta$ (\%)} & SE & \multicolumn{2}{c}{Median width}\\
\cmidrule(lr){4-8}\cmidrule(lr){9-9}\cmidrule(l){10-11}
Selection & $h$ & $\rho$ & Raw & BRIVW & Known & Moment & RMS & RMS & BRIVW & RMS\\
\midrule""")
for h in (0.6, 0.85):
    if h > 0.6:
        out.append(r"\addlinespace")
    for s, r in [("random", -0.3), ("random", 0), ("random", 0.5), ("fixed", 0.5)]:
        line(
            [
                "Fresh" if s == "random" else "Fixed",
                show(h, 2),
                str(r) if r >= 0 else "$-0.3$",
            ],
            sub(b, h, s, r),
            "raw brivw_estimated known_rms estimated_moment estimated_rms",
            "brivw_estimated estimated_rms",
            True,
        )
out.append(r"""\bottomrule
\end{tabular*}
\par\medskip
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lr*{8}{r}@{}}
\multicolumn{10}{@{}l}{\textit{C. Finite-sample check for the same draws at $\rho=0.5$}}\\
\toprule
& & \multicolumn{2}{c}{Coverage (\%)} & \multicolumn{3}{c}{Unbounded (\%)} & \multicolumn{3}{c}{Median width}\\
\cmidrule(lr){3-4}\cmidrule(lr){5-7}\cmidrule(l){8-10}
Selection & $h$ & Point & Range & RMS & Point & Range & RMS & Point & Range\\
\midrule""")
for h in (0.6, 0.85):
    for s in ("random", "fixed"):
        line(
            ["Fresh" if s == "random" else "Fixed", show(h, 2)],
            sub(c, h, s, 0.5),
            "known finite rms_unbounded known_unbounded finite_unbounded",
            "rms known finite",
        )
out.append(r"""\bottomrule
\end{tabular*}
\par\smallskip\raggedright\fontsize{9}{11}\selectfont
SE is the standard error of mean RMS coverage in percentage points across architectures. Point uses the true $\rho$. Range uses an independent 99\% confidence range. RMS includes its full-score fallback.
\end{minipage}}
\end{table}""")
Path("table-overlap.tex").write_text("\n".join(out) + "\n")
