import csv, sys, random
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
cur = list(csv.DictReader(open("results/curve.csv"))); pts = list(csv.DictReader(open("results/draws.csv")))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True, constrained_layout=True)
random.seed(1); B, V = "#0072B2", "#D55E00"
for a, lump, name in zip(ax, ("FALSE", "TRUE"), ("A. 22 withdrawals only", "B. All 58 early losses")):
    c = [r for r in cur if r["lump"] == lump]; x = [100 * float(r["rho"]) for r in c]
    y = lambda k: [float(r[k]) for r in c]
    p = [r for r in pts if r["lump"] == lump]
    a.scatter([100 * float(r["rho"]) + random.uniform(-1.6, 1.6) for r in p], [float(r["value"]) for r in p], s=5, color="#9a9a9a", alpha=.5, lw=0, label="Randomly chosen patients (200 draws)")
    a.plot(x, y("even"), color=V, lw=2, label="Average timing")
    a.plot(x, y("even_l"), color=V, lw=1.3, ls="--", label="97.5% lower limit, average timing")
    a.plot(x, y("sharp"), color=B, lw=2, label="Worst timing (sharp bound)")
    a.plot(x, y("sharp_l"), color=B, lw=1.3, ls="--", label="97.5% lower limit, worst timing")
    a.axhline(0, color="#555555", lw=.8); a.set_title(name, loc="left", fontsize=9.5)
    a.set_xlabel("Fraction of losses allowed to depart (%)"); a.set_xlim(0, 100); a.grid(axis="y", color="#e6e6e6", lw=.6); a.set_axisbelow(True)
ax[0].set_ylabel("Lower bound on benefit (days)")
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncol=2, frameon=False, fontsize=8)
fig.savefig("figure/figure1.png", dpi=600); fig.savefig("figure/figure1.pdf"); fig.savefig("figure/figure1.tiff", dpi=1200, pil_kwargs={"compression": "tiff_lzw"})
