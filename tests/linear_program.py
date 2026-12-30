import csv
import numpy as np
from scipy.optimize import linprog
num = lambda x: np.array([float(v) for v in x.split()])
worst = 0
rows = list(csv.DictReader(open("results/laws.csv")))
for q in rows:
    k, rho, s = int(q["k"]), float(q["rho"]), int(q["s"])
    f, h, r = num(q["f"]), np.append(num(q["h"]), 1.0), num(q["r"])
    left, seen, gone = 1.0, 0.0, []
    for j in range(k):
        gone.append(left * r[j]); left *= 1 - r[j]
        seen += left * h[j] * f[j]; left *= 1 - h[j]
    idx = [(j, l) for j in range(k) for l in range(j, k)]
    base = np.zeros((k, k))
    for j in range(k):
        t = 1.0
        for l in range(j, k): base[j, l] = t * h[l]; t *= 1 - h[l]
    n = len(idx); c = np.zeros(n + k)
    for i, (j, l) in enumerate(idx): c[i] = f[l]
    for j in range(k): c[n + j] = -base[j] @ f
    eq = np.zeros((k, n + k))
    for i, (j, l) in enumerate(idx): eq[j, i] = 1
    for j in range(k): eq[j, n + j] = -1
    ub = np.zeros((1, n + k)); ub[0, n:] = 1
    a = linprog(-s * c, A_ub=ub, b_ub=[rho * sum(gone)], A_eq=eq, b_eq=np.zeros(k), bounds=[(0, None)] * n + [(0, g) for g in gone], method="highs")
    total = s * (seen + sum(gone[j] * (base[j] @ f) for j in range(k))) - a.fun
    worst = max(worst, abs(total - float(q["value"])))
print("linear program against the R code with closure,", len(rows), "random laws, largest gap", worst)
