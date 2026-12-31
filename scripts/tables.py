import csv, math, os
rd = lambda p: list(csv.DictReader(open("results/" + p)))
des = ["spread", "heavy", "early", "crossing", "kink"]
S = {(r["design"], r["cutoff"], int(r["n"])): {k: float(v) for k, v in r.items() if k not in ("design", "cutoff")} for r in rd("simulation.csv")}
E = {(r["design"], int(r["n"])): r for r in rd("average.csv")}
pc = lambda x, k=1: f"{100*float(x)+1e-9:.{k}f}"
fl = lambda x, k=0: f"{math.floor(float(x) * 10**k + 1e-9) / 10**k:.{k}f}"
show = lambda x: "None" if x == "Inf" else fl(100 * float(x)) + "%"
u = rd("udca.csv"); lab = {"730": "2 years", "1095": "3 years", "1460": "4 years"}
t = ["Table 1. Gain in restricted mean event-free time (days) in the ursodeoxycholic acid trial, with the worst case when a fraction $\\rho$ of losses may depart from independent censoring. Losses are withdrawals, or withdrawals and closure where stated", "",
 "| Horizon | Losses, active / placebo | Reference (95% CI) | Worst case, *ρ* = 0.25 | Worst case, *ρ* = 0.5 | Worst case, *ρ* = 1 | Lower limit, *ρ* = 1 | Limit, tipping fraction | Limit, 1 added patient per arm |", "|:--|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|"]
for r in u:
    l = r["lump"] == "TRUE"
    if r["horizon"] == "730" and l: continue
    a = int(r["w1"]) + (int(r["c1"]) if l else 0); b = int(r["w0"]) + (int(r["c0"]) if l else 0)
    f = lambda k: f"{float(r[k]):.0f}"
    t.append(f"| {lab[r['horizon']]}{', ' if l else ''}{'with closure' if l else ''} | {a} / {b} | {f('ref')} ({f('ref_lcl')} to {f('ref_ucl')}) | {f('low25')} | {f('low50')} | {f('low100')} | {fl(r['lcl100'], 1).replace('-','−')} | {show(r['limit'])} | {show(r['added'])} |")
t += ["", "The estimated tipping fraction is infinite in every row, so finite limits reflect sampling error. Limits are 1-sided at 97.5% and rounded down. “None” indicates that the lower confidence limit for the effect remains positive even in the full worst case. No patient had reached closure before 2 years."]

e = ["Table 2. False claims of robustness (%) at the true tipping fraction, nominal 2.5%", "",
 "| Design | Closure | Proposed, *n* = 100 | Proposed, *n* = 250 | Proposed, *n* = 1,000 | Band, *n* = 100 | Band, *n* = 250 | Band, *n* = 1,000 | Average, *n* = 250 | Average, *n* = 1,000 |", "|:--|:--|" + ":-:|" * 8]
for d in des:
    for c, n in (("FALSE", "No"), ("TRUE", "Yes")):
        e.append(f"| {d.title()} | {n} | " + " | ".join(pc(S[d, c, k]["err_inv"]) for k in (100, 250, 1000)) + " | " + " | ".join(pc(S[d, c, k]["err_band"]) for k in (100, 250, 1000)) + " | " + (" | ".join(pc(E[d, k]["false_even"]) for k in (250, 1000)) if n == "No" else "– | –") + " |")
e += ["", "$n$ is the number of patients per arm. Average is the limit from equation (5), which has a different target, run without closure only."]
p = ["Table 3. Chance (%) of confirming a benefit when 10% of withdrawals may depart, trials without closure", "",
 "| Design | Proposed, *n* = 100 | Band, *n* = 100 | Proposed, *n* = 250 | Band, *n* = 250 | Proposed, *n* = 1,000 | Band, *n* = 1,000 |", "|:--|" + ":-:|" * 6]
for d in des:
    p.append(f"| {d.title()} | " + " | ".join(pc(S[d, "FALSE", k][m]) for k in (100, 250, 1000) for m in ("pow10_inv", "pow10_band")) + " |")
S = rd("simulation.csv")
num = lambda x: fl(100 * float(x)) + "%"
show = lambda x: "None" if x == "Inf" else num(x)
T = []
tl = {(r["withdrawal"], r["n"]): r["false"] for r in rd("tail.csv")}; ST = rd("stress.csv")
T.append(("Table S1. Simulation designs", ["Design", "Event hazard, experimental", "Event hazard, control", "Withdrawal, experimental", "Withdrawal, control", "True $\\rho_{\\mathrm{tip}}$", "$\\rho_{\\mathrm{tip}}$ from average timing"], [
 ["Spread", "0.045", "0.055", "0.025 after steps 1 to 11", "0.025 after steps 1 to 11"],
 ["Heavy", "0.05", "0.075", "0.05 after steps 1 to 11", "0.04 after steps 1 to 11"],
 ["Early", "0.05", "0.07", "0.05 after step 0, 0.04 after steps 1 to 5, 0.005 after steps 6 to 11", "0.03 after steps 0 to 5, 0.005 after steps 6 to 11"],
 ["Crossing", "0.06 at steps 1 to 5, 0.035 at steps 6 to 11", "0.05 at steps 1 to 5, 0.09 at steps 6 to 11", "0.045 after steps 1 to 11", "0.015 after steps 1 to 11"],
 ["Kink", "0.05", "KINK", "0.10 after step 0, 0.15 after step 8", "0.10 after step 0, 0.15 after step 8"]], ""))
ev = {r["design"]: r for r in rd("average.csv")}
for row, d in zip(T[0][2], des): row += [f"{float(ev[d]['sharp']):.3f}", f"{float(ev[d]['even']):.3f}"]
T[0][2][4][2] = "0.0772"
T.append(("Table S2. Full simulation results, 4,000 trials per setting", ["Design", "Closure", "$n$ per arm", "False claim, proposed (%)", "False claim, best sample price only (%)", "False claim, band (%)", "False claim, proposed with added patients (%)", "10% may depart, proposed (%)", "10% may depart, band (%)", "10% may depart, proposed with added patients (%)", "Mean estimate of $L(\\rho_{\\mathrm{tip}})$", "Mean standard error", "Empirical standard deviation"],
 [[r["design"].title(), "Yes" if r["cutoff"] == "TRUE" else "No", f"{int(r['n']):,}"] + [pc(r[k]) for k in ("err_inv", "err_single", "err_band", "err_added", "pow10_inv", "pow10_band", "pow10_added")] + [f"{float(r[k]):.3f}".replace("-0.000", "0.000").replace("-", "−") for k in ("bias", "se", "sd")] for r in S],
 "The columns for 10% give the chance that the limit for the tipping fraction is above 10%. The added-patient analysis includes 1 patient per arm with a worst-case outcome. The true value of $L(\\rho_{\\mathrm{tip}})$ is 0. No trial failed."))
T.append(("Table S3. Very small trials with closure, 20,000 trials per setting", ["Design", "$n$ per arm", "Trials with an empty risk set (%)", "False claims among analyzed trials (%)", "False claims among all trials (%)", "False claims among analyzed trials, added patients (%)"],
 [[r["design"].title(), r["n"], pc(r["failed"], 2), pc(r["false_given_ok"]), pc(r["false_all"]), pc(r["added_given_ok"])] for r in rd("small.csv")], "The nominal level is 2.5%."))
F = {(r["design"], int(r["n"]), r["width"]): r for r in rd("fine.csv")}
T.append(("Table S4. Exact event times analyzed on 3 grids, with closure, 4,000 trials per setting", ["Design", "$n$ per arm", "True $\\rho_{\\mathrm{tip}}$", "False claims, 1 day (%)", "False claims, 10 days (%)", "False claims, 30 days (%)", "False claims, 1 day, best sample price only (%)", "False claims, 1 day, added patients (%)", "Empty risk set, 1 day (%)", "Mean estimate of $L(\\rho_{\\mathrm{tip}})$, 1 day", "Mean standard error, 1 day", "Empirical standard deviation, 1 day"],
 [[d.title(), f"{n:,}", f"{float(F[d, n, '1']['star']):.3f}"] + [pc(F[d, n, w]["false"]) for w in ("1", "10", "30")] + [pc(F[d, n, "1"]["single"]), pc(F[d, n, "1"]["added"]), pc(F[d, n, "1"]["failed"], 2)] + [f"{float(F[d, n, '1'][k]):.3f}".replace("-0.000", "0.000").replace("-", "−") for k in ("mean", "se", "sd")]
  for d in des[:4] for n in (85, 250, 1000)], "The nominal level is 2.5%. Estimates are in intervals of 30 days. In this table the added event was placed at the first step only, to limit computation. Trying every step can only lower the rate of false claims."))
T.append(("Table S5. Influence of the grid at a horizon of 1,440 days, effects in days", ["Step (days)", "Reference effect", "Worst case, all withdrawals", "Lower limit of the worst case", "Lower limit for the tipping fraction, closure counted as loss (%)"],
 [[r["width"]] + [f"{float(r[k]):.1f}" for k in ("ref", "low100")] + [fl(r["lcl100"], 1), fl(100 * float(r["lumped_limit"]), 1)] for r in rd("udca_grid.csv")], "With withdrawals only, no step size gave a finite limit for the tipping fraction. Lower limits are 1-sided at 97.5% and rounded down."))
name = {"event": "Recorded date (main analysis)", "earlier": "Event dated at the last visit if that was earlier", "visit": "Follow-up ends at last visit"}
T.append(("Table S6. First example with other rules for dating events and closing follow-up, and with 10 missing patients, effects in days", ["Rule", "Horizon and losses examined", "Events, active / placebo", "Losses, active / placebo", "Under observation at the horizon, active / placebo", "Reference (95% CI)", "Worst case, $\\rho=1$", "Lower limit, $\\rho=1$", "Limit, tipping fraction", "Limit, 1 added patient per arm"],
 [[name[r["rule"]], {"730": "2 years", "1460": "4 years"}[r["horizon"]] + (", withdrawals and closure" if r["lump"] == "TRUE" else ", withdrawals"), f"{r['events1']} / {r['events0']}", f"{int(r['w1']) + (r['lump'] == 'TRUE') * int(r['c1'])} / {int(r['w0']) + (r['lump'] == 'TRUE') * int(r['c0'])}", f"{r['left1']} / {r['left0']}", f"{float(r['ref']):.1f} ({float(r['ref_lcl']):.1f} to {float(r['ref_ucl']):.1f})"] + [f"{float(r['low100']):.1f}", fl(r["lcl100"], 1).replace("-", "−"), show(r["limit"]), show(r["added"])] for r in rd("udca_rules.csv")],
 "Lower limits are 1-sided at 97.5% and rounded down. “None” means that the lower limit at $\\rho=1$ is above 0, so there is no tipping point."))
for r in rd("udca_closure.csv"):
    T[-1][2].append([name[r["rule"]].replace(" (main analysis)", "") + ", closure on May 31, 1992", {"730": "2 years", "1095": "3 years", "1460": "4 years"}[r["horizon"]] + ", withdrawals", f"{r['events1']} / {r['events0']}", f"{r['w1']} / {r['w0']}", f"{r['left1']} / {r['left0']}", f"{float(r['ref']):.1f} ({float(r['ref_lcl']):.1f} to {float(r['ref_ucl']):.1f})", f"{float(r['low100']):.1f}", fl(r["lcl100"], 1).replace("-", "−"), show(r["limit"]), show(r["added"])])
for r in rd("udca_missing.csv"):
    T[-1][2].append(["10 missing patients added", {"730": "2 years", "1095": "3 years", "1460": "4 years"}[r["horizon"]] + ", withdrawals", f"{r['events1']} / {r['events0']}", f"{r['w1']} / {r['w0']}", f"{r['left1']} / {r['left0']}", f"{float(r['ref']):.1f} ({float(r['ref_lcl']):.1f} to {float(r['ref_ucl']):.1f})", f"{float(r['low100']):.1f}", fl(r["lcl100"], 1).replace("-", "−"), show(r["limit"]), show(r["added"])])
T.append(("Table S7. Minimum fraction of withdrawals compatible with a constant hazard ratio after withdrawal, horizon 4 years", ["Hazard ratio after withdrawal", "Active arm (%)", "Placebo arm (%)"],
 [[f"{float(r['ratio']):g}", pc(r["active"]), pc(r["placebo"])] for r in rd("udca_ratio.csv")], ""))
prog = {(r["lump"] == "TRUE", float(r["rho"])): float(r["prognosis"]) for r in rd("selected.csv") if r["horizon"] == "1460"}; prog[False, 0.0] = float(rd("landmark.csv")[0]["sharp"])
T.append(("Table S8. Worst timing, average timing and random selection at 4 years, effects in days", ["Losses examined", "Fraction affected (%)", "Worst timing", "Average timing, equation (5)", "Departures chosen by prognosis, S1.6", "Random selection, mean of 400 draws", "Random selection, smallest", "Random selection, largest"],
 [["Withdrawals and closure" if r["lump"] in ("1", "TRUE") else "Withdrawals", pc(r["rho"], 0)] + [f"{float(r[k]):.1f}" for k in ("sharp", "even")] + [f"{prog[r['lump'] in ('1', 'TRUE'), float(r['rho'])]:.1f}"] + [f"{float(r[k]):.1f}" for k in ("landmark_mean", "landmark_min", "landmark_max")] for r in rd("landmark.csv")],
 "The first 3 effect estimates do not depend on random draws. Random selection refits the survival curves, so its result at 100% need not equal the bound."))
T.append(("Table S9. Gain in mean time free of exacerbation (days) in the dornase alfa trial", ["Analysis", "Horizon (days)", "Patients, active / placebo", "Events, active / placebo", "Losses, active / placebo", "Reference (95% CI)", "Worst case, $\\rho=0.5$", "Worst case, $\\rho=1$", "Lower limit, $\\rho=1$", "Lower limit, $\\rho=1$, 1 added patient per arm", "Limit, tipping fraction, both ways"],
 [[r["analysis"], r["horizon"], f"{r['n1']} / {r['n0']}", f"{r['event1']} / {r['event0']}", f"{r['w1']} / {r['w0']}", f"{float(r['ref']):.1f} ({float(r['ref_lcl']):.1f} to {float(r['ref_ucl']):.1f})"] + [f"{float(r[k]):.1f}" for k in ("low50", "low100")] + [fl(r["lcl100"], 1), fl(r["added100"], 1), show(r["limit"]) if r["limit"] == r["added"] else show(r["limit"]) + " / " + show(r["added"])] for r in rd("dnase.csv")],
 "Lower limits are 1-sided at 97.5% and rounded down. “None” indicates that the lower confidence limit for the effect remains positive even in the full worst case."))
TA = {r["withdrawal"]: r["added"] for r in rd("tail_added.csv")}
T.append(("Table S10. Exact false claim rate when few patients remain in the experimental risk set, nominal 2.5%", ["Withdrawal at the start, experimental arm (%)", "$n=85$ per arm (%)", "$n=250$ per arm (%)", "$n=1{,}000$ per arm (%)", "$n=85$ per arm, added patients (%)"],
 [[pc(w, 0)] + [pc(tl[w, n], 2) for n in ("85", "250", "1000")] + [pc(TA[w], 2)] for w in ("0.95", "0.8", "0.6", "0.4", "0.2")], "All rates are exact probabilities over all samples. Samples in which every experimental patient withdraws cannot be analyzed. They count as no claim and stay in the total."))
T.append(("Table S11. Harder cases with closure, 4,000 trials per setting", ["Case", "$n$ per arm", "True $\\rho_{\\mathrm{tip}}$", "False claims, proposed (%)", "False claims, best sample price only (%)", "False claims, added patients (%)"],
 [[r["case"], f"{int(r['n']):,}", f"{float(r['tip']):.3f}", pc(r["false"]), pc(r["single"]), pc(r["added"])] for r in ST], "The nominal level is 2.5%. " + ("No trial had an empty risk set." if all(float(r["failed"]) == 0 for r in ST) else f"At most {max(float(r['failed']) for r in ST) * 100:.1f}% of trials had an empty risk set and were left out.")))
RA = rd("rare.csv"); LK = rd("like_example.csv")
T.append(("Table S12. Rare early events, 4,000 trials per setting, nominal 2.5%", ["Steps", "Early hazard (%)", "$n$ per arm", "Trials with no early event (%)", "False claims, test at $\\rho=1$ (%)", "False claims, first crossing (%)", "False claims, proposed (%)", "False claims, added patients (%)", "Error of the usual interval (%)"],
 [[r["steps"] + (", other risks 0.0001" if float(r["elsewhere"]) > 0 else ""), pc(r["early"]), f"{int(r['n']):,}", pc(r["unseen"])] + [pc(r[k]) for k in ("at_one", "first_only", "false", "added", "ordinary")] for r in RA], "The true tipping fraction is 0.5. " + ("No trial had an empty risk set." if all(float(r["failed"]) == 0 for r in RA) else "Trials with an empty risk set were left out.")))
T.append(("Table S13. Trials like the first example, 4,000 trials per setting, nominal 2.5%", ["Horizon (days)", "True $\\rho_{\\mathrm{tip}}$", "Early hazard of the active arm", "Chance of an event by 90 days (%)", "Chance of an event by 180 days (%)", "False claims, proposed (%)", "False claims, added patients (%)", "Error of the usual interval (%)"],
 [[f"{int(r['horizon']):,}", f"{float(r['tip']):.3f}", {"0": "As estimated", "0.5": "0.5 times the mean", "1": "Mean of both arms", "2": "2 times the mean"}[r["times"]]] + [pc(r[k]) for k in ("first90", "early", "false", "added", "ordinary")] for r in LK], "The usual interval was applied to separate trials without withdrawal in which the true difference is 0. " + ("No trial had an empty risk set." if all(float(r["failed"]) == 0 for r in LK) else "Trials with an empty risk set were left out.")))
CL = rd("closure.csv")
T.append(("Table S14. Rare events after the risk set has shrunk, 4,000 trials per setting, nominal 2.5%", ["Patients leaving after step 1", "Share leaving (%)", "Later early hazard, total (%)", "Steps with this hazard", "True $\\rho_{\\mathrm{tip}}$", "$n$ per arm", "Trials with no such event (%)", "False claims, proposed (%)", "False claims, added event at step 1 only (%)", "False claims, added patients (%)"],
 [[{"closure": "Closure, both arms", "withdrawal": "Withdrawal, experimental arm"}[r["kind"]], pc(r["share"], 0), pc(r["early"], 0), "2" if r["spread"] == "1" else "2 to 5", f"{float(r['tip']):g}", f"{int(r['n']):,}"] + [pc(r[k]) for k in ("unseen", "false", "first_step", "added")] for r in CL], ("No trial had an empty risk set." if all(float(r["failed"]) == 0 for r in CL) else f"At most {max(float(r['failed']) for r in CL) * 100:.1f}% of trials in a setting had an empty risk set and were left out.")))

L = {"$L(\\rho_{\\mathrm{tip}})$": "L(rho_tip)", "$\\rho_{\\mathrm{tip}}$": "rho_tip", "$\\rho$": "rho", "$n=1{,}000$": "n = 1,000", "$n=85$": "n = 85", "$n=250$": "n = 250", "$n$": "n", "$\\rho=1$": "rho = 1", "$\\rho=0.5$": "rho = 0.5", "*": "", "ρ": "rho"}
def clean(x):
    for a, b in L.items(): x = x.replace(a, b)
    return x
def table(lines):
    cells = [[c.strip() for c in l.strip("|").split("|")] for l in lines if l.startswith("|")]
    return lines[0], cells[0], cells[2:], lines[-1]
os.makedirs("results/tables", exist_ok=True)
RW = rd("rare_withdrawal.csv")
T.append(("Table S15. Rare early withdrawals, 4,000 trials per setting, nominal 2.5%", ["Withdrawal at the start, experimental arm (%)", "$n$ per arm", "Trials with no early withdrawal (%)", "False claims, proposed (%)", "False claims, added patients (%)"],
 [[pc(r["early"]), f"{int(r['n']):,}"] + [pc(r[k]) for k in ("unseen", "false", "added")] for r in RW], "The true tipping fraction is 0.5. " + ("No trial had an empty risk set." if all(float(r["failed"]) == 0 for r in RW) else "Trials with an empty risk set were left out.")))
for i, (cap, head, rows, note) in enumerate([table(t), table(e), table(p)] + T):
    name = clean(cap).split(".")[0].replace(" ", "_").lower()
    with open(f"results/tables/{name}.csv", "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow([clean(cap)]); w.writerow([clean(x) for x in head]); w.writerows([[clean(x) for x in r] for r in rows])
