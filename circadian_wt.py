# Are mitochondrial pathways rhythmic in wild-type microglia?
# Self-contained: loads MitoCarta and the GEO counts itself.
# Run inside the notebook with:  %run circadian_wt.py

import numpy as np
import pandas as pd
import requests
import matplotlib.pyplot as plt
from scipy import stats
from statsmodels.stats.multitest import multipletests

# ---- 1. MitoCarta 3.0 pathways ----
gmx = requests.get("https://personal.broadinstitute.org/scalvo/"
                   "MitoCarta_Download/Mouse.MitoPathways3.0.gmx", timeout=120).text
rows_g = [line.rstrip("\n").split("\t") for line in gmx.strip().split("\n")]
width = max(len(r) for r in rows_g)
rows_g = [r + [""] * (width - len(r)) for r in rows_g]
pathways = {}
for col in zip(*rows_g):
    name = col[0].strip()
    if name:
        pathways[name] = [g.strip() for g in col[2:] if g.strip()]
print("Pathways loaded:", len(pathways))

# ---- 2. Wild-type microglia counts ----
base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261698/suppl/"
raw = pd.read_csv(base + "GSE261698_WT_Microglia_Counts.csv.gz", low_memory=False)
gid = raw.pop("gene_id").astype(str)
raw.index = gid.str.split("_").str[1:-1].str.join("_")
wt = raw.groupby(level=0).sum()
print("Genes:", wt.shape[0], "| Samples:", wt.shape[1], "\n")

# ---- 3. Time of day and batch from the sample names ----
def hour_of(name):
    tok = name.split("_")[1]
    h = int(tok.replace("am", "").replace("pm", ""))
    if tok.endswith("am"):
        return 0 if h == 12 else h
    return 12 if h == 12 else h + 12

hours = pd.Series({c: hour_of(c) for c in wt.columns}).sort_values()
batch = pd.Series({c: c.split("_")[-1] for c in wt.columns})

print("Batch against time of day (the confound to watch):")
print(pd.crosstab(hours, batch[hours.index]).to_string(), "\n")

# ---- 4. Cosinor fit, 24 h period ----
def cosinor(y, t):
    X = np.column_stack([np.ones(len(t)),
                         np.cos(2 * np.pi * t / 24),
                         np.sin(2 * np.pi * t / 24)])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    ss_res = ((y - X @ beta) ** 2).sum()
    ss_tot = ((y - y.mean()) ** 2).sum()
    df1, df2 = 2, len(t) - 3
    if ss_res <= 0 or ss_tot <= 0 or df2 < 1:
        return np.nan, np.nan, 1.0
    f = ((ss_tot - ss_res) / df1) / (ss_res / df2)
    amp = float(np.hypot(beta[1], beta[2]))
    peak = float((np.arctan2(beta[2], beta[1]) * 24 / (2 * np.pi)) % 24)
    return amp, peak, float(stats.f.sf(f, df1, df2))

# ---- 5. One pass over a chosen set of samples ----
def run(samples, label):
    h = hours[samples].sort_values()
    m = wt[h.index].astype(float)
    m = np.log2(m / m.sum() * 1e6 + 1)
    m = m[(m > 1).sum(axis=1) >= max(3, len(h) // 4)]
    t = h.values.astype(float)
    z = m.sub(m.mean(axis=1), axis=0).div(m.std(axis=1) + 1e-9, axis=0)

    out = []
    for name, genes in pathways.items():
        members = [g for g in genes if g in z.index]
        if len(members) < 15:
            continue
        a, pk, p = cosinor(z.loc[members].mean().values, t)
        out.append({"Pathway": name.strip(), "Genes": len(members),
                    "Amplitude": a, "Peak hour": pk, "p": p})

    res = pd.DataFrame(out)
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    res = res.sort_values("p").reset_index(drop=True)
    print(f"{label}: {len(h)} samples, {len(m)} genes, {len(res)} pathways,"
          f" {int((res['q'] < 0.05).sum())} rhythmic at q < 0.05\n")
    return res, m, t

def show(res, n=12):
    o = res.head(n).copy()
    o["Amplitude"] = o["Amplitude"].round(3)
    o["Peak hour"] = o["Peak hour"].round(1)
    o["p"] = o["p"].map("{:.1e}".format)
    o["q"] = o["q"].map("{:.1e}".format)
    print(o.to_string(index=False), "\n")

# ---- 6. All samples ----
full, m_full, t_full = run(list(wt.columns), "All samples")

print("Clock genes, the positive control:")
ctrl = []
for g in ["Arntl", "Npas2", "Per1", "Per2", "Per3", "Cry1", "Cry2",
          "Nr1d1", "Nr1d2", "Dbp", "Ciart", "Tef"]:
    if g in m_full.index:
        a, pk, p = cosinor(m_full.loc[g].values, t_full)
        ctrl.append({"Gene": g, "Amplitude": round(a, 2),
                     "Peak hour": round(pk, 1), "p": "{:.1e}".format(p)})
print(pd.DataFrame(ctrl).to_string(index=False), "\n")

print("All samples, strongest pathways:")
show(full)

# ---- 7. Batch1 alone: one sample per timepoint, the whole cycle ----
b1 = [c for c in wt.columns if batch[c] == "batch1"]
only1, m1, t1 = run(b1, "Batch1 only")
print("Batch1 only, strongest pathways:")
show(only1)

# ---- 8. Do the two agree? ----
both = full[["Pathway", "Amplitude", "Peak hour", "q"]].merge(
    only1[["Pathway", "Amplitude", "Peak hour", "q"]],
    on="Pathway", suffixes=("_all", "_b1"))
rho, p_rho = stats.spearmanr(both["Amplitude_all"], both["Amplitude_b1"])
agree = both[(both["q_all"] < 0.05) & (both["q_b1"] < 0.05)]
print(f"Amplitudes agree: Spearman rho = {rho:.2f}, p = {p_rho:.1e}")
print(f"Rhythmic in both analyses: {len(agree)} pathways\n")
if len(agree):
    print(agree[["Pathway", "Peak hour_all", "Peak hour_b1"]]
          .round(1).to_string(index=False), "\n")

# ---- 9. OXPHOS beside Dbp, in time ----
key = "OXPHOS" if "OXPHOS" in set(full["Pathway"]) else full.loc[0, "Pathway"]
z_full = m_full.sub(m_full.mean(axis=1), axis=0).div(m_full.std(axis=1) + 1e-9, axis=0)
members = [g for g in pathways[[k for k in pathways if k.strip() == key][0]]
           if g in z_full.index]
series = [(z_full.loc[members].mean().values, key, "Pathway score"),
          (m_full.loc["Dbp"].values, "Dbp", "log2 CPM")]

grid = np.linspace(0, 24, 200)
fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
for ax, (y, label, ylab) in zip(axes, series):
    a, pk, p = cosinor(y, t_full)
    X = np.column_stack([np.ones(len(t_full)),
                         np.cos(2*np.pi*t_full/24), np.sin(2*np.pi*t_full/24)])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    ax.plot(grid, beta[0] + beta[1]*np.cos(2*np.pi*grid/24)
                          + beta[2]*np.sin(2*np.pi*grid/24),
            color="#9d2c2c", lw=1.4)
    ax.scatter(t_full, y, s=34, color="#2f5d8a", zorder=3)
    ax.axvline(pk, color="grey", lw=.8, ls="--")
    ax.set_xticks(range(0, 25, 6))
    ax.set_xlabel("Time of day (h)")
    ax.set_ylabel(ylab)
    ax.set_title(f"{label}\npeak {pk:.1f} h, p = {p:.1e}", fontsize=10)
plt.tight_layout()
plt.show()
