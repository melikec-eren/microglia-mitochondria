# Does the rhythm survive once batch is taken out of the model?
# Cosinor with batch as a covariate, tested against a batch-only null.
# Self-contained. Run with:  exec(open("circadian_batch.py").read())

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

# ---- 2. Wild-type microglia counts ----
base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261698/suppl/"
raw = pd.read_csv(base + "GSE261698_WT_Microglia_Counts.csv.gz", low_memory=False)
gid = raw.pop("gene_id").astype(str)
raw.index = gid.str.split("_").str[1:-1].str.join("_")
wt = raw.groupby(level=0).sum()

def hour_of(name):
    tok = name.split("_")[1]
    h = int(tok.replace("am", "").replace("pm", ""))
    if tok.endswith("am"):
        return 0 if h == 12 else h
    return 12 if h == 12 else h + 12

hours = pd.Series({c: hour_of(c) for c in wt.columns}).sort_values()
batch = pd.Series({c: c.split("_")[-1] for c in wt.columns})[hours.index]
sex = pd.Series({c: c.split("_")[2] for c in wt.columns})[hours.index]

m = wt[hours.index].astype(float)
m = np.log2(m / m.sum() * 1e6 + 1)
m = m[(m > 1).sum(axis=1) >= 6]
t = hours.values.astype(float)
n = len(t)
print(f"{n} samples, {len(m)} genes\n")

# ---- 3. Design matrices ----
B = pd.get_dummies(batch, drop_first=True).values.astype(float)
S = pd.get_dummies(sex, drop_first=True).values.astype(float)
COS = np.column_stack([np.cos(2*np.pi*t/24), np.sin(2*np.pi*t/24)])
ONE = np.ones((n, 1))

def ssr(X, y):
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    return float(((y - X @ beta) ** 2).sum()), beta

def nested(y, Xred, Xfull):
    """F test for the two rhythm terms, on top of whatever Xred holds."""
    sr, _ = ssr(Xred, y)
    sf, beta = ssr(Xfull, y)
    df2 = n - Xfull.shape[1]
    if sf <= 0 or df2 < 1 or sr <= sf:
        return np.nan, np.nan, 1.0
    f = ((sr - sf) / 2) / (sf / df2)
    b_cos, b_sin = beta[-2], beta[-1]
    amp = float(np.hypot(b_cos, b_sin))
    peak = float((np.arctan2(b_sin, b_cos) * 24 / (2 * np.pi)) % 24)
    return amp, peak, float(stats.f.sf(f, 2, df2))

models = {
    "time only":        (ONE,                              np.column_stack([ONE, COS])),
    "batch removed":    (np.column_stack([ONE, B]),        np.column_stack([ONE, B, COS])),
    "batch + sex out":  (np.column_stack([ONE, B, S]),     np.column_stack([ONE, B, S, COS])),
}

# ---- 4. Positive control under every model ----
clock = ["Arntl", "Npas2", "Per2", "Nr1d1", "Dbp", "Ciart", "Cry1", "Tef"]
ctrl = []
for g in clock:
    if g not in m.index:
        continue
    row = {"Gene": g}
    for label, (Xr, Xf) in models.items():
        a, pk, p = nested(m.loc[g].values, Xr, Xf)
        row[f"p ({label})"] = "{:.1e}".format(p)
        if label == "batch removed":
            row["Peak hour"] = round(pk, 1)
    ctrl.append(row)
print("Clock genes under each model:")
print(pd.DataFrame(ctrl).to_string(index=False), "\n")

# ---- 5. Pathway scores ----
z = m.sub(m.mean(axis=1), axis=0).div(m.std(axis=1) + 1e-9, axis=0)
scores, sizes = {}, {}
for name, genes in pathways.items():
    members = [g for g in genes if g in z.index]
    if len(members) < 15:
        continue
    key = name.strip()
    scores[key] = z.loc[members].mean().values
    sizes[key] = len(members)

# ---- 6. Every pathway under every model ----
tables = {}
for label, (Xr, Xf) in models.items():
    out = []
    for key, y in scores.items():
        a, pk, p = nested(y, Xr, Xf)
        out.append({"Pathway": key, "Genes": sizes[key],
                    "Amplitude": a, "Peak hour": pk, "p": p})
    res = pd.DataFrame(out)
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    tables[label] = res.sort_values("p").reset_index(drop=True)
    print(f"{label}: {int((res['q'] < 0.05).sum())} of {len(res)}"
          f" pathways rhythmic at q < 0.05")
print()

key_model = "batch removed"
res = tables[key_model]
out = res.head(14).copy()
out["Amplitude"] = out["Amplitude"].round(3)
out["Peak hour"] = out["Peak hour"].round(1)
out["p"] = out["p"].map("{:.1e}".format)
out["q"] = out["q"].map("{:.1e}".format)
print(f"Strongest pathways with {key_model}:")
print(out.to_string(index=False), "\n")

# ---- 7. Where do the rhythmic pathways peak? ----
sig = res[res["q"] < 0.05]
print(f"Rhythmic pathways: {len(sig)}")
if len(sig):
    mito = sig[sig["Pathway"].str.contains("OXPHOS|Complex|CI|CIV|CV|TCA", regex=True)]
    if len(mito):
        print(f"Of these, respiratory chain and TCA: {len(mito)}, "
              f"peaking between {mito['Peak hour'].min():.1f} "
              f"and {mito['Peak hour'].max():.1f} h")
print()

# ---- 8. Phases on a 24 h dial ----
fig, ax = plt.subplots(figsize=(5.6, 5.6), subplot_kw={"projection": "polar"})
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
ax.set_xticks(np.linspace(0, 2*np.pi, 12, endpoint=False))
ax.set_xticklabels([f"{h}" for h in range(0, 24, 2)])

for g in ["Dbp", "Arntl", "Per2", "Nr1d1"]:
    if g in m.index:
        a, pk, p = nested(m.loc[g].values, *models[key_model])
        ax.annotate(g, (pk/24*2*np.pi, a), fontsize=8, color="#555555")
        ax.scatter(pk/24*2*np.pi, a, s=46, color="#888888", marker="x", zorder=3)

if len(sig):
    ax.scatter(sig["Peak hour"]/24*2*np.pi, sig["Amplitude"],
               s=54, color="#9d2c2c", alpha=.85, zorder=4)
    for _, r in sig.iterrows():
        if r["Amplitude"] > 0.35:
            ax.annotate(r["Pathway"][:18], (r["Peak hour"]/24*2*np.pi, r["Amplitude"]),
                        fontsize=7.5, xytext=(4, 4), textcoords="offset points")

ax.set_title("When each rhythmic pathway peaks\n"
             "radius is amplitude, grey crosses are clock genes", fontsize=10, pad=18)
plt.tight_layout()
plt.savefig("mitochondrial_phases.png", dpi=200, bbox_inches="tight")
print("Saved: mitochondrial_phases.png")
plt.show()
