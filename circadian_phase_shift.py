# Is the respiratory chain phase delayed in APP/PS1, and is the delay specific?
# Paired comparison, gene by gene, inside batch1 of each genotype,
# where no batch difference can act.
# Self-contained. Run with:  exec(open("circadian_phase_shift.py").read())

import numpy as np
import pandas as pd
import requests
import matplotlib.pyplot as plt
from scipy import stats

rng = np.random.default_rng(0)

# ---- 1. MitoCarta ----
gmx = requests.get("https://personal.broadinstitute.org/scalvo/"
                   "MitoCarta_Download/Mouse.MitoPathways3.0.gmx", timeout=120).text
rows_g = [l.rstrip("\n").split("\t") for l in gmx.strip().split("\n")]
w = max(len(r) for r in rows_g)
rows_g = [r + [""] * (w - len(r)) for r in rows_g]
pathways = {}
for col in zip(*rows_g):
    if col[0].strip():
        pathways[col[0].strip()] = [g.strip() for g in col[2:] if g.strip()]
mito_all = set().union(*pathways.values())
oxphos = set(pathways[[k for k in pathways if k.strip() == "OXPHOS"][0]])

base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261698/suppl/"

def hour_of(name):
    tok = name.split("_")[1]
    h = int(tok.replace("am", "").replace("pm", ""))
    if tok.endswith("am"):
        return 0 if h == 12 else h
    return 12 if h == 12 else h + 12

def fit_all(M, t):
    Y = M.values.T
    red = np.ones((len(t), 1))
    full = np.column_stack([red, np.cos(2*np.pi*t/24), np.sin(2*np.pi*t/24)])
    beta = np.linalg.lstsq(full, Y, rcond=None)[0]
    return pd.DataFrame({"Amplitude": np.hypot(beta[-2], beta[-1]),
                         "Peak hour": (np.arctan2(beta[-1], beta[-2])
                                       * 24 / (2*np.pi)) % 24}, index=M.index)

def rayleigh(ph):
    a = np.asarray(ph) / 24 * 2*np.pi
    n = len(a)
    if n < 3:
        return np.nan, np.nan, 1.0
    C, S = np.cos(a).sum(), np.sin(a).sum()
    R = np.hypot(C, S)
    mean_h = (np.arctan2(S, C) * 24 / (2*np.pi)) % 24
    return R / n, mean_h, float(np.exp(np.sqrt(1 + 4*n + 4*(n**2 - R**2)) - (1 + 2*n)))

def wrap(d):
    """Signed difference in hours, folded to the range minus 12 to plus 12."""
    return (np.asarray(d) + 12) % 24 - 12

def load_batch1(fname, label):
    raw = pd.read_csv(base + fname, low_memory=False)
    gid = raw.pop("gene_id").astype(str)
    raw.index = gid.str.split("_").str[1:-1].str.join("_")
    counts = raw.groupby(level=0).sum()
    hours = pd.Series({c: hour_of(c) for c in counts.columns})
    batch = pd.Series({c: c.split("_")[-1] for c in counts.columns})
    sub = sorted([c for c in counts.columns if batch[c] == "batch1"],
                 key=lambda c: hours[c])
    m = counts[sub].astype(float)
    m = np.log2(m / m.sum() * 1e6 + 1)
    m = m[(m > 1).sum(axis=1) >= 3]
    res = fit_all(m, hours[sub].values.astype(float))
    print(f"{label}: {len(sub)} samples, {hours[sub].nunique()} timepoints, "
          f"{len(res)} genes")
    return res

print("Inside batch1 of each genotype, where every sample shares one batch.\n")
wt = load_batch1("GSE261698_WT_Microglia_Counts.csv.gz", "wild type")
app = load_batch1("GSE261698_APP_Microglia_Counts.csv.gz", "APP/PS1")
print()

# ---- 2. How clustered is the background in each? ----
print("Background clustering, all genes above the median amplitude:")
for res, label in [(wt, "wild type"), (app, "APP/PS1")]:
    strong = res[res["Amplitude"] > res["Amplitude"].median()]
    rb, mb, pb = rayleigh(strong["Peak hour"].values)
    ro, mo, po = rayleigh(strong.loc[strong.index.isin(oxphos), "Peak hour"].values)
    print(f"  {label:10s} background {rb:.2f} (mean {mb:.1f} h) | "
          f"OXPHOS {ro:.2f} (mean {mo:.1f} h) | excess {ro - rb:+.2f}")
print()

# ---- 3. Paired phase difference, gene by gene ----
shared = wt.index.intersection(app.index)
amp_ok = shared[(wt.loc[shared, "Amplitude"] > wt["Amplitude"].median()) &
                (app.loc[shared, "Amplitude"] > app["Amplitude"].median())]
print(f"Genes measured in both and above median amplitude in both: {len(amp_ok)}")

diff = pd.Series(wrap(app.loc[amp_ok, "Peak hour"].values
                      - wt.loc[amp_ok, "Peak hour"].values), index=amp_ok)

in_ox = diff.index.isin(oxphos)
in_mito = diff.index.isin(mito_all)

def describe(d, label):
    if len(d) < 3:
        print(f"  {label}: too few genes")
        return np.nan, np.nan
    r, mean_h, p = rayleigh((np.asarray(d) % 24))
    shift = wrap([mean_h])[0]
    boot = [wrap([rayleigh(rng.choice(np.asarray(d), len(d)) % 24)[1]])[0]
            for _ in range(1000)]
    lo, hi = np.percentile(boot, [2.5, 97.5])
    print(f"  {label:22s} n = {len(d):5d} | shift {shift:+.1f} h "
          f"[{lo:+.1f}, {hi:+.1f}] | concentration {r:.2f} | p = {p:.1e}")
    return shift, r

print("\nPhase difference, APP minus wild type (positive means later in APP):")
sh_ox, r_ox = describe(diff[in_ox], "OXPHOS genes")
sh_mt, r_mt = describe(diff[in_mito], "all MitoCarta genes")
sh_bg, r_bg = describe(diff[~in_mito], "all other genes")

# ---- 4. Is the OXPHOS shift different from the background shift? ----
if not np.isnan(sh_ox):
    k = int(in_ox.sum())
    pool = diff[~in_mito].values
    obs = abs(wrap([sh_ox - sh_bg])[0])
    draws = 4000
    hits = 0
    for _ in range(draws):
        samp = rng.choice(pool, size=k, replace=False)
        _, mh, _ = rayleigh(samp % 24)
        if abs(wrap([wrap([mh])[0] - sh_bg])[0]) >= obs:
            hits += 1
    print(f"\nOXPHOS shift against the background shift: "
          f"difference {obs:.1f} h, permutation p = {(hits + 1) / (draws + 1):.3f}")

# ---- 5. Picture ----
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4))
bins = np.linspace(-12, 12, 25)
for ax, (d, label, colour) in zip(axes, [
        (diff[in_ox], "OXPHOS genes", "#9d2c2c"),
        (diff[~in_mito], "all other genes", "#8c8c8c")]):
    ax.hist(d, bins=bins, color=colour, alpha=.8)
    ax.axvline(0, color="black", lw=.9)
    if len(d) >= 3:
        _, mh, _ = rayleigh(np.asarray(d) % 24)
        ax.axvline(wrap([mh])[0], color="#2f5d8a", lw=1.6, ls="--")
    ax.set_xlabel("Peak hour in APP minus peak hour in wild type")
    ax.set_ylabel("Genes")
    ax.set_title(label, fontsize=10)
plt.tight_layout()
plt.savefig("phase_shift.png", dpi=200, bbox_inches="tight")
print("\nSaved: phase_shift.png")
plt.show()
