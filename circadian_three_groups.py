# Does the respiratory chain keep its phase in amyloid pathology and in ageing?
# Same test in wild type, APP/PS1 and aged microglia.
# Self-contained. Run with:  exec(open("circadian_three_groups.py").read())

import numpy as np
import pandas as pd
import requests
import matplotlib.pyplot as plt
from scipy import stats
from statsmodels.stats.multitest import multipletests

rng = np.random.default_rng(0)

# ---- 1. MitoCarta 3.0 ----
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
mito_all = set().union(*pathways.values())
oxphos = set(pathways[[k for k in pathways if k.strip() == "OXPHOS"][0]])

base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261698/suppl/"

def hour_of(name):
    tok = name.split("_")[1]
    h = int(tok.replace("am", "").replace("pm", ""))
    if tok.endswith("am"):
        return 0 if h == 12 else h
    return 12 if h == 12 else h + 12

def load(fname):
    raw = pd.read_csv(base + fname, low_memory=False)
    gid = raw.pop("gene_id").astype(str)
    raw.index = gid.str.split("_").str[1:-1].str.join("_")
    return raw.groupby(level=0).sum()

def fit_all(M, t):
    Y = M.values.T
    red = np.ones((len(t), 1))
    full = np.column_stack([red, np.cos(2*np.pi*t/24), np.sin(2*np.pi*t/24)])
    def rss(X):
        beta = np.linalg.lstsq(X, Y, rcond=None)[0]
        return ((Y - X @ beta) ** 2).sum(axis=0), beta
    sr, _ = rss(red)
    sf, beta = rss(full)
    df2 = len(t) - 3
    with np.errstate(divide="ignore", invalid="ignore"):
        f = ((sr - sf) / 2) / (sf / df2)
    p = stats.f.sf(np.nan_to_num(f, nan=0.0), 2, df2)
    return pd.DataFrame({"Amplitude": np.hypot(beta[-2], beta[-1]),
                         "Peak hour": (np.arctan2(beta[-1], beta[-2])
                                       * 24 / (2*np.pi)) % 24,
                         "p": p}, index=M.index)

def rayleigh(phases):
    a = np.asarray(phases) / 24 * 2 * np.pi
    n = len(a)
    if n < 3:
        return np.nan, np.nan, 1.0
    C, S = np.cos(a).sum(), np.sin(a).sum()
    R = np.hypot(C, S)
    mean_hour = (np.arctan2(S, C) * 24 / (2*np.pi)) % 24
    p = np.exp(np.sqrt(1 + 4*n + 4*(n**2 - R**2)) - (1 + 2*n))
    return R / n, mean_hour, float(p)

def permuted(pool, k, observed, draws=2000):
    pool = np.asarray(pool)
    if k > len(pool):
        return np.nan
    hits = sum(rayleigh(rng.choice(pool, size=k, replace=False))[0] >= observed
               for _ in range(draws))
    return (hits + 1) / (draws + 1)

groups = [("WT",    "GSE261698_WT_Microglia_Counts.csv.gz",    "wild type, young"),
          ("APP",   "GSE261698_APP_Microglia_Counts.csv.gz",   "APP/PS1, young"),
          ("Aged",  "GSE261698_Aged_Microglia_Counts.csv.gz",  "aged")]

summary, store = [], {}

for key, fname, label in groups:
    counts = load(fname)
    hours = pd.Series({c: hour_of(c) for c in counts.columns}).sort_values()
    batch = pd.Series({c: c.split("_")[-1] for c in counts.columns})[hours.index]

    m = counts[hours.index].astype(float)
    m = np.log2(m / m.sum() * 1e6 + 1)
    m = m[(m > 1).sum(axis=1) >= max(3, len(hours) // 4)]
    t = hours.values.astype(float)

    print("=" * 62)
    print(f"{label}: {len(hours)} samples, {len(m)} genes, "
          f"{hours.nunique()} timepoints")
    print("Samples per batch:", batch.value_counts().to_dict())

    res = fit_all(m, t)
    res["q"] = multipletests(res["p"], method="fdr_bh")[1]
    sig = res[res["q"] < 0.05]
    frac = 100 * len(sig) / len(res)
    print(f"Rhythmic genes at q < 0.05: {len(sig)} ({frac:.1f} per cent)")

    is_mito = res.index.isin(mito_all)
    tab = pd.crosstab(is_mito, res["q"] < 0.05)
    try:
        odds, pf = stats.fisher_exact(tab.values)
    except Exception:
        odds, pf = np.nan, np.nan
    print(f"MitoCarta enrichment among rhythmic genes: "
          f"odds ratio {odds:.2f}, p = {pf:.1e}")

    ph = sig.loc[sig.index.isin(oxphos), "Peak hour"].values
    r, mean_h, p_ray = rayleigh(ph)
    p_perm = permuted(sig["Peak hour"].values, len(ph), r) if len(ph) >= 3 else np.nan
    print(f"OXPHOS: {len(ph)} rhythmic genes, mean peak {mean_h:.1f} h, "
          f"concentration {r:.2f}")
    print(f"   Rayleigh p = {p_ray:.1e} | against other rhythmic genes, "
          f"p = {p_perm}")

    # within the largest batch, where no batch difference can act
    big = batch.value_counts().idxmax()
    sub = [c for c in m.columns if batch[c] == big]
    note = ""
    if len(sub) >= 9 and hours[sub].nunique() >= 8:
        m2 = counts[sub].astype(float)
        m2 = np.log2(m2 / m2.sum() * 1e6 + 1)
        m2 = m2[(m2 > 1).sum(axis=1) >= 3]
        r2res = fit_all(m2, hours[sub].values.astype(float))
        strong = r2res[r2res["Amplitude"] > r2res["Amplitude"].median()]
        ph2 = strong.loc[strong.index.isin(oxphos), "Peak hour"].values
        r2, mh2, pr2 = rayleigh(ph2)
        pp2 = permuted(strong["Peak hour"].values, len(ph2), r2)
        print(f"Within {big} alone ({len(sub)} samples, "
              f"{hours[sub].nunique()} timepoints): OXPHOS {len(ph2)} genes, "
              f"mean peak {mh2:.1f} h, concentration {r2:.2f}, "
              f"permutation p = {pp2:.3f}")
        note = f"{mh2:.1f} h (p {pp2:.3f})"
    else:
        print(f"No single batch covers the cycle; within-batch test skipped.")
        note = "not testable"
    print()

    summary.append({"Group": label, "Samples": len(hours),
                    "Rhythmic %": round(frac, 1),
                    "OXPHOS rhythmic": len(ph),
                    "OXPHOS peak": round(mean_h, 1),
                    "Concentration": round(r, 2),
                    "Permutation p": p_perm,
                    "Within batch": note})
    store[key] = (sig, label)

print("=" * 62)
print("Summary\n")
print(pd.DataFrame(summary).to_string(index=False))

# ---- Picture ----
fig, axes = plt.subplots(1, 3, figsize=(13, 4.4),
                         subplot_kw={"projection": "polar"})
for ax, (key, _, label) in zip(axes, groups):
    sig, lab = store[key]
    inside = sig.loc[sig.index.isin(oxphos), "Peak hour"].values
    outside = sig.loc[~sig.index.isin(mito_all), "Peak hour"].values
    bins = np.linspace(0, 2*np.pi, 25)
    for vals, colour in [(outside, "#cccccc"), (inside, "#9d2c2c")]:
        h, _ = np.histogram(vals / 24 * 2*np.pi, bins=bins)
        ax.bar(bins[:-1] + np.diff(bins)/2, h / max(h.max(), 1),
               width=np.diff(bins), alpha=.7, color=colour)
    r, mh, _ = rayleigh(inside)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_xticks(np.linspace(0, 2*np.pi, 12, endpoint=False))
    ax.set_xticklabels([str(h) for h in range(0, 24, 2)], fontsize=7.5)
    ax.set_yticklabels([])
    ax.set_title(f"{lab}\nOXPHOS peak {mh:.1f} h, concentration {r:.2f}",
                 fontsize=9.5, pad=14)

plt.tight_layout()
plt.savefig("three_groups_phases.png", dpi=200, bbox_inches="tight")
print("\nSaved: three_groups_phases.png")
plt.show()
