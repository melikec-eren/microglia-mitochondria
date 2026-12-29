# Gene by gene, rather than pathway by pathway.
# Two questions: are mitochondrial genes rhythmic more often than chance,
# and do the rhythmic ones peak at the same time?
# Self-contained. Run with:  exec(open("circadian_genes.py").read())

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
print(f"MitoCarta genes: {len(mito_all)} | OXPHOS genes: {len(oxphos)}\n")

# ---- 2. Counts ----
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

m_all = wt[hours.index].astype(float)
m_all = np.log2(m_all / m_all.sum() * 1e6 + 1)
m_all = m_all[(m_all > 1).sum(axis=1) >= 6]
print(f"Samples: {m_all.shape[1]} | genes tested: {m_all.shape[0]}\n")

# ---- 3. Cosinor for every gene at once ----
def design(t, extra=None):
    cols = [np.ones((len(t), 1))]
    if extra is not None:
        cols.append(extra)
    red = np.hstack(cols)
    full = np.hstack(cols + [np.column_stack([np.cos(2*np.pi*t/24),
                                              np.sin(2*np.pi*t/24)])])
    return red, full

def fit_all(M, t, extra=None):
    Y = M.values.T                      # samples x genes
    red, full = design(t, extra)
    def rss(X):
        beta = np.linalg.lstsq(X, Y, rcond=None)[0]
        return ((Y - X @ beta) ** 2).sum(axis=0), beta
    sr, _ = rss(red)
    sf, beta = rss(full)
    df2 = len(t) - full.shape[1]
    with np.errstate(divide="ignore", invalid="ignore"):
        f = ((sr - sf) / 2) / (sf / df2)
    p = stats.f.sf(np.nan_to_num(f, nan=0.0), 2, df2)
    amp = np.hypot(beta[-2], beta[-1])
    phase = (np.arctan2(beta[-1], beta[-2]) * 24 / (2 * np.pi)) % 24
    return pd.DataFrame({"Amplitude": amp, "Peak hour": phase, "p": p},
                        index=M.index)

# ---- 4. Rayleigh test for phase clustering ----
def rayleigh(phases):
    a = np.asarray(phases) / 24 * 2 * np.pi
    n = len(a)
    if n < 3:
        return np.nan, np.nan, 1.0
    C, S = np.cos(a).sum(), np.sin(a).sum()
    R = np.hypot(C, S)
    mean_hour = (np.arctan2(S, C) * 24 / (2 * np.pi)) % 24
    p = np.exp(np.sqrt(1 + 4*n + 4*(n**2 - R**2)) - (1 + 2*n))
    return R / n, mean_hour, float(p)

def permuted(phases_pool, k, observed, draws=2000):
    """How often does a random set of k genes cluster this tightly?"""
    pool = np.asarray(phases_pool)
    hits = 0
    for _ in range(draws):
        r, _, _ = rayleigh(rng.choice(pool, size=k, replace=False))
        if r >= observed:
            hits += 1
    return (hits + 1) / (draws + 1)

# ---- 5. All samples, batch not modelled ----
t_all = hours.values.astype(float)
res = fit_all(m_all, t_all)
res["q"] = multipletests(res["p"], method="fdr_bh")[1]

sig = res[res["q"] < 0.05]
print(f"Rhythmic genes at q < 0.05: {len(sig)} of {len(res)} "
      f"({100*len(sig)/len(res):.1f} per cent)\n")

# ---- 6. Are mitochondrial genes rhythmic more often than the rest? ----
is_mito = res.index.isin(mito_all)
tab = pd.crosstab(is_mito, res["q"] < 0.05)
odds, p_fisher = stats.fisher_exact(tab.values)
mito_rate = 100 * tab.loc[True, True] / tab.loc[True].sum()
rest_rate = 100 * tab.loc[False, True] / tab.loc[False].sum()
print(f"Rhythmic among MitoCarta genes: {mito_rate:.1f} per cent "
      f"({tab.loc[True, True]} of {tab.loc[True].sum()})")
print(f"Rhythmic among all other genes: {rest_rate:.1f} per cent")
print(f"Fisher exact: odds ratio {odds:.2f}, p = {p_fisher:.1e}\n")

# ---- 7. Do the rhythmic mitochondrial genes share a phase? ----
pool = sig["Peak hour"].values
for label, members in [("MitoCarta", mito_all), ("OXPHOS", oxphos)]:
    ph = sig.loc[sig.index.isin(members), "Peak hour"].values
    if len(ph) < 3:
        print(f"{label}: too few rhythmic genes to test\n")
        continue
    r, mean_h, p_ray = rayleigh(ph)
    p_perm = permuted(pool, len(ph), r)
    print(f"{label}: {len(ph)} rhythmic genes, mean peak {mean_h:.1f} h, "
          f"concentration {r:.2f}")
    print(f"   Rayleigh p = {p_ray:.1e} | against other rhythmic genes, "
          f"p = {p_perm:.3f}\n")

# ---- 8. Batch1 alone, where no batch difference exists ----
b1 = [c for c in m_all.columns if batch[c] == "batch1"]
m1 = wt[b1].astype(float)
m1 = np.log2(m1 / m1.sum() * 1e6 + 1)
m1 = m1[(m1 > 1).sum(axis=1) >= 3]
res1 = fit_all(m1, hours[b1].values.astype(float))

print(f"Batch1 only: {len(b1)} samples, {len(res1)} genes")
print("No multiple testing here. The question is only whether the estimated")
print("phases of mitochondrial genes pile up, within a single batch.\n")

strong = res1[res1["Amplitude"] > res1["Amplitude"].median()]
pool1 = strong["Peak hour"].values
for label, members in [("MitoCarta", mito_all), ("OXPHOS", oxphos)]:
    ph = strong.loc[strong.index.isin(members), "Peak hour"].values
    if len(ph) < 3:
        continue
    r, mean_h, p_ray = rayleigh(ph)
    p_perm = permuted(pool1, len(ph), r)
    print(f"{label}: {len(ph)} genes, mean peak {mean_h:.1f} h, "
          f"concentration {r:.2f}")
    print(f"   Rayleigh p = {p_ray:.1e} | against other genes, "
          f"p = {p_perm:.3f}\n")

# ---- 9. Picture ----
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6),
                         subplot_kw={"projection": "polar"})
panels = [(sig, mito_all, "All 22 samples\nrhythmic genes, q < 0.05"),
          (strong, mito_all, "Batch1 only\nhigher amplitude half, all genes")]

for ax, (table, members, title) in zip(axes, panels):
    inside = table.loc[table.index.isin(members), "Peak hour"].values
    outside = table.loc[~table.index.isin(members), "Peak hour"].values
    bins = np.linspace(0, 2*np.pi, 25)
    for vals, colour, lab in [(outside, "#bbbbbb", "other genes"),
                              (inside, "#9d2c2c", "MitoCarta")]:
        h, _ = np.histogram(vals / 24 * 2*np.pi, bins=bins)
        ax.bar(bins[:-1] + np.diff(bins)/2, h / max(h.max(), 1),
               width=np.diff(bins), alpha=.65, color=colour, label=lab)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_xticks(np.linspace(0, 2*np.pi, 12, endpoint=False))
    ax.set_xticklabels([str(h) for h in range(0, 24, 2)], fontsize=8)
    ax.set_yticklabels([])
    ax.set_title(title, fontsize=10, pad=16)

axes[1].legend(loc="lower center", bbox_to_anchor=(0.5, -0.28),
               ncol=2, frameon=False, fontsize=8.5)
plt.tight_layout()
plt.savefig("gene_phases.png", dpi=200, bbox_inches="tight")
print("Saved: gene_phases.png")
plt.show()
