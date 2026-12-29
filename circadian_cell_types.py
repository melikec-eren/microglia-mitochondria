# Is the respiratory chain rhythm specific to microglia, and where is it written?
#   Part one: microglia against astrocytes and bulk tissue, same animals, same times.
#   Part two: nuclear encoded subunits against the thirteen from mitochondrial DNA.
# Self-contained. Run with:  exec(open("circadian_cell_types.py").read())

import re
import numpy as np
import pandas as pd
import requests
import matplotlib.pyplot as plt
from scipy import stats

rng = np.random.default_rng(0)

# ---- MitoCarta ----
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

TIME = re.compile(r"^(\d{1,2})(am|pm)$", re.I)
BATCH = re.compile(r"^batch\d+$", re.I)

def hour_of(name):
    for tok in name.split("_"):
        hit = TIME.match(tok)
        if hit:
            h, half = int(hit.group(1)), hit.group(2).lower()
            if half == "am":
                return 0 if h == 12 else h
            return 12 if h == 12 else h + 12
    return None

def batch_of(name):
    for tok in name.split("_"):
        if BATCH.match(tok):
            return tok.lower()
    return "single"

def rayleigh(ph):
    a = np.asarray(ph, dtype=float) / 24 * 2*np.pi
    n = len(a)
    if n < 3:
        return np.nan, np.nan, 1.0
    C, S = np.cos(a).sum(), np.sin(a).sum()
    R = np.hypot(C, S)
    mean_h = (np.arctan2(S, C) * 24 / (2*np.pi)) % 24
    return R / n, mean_h, float(np.exp(np.sqrt(1 + 4*n + 4*(n**2 - R**2)) - (1 + 2*n)))

def permuted(pool, k, observed, draws=2000):
    pool = np.asarray(pool, dtype=float)
    if not np.isfinite(observed) or k < 3 or k > len(pool):
        return np.nan
    hits = sum(rayleigh(rng.choice(pool, size=k, replace=False))[0] >= observed
               for _ in range(draws))
    return (hits + 1) / (draws + 1)

def wrap(d):
    return (np.asarray(d, dtype=float) + 12) % 24 - 12

def fit_all(M, t):
    Y = M.values.T
    X = np.column_stack([np.ones(len(t)),
                         np.cos(2*np.pi*t/24), np.sin(2*np.pi*t/24)])
    beta = np.linalg.lstsq(X, Y, rcond=None)[0]
    return pd.DataFrame({"Amplitude": np.hypot(beta[-2], beta[-1]),
                         "Peak hour": (np.arctan2(beta[-1], beta[-2])
                                       * 24 / (2*np.pi)) % 24}, index=M.index)

def prepare(fname, label):
    raw = pd.read_csv(base + fname, low_memory=False)
    gid = raw.pop("gene_id").astype(str)
    raw.index = gid.str.split("_").str[1:-1].str.join("_")
    counts = raw.groupby(level=0).sum()

    hrs = {c: hour_of(c) for c in counts.columns}
    good = [c for c, h in hrs.items() if h is not None]
    if len(good) < len(counts.columns):
        print(f"  {label}: {len(counts.columns) - len(good)} columns "
              f"had no readable time and were dropped")
    hours = pd.Series({c: hrs[c] for c in good}).sort_values()
    batch = pd.Series({c: batch_of(c) for c in good})[hours.index]
    print(f"  {label}: {len(hours)} samples, {hours.nunique()} timepoints, "
          f"batches {batch.value_counts().to_dict()}")
    return counts, hours, batch

def score(counts, samples, hours, label, quiet=False):
    sub = sorted(samples, key=lambda c: hours[c])
    m = counts[sub].astype(float)
    m = np.log2(m / m.sum() * 1e6 + 1)
    m = m[(m > 1).sum(axis=1) >= 3]
    res = fit_all(m, hours[sub].values.astype(float))
    strong = res[res["Amplitude"] > res["Amplitude"].median()]
    bg_r, bg_h, _ = rayleigh(strong["Peak hour"].values)
    ox = strong.loc[strong.index.isin(oxphos), "Peak hour"].values
    ox_r, ox_h, _ = rayleigh(ox)
    p = permuted(strong["Peak hour"].values, len(ox), ox_r)
    if not quiet:
        print(f"    {label:34s} OXPHOS {len(ox):3d} genes | peak {ox_h:5.1f} h "
              f"| concentration {ox_r:.2f} | background {bg_r:.2f} "
              f"| excess {ox_r - bg_r:+.2f} | p = {p}")
    return res, strong, (ox_h, ox_r, bg_r, p)

print("Loading three preparations from the same wild-type animals.\n")
cells = {}
for key, fname, label in [
        ("Microglia", "GSE261698_WT_Microglia_Counts.csv.gz", "microglia"),
        ("Astrocyte", "GSE261698_WT_Astrocyte_Counts.csv.gz", "astrocytes"),
        ("Bulk",      "GSE261698_WT_Bulk_Counts.csv.gz",      "bulk tissue")]:
    try:
        cells[key] = prepare(fname, label)
    except Exception as exc:
        print(f"  {label}: could not load ({exc})")

print("\nPhase of the respiratory chain in each preparation:\n")
print("  All samples")
fits = {}
for key, (counts, hours, batch) in cells.items():
    fits[key] = score(counts, list(hours.index), hours, key)

print("\n  Largest batch only, where no batch difference can act")
fits_b = {}
for key, (counts, hours, batch) in cells.items():
    big = batch.value_counts().idxmax()
    sub = [c for c in hours.index if batch[c] == big]
    if len(sub) >= 8 and hours[sub].nunique() >= 6:
        fits_b[key] = score(counts, sub, hours, f"{key} ({big})")
    else:
        print(f"    {key}: no batch covers the cycle, skipped")

# ---- Paired comparison, microglia against astrocytes ----
if "Microglia" in fits and "Astrocyte" in fits:
    print("\nPaired difference, astrocytes minus microglia, gene by gene:")
    a = fits["Microglia"][1]
    b = fits["Astrocyte"][1]
    shared = a.index.intersection(b.index)
    d = pd.Series(wrap(b.loc[shared, "Peak hour"].values
                       - a.loc[shared, "Peak hour"].values), index=shared)
    for label, mask in [("OXPHOS genes", d.index.isin(oxphos)),
                        ("all other genes", ~d.index.isin(mito_all))]:
        vals = d[mask]
        if len(vals) < 3:
            continue
        r, mh, p = rayleigh(np.asarray(vals) % 24)
        boot = [wrap([rayleigh(rng.choice(np.asarray(vals), len(vals)) % 24)[1]])[0]
                for _ in range(1000)]
        lo, hi = np.percentile(boot, [2.5, 97.5])
        print(f"    {label:18s} n = {len(vals):5d} | shift {wrap([mh])[0]:+.1f} h "
              f"[{lo:+.1f}, {hi:+.1f}] | concentration {r:.2f} | p = {p:.1e}")

# ---- Part two: two genomes ----
print("\nWhere is the rhythm written? Microglia, respiratory chain subunits:")
if "Microglia" in fits:
    strong = fits["Microglia"][1]
    ox_here = strong.index[strong.index.isin(oxphos)]
    mtdna = [g for g in ox_here if g.lower().startswith("mt-")]
    nuclear = [g for g in ox_here if not g.lower().startswith("mt-")]
    for label, genes in [("nuclear encoded", nuclear),
                         ("mitochondrial DNA encoded", mtdna)]:
        ph = strong.loc[genes, "Peak hour"].values
        if len(ph) < 3:
            print(f"    {label:28s} only {len(ph)} genes above median amplitude, "
                  f"not testable")
            continue
        r, mh, p_ray = rayleigh(ph)
        p_perm = permuted(strong["Peak hour"].values, len(ph), r)
        print(f"    {label:28s} {len(ph):3d} genes | peak {mh:5.1f} h "
              f"| concentration {r:.2f} | Rayleigh p = {p_ray:.1e} "
              f"| against background p = {p_perm}")
    if len(mtdna):
        print(f"    mtDNA genes found: {sorted(mtdna)}")

# ---- Picture ----
have = [k for k in ["Microglia", "Astrocyte", "Bulk"] if k in fits]
fig, axes = plt.subplots(1, len(have), figsize=(4.4*len(have), 4.4),
                         subplot_kw={"projection": "polar"})
if len(have) == 1:
    axes = [axes]
for ax, key in zip(axes, have):
    strong = fits[key][1]
    inside = strong.loc[strong.index.isin(oxphos), "Peak hour"].values
    outside = strong.loc[~strong.index.isin(mito_all), "Peak hour"].values
    bins = np.linspace(0, 2*np.pi, 25)
    for vals, colour in [(outside, "#cccccc"), (inside, "#9d2c2c")]:
        h, _ = np.histogram(np.asarray(vals) / 24 * 2*np.pi, bins=bins)
        ax.bar(bins[:-1] + np.diff(bins)/2, h / max(h.max(), 1),
               width=np.diff(bins), alpha=.75, color=colour)
    r, mh, _ = rayleigh(inside)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_xticks(np.linspace(0, 2*np.pi, 12, endpoint=False))
    ax.set_xticklabels([str(h) for h in range(0, 24, 2)], fontsize=7.5)
    ax.set_yticklabels([])
    ax.set_title(f"{key}\nOXPHOS peak {mh:.1f} h, concentration {r:.2f}",
                 fontsize=9.5, pad=14)
plt.tight_layout()
plt.savefig("cell_type_phases.png", dpi=200, bbox_inches="tight")
print("\nSaved: cell_type_phases.png")
plt.show()
