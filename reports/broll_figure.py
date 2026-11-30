#!/usr/bin/env python
"""Dark-mode multi-panel DepMap figure, for B-roll in the course intro video.

Six panels chosen for visual density rather than a single argument: the shot
is a slow push into the figure lasting a few seconds, so what matters is that
it reads as real, busy, multi-modal analysis.

Output is vector PDF -- a camera zoom into vector stays sharp at any scale.
"""

from __future__ import annotations

import os

import duckdb
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from scipy import stats

DB = os.path.expanduser("~/.depmap/depmap.duckdb")
OUT = os.path.expanduser("~/code/y3-bio-python/scratch/intro-video")

BG = "#0d0f13"
FG = "#d1d5db"
MUTED = "#6b7280"
BLUE, GREEN, AMBER, RED, PURPLE, CYAN = (
    "#5b9df9",
    "#5fb37a",
    "#d6a44c",
    "#f87171",
    "#c084fc",
    "#22d3ee",
)

plt.rcParams.update(
    {
        "figure.facecolor": BG,
        "axes.facecolor": BG,
        "savefig.facecolor": BG,
        "text.color": FG,
        "axes.labelcolor": FG,
        "xtick.color": FG,
        "ytick.color": FG,
        "axes.edgecolor": "#374151",
        "grid.color": "#1f2937",
        "font.size": 7,
        "axes.titlesize": 8,
        "axes.labelsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.4,
        "axes.axisbelow": True,
        "legend.frameon": False,
    }
)

# Dependency scores are almost all negative -- zero means the knockout did
# nothing, and that is the common case. So this is effectively a sequential
# scale, not a diverging one: zero sits at the page colour and only genuine
# essentiality lifts off it. Most of the ramp is dark on purpose; a diverging
# map here either puts white at "no effect" or sets the whole panel alight.
DEPMAP_CMAP = LinearSegmentedColormap.from_list(
    "depdark",
    [
        (0.00, "#fde68a"),  # -1.6  pan-essential
        (0.14, "#f59e0b"),
        (0.32, "#c2410c"),
        (0.52, "#7f1d1d"),
        (0.72, "#3b1114"),
        (0.88, "#170d11"),
        (1.00, "#0d0f13"),  # +0.2  no effect, sits on the page
    ],
)

con = duckdb.connect(DB, read_only=True)
print("loading...")

models = con.sql("""
    select model_id, cell_line_name, oncotree_lineage
    from models where oncotree_lineage is not null
""").fetchdf()

# ---- dependency matrix ---------------------------------------------------
dep = con.sql("select * from gene_effects_wide").fetchdf()
dep = dep.merge(models, on="model_id")
# Wide tables carry metadata columns alongside the genes; take the numeric
# block and drop anything that is not a per-gene score.
META = {
    "model_id",
    "cell_line_name",
    "oncotree_lineage",
    "created_at",
    "source_dataset",
    "source_filename",
    "release_label",
}
gene_cols = [
    c for c in dep.select_dtypes(include=[np.number]).columns if c not in META
]
D = dep[gene_cols].to_numpy(dtype=np.float32)
lineage = dep["oncotree_lineage"].to_numpy()
print(f"  dependency {D.shape}")

fig = plt.figure(figsize=(16, 9))
gs = GridSpec(
    2,
    3,
    figure=fig,
    hspace=0.34,
    wspace=0.26,
    left=0.05,
    right=0.985,
    top=0.92,
    bottom=0.07,
)

# ---- A. volcano: skin vs rest -------------------------------------------
ax = fig.add_subplot(gs[0, 0])
is_skin = lineage == "Skin"
ok = np.isfinite(D).all(axis=0)
d_skin, d_rest = D[is_skin][:, ok], D[~is_skin][:, ok]
diff = d_skin.mean(0) - d_rest.mean(0)
_, p = stats.ttest_ind(d_skin, d_rest, axis=0, equal_var=False)
nlp = -np.log10(np.clip(p, 1e-300, None))

sig = (np.abs(diff) > 0.25) & (nlp > 12)
ax.scatter(
    diff[~sig],
    nlp[~sig],
    s=1.2,
    c=MUTED,
    alpha=0.30,
    linewidths=0,
    rasterized=True,
)
ax.scatter(
    diff[sig & (diff < 0)],
    nlp[sig & (diff < 0)],
    s=5,
    c=BLUE,
    alpha=0.9,
    linewidths=0,
)
ax.scatter(
    diff[sig & (diff > 0)],
    nlp[sig & (diff > 0)],
    s=5,
    c=RED,
    alpha=0.9,
    linewidths=0,
)
names = np.array(gene_cols)[ok]
for i in np.argsort(diff)[:6]:
    ax.annotate(
        names[i].split(" (")[0],
        (diff[i], nlp[i]),
        fontsize=6,
        color=BLUE,
        xytext=(3, 2),
        textcoords="offset points",
    )
ax.axvline(0, color="#374151", lw=0.6)
ax.set_xlabel("Δ gene effect  (skin − other)")
ax.set_ylabel("−log₁₀ p")
ax.set_title("A   Selective dependencies in melanoma", loc="left", color=FG)

# ---- B. PCA of the expression landscape ---------------------------------
ax = fig.add_subplot(gs[0, 1])
ex = con.sql("select * from gene_expression_wide").fetchdf()
ex = ex.merge(models, on="model_id")
ex_num = ex.select_dtypes(include=[np.number])
E = ex_num.to_numpy(dtype=np.float32)
ok_e = np.isfinite(E).all(axis=0)
E = E[:, ok_e]
E = E[:, np.argsort(E.std(0))[-4000:]]  # the genes that actually vary
E = E - E.mean(0)
U, S, _ = np.linalg.svd(E, full_matrices=False)
pcs = U[:, :2] * S[:2]
lin_e = ex["oncotree_lineage"].to_numpy()

keep = ["Lymphoid", "Myeloid", "Skin", "CNS/Brain", "Lung", "Bowel"]
cols = dict(zip(keep, [BLUE, CYAN, AMBER, PURPLE, GREEN, RED], strict=False))
other = ~np.isin(lin_e, keep)
ax.scatter(
    pcs[other, 0],
    pcs[other, 1],
    s=3,
    c="#374151",
    alpha=0.55,
    linewidths=0,
    rasterized=True,
)
for lin in keep:
    m = lin_e == lin
    ax.scatter(
        pcs[m, 0],
        pcs[m, 1],
        s=8,
        c=cols[lin],
        alpha=0.85,
        linewidths=0,
        label=lin,
    )
ax.legend(fontsize=5.5, markerscale=1.4, loc="best", labelcolor=FG, ncols=2)
ax.set_xlabel(f"PC1  ({100 * S[0] ** 2 / np.sum(S**2):.0f}%)")
ax.set_ylabel(f"PC2  ({100 * S[1] ** 2 / np.sum(S**2):.0f}%)")
ax.set_title(
    f"B   {len(ex):,} cell lines by expression profile", loc="left", color=FG
)

# ---- C. heatmap: selective genes x lineage ------------------------------
ax = fig.add_subplot(gs[0, 2])
big = [lin for lin in np.unique(lineage) if (lineage == lin).sum() >= 40]
sel = np.argsort(diff)[:26]
M = np.array(
    [[D[lineage == lin][:, ok][:, g].mean() for lin in big] for g in sel]
)
im = ax.imshow(
    M,
    aspect="auto",
    cmap=DEPMAP_CMAP,
    vmin=-1.6,
    vmax=0.2,
    interpolation="nearest",
)
ax.set_xticks(range(len(big)))
ax.set_xticklabels(big, rotation=90, fontsize=5, color=FG)
ax.set_yticks(range(len(sel)))
ax.set_yticklabels(
    [names[g].split(" (")[0] for g in sel], fontsize=5, color=FG
)
ax.grid(False)
cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
cb.set_label("mean gene effect", fontsize=6)
cb.ax.tick_params(labelsize=5, colors=FG)
ax.set_title("C   Lineage-selective essentiality", loc="left", color=FG)

# ---- D. expression vs dependency ----------------------------------------
ax = fig.add_subplot(gs[1, 0])
expr = con.sql(
    'select model_id, "SOX10", "MITF" from gene_expression_wide'
).fetchdf()
j = dep[["model_id", "oncotree_lineage"]].copy()
j["dep"] = D[
    :, [i for i, c in enumerate(gene_cols) if c.startswith("SOX10")][0]
]
j = j.merge(expr, on="model_id").dropna()
skin = j["oncotree_lineage"] == "Skin"
ax.scatter(
    j.loc[~skin, "SOX10"],
    j.loc[~skin, "dep"],
    s=5,
    c=MUTED,
    alpha=0.35,
    linewidths=0,
    rasterized=True,
)
ax.scatter(
    j.loc[skin, "SOX10"],
    j.loc[skin, "dep"],
    s=9,
    c=AMBER,
    alpha=0.9,
    linewidths=0,
    label="skin",
)
r = stats.pearsonr(j["SOX10"], j["dep"])
ax.axhline(0, color="#374151", lw=0.6)
ax.legend(fontsize=6, labelcolor=FG, loc="lower left")
ax.set_xlabel("SOX10 expression  log₂(TPM+1)")
ax.set_ylabel("SOX10 gene effect")
ax.set_title(
    f"D   Expression predicts dependency   r = {r[0]:.2f}",
    loc="left",
    color=FG,
)

# ---- E. distributions across lineages -----------------------------------
ax = fig.add_subplot(gs[1, 1])
gi = [i for i, c in enumerate(gene_cols) if c.startswith("SOX10")][0]
order = sorted(big, key=lambda lin: np.median(D[lineage == lin][:, gi]))
data = [D[lineage == lin][:, gi] for lin in order]
for k, (lin, vals) in enumerate(zip(order, data, strict=False)):
    x = np.random.normal(k, 0.075, len(vals))
    ax.scatter(
        x,
        vals,
        s=2.5,
        c=AMBER if lin == "Skin" else "#4b5563",
        alpha=0.55,
        linewidths=0,
        rasterized=True,
    )
bp = ax.boxplot(
    data,
    positions=range(len(order)),
    widths=0.6,
    showfliers=False,
    patch_artist=True,
)
for b, lin in zip(bp["boxes"], order, strict=False):
    b.set_facecolor(AMBER if lin == "Skin" else "#1f2937")
    b.set_alpha(0.55)
    b.set_edgecolor("#6b7280")
    b.set_linewidth(0.6)
for part in ("whiskers", "caps", "medians"):
    for a in bp[part]:
        a.set_color("#9ca3af")
        a.set_linewidth(0.6)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=90, fontsize=5, color=FG)
ax.axhline(0, color="#374151", lw=0.6)
ax.set_ylabel("SOX10 gene effect")
ax.set_title("E   One gene, every lineage", loc="left", color=FG)

# ---- F. dose-response curves --------------------------------------------
ax = fig.add_subplot(gs[1, 2])
fits = con.sql("""
    select f.compound_name, f.model_id, f.upper_limit, f.lower_limit,
           f.slope, f.ec50, m.oncotree_lineage
    from drug_response_secondary f
    join models m using (model_id)
    where lower(f.compound_name) in ('vemurafenib', 'dabrafenib')
      -- successful_fit is NULL throughout this release, so bound the
      -- parameters instead: a usable curve needs a real fit and an EC50
      -- inside the dose range actually screened.
      and f.r2 > 0.7
      and f.ec50 between 1e-3 and 5e1
      and f.slope between 0.2 and 8
      and f.upper_limit between 0.5 and 1.5
      and f.lower_limit between -0.2 and 1.2
""").fetchdf()

x = np.logspace(-4, 1.2, 200)
drawn = {"Skin": 0, "other": 0}
for _, r in fits.iterrows():
    is_skin = r["oncotree_lineage"] == "Skin"
    key = "Skin" if is_skin else "other"
    if drawn[key] >= (70 if is_skin else 110):
        continue
    drawn[key] += 1
    # 4-parameter logistic, as fitted by PRISM
    y = r["lower_limit"] + (r["upper_limit"] - r["lower_limit"]) / (
        1 + (x / r["ec50"]) ** r["slope"]
    )
    ax.plot(
        x,
        y,
        lw=0.7,
        alpha=0.85 if is_skin else 0.22,
        color=AMBER if is_skin else "#4b5563",
        zorder=3 if is_skin else 1,
    )

ax.set_xscale("log")
ax.axhline(0.5, color="#374151", lw=0.6, ls="--")
ax.plot([], [], color=AMBER, lw=1.4, label=f"skin  (n={drawn['Skin']})")
ax.plot([], [], color="#4b5563", lw=1.4, label=f"other  (n={drawn['other']})")
ax.legend(fontsize=6, labelcolor=FG, loc="lower left")
ax.set_ylim(-0.05, 1.35)
ax.set_xlabel("dose  (\u00b5M, log scale)")
ax.set_ylabel("fitted viability")
ax.set_title("F   PRISM dose–response", loc="left", color=FG)

fig.suptitle(
    "Cancer Dependency Map   ·   CRISPR knockouts, expression and drug response across 1,165 cancer cell lines",
    color=FG,
    fontsize=9.5,
    x=0.05,
    ha="left",
    y=0.975,
)

os.makedirs(OUT, exist_ok=True)
fig.savefig(f"{OUT}/depmap_panel.pdf", format="pdf")
fig.savefig(f"{OUT}/depmap_panel.png", dpi=220)
print(f"wrote {OUT}/depmap_panel.pdf and .png")
