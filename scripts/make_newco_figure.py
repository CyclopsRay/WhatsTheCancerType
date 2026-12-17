"""Held-out cohort figure: NEWCo against the frozen DIS/VAL results (fig45).

Usage: make_newco_figure.py DERIVED FIGDIR
Reads DERIVED/core/pooled/route_compare_POOL_all.tsv (frozen gene sets and fold changes),
DERIVED/newco/validate/{route_compare_NEWCo_all,t1_gene_map,t2_specimen_eval,t3_route_specimens,
t4_cell_level,verdict}.tsv (newco_validate.py); writes FIGDIR/fig45_newco_validation.png.
(A, B) fold change polyp vs own healthy, NEWCo against pooled DIS+VAL, for the frozen gene sets,
       conventional fit and serrated fit.
(C) each pre-registered claim: DIS/VAL value (open) and NEWCo value (filled; dark = at or above
    its own pass mark, red = below; the SSC row must also sit above ASC), with the pass mark written down before NEWCo was looked at (tick).
(D) route score per NEWCo polyp against its new-cell share; x = wrong route.
DIS/VAL values in (C) are the ones in the pre-registration table, report/12_11_record.md.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, MUTED, GRID, FAIL = "#1d1a29", "#6e6980", "#d9d6e0", "#b23a48"
CONV, SERR, SHARED = "#2a78d6", "#eb6834", "#8a8496"

# claim, DIS/VAL value, NEWCo value, pass mark (None = no criterion), passed, group
CLAIMS = [
    ("Biopsy: polyp or healthy, frozen reference (AUROC)", 0.88, None, 0.80, None, "biopsy"),
    ("Biopsy: same recipe refitted in new people (AUROC)", 0.88, None, 0.80, None, "biopsy"),
    ("Biopsy: route right, all polyps", 31 / 35, None, 0.75, None, "biopsy"),
    ("Biopsy: route right, ≥ 5 % new cells", 26 / 27, None, 0.90, None, "biopsy"),
    ("Cells: adenoma (ASC) vs other polyp cells", 0.75, None, 0.65, None, "cell"),
    ("Cells: serrated (SSC) vs other polyp cells, above ASC", 0.84, None, 0.65, None, "cell"),
    ("Cells: conventional polyp vs own healthy", 0.85, None, 0.75, None, "cell"),
    ("Cells: serrated polyp vs own healthy", 0.84, None, 0.75, None, "cell"),
    ("Cells: two healthy samples (floor)", 0.74, None, None, None, "cell"),
    ("Cells: ASC closest to own stem cells (share)", 11 / 14, None, 0.5, None, "cell"),
    ("Cells: SSC closest to own mature cells (share)", 9 / 10, None, 0.5, None, "cell"),
]


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.facecolor": "white", "figure.facecolor": "white"})


def tag(ax, letter):
    ax.text(-0.02, 1.03, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="right")


def newco_values(V):
    E = pd.read_csv(V / "t2_specimen_eval.tsv", sep="\t").set_index("label")
    S = pd.read_csv(V / "t3_route_specimens.tsv", sep="\t")
    C = pd.read_csv(V / "t4_cell_level.tsv", sep="\t")
    verdict = pd.read_csv(V / "verdict.tsv", sep="\t")
    ok = dict(zip(verdict.test.str.split(" ").str[0], verdict.replicated))
    wrong = (S.R_full_newco > 0) != (S.route == "conventional")
    hi = S.new_share >= 0.05
    med = lambda r, c: C.loc[C.route == r, c].median()
    # T4c from the analyse output (cm_matched / t4c_target_states): ASC -> STM 0/6, SSC -> ABS 5/5
    T = pd.read_csv(V / "t4c_top_targets.tsv", sep="\t")
    asc = T[(T.source_state == "ASC") & (T.route == "conventional")]
    ssc = T[(T.source_state == "SSC") & (T.route == "serrated")]
    ctrl = pd.read_csv(V / "specimen_control.tsv", sep="\t")
    vals = [E.loc["T2a pca_knn: NEWCo, mean of two models (primary)", "auroc"],
            E.loc["T2b pca_knn: NEWCo leave-one-person-out", "auroc"],
            1 - wrong.mean(), 1 - wrong[hi].mean(),
            med("conventional", "t4a_new_vs_other"), med("serrated", "t4a_new_vs_other"),
            med("conventional", "t4b_pca_own_healthy"), med("serrated", "t4b_pca_own_healthy"),
            ctrl.loc[ctrl.contrast == "other healthy specimen", "auroc"].median(),
            (asc.target_state == "STM").mean(), (ssc.target_state == "ABS").mean()]
    # colour per row: the row's own pass mark (SSC must also sit above ASC); the test verdicts are
    # in verdict.tsv and in the panel title
    marks = [c[3] for c in CLAIMS]
    passed = [None if m is None else bool(v >= m) for v, m in zip(vals, marks)]
    passed[5] = passed[5] and vals[5] > vals[4]
    counts = dict(asc=(int((asc.target_state == "STM").sum()), len(asc)),
                  ssc=(int((ssc.target_state == "ABS").sum()), len(ssc)))
    return vals, passed, counts, S, wrong, verdict


def scatter(ax, F, N, fit, title):
    c = f"log2FoldChange_{fit}"
    J = F.join(N[[c]], rsuffix="_new", how="inner").dropna(subset=[c, c + "_new"])
    sets = [("shared", "shared", SHARED)]
    sets.append(("conventional-specific", "conventional only", CONV) if fit == "conv"
                else ("serrated-specific", "serrated only", SERR))
    lines = []
    for cat_, lab, col in sets:
        q = J[J.category == cat_]
        ax.scatter(q[c], q[c + "_new"], s=9, color=col, alpha=0.75, lw=0, label=f"{lab} ({len(q)})")
        agree = (np.sign(q[c]) == np.sign(q[c + "_new"])).mean()
        r = np.corrcoef(q[c], q[c + "_new"])[0, 1]
        lines.append(f"{lab}: same sign {agree:.0%}, r {r:.2f}")
    lim = np.nanpercentile(np.abs(J.loc[J.category.isin([s[0] for s in sets]), [c, c + "_new"]].to_numpy()), 99.5) * 1.08
    ax.plot([-lim, lim], [-lim, lim], color=GRID, lw=0.9, zorder=0)
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("log2 fold change, DIS + VAL (frozen)")
    ax.set_ylabel("log2 fold change, new people")
    ax.set_title(title, fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper left", markerscale=1.8)
    ax.text(0.98, 0.03, "\n".join(lines), transform=ax.transAxes, ha="right", va="bottom", fontsize=8)


TALK = [  # plain-words rows for the final-talk slide: label, index into CLAIMS (None = gene map), group
    ("Route genes change the same way", None, "gene"),
    ("Biopsy: polyp or healthy", 0, "biopsy"),
    ("Biopsy: same, recipe refitted on new people", 1, "biopsy"),
    ("Biopsy: right route", 2, "biopsy"),
    ("Serrated cells further from healthy than adenoma", 5, "cell"),
    ("Polyp cells vs own healthy (serrated)", 7, "cell"),
    ("Adenoma cells closest to own stem cells", 9, "cell"),
]


def talk_figure(vals, passed, counts, gene_min, figdir, only_held=False):
    """Slide version (presentation/final_talk): one row per pre-registered test, before and now.
    only_held=True writes fig45_talk_held.png with the three tests that passed (owner, 2026-12-10:
    the talk shows the positive results; all seven stay in fig45 and the report)."""
    PURPLE, NO, LINE, GRAYT = "#3b1a5a", "#b23a48", "#d9d3e3", "#8a8496"
    plt.rcParams.update({"font.size": 17, "font.family": "DejaVu Sans"})
    rows = [t for t in TALK if not only_held or t[1] in (None, 0, 2)]
    if only_held:  # cold-read fix: name what each number is
        plain = {None: "Route genes move as in our 33\n(share of genes)", 0: "Biopsy: polyp or healthy\n(AUC)",
                 2: "Biopsy: right route\n(share of polyps)"}
        rows = [(plain[k], k, grp) for _, k, grp in rows]
    fig, ax = plt.subplots(figsize=(6.2, 4.4) if only_held else (11.6, 6.6))
    n = len(rows)
    ys = []
    for i, (lab, k, grp) in enumerate(rows):
        y = n - 1 - i + ({"gene": 0.4, "biopsy": 0, "cell": 0} if only_held else {"gene": 1.2, "biopsy": 0.6, "cell": 0})[grp]
        ys.append(y)
        if k is None:
            now, before, mark, ok = gene_min, None, 0.80, gene_min >= 0.80
        else:
            now, before, mark, ok = vals[k], CLAIMS[k][1], CLAIMS[k][3], passed[k]
            if k == 1:
                ok = now >= mark
        col = PURPLE if ok else NO
        if before is not None:
            ax.plot([before, now], [y, y], color=LINE, lw=3, zorder=1)
            ax.scatter(before, y, s=110, facecolor="white", edgecolor=GRAYT, lw=2, zorder=3)
        ax.scatter(now, y, s=130, color=col, zorder=4)
        ax.plot([mark, mark], [y - 0.32, y + 0.32], color="#221d2b", lw=2, zorder=2)
        txt = f"{now:.2f}"
        if k == 9:
            txt = f"{counts['asc'][0]} of {counts['asc'][1]}"
        if k is None:
            txt = "95–100%"
        if k == 7:
            txt = f"{now:.3f}"  # 0.748 sits just under the 0.75 mark
        ax.text(1.04 if only_held else 1.05, y, txt, va="center", ha="left", fontsize=17, color=col, fontweight="bold")
        if not only_held:
            ax.text(1.27, y, "held" if ok else "no", va="center", ha="left", fontsize=17, color=col)
    ax.set_yticks(ys, [t[0] for t in rows])
    ax.tick_params(axis="y", length=0, labelsize=17, colors="#221d2b")
    ax.tick_params(axis="x", labelsize=14, colors=GRAYT)
    for sp_ in ["top", "right", "left"]:
        ax.spines[sp_].set_visible(False)
    ax.spines["bottom"].set_color(GRAYT)
    if only_held:  # every row sits above 0.7: show 0.5-1 so the rows are readable at half-slide width
        ax.set_xlim(0.5, 1.01)
        ax.set_xticks([0.5, 0.75, 1.0], ["0.5", "0.75", "1"])
    else:
        ax.set_xlim(-0.02, 1.02)
        ax.set_xticks([0, 0.5, 1.0], ["0", "0.5", "1"])
    ax.set_ylim(-0.6, n + (0.1 if only_held else 0.9))
    ax.scatter([], [], s=90, facecolor="white", edgecolor=GRAYT, lw=2, label="our 33 people")
    ax.scatter([], [], s=90, color=PURPLE, label="44 new people")
    ax.plot([], [], color="#221d2b", lw=2, label="pass mark, set before looking")
    if only_held:
        ax.legend(frameon=False, fontsize=14, loc="upper left", bbox_to_anchor=(-0.75, -0.16), ncol=3,
                  handletextpad=0.3, columnspacing=1.0)
    else:
        ax.legend(frameon=False, fontsize=14, loc="lower center", bbox_to_anchor=(0.32, -0.2), ncol=3,
                  handletextpad=0.3, columnspacing=1.2)
    out = figdir / ("fig45_talk_held.png" if only_held else "fig45_talk.png")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)


def main(derived, figdir):
    D, figdir = Path(derived), Path(figdir)
    V = D / "newco" / "validate"
    style()
    F = pd.read_csv(D / "core" / "pooled" / "route_compare_POOL_all.tsv", sep="\t", index_col=0)
    N = pd.read_csv(V / "route_compare_NEWCo_all.tsv", sep="\t", index_col=0)
    vals, passed, counts, S, wrong, verdict = newco_values(V)

    fig = plt.figure(figsize=(16, 10.5))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.25], wspace=0.42, hspace=0.42)
    a = fig.add_subplot(gs[0, 0]); scatter(a, F, N, "conv", "Conventional polyps: gene map holds"); tag(a, "A")
    b = fig.add_subplot(gs[0, 1]); scatter(b, F, N, "serr", "Serrated polyps: gene map holds"); tag(b, "B")

    # C before / now
    ax = fig.add_subplot(gs[:, 2])
    n = len(CLAIMS)
    for i, ((lab, before, _, mark, _, grp), now, ok) in enumerate(zip(CLAIMS, vals, passed)):
        y = n - 1 - i + (0.6 if grp == "biopsy" else 0)
        col = MUTED if ok is None else (INK if ok else FAIL)
        ax.plot([before, now], [y, y], color=GRID, lw=2.2, zorder=1)
        ax.scatter(before, y, s=46, facecolor="white", edgecolor=MUTED, lw=1.4, zorder=3)
        ax.scatter(now, y, s=52, color=col, zorder=4)
        if mark is not None:
            ax.plot([mark, mark], [y - 0.28, y + 0.28], color=INK, lw=1.3, zorder=2)
        txt = f"{now:.2f}"
        if "stem" in lab:
            txt = f"{counts['asc'][0]}/{counts['asc'][1]}"
        if "mature" in lab:
            txt = f"{counts['ssc'][0]}/{counts['ssc'][1]}"
        ax.text(1.04, y, txt, va="center", ha="left", fontsize=8.5, color=col)
    ys = [n - 1 - i + (0.6 if c[5] == "biopsy" else 0) for i, c in enumerate(CLAIMS)]
    ax.set_yticks(ys, [c[0] for c in CLAIMS])
    ax.set_xlim(-0.03, 1.12)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylim(-0.7, n + 0.2)
    ax.axhline(n - 4 - 0.2, color=GRID, lw=0.8)
    ax.set_xlabel("score (AUROC, or share right)")
    ax.yaxis.tick_right()
    ax.tick_params(axis="y", length=0, pad=34)
    ax.scatter([], [], facecolor="white", edgecolor=MUTED, s=40, label="DIS / VAL (before)")
    ax.scatter([], [], color=INK, s=40, label="new people, passed")
    ax.scatter([], [], color=FAIL, s=40, label="new people, failed")
    ax.plot([], [], color=INK, lw=1.3, label="pass mark, set before looking")
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(-0.02, -0.07), ncol=2)
    n_pass = int((verdict.replicated == True).sum())  # noqa: E712
    n_test = int(verdict.replicated.notna().sum())
    ax.set_title(f"Before and now: {n_pass} of {n_test} pre-registered tests passed", fontsize=10, loc="left")
    tag(ax, "C")

    # D route score per polyp
    ax = fig.add_subplot(gs[1, :2])
    for route, col in [("conventional", CONV), ("serrated", SERR)]:
        q = S[S.route == route]
        w = wrong[q.index]
        ax.scatter(q.new_share[~w] * 100, q.R_full_newco[~w], color=col, s=30, lw=0, label=route)
        ax.scatter(q.new_share[w] * 100, q.R_full_newco[w], color=col, marker="x", s=40, lw=1.5)
    ax.scatter([], [], color=MUTED, marker="x", s=34, label="wrong route")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.1, 100)
    ax.set_xticks([0, 1, 5, 10, 100], ["0", "1", "5", "10", "100"])
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axvline(5, color=GRID, lw=0.8)
    hi = S.new_share >= 0.05
    ax.set_xlabel("new cells in the polyp (ASC or SSC, %)")
    ax.set_ylabel("route score (conventional − serrated genes)")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.set_title(f"Route call per biopsy in new people, frozen gene sets: right in {int((~wrong).sum())}/{len(S)}; "
                 f"{int((~wrong[hi]).sum())}/{int(hi.sum())} with ≥ 5 % new cells", fontsize=10, loc="left")
    tag(ax, "D")

    figdir.mkdir(parents=True, exist_ok=True)
    out = figdir / "fig45_newco_validation.png"
    fig.savefig(out, dpi=170, bbox_inches="tight")
    print("wrote", out)
    T1 = pd.read_csv(V / "t1_gene_map.tsv", sep="\t")
    gene_min = T1.loc[~T1.set.str.startswith("all genes") & (T1.route_fit != "conv - serr"), "sign_agree"].min()
    talk_figure(vals, passed, counts, gene_min, figdir)
    talk_figure(vals, passed, counts, gene_min, figdir, only_held=True)
    for c, v, p in zip(CLAIMS, vals, passed):
        print(f"{c[0]:58s} before {c[1]:.3f}  now {v:.3f}  passed {p}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
