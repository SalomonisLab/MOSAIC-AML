"""Figures for deliverables/ACCURACY_PLAN.md, drawn from deliverables/accuracy_evidence.json only (no cache needed).

Acc1  the five fusion signatures, in every cohort that has cases: how many real cases each flags, how many of its flags were right, and how
      many patients WITHOUT the abnormality it wrongly flagged (the negatives that a chart of the cases alone would hide).
Acc2  what the mutation words were worth: how often the mutation was really there, for each word, in cross-validation and in TCGA-LAML.

Bars are the measured share, whiskers the 95% Wilson interval (so 7 of 7 is not drawn as certain), the dashed line the 95% target.
Colours: slots 1 and 2 of the reference palette (blue, orange); orange is under 3:1 on white, so every bar carries its count as a label."""
import os, json, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
E = json.load(open(os.path.join(REPO, "deliverables", "accuracy_evidence.json"), encoding="utf-8"))
FIG = os.path.join(REPO, "deliverables", "figures")
BLUE, ORANGE, GRID, INK, MUTE = "#257de0", "#f47230", "#d9dde3", "#1f2933", "#52606d"


def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 1.0
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); r = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - r) / d, (c + r) / d


def style(ax, xmax, ticks, target=None, target_label=None):
    ax.set_xlim(0, xmax); ax.set_xticks(ticks); ax.set_xticklabels(["%d%%" % t for t in ticks], fontsize=8.3, color=MUTE)
    if target is not None:
        ax.axvline(target, color=INK, lw=1.0, ls=(0, (4, 3)), zorder=2)
        ax.text(target, 1.012, target_label, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=8, color=INK)
    ax.grid(axis="x", color=GRID, lw=0.7, zorder=0); ax.set_axisbelow(True)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(GRID); ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", length=0)


def bar(ax, y, k, n, color, label_x, height=0.34):
    if n == 0:
        ax.text(label_x, y, "no cases", va="center", ha="left", fontsize=8.4, color=MUTE, style="italic"); return
    p = k / n; lo, hi = wilson(k, n)
    ax.barh(y, p * 100, height=height, color=color, zorder=3)
    ax.plot([lo * 100, hi * 100], [y, y], color=INK, lw=1.0, zorder=4)
    txt = "%.0f%%  (%d of %d)" % (p * 100, k, n) if (p >= 0.1 or p == 0) else "%.1f%%  (%d of %d)" % (p * 100, k, n)
    ax.text(label_x, y, txt, va="center", ha="left", fontsize=8.4, color=INK, zorder=5)


# ------------------------------------------------------------------ Acc1: fusion signatures
SIGS = [("t15_17", "APL  PML::RARA"), ("inv16", "inv(16)  CBFB::MYH11"), ("t8_21", "t(8;21)  RUNX1::RUNX1T1"), ("kmt2a", "KMT2A rearranged"), ("complex_or_del7", "Complex karyotype / -7")]
adult = E["cohorts"]["external"]["name"]; kids = E.get("cohort_children", {}).get("name")
fig, axes = plt.subplots(1, 3, figsize=(13.4, 5.0), sharey=True, gridspec_kw={"wspace": 0.05})
titles = ("Of the real cases,\nhow many does it flag?", "Of the patients it flags,\nhow many really have it?", "Of the patients without it,\nhow many does it wrongly flag?")
ys = [float(i) for i in range(len(SIGS))]
for which, ax in enumerate(axes):
    label_x = 104 if which < 2 else 55
    for yi, (key, _label) in zip(ys, SIGS):
        f = E["fusions"][key]
        series = [(-0.2, f, BLUE)] + ([(0.2, f.get("target"), ORANGE)] if kids else [])
        for off, c, color in series:
            if c is None:
                bar(ax, yi + off, 0, 0, color, label_x); continue
            found, pos, fa, n = c["found"], c["positives"], c["false_alarms"], c["patients"]
            if which == 0: bar(ax, yi + off, found, pos, color, label_x)
            elif which == 1: bar(ax, yi + off, found, found + fa, color, label_x)
            else: bar(ax, yi + off, fa, n - pos, color, label_x)
    if which < 2: style(ax, 142, [0, 25, 50, 75, 100], 95, "95%")
    else: style(ax, 85, [0, 10, 20, 30, 40, 50], 5, "5%")
    ax.set_title(titles[which], fontsize=10, color=INK, loc="left", pad=22, fontweight="bold", linespacing=1.25)
axes[0].set_yticks(ys); axes[0].set_yticklabels([s[1] for s in SIGS], fontsize=9.4, color=INK)
axes[0].set_ylim(len(SIGS) - 0.45, -0.7)
swatch = [plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)]
names = ["%s, adults (%d patients)" % (adult, E["cohorts"]["external"]["patients"])] + (["%s, children (%d patients)" % (kids, E["cohort_children"]["patients"])] if kids else [])
fig.legend(swatch[: len(names)], names, loc="lower center", ncol=2, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.045))
fig.text(0.01, 0.012, "Each signature at its own cut-off. Bars: measured share; whiskers: 95% Wilson interval; dashed line: the 95% target (5% for wrongly flagged). Each cohort is scored by a copy of the signature built without it. TARGET-AML excluded APL.",
         fontsize=7.4, color=MUTE, ha="left", va="bottom")
fig.subplots_adjust(left=0.17, right=0.995, top=0.82, bottom=0.17)
fig.savefig(os.path.join(FIG, "Acc1_fusion_signatures.png"), dpi=200); fig.savefig(os.path.join(FIG, "Acc1_fusion_signatures.pdf")); plt.close(fig)

# ------------------------------------------------------------------ Acc2: what the mutation words were worth
M = E["mutation_words"]["calibrated_without_tcga"]
fig, ax = plt.subplots(figsize=(8.6, 3.6))
words = [("likely", "likely  (50% or more)"), ("possible", "possible  (20% to 50%)"), ("unlikely", "unlikely  (under 20%)")]
for i, (w, _lab) in enumerate(words):
    for off, tag, color in ((-0.2, "cv", BLUE), (0.2, "external", ORANGE)):
        t = M[tag][w]; bar(ax, i + off, t["mutated"], t["rows"], color, 82)
ax.set_yticks(range(3)); ax.set_yticklabels([w[1] for w in words], fontsize=9.4, color=INK); ax.set_ylim(2.6, -0.6)
style(ax, 112, [0, 20, 40, 60, 80, 100])
ax.set_title("How often the mutation was really there, for rows given each word", fontsize=10, color=INK, loc="left", pad=12, fontweight="bold")
ax.legend(swatch, ["BeatAML cross-validation (%d patients)" % E["cohorts"]["cv"]["patients"], "%s, independent (%d patients)" % (adult, E["cohorts"]["external"]["patients"])], loc="lower right", frameon=False, fontsize=8.6)
fig.text(0.01, 0.012, "39 of the 47 rated mutations (the other 8 were calibrated on TCGA-LAML). For \"unlikely\", lower is better. Whiskers: 95% Wilson interval.", fontsize=7.4, color=MUTE, ha="left", va="bottom")
fig.subplots_adjust(left=0.215, right=0.99, top=0.88, bottom=0.14)
fig.savefig(os.path.join(FIG, "Acc2_mutation_words.png"), dpi=200); fig.savefig(os.path.join(FIG, "Acc2_mutation_words.pdf")); plt.close(fig)
print("wrote Acc1_fusion_signatures.png and Acc2_mutation_words.png in", FIG)
