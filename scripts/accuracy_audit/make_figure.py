"""Figures for deliverables/ACCURACY_PLAN.md, drawn from deliverables/accuracy_evidence.json only (no cache needed).

Acc1  the five fusion signatures, in every cohort that has cases: how many of the real cases each catches, how many of its flags were right, how
      many patients WITHOUT the abnormality it wrongly flagged (the negatives that a chart of the cases alone would hide), and the share of all
      patients it answers correctly beside what a model that always said "no" would score: a signature that mostly says "no" can look good on that
      last measure while catching nothing, which the first panel shows.
Acc2  what the mutation words were worth: how often the mutation was really there, for each word, and how many of ALL the real mutations get each
      word, in cross-validation and in TCGA-LAML (the "unlikely" band is right most of the time because most rows have no mutation; it also holds
      most of the real ones).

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


def acc_bar(ax, y, acc, never, color, label_x, height=0.34):
    """The share of patients answered correctly (bar), and what a model that always said "no" would score (diamond)."""
    ax.barh(y, acc * 100, height=height, color=color, zorder=3)
    ax.plot([never * 100], [y], marker="D", ms=5.5, color=INK, zorder=5, mec="white", mew=0.8)
    ax.text(label_x, y, "%.1f%%   (always no: %.1f%%)" % (acc * 100, never * 100), va="center", ha="left", fontsize=8.4, color=INK, zorder=5)


# ------------------------------------------------------------------ Acc1: fusion signatures
SIGS = [("t15_17", "APL  PML::RARA"), ("inv16", "inv(16)  CBFB::MYH11"), ("t8_21", "t(8;21)  RUNX1::RUNX1T1"), ("kmt2a", "KMT2A rearranged"), ("complex_or_del7", "Complex karyotype / -7")]
adult = E["cohorts"]["external"]["name"]; kids = E.get("cohort_children", {}).get("name")
fig, axes = plt.subplots(1, 4, figsize=(17.6, 5.0), sharey=True, gridspec_kw={"wspace": 0.05})
titles = ("Of the real cases,\nhow many does it catch?", "Of the patients it flags,\nhow many really have it?", "Of the patients without it,\nhow many does it wrongly flag?",
          "Right answers over all patients\n(diamond: if it always said no)")
ys = [float(i) for i in range(len(SIGS))]
for which, ax in enumerate(axes):
    label_x = 104 if which in (0, 1, 3) else 55
    for yi, (key, _label) in zip(ys, SIGS):
        f = E["fusions"][key]
        series = [(-0.2, f, BLUE)] + ([(0.2, f.get("target"), ORANGE)] if kids else [])
        for off, c, color in series:
            if c is None:
                bar(ax, yi + off, 0, 0, color, label_x); continue
            found, pos, fa, n = c["found"], c["positives"], c["false_alarms"], c["patients"]
            if which == 0: bar(ax, yi + off, found, pos, color, label_x)
            elif which == 1: bar(ax, yi + off, found, found + fa, color, label_x)
            elif which == 2: bar(ax, yi + off, fa, n - pos, color, label_x)
            else: acc_bar(ax, yi + off, (found + (n - pos - fa)) / n, c["accuracy_if_never_present"] if "accuracy_if_never_present" in c else 1 - pos / n, color, label_x)
    if which < 2: style(ax, 142, [0, 25, 50, 75, 100], 95, "95%")
    elif which == 2: style(ax, 85, [0, 10, 20, 30, 40, 50], 5, "5%")
    else: style(ax, 210, [0, 25, 50, 75, 100], 95, "95%")
    ax.set_title(titles[which], fontsize=10, color=INK, loc="left", pad=22, fontweight="bold", linespacing=1.25)
axes[0].set_yticks(ys); axes[0].set_yticklabels([s[1] for s in SIGS], fontsize=9.4, color=INK)
axes[0].set_ylim(len(SIGS) - 0.45, -0.7)
swatch = [plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)]
names = ["%s, adults (%d patients)" % (adult, E["cohorts"]["external"]["patients"])] + (["%s, children (%d patients)" % (kids, E["cohort_children"]["patients"])] if kids else [])
fig.legend(swatch[: len(names)], names, loc="lower center", ncol=2, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.07))
fig.text(0.01, 0.012, "Each signature at its own cut-off (the complex karyotype signature, which the report never calls, at 20%: the lowest word it is given, \"possible\"). Bars: measured share; whiskers: 95% Wilson interval; dashed line: the 95% target (5% for wrongly flagged).\n"
         "Each cohort is scored by a copy of the signature built without it. TARGET-AML excluded APL. Diamond: the share of patients answered correctly by a model that always said \"no\" (it catches none of the real cases).",
         fontsize=7.4, color=MUTE, ha="left", va="bottom", linespacing=1.4)
fig.subplots_adjust(left=0.17, right=0.995, top=0.82, bottom=0.2)
fig.savefig(os.path.join(FIG, "Acc1_fusion_signatures.png"), dpi=200); fig.savefig(os.path.join(FIG, "Acc1_fusion_signatures.pdf")); plt.close(fig)

# ------------------------------------------------------------------ Acc2: what the mutation words were worth
M = E["mutation_words"]["calibrated_without_tcga"]
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(14.6, 3.9), sharey=True, gridspec_kw={"wspace": 0.05})
words = [("likely", "likely  (50% or more)"), ("possible", "possible  (20% to 50%)"), ("unlikely", "unlikely  (under 20%)")]
for i, (w, _lab) in enumerate(words):
    for off, tag, color in ((-0.2, "cv", BLUE), (0.2, "external", ORANGE)):
        t = M[tag][w]; bar(ax, i + off, t["mutated"], t["rows"], color, 82)
        total = sum(M[tag][x]["mutated"] for x in ("likely", "possible", "unlikely"))
        bar(ax2, i + off, t["mutated"], total, color, 70)
ax.set_yticks(range(3)); ax.set_yticklabels([w[1] for w in words], fontsize=9.4, color=INK); ax.set_ylim(2.6, -0.6)
style(ax, 112, [0, 20, 40, 60, 80, 100]); style(ax2, 112, [0, 20, 40, 60, 80, 100])
ax.set_title("Of the rows given each word,\nhow often was the mutation really there?", fontsize=10, color=INK, loc="left", pad=12, fontweight="bold", linespacing=1.25)
ax2.set_title("Of ALL the real mutations,\nhow many get each word?", fontsize=10, color=INK, loc="left", pad=12, fontweight="bold", linespacing=1.25)
swatch = [plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)]
fig.legend(swatch, ["BeatAML cross-validation (%d specimens)" % E["cohorts"]["cv"]["specimens"], "%s, independent (%d patients)" % (adult, E["cohorts"]["external"]["patients"])],
           loc="lower center", ncol=2, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.085))
never = {tag: M[tag]["accuracy_if_never_a_mutation"] for tag in ("cv", "external")}
fig.text(0.01, 0.012, "39 of the 47 rated mutations (the other 8 were calibrated on TCGA-LAML). Left: for \"unlikely\", lower is better; BeatAML probabilities are calibrated without the row's own donor.\n"
         "Right: a model that always said \"no mutation\" would be right for %.1f%% (BeatAML) and %.1f%% (TCGA-LAML) of rows, and catch none of the real mutations. Whiskers: 95%% Wilson interval." % (100 * never["cv"], 100 * never["external"]),
         fontsize=7.4, color=MUTE, ha="left", va="bottom", linespacing=1.4)
fig.subplots_adjust(left=0.115, right=0.99, top=0.84, bottom=0.25)
fig.savefig(os.path.join(FIG, "Acc2_mutation_words.png"), dpi=200); fig.savefig(os.path.join(FIG, "Acc2_mutation_words.pdf")); plt.close(fig)
print("wrote Acc1_fusion_signatures.png and Acc2_mutation_words.png in", FIG)
