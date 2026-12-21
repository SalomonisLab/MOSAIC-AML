"""Shared by exp45 and exp46: Leucegene as a fusion training cohort, the training-row cut-off rule and the counts of one cut-off."""
import numpy as np
from round2_lib import load_leucegene as leucegene
from lib_acc import wilson_lower, wilson_upper


def cut_off(p, y):
    """The calibrated probability that maximizes min(recall, precision); the median of the tied cuts."""
    s = np.unique(p); cuts = (s[:-1] + s[1:]) / 2
    score = []
    for t in cuts:
        c = p >= t; tp = int((c & (y == 1)).sum())
        score.append(min(tp / max(int(y.sum()), 1), tp / max(int(c.sum()), 1)))
    score = np.array(score)
    return float(np.median(cuts[score >= score.max() - 1e-12])), float(score.max())


def measure(y, p, t):
    c = p >= t; tp = int((c & (y == 1)).sum()); fp = int((c & (y == 0)).sum()); fn = int((~c & (y == 1)).sum()); tn = int((~c & (y == 0)).sum())
    return dict(cases=int(y.sum()), without=int((y == 0).sum()), found=tp, missed=fn, false_alarms=fp, true_negatives=tn,
                recall=round(tp / max(tp + fn, 1), 4), recall_ci=[round(wilson_lower(tp, tp + fn), 4), round(wilson_upper(tp, tp + fn), 4)],
                precision=round(tp / (tp + fp), 4) if tp + fp else None,
                precision_ci=[round(wilson_lower(tp, tp + fp), 4), round(wilson_upper(tp, tp + fp), 4)] if tp + fp else None,
                balanced_accuracy=round(0.5 * (tp / max(tp + fn, 1) + tn / max(tn + fp, 1)), 4))
