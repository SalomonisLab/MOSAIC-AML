# exp49: NPM1 on converted counts is not adopted

The rule passed (likely 64 to 141 of 222 mutated, unlikely 11 to 7), but the gain is a shift of the scores, not better detection, and it costs more false
alarms. An independent audit after the run found, and a recount confirmed:

* AUROC is unchanged (0.9336 to 0.9335). The unconverted counts with "likely" set at 43.7% instead of 50% give 142 of 222 with 7 false, against the
  converted 141 with 7: the conversion does here what a lower cut-off would do.
* False "likely" more than doubles on this cohort (3 to 7 of 139, 2.2% to 5.0%).
* On TARGET-AML (development, `exp48_unit_conversion_dev.json`) false "likely" goes from 3 to 11 and log-loss from 0.152 to 0.185.

The project's rules are that no figure may get worse and that nothing counts as an improvement if a lower cut-off would do the same, so the app keeps the
counts as uploaded. The counts scored were STAR's unstranded column, as registered.
