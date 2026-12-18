# Correction notice

18 December 2026

This repository is retained for the record. The project is closed, and the associated paper was not published in a journal. Results that depend on the analyses described below should not be relied upon.

## What is wrong

Sections 8 and 9 of `scripts/08_event_study_did.R` (the dose-response analysis across ATC classes and the triple-difference estimator) rank drug classes by a price-exposure variable, `dose_bps`. The code computes it as each class's mean general-patient (19 to 64 years) benefit per script in January to October 2023 minus its mean over all months before the reform. That difference reflects about two decades of drug-price change, not the January 2023 copayment reduction.

In `outputs/tables/dose_response_classes.csv`, as produced by this code, `dose_bps` runs from -$530.64 to +$13,393.34 per script (median -$1.15). The reform could change the benefit paid on a script by at most $12.50, and 39 of the 76 classes lie outside that range in either direction. The triple-difference uses terciles of the same variable to define high- and low-exposure classes.

## Consequences

- The dose-response slope and the triple-difference estimate do not test whether dispensing scaled with exposure to the price cut, and cannot be interpreted.
- The conclusion stated in the README and in the associated SSRN preprint (doi:10.2139/ssrn.6397558), that the reform produced no detectable change in dispensing, rested mainly on those two analyses and is not established.
- The remaining estimates compare age groups as a proxy for patient category, and the de-seasonalised estimate changes sign with the pre-reform baseline period chosen (de-seasonalised pre-period anchor grid in Section 6 of the same script).
- Scripts `03`, `04` and `05` reproduce analyses from the first preprint version (March 2026), which were superseded in June 2026.

## What is unchanged

No code, data or output has been altered. The scripts are retained exactly as released in v1.0.1, so that the published preprint versions can still be traced to the code that produced them.

A valid analysis of this reform needs dispensing data by medicine price and patient category.

Hayden Farquhar, ORCID 0009-0002-6226-440X
