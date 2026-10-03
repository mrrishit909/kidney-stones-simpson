# Which kidney-stone treatment works better? (R)

The classic example of Simpson's paradox: in a published comparison of two kidney-stone treatments, treatment B has the higher
overall success rate, yet treatment A does better for small stones and for large stones. This project does the analysis properly
(R, with every number recomputed in Python), then runs the identical analysis on a second real table, the 1973 Berkeley graduate
admissions, where an overall gap against women turns around inside the departments.

The question follows DataCamp's "Assessing the Effectiveness of Medical Treatments" project (R, Simpson's paradox).

Build log: https://mrrishit909.github.io/projects/kidney-stones-simpson/

## Data

Both tables are tiny, so they are committed in `data/`.
- **Kidney stones:** 700 patients, 350 per treatment. A is open surgery and B is percutaneous nephrolithotomy (keyhole
  surgery). Success counts by stone size are from Charig et al., BMJ 1986, as tabulated by Julious & Mullee, BMJ 1994
  (doi 10.1136/bmj.309.6967.1480). The BMJ and PubMed Central pages are behind a bot check, so `download.R` reads the table from
  Wikipedia's "Simpson's paradox" article, which quotes it, and asserts all six counts.
- **Berkeley admissions, fall 1973:** 4,526 applicants to the six largest departments (Bickel, Hammel and O'Connell, Science 1975),
  as shipped with R (`datasets::UCBAdmissions`).

```
Rscript download.R      # data/*.csv, results/pull.json
Rscript analyze.R       # results/*
./venv/bin/pip install numpy scipy matplotlib pandas      # in a venv
./venv/bin/python check.py
./venv/bin/python charts.py
```

## Steps

1. **Download** the two tables (the kidney counts are checked against the published ones).
2. **Rates:** the success or admission rate overall and inside each group, with Wilson 95% intervals, and Fisher's exact test per group.
3. **Why they disagree:** how each treatment's (or sex's) cases are spread over the groups, and how hard each group is.
4. **Adjusting:** odds ratios, crude and within groups (Mantel-Haenszel and logistic regression), a likelihood-ratio test for
   interaction, and rates standardised to one group mix, with a bootstrap interval (10,000 draws).
5. **Check.** `check.py` recomputes all 192 numbers in Python from textbook formulas (Fisher by hypergeometric sums,
   Mantel-Haenszel with the Robins-Breslow-Greenland variance, Newton-Raphson logistic regression on grouped counts, the
   interaction test from the saturated model, the bootstrap with another random generator). It shares no code with R.
6. **Charts.**

## Results

**Kidney stones** (odds ratio is A against B; above 1 favours A):

| | A (open surgery) | B (keyhole) |
|---|---|---|
| All patients | 78.0% (273/350) | 82.6% (289/350) |
| Small stones | 93.1% (81/87) | 86.7% (234/270) |
| Large stones | 73.0% (192/263) | 68.8% (55/80) |
| Share of its patients with large stones | 75% | 23% |

- Crude odds ratio 0.75 (95% interval 0.51 to 1.09; p = 0.13): B looks better. Within stone size, Mantel-Haenszel gives 1.45
  (0.92 to 2.29; p = 0.12): A looks better. Standardised to the same stone mix, A succeeds 83.3% and B 77.9% (+5.4 points,
  bootstrap interval -1.1 to +12.0).
- **So the direction reverses, but neither answer is statistically clear.** With 700 patients the small advantage of A inside each
  size (+6.4 and +4.3 points, Fisher p = 0.13 and 0.48) cannot be told from chance. The paradox is real; a verdict is not.
- Stone size is fixed before treatment is chosen, so adjusting for it is right here. It would be wrong to adjust for something the
  treatment itself changes. The data cannot tell you which; the story does.

**Berkeley** (odds ratio is men against women):

- Men were admitted 44.5% of the time (1,198/2,691), women 30.4% (557/1,835): crude odds ratio 1.84 (1.62 to 2.09).
- Inside departments, women's rate was higher in 4 of 6 (A: 82% against 62%, p = 0.00002) and lower in 2. Mantel-Haenszel
  odds ratio 0.90 (0.77 to 1.06; p = 0.22). Standardised to all applicants' department mix, women's rate is 43.0% and men's
  38.7% (women higher by 4.3 points, bootstrap interval 0.6 to 7.8).
- **Why:** 93% of women applied to the four departments with below-average admission rates (C to F), against 49% of men.
  Department A drives the interaction (likelihood-ratio p = 0.001).

## Not done, and caveats

- Neither table is a randomised trial. Other differences between patients (age, stone location, who the surgeon was) can
  remain, and the kidney comparison was not designed to settle which treatment is better.
- The Berkeley figures describe decisions inside departments. They say nothing about why women's applications were concentrated
  where they were, which can itself reflect earlier barriers.
- Both tables are small summaries (12 and 4 cells); there is no patient-level data.
