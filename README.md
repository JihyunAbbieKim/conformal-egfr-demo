# Conformal prediction for eGFR trajectories — methods demo

A from-scratch, **base-R** implementation of distribution-free conformal prediction for
kidney-function (eGFR) trajectories, covering both **regression** (future eGFR) and
**classification** (rapid decline, a rare clinical event).

> **Data note.** I studied these methods on national health-insurance kidney-screening
> records inside a secure analysis environment; those data cannot leave it. **This
> repository uses only synthetic data generated in the script**, so anyone can run it and
> reproduce the behaviours below without access to any real records. No external packages
> are used (base R + `splines`), mirroring the constrained environment in which the
> original work was done.

## What it shows

The central point is about **where a coverage guarantee holds and where it does not**:

- A **marginal** guarantee can hold on average yet badly **under-cover a rare,
  decision-relevant subgroup** (patients who actually decline).
- Calibrating **within a few known groups** (Mondrian / class-conditional) restores
  coverage for that subgroup in finite samples.
- But coverage **conditional on each patient's own covariates** admits no such fix: it
  cannot be guaranteed distribution-free in finite samples without prediction sets too
  large to be informative.

![class-conditional coverage](figures/fig1_class_coverage.png)

*On synthetic data, the marginal prediction sets cover the rare "rapid decline" class only
~55% of the time against a 90% target; class-conditional calibration brings it back to
~90%, at the cost of larger sets.*

## Methods implemented (`R/conformal_egfr_demo.R`)

**Regression — predict future eGFR**

| | method | property shown |
|---|---|---|
| A | split conformal | marginal coverage at the target |
| B | locally-adaptive conformal | interval width scales with predicted spread |
| C | Mondrian / class-conditional | coverage within each CKD stage |
| D | Adaptive Conformal Inference (Gibbs & Candès, 2021) | coverage recovered under calendar drift |

**Classification — predict rapid eGFR decline (rare event)**

| | method | property shown |
|---|---|---|
| E | split conformal prediction **sets** | marginal coverage + set-size breakdown |
| F | class-conditional (Mondrian) sets | restores rare-class coverage |
| G | calibrated-risk reliability | predicted vs observed risk |

The feature engineering mirrors the real pipeline: per-visit **anchors** with a prior slope
and a future outcome, a **person-level split** (a patient's repeated visits never cross
calibration and test), CKD staging, and a KDIGO-style rapid-decline label
(annualised eGFR change ≤ −5 mL/min/1.73m²/yr).

## Representative output (synthetic)

```
== (A) split conformal, marginal (target 0.90) ==    coverage = 0.905
== (D) ACI vs fixed conformal under drift ==         fixed 0.83 -> ACI climbs to ~0.92
== (F) class-conditional coverage (target 0.90) ==
   within EVENT(rapid)  marginal = 0.55  ->  Mondrian = 0.92
```

<p float="left">
  <img src="figures/fig3_aci_drift.png" width="48%" />
  <img src="figures/fig2_calibration.png" width="48%" />
</p>

*Left: under calendar drift a fixed split-conformal band under-covers, while ACI adapts its
level back toward the 0.90 target. Right: predicted risks track observed frequencies along
the diagonal.*

Exact numbers vary with the random seed; the qualitative story does not.

## Run it

```bash
Rscript R/conformal_egfr_demo.R
```

Requires R (≥ 4.0) with the `splines` package (part of base R). Tables print to the console
and four figures are written to `figures/`. A captured run is in `results/demo_output.txt`.

## Layout

```
R/conformal_egfr_demo.R   # everything: synthetic data, methods A–G, figures
figures/                  # generated PNGs
results/demo_output.txt   # captured console output
```

## License

MIT (see `LICENSE`).
