[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Status](https://img.shields.io/badge/status-experimental-orange)]()
[![Linkedin Badge](https://img.shields.io/badge/-LinkedIn-blue?style=flat-square&logo=Linkedin&logoColor=white&link=https://www.linkedin.com/in/voiculaura/)](https://www.linkedin.com/in/voiculaura/)

# FAIR ALE: Closed Form vs Monte Carlo

Does a FAIR analysis need a Monte Carlo simulation to get the expected annual loss?

If you estimate a scenario at the Loss Event Frequency (LEF) and Loss Magnitude (LM) level, and your model treats the two as independent, it doesn't: ALE = E[LEF] · E[LM] (the law of total expectation; with one loss magnitude per event, this is Wald's equation), in which case a pen and paper or a calculator are enough. The simulation is for something else, and this study is about what that is.

The notebook shows:
- how to derive the closed form and check it against the two common ways of implementing FAIR Monte Carlo (one LM draw per year, or one per event);
- what the simulation is needed for: quantiles and loss exceedance curves, which differ between the two implementations even when the mean is the same;
- what happens when we break each condition on purpose (correlated LEF and LM, an aggregate limit, LEF rounded to whole events) to see where the closed form stops holding;
- four statements about how these results change with the inputs, and where they flip.

The inputs are illustrative and describe no real organisation. Every number the notebook reports is computed from them, so you can replace them with your own estimates and rerun.

## Run

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Then open `fair_ale_closed_form.ipynb` and run all cells.

## Interactive explainers

If you'd rather not go through the notebook, three short pages cover the main points in about five minutes each. They run in your browser, you can enter your own inputs on each one, and nothing is sent anywhere.

- [Does the ALE need a simulation?](https://security-decision-science.github.io/security-decision-studies/studies/fair-ale-closed-form/explainers/mean-vs-simulation.html): the closed form by hand, simulated means converging to it, and when the mean is noisier than the P99.
- [Same mean, different tail](https://security-decision-science.github.io/security-decision-studies/studies/fair-ale-closed-form/explainers/product-vs-compound.html): the product and compound implementations, their quantiles and loss exceedance curves as LEF scales.
- [When the ALE does need a simulation](https://security-decision-science.github.io/security-decision-studies/studies/fair-ale-closed-form/explainers/when-ale-needs-simulation.html): correlated LEF and LM, an annual cap, and LEF rounded to whole events.

## Reference

Klugman, S. A., Panjer, H. H., & Willmot, G. E. (2012). *Loss Models: From Data to Decisions* (4th ed.). Wiley. Chapter 9, Section 9.3, equation (9.9).

Gallager, R. G. *Discrete Stochastic Processes*. LibreTexts, from MIT OpenCourseWare 6.262 (Spring 2011). Section 4.5, Theorem 4.5.1 (Wald's equality).
