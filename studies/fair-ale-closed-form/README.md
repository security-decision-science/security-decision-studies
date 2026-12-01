[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Status](https://img.shields.io/badge/status-experimental-orange)]()
[![Linkedin Badge](https://img.shields.io/badge/-LinkedIn-blue?style=flat-square&logo=Linkedin&logoColor=white&link=https://www.linkedin.com/in/voiculaura/)](https://www.linkedin.com/in/voiculaura/)

# FAIR ALE: Closed Form vs Monte Carlo

This is a small study/single notebook that answers one question: when a single FAIR analysis is estimated at Loss Event Frequency (LEF) and Loss Magnitude (LM), does the expected annual loss need a simulation?

Under stated conditions it doesn't: E[ALE] = E[LEF] · E[LM] (Wald's identity). The notebook derives this, checks it against simulation for the two common ways of implementing FAIR Monte Carlo (one LM draw per year, or one per event), and then breaks each condition on purpose: correlated LEF and LM, an aggregate limit, and rounding LEF to whole events. It also shows what the simulation is needed for: quantiles and loss exceedance curves, which differ between the two implementations even when the mean is the same. A last section checks four claims about how the results change with the inputs (which implementation has the wider tail, when the mean becomes the noisier estimate, when rounding LEF matters, and the mean under correlation), on your inputs and variations of them.

A teaching study with illustrative inputs, without real data. You can replace the inputs with your own since every reported number is computed from them.

## Run

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Then open `fair_ale_closed_form.ipynb` and run all cells.

## Interactive explainers

Three short pages that run in the browser from the same inputs. Open them directly; nothing is sent anywhere.

- [Does the mean ALE need a simulation?](explainers/mean-vs-simulation.html): the closed form by hand, simulated means converging to it, and when the mean is noisier than the P99.
- [Same mean, different tail](explainers/product-vs-compound.html): the product and compound implementations, their quantiles and loss exceedance curves as LEF scales.
- [When the shortcut stops working](explainers/when-it-breaks.html): correlated LEF and LM, an annual cap, and LEF rounded to whole events.

## Reference

Klugman, S. A., Panjer, H. H., & Willmot, G. E. (2019). *Loss Models: From Data to Decisions* (5th ed.). Wiley. Aggregate loss models chapter.
