[![Organization](https://img.shields.io/badge/org-security--decision--science-blue)](https://github.com/security-decision-science)
[![Linkedin Badge](https://img.shields.io/badge/-LinkedIn-blue?style=flat-square&logo=Linkedin&logoColor=white&link=https://www.linkedin.com/in/voiculaura/)](https://www.linkedin.com/in/voiculaura/)

# Security Decision Science Studies

Built and maintained by Laura Voicu ([LinkedIn](https://www.linkedin.com/in/voiculaura/) · [ORCID](https://orcid.org/0009-0008-4623-2532)).

This repo is meant for worked studies: a single question with real data, (ideally) from start to finish. Each study is self-contained, with its own README, licence and setup. 

Part of [Apropos Security](https://apropos-security.com) · [Notebooks](https://security-decision-science.github.io/security-decision-science/) · [Tools](https://github.com/security-decision-science/security-decision-labs) · [Library (pip)](https://github.com/security-decision-science/decision-security) · [Blog](https://medium.com/apropos-security)

---

## Studies

### Security AI Evals
[![Status](https://img.shields.io/badge/status-coming%20soon-lightgrey)]()

Nine notebooks on how to evaluate an AI system that makes a security decision, and how that evaluation can go wrong. The worked example is an LLM classifier triaging static analysis (SAST) findings, chosen because the OWASP Benchmark gives public code with labels that do not come from this repository.

A teaching study (not a benchmark of models or tools). Coming soon.

<!-- When the study is committed, restore the heading link, the licence badge (studies/security-ai-evals/LICENSE), the experimental status badge, and:
[Read More](studies/security-ai-evals/README.md) | [Known limitations](studies/security-ai-evals/KNOWN_LIMITATIONS.md) | [Interactive explainer](studies/security-ai-evals/docs/explainer/index.html)
-->



### [Agent Reward Hacking](studies/agent-reward-hacking/README.md)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](studies/agent-reward-hacking/LICENSE)
[![Status](https://img.shields.io/badge/status-experimental-orange)]()

A small LLM reinforcement-learning environment, built end to end, and a set of experiments on reward hacking: what an LLM agent does when the grader's answer is within reach, and whether you can tell it not to use it.

A playground experiment (by no means a benchmark).

[Read More](studies/agent-reward-hacking/README.md) | [Results](studies/agent-reward-hacking/RESULTS.md) | [Tutorial](studies/agent-reward-hacking/TUTORIAL.md)

### [FAIR ALE: Closed Form vs Monte Carlo](studies/fair-ale-closed-form/README.md)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](studies/fair-ale-closed-form/LICENSE)
[![Status](https://img.shields.io/badge/status-experimental-orange)]()

When a FAIR analysis is estimated at LEF and LM, the expected annual loss (ALE) has a closed form. One notebook that checks it against both common Monte Carlo implementations, breaks each condition on purpose, and shows that the simulation is needed for the tail, not for the ALE.

A teaching study with illustrative inputs.

[Read More](studies/fair-ale-closed-form/README.md) | [Interactive explainers](studies/fair-ale-closed-form/README.md#interactive-explainers)
