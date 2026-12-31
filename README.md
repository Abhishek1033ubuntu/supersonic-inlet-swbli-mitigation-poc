# Supersonic Inlet SWBLI Mitigation PoC (`supersonic-inlet-swbli-mitigation-poc`)

[![Status](https://img.shields.io/badge/status-CLOSE__VERIFIED__IN__SILICO-blue)](#iterative-verification-summary-v1-v10)
[![Scope](https://img.shields.io/badge/validation-reduced__order%20in--silico-orange)](#pre-publication--scope-notice)
[![Regime](https://img.shields.io/badge/Mach-2.2--3.6-informational)](#architecture-overview)
[![Python](https://img.shields.io/badge/python-3.10%2B-3776AB?logo=python&logoColor=white)](#repository-structure)
[![Markdown](https://img.shields.io/badge/markdown-plain%20GitHub%20(no%20MathJax)-lightgrey)](#references-credentials--attribution)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0004--6913--096X-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0009-0004-6913-096X)
[![GitHub](https://img.shields.io/badge/GitHub-Abhishek1033ubuntu-181717?logo=github&logoColor=white)](https://github.com/Abhishek1033ubuntu)
[![PayPal](https://img.shields.io/badge/PayPal-Abhishek1033ubuntu-00457C?logo=paypal&logoColor=white)](https://www.paypal.me/Abhishek1033ubuntu)  
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25840418-blue?style=for-the-badge&logo=zenodo&logoColor=white)](https://doi.org/10.5281/zenodo.25840418)  


> **Pre-Publication & Scope Notice:** This repository documents an independent, AI-assisted **reduced-order in-silico proof-of-concept** (V1–V10) coupled to a 1D Brayton/ram-cycle deck. It is **not** a substitute for 3D RANS/LES CFD, coupled CHT, wind-tunnel testing, or airworthiness certification. Numerical code generation and mathematical formulations were developed in collaboration with **Google Gemini**.

---

## Case Statement & Problem Definition

**Original Case Text:**

> Shock-Wave / Boundary-Layer Interaction (SWBLI) Unsteadiness in Supersonic Inlets: Impinging oblique shocks separate turbulent boundary layers and drive low-frequency, high-amplitude shock oscillation that can trigger inlet buzz or structural fatigue.

### Core Engineering Problem

At Mach 2.2–3.6, impinging oblique shocks separate near-wall turbulent boundary layers, producing low-frequency shock-foot excursions (~75–85 Hz buzz band) and coupled structural/mount loads. Traditional fixed bleed slots reduce separation at the cost of continuous mass-flow debit, while unshielded sub-skin damping elements risk thermal degradation under high-Mach heating or fouling biases (`-25 K` to `+50 K`).

---

## Architecture Overview

* **Hot Face:** Continuous $\text{SiC}_f/\text{SiC}$ CMC skin with micro-cavity acoustic relief.
* **Shock-Foot Restraint:** `k_anchor = 0.60` throat/ramp anchoring plus gated bleed (`0.07` nominal cruise, `0.20` on excursion spikes).
* **Thermal Gate & Area Scaling:** `1.35x` zone-cooled heat-exchange footprint with proportional bypass/zone trim (`851.8 K` nominal at Mach 2.8, holding the `<= 900 K` sub-skin SMA damping gate across `0 K`, `+25 K`, and `+50 K` bias checks).
* **Sub-Skin Damping:** Sparse Fe-SMA damping ribs active within the `<= 900 K` envelope, gracefully de-rating at high-Mach regimes (`M = 3.2–3.6`).
* **Propulsion Handoff:** Station 1–8 1D Brayton/ram-cycle deck with afterburner reheat and Mach-scheduled variable bypass (`alpha = 0.20–0.45`), plus dry-cruise variable-bypass sweeps at Mach 2.8.

![SWBLI Mitigation Architecture](assets/swbli_mitigation_architecture.png)

---

## Iterative Verification Summary (V1–V10)

| Stage / Check | Focus | Key Result vs. Rigid Baseline | Status / Caveat |
| --- | --- | --- | --- |
| **V1–V8** | Baseline ODE, anchoring & bleed gating | Established `k_anchor = 0.60` and gated bleed (`0.07` / `0.20`) | Reduced-order 1D proxy |
| **V9.2** | Initial thermal-gate sensitivity (`M = 2.8`) | `T_subskin = 896.0 K` (`4 K` buffer); `+25 K` flipped SMA to `False` | Razor-thin nominal margin |
| **V9.3** | Proportional bypass/zone trim (`1.00x`) | `885.2 K` at `0 K` (`True`), `906.5 K` at `+25 K` (`False`) | Still tripped at `+25 K` |
| **V9.4 (`1.35x`)** | Area-scaled zone cooling + 100-shot MC | `dx_s` mean `-14.41%` (`0.0%` worse), `dmount` mean `-29.48%`, SMA active `42.0%`, `P_eff` mean `4.13%` | Recommended inlet baseline |
| **V10 Multi-Physics** | Coupled thermal, SMA, joint proxy & debit | M2.8: `dx = -14.18%`, `dm = -29.89%`, `loss = 4.93%`; M3.2 (`+25 K`): `5.95%`; M3.6 (`+50 K`): `6.19%` | SMA drops out at M3.2–3.6; lumped CTE proxy |
| **Buzz Spectral Audit** | Phase & FFT check (`75.9 Hz +/- 15 Hz`) | Buzz-band energy `-25.99%` (`rms_prod` `+2.02%` broadband/phase) | Confirms spectral suppression |
| **AB / VBP & Dry Deck** | Station 1–8 propulsion handoff | M2.8 AB (`alpha=0.20`): `892.6 N*s/kg` (`-0.9%` thrust debit); Dry V10 (`alpha=0.20–0.50`): TSFC `49.8–48.2 mg/N*s` | Bypass heat-sink not yet coupled |

---

## Similar Global Case Studies & Context

* **NASA Wall-Resolved LES of Impinging SBLI:** High-fidelity sidewall-resolved large-eddy simulation studying corner separation and unsteady frequencies in propulsion inlets ([NASA SC18 SBLI Simulation Overview](https://www.nas.nasa.gov/SC18/demos/demo16.html)).
* **Supersonic Inlet Buzz & Acoustic Resonance:** Experimental and DES/CFD investigations of subcritical shock oscillations, throttle choking, and lip/ramp separation ([Analysis of Buzz in a Supersonic Inlet](https://core.ac.uk/download/pdf/10568098.pdf); [The Origin of Inlet Buzz in a Mach 1.7 Low Boom Inlet Design](https://sti-public.s3.us-gov-west-1.amazonaws.com/20140016538/20140016538.pdf?AWSAccessKeyId=AKIASEVSKC455OUWOA4Z&Expires=1798381066&Signature=xNWuve7eEpWatYjhsgMtNihVpBQ%3D)).
* **Micro-Ramps & Vortex Generators (MVGs):** Passive boundary-layer energization pioneered by Babinsky et al. and evaluated across supersonic/hypersonic regimes ([TU Delft SWBLI Control](https://research.tudelft.nl/files/311418203/978-3-031-86605-0_9.pdf); [Micro-Ramps for Hypersonic Flow Control](https://www.mdpi.com/2072-666X/3/2/364)).
* **Plasma & Pulsed Actuation for SWBLI:** Nanosecond-pulse dielectric barrier discharge and energy-deposition studies trading actuation authority against thermal/electrical cost ([AIAA NS-DBD SWBLI Control](https://arc.aiaa.org/doi/10.2514/1.B36530)).

**Where this PoC stands:** Rather than competing with wall-resolved LES or wind-tunnel campaigns, this repository integrates four domains (anchoring, gated bleed, `1.35x` zone-cooled SMA gating, and 1D cycle debits) into a single screening blueprint.

---

## Repository Structure

```text
supersonic-inlet-swbli-mitigation-poc/
├── README.md
├── References.md
├── LICENSE
├── CITATION.cff
├── FUNDING.yml
├── requirements.txt
├── .gitignore
├── src/
│   ├── __init__.py
│   ├── swbli_v9_4_area_sweep.py
│   ├── swbli_v10_multiphysics.py
│   ├── buzz_spectral_audit.py
│   └── ram_brayton_cycle_deck.py
├── notebooks/
│   └── colab_v10_verification.ipynb
├── data/
│   ├── swbli_v10_multiphysics_audit.json
│   ├── swbli_v10_cycle_handoff.json
│   ├── swbli_v10_ab_vbp_cycle.json
│   └── swbli_v10_dry_m28_vbp.json
└── docs/
    ├── swbli_systems_engineering_report.pdf
    └── caveats_and_scope.md

```

---

## References, Credentials & Attribution

* **References Policy:** Full citations and supporting literature notes are withheld from public repository text under the IP-protection notice in `References.md` and supplied on request.
* **Author:** Abhishek Singh — B.E./B.Tech in Electronics and Telecommunication Engineering (Maharana Pratap College of Technology, Gwalior); MBA/PGDM in Marketing (IILM Business School, Delhi); ORCID: `[https://orcid.org/0009-0004-6913-096X](https://orcid.org/0009-0004-6913-096X)`; GitHub: `[https://github.com/Abhishek1033ubuntu](https://github.com/Abhishek1033ubuntu)`.
* **Scope Disclaimers:** No formal specialization in mechanical engineering, aerospace structural airworthiness certification, or nuclear physics. (Clinical/pharmacy credentials are intentionally omitted from this engineering portfolio.)
* **AI Collaboration:** Numerical solvers, ODE/cycle formulations, and documentation drafts were developed with **Google Gemini**; physical boundaries, trade-off criteria, and verification sign-off remain with the author.
