# Caveats, Boundaries & Scope (`supersonic-inlet-swbli-mitigation-poc`)

This document defines the engineering boundaries, known model caveats, and attribution policy for the V1–V10 supersonic inlet SWBLI mitigation proof-of-concept.

## 1. Reduced-Order In-Silico Boundary
* This repository implements **1D lumped ODE, thermal-balance, and station-deck simulations** (`CLOSE_VERIFIED_IN_SILICO`).
* It is **not** a substitute for:
  * 3D RANS/LES computational fluid dynamics (CFD) or coupled conjugate heat transfer (CHT),
  * physical wind-tunnel testing,
  * S-N / crack-growth structural fatigue life testing or braze/interlayer FEA,
  * formal aerospace airworthiness or propulsion certification.

## 2. Known Technical Caveats (V10 Frozen Baseline)
* **High-Mach SMA Damping Gate Dropout:** With `area_scale = 1.35x` zone cooling, the sub-skin Fe-SMA damping gate (`<= 900 K`) remains active at Mach 2.8 (`851.8 K` nominal, `876.5 K` at `+25 K` bias, `897.8 K` at `+50 K` bias), but **de-rates to OFF** at Mach 3.2 (`1,028.8 K`, `+25 K` bias) and Mach 3.6 (`1,173.8 K`, `+50 K` bias). Above Mach 2.8, Phase 1 (`SiC_f/SiC` CMC hot face, micro-cavities, `k_anchor = 0.60`, and gated bleed) carries the primary load.
* **Buzz Spectral vs. Broadband Check (Mach 2.8):** Buzz-band energy (`75.9 Hz +/- 15 Hz`) drops `-25.99%` versus `rigid`, while the instantaneous `forcing * x_s` RMS product ticks up `+2.02%` due to broadband/phase alignment—not buzz-band amplification.
* **Thermal-Stress Proxy:** The `sigma_cte_MPa` joint-stress figure (`6.3–7.5 MPa` vs. `260 MPa` cap) is a lumped sanity check on the ODE/thermal hook, not a detailed thermal-shock or cyclic fatigue analysis.
* **Propulsion Cycle Coupling:** The Station 1–8 1D Brayton/ram-cycle deck verifies positive net specific thrust under afterburner/variable-bypass (`702.7–892.6 N*s/kg`) and dry-cruise VBP (`331.9–613.8 N*s/kg` at Mach 2.8), but does not yet feed bypass heat-sink temperature rise back into `T_t_bp`.

## 3. Credentials, Attribution & AI Disclosure
* **Author:** Abhishek Singh — B.E./B.Tech in Electronics and Telecommunication Engineering (Maharana Pratap College of Technology, Gwalior); MBA/PGDM in Marketing (IILM Business School, Delhi); ORCID: `https://orcid.org/0009-0004-6913-096X`; GitHub: `https://github.com/Abhishek1033ubuntu`.
* **Specialization Boundary:** The author holds **no formal specialization** in mechanical engineering, aerospace structural airworthiness, or nuclear physics. (Clinical/pharmacy credentials are intentionally omitted from this engineering portfolio.)
* **AI-Assisted R&D:** Numerical code generation, ODE/cycle formulations, and documentation drafts were developed in collaboration with **Google Gemini**. Physical intuition, boundary constraints, trade-off criteria, and verification sign-off remain with the author.
* **Documentation & IP Policy:** Plain GitHub Markdown (no MathJax dependencies). Full bibliographic citations are withheld in `References.md` and supplied on request.
