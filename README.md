# 🧬 Modeling Hypoxia and EGFR Amplification in TKI Resistance (BioModels 623 Extended)

*This project was developed as part of the PHCCO summer internship program at the Indian Institute of Science (IISc), Bangalore.*

## 📌 Biological Overview
Targeted therapies, such as the Tyrosine Kinase Inhibitor (TKI) **Gefitinib**, have revolutionized the treatment of EGFR-mutated cancers. However, clinical efficacy is often limited by acquired or intrinsic drug resistance. 

This project extends the mathematical model of the **EGFR-ERK signaling pathway** ([BioModels 623](https://www.ebi.ac.uk/biomodels/BIOMD0000000623)) to computationally investigate two primary resistance mechanisms:
1. **The Tumor Microenvironment (Hypoxia):** Low oxygen levels (1% O₂) trigger the stabilization of Hypoxia-Inducible Factor 2-alpha (HIF-2α).
2. **Genetic Alterations (Gene Amplification):** Cancer cells frequently amplify the EGFR gene to aggressively upregulate receptor expression.

**The core biological question:** How do these microenvironmental and genetic factors independently and synergistically upregulate free EGFR, alter downstream ERK signaling transients, and ultimately override the inhibitory effects of TKIs?

## 🔬 What We Are Comparing
Our *in silico* experiments systematically compare three distinct cellular states:
1. **Normoxia (21% O₂):** The physiological baseline, where Gefitinib effectively blocks EGFR phosphorylation and dampens the downstream ERK survival signal.
2. **Hypoxia (1% O₂):** The stressed tumor microenvironment, where stabilized HIF-2α acts as a transcription factor to synthesize excess EGFR, acting as a receptor buffer against TKI blockade.
3. **EGFR Gene Amplification (4x):** A genetic resistance state that permanently elevates the baseline pool of EGFR molecules.

## 💡 Key Biological Takeaways
By digitizing these pathways, our simulations reveal several quantitative insights:
* **Receptor Upregulation Overwhelms Inhibition:** Both hypoxia and gene amplification massively expand the pool of uninhibited EGFR. Even at high Gefitinib concentrations, there are enough free receptors to initiate a strong downstream signal upon EGF stimulation.
* **Altered ERK Signaling Dynamics:** Resistance isn't just about steady-states; it changes the *transient* dynamics. Hypoxia significantly shifts the peak and duration of the active ERK signal, ensuring cell survival and proliferation signals are transmitted despite treatment.
* **Predictive Tipping Points:** Our dose-response and washout models allow us to mathematically predict the exact threshold of TKI concentration required to suppress the ERK signal in a hypoxic tumor versus a normoxic one.

## ⚙️ Computational Approach & Simulations
We translated these biological hypotheses into a computational framework using Python and the Systems Biology Markup Language (SBML).

### Key Experiments in this Repository:
* **`simulate_623_hypoxia_clean.py`**: Simulates the 48-hour stabilization of HIF-2α under hypoxia and tracks the subsequent alteration of the active ERK transient upon EGF binding.
* **`dose_response_623.py`**: Generates Gefitinib dose-response curves, identifying the shift in IC50 values across normoxic, hypoxic, and amplified states.
* **`drug_washout_623_egfr.py`**: Models the 24-to-72 hour recovery timeline of the EGFR-ERK pathway following the sudden removal of the TKI.
* **`dynamic_o2_623.py`**: Explores how fluctuating oxygen environments (cycling between hypoxia and normoxia) dynamically impact pathway activation.
* **`sensitivity_623.py`**: Conducts a pathway sensitivity analysis to pinpoint critical biological bottlenecks that could be targeted by novel combination therapies.

## 💻 Technical Stack & Usage
This project relies on Python and `tellurium` for SBML simulation.

**Requirements:** `python >= 3.8`, `tellurium`, `numpy`, `matplotlib`
```bash
pip install tellurium numpy matplotlib
```

**Running an Experiment:**
Execute any of the Python scripts to run the mathematical simulation and generate the corresponding high-resolution graphics.
```bash
python simulate_623_hypoxia_clean.py
```

## 📁 Repository Structure
```text
├── 623.ant                         # Antimony format of the base biological model
├── BIOMD0000000623_url.xml         # Original SBML model (EGFR-ERK pathway)
├── simulate_623_hypoxia_clean.py   # HIF-2a stabilization & ERK transients model
├── dose_response_623.py            # Generates IC50 & TKI dose-response curves
├── drug_response_*_623.py          # Extended multi-panel drug response models
├── drug_washout_623_egfr.py        # Simulates receptor recovery post-washout
├── dynamic_o2_623.py               # Models fluctuating oxygen environments
├── sensitivity_623.py              # Identifies critical pathway bottlenecks
└── *.png / *.svg                   # High-resolution simulation outputs (graphs)
```
