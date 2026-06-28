# EGFR-ERK Pathway Model (BioModels 623) Extended

## 📌 Overview
This computational systems biology project extends the established EGFR-ERK mathematical model ([BioModels 623](https://www.ebi.ac.uk/biomodels/BIOMD0000000623)) to investigate the mechanisms of targeted therapy resistance in cancer. By integrating custom modules for hypoxia-driven HIF-2α stabilization and gene amplification, the project simulates how these microenvironmental and genetic factors synergistically upregulate EGFR, alter ERK signaling dynamics, and drive resistance to Tyrosine Kinase Inhibitors (TKIs) such as Gefitinib.

## 🧬 Biological Context
While targeted therapies like Gefitinib show high initial efficacy against EGFR-mutated cancers, tumors frequently develop resistance. This project mathematically models two primary resistance mechanisms:
* **Hypoxia (Low Oxygen)**: Drives the stabilization of HIF-2α, leading to downstream transcriptional changes.
* **Gene Amplification**: Synergizes with HIF-2α to significantly upregulate the synthesis of free EGFR molecules on the cell surface.
* **TKI Resistance**: This massive receptor upregulation overrides the inhibitory effects of Gefitinib, altering the ERK signaling transient and allowing cancer cells to survive.

## ⚙️ Key Features & Simulations
The repository contains several distinct *in silico* experiments:
1. **Hypoxia & ERK Transients** (`simulate_623_hypoxia_clean.py`, `erk_transient_623.py`): Models the stabilization of HIF-2α over 48h and the subsequent alteration of the active ERK peak upon EGF stimulation.
2. **Dose-Response Modeling** (`dose_response_623.py`): Generates dose-response curves for Gefitinib under varying oxygen levels and EGFR amplification states.
3. **Multi-Panel Drug Response** (`drug_response_4panel_623.py`, `drug_response_6panel_623.py`): Simulates extended drug response models over multiple pathways.
4. **Drug Washout Scenarios** (`drug_washout_623.py`, `drug_washout_623_egfr.py`): Simulates the recovery of the EGFR-ERK pathway 24-72 hours after the removal of the TKI.
5. **Dynamic Oxygen Fluctuations** (`dynamic_o2_623.py`): Tracks pathway behavior under varying O₂ conditions over time.
6. **Sensitivity Analysis** (`sensitivity_623.py`): Identifies critical bottlenecks and tipping points within the pathway.

## 💻 Tech Stack & Requirements
This project relies on Python and the SBML (Systems Biology Markup Language) ecosystem.

**Dependencies:**
* `python >= 3.8`
* `tellurium` (for SBML simulation)
* `numpy`
* `matplotlib` (for data visualization)

You can install the required packages using pip:
```bash
pip install tellurium numpy matplotlib
```

## 🚀 Usage
To run any of the simulations, simply execute the corresponding Python script. For example, to run the main hypoxia simulation:

```bash
python simulate_623_hypoxia_clean.py
```
Each script will output high-resolution `.png` and `.svg` graphics directly into the repository directory.

## 📁 Repository Structure
```text
├── 623.ant                         # Antimony representation of the base model
├── BIOMD0000000623_url.xml         # Original SBML model from BioModels database
├── simulate_623_hypoxia_clean.py   # Main script: HIF-2a stabilization & ERK transients
├── dose_response_623.py            # Generates TKI dose-response curves
├── drug_response_*_623.py          # Scripts for generating multi-panel drug responses
├── drug_washout_623_egfr.py        # Simulates receptor recovery post-washout
├── dynamic_o2_623.py               # Models fluctuating oxygen environments
├── sensitivity_623.py              # Pathway sensitivity analysis
└── *.png / *.svg                   # Generated high-resolution and vector graphics
```

## 📊 Outputs
The generated plots clearly visualize the quantitative differences between:
1. **Normoxia (21% O₂)**
2. **Hypoxia (1% O₂)**
3. **Gene Amplification (4x)**

These visualizations offer predictive insights into the exact tipping points where cells bypass TKI inhibition, aiding in the conceptualization of new combination therapies and alternative dosing schedules.
