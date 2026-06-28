import tellurium as te
import numpy as np

with open('623.ant', 'r') as f:
    ant_str = f.read()

hypoxia_module = """
// --- CUSTOM HYPOXIA MODULE ---
species HIF2a in compartment_0;
HIF2a = 1.0;
O2 = 21.0;
Km_O2 = 8.0;
k_syn_HIF = 0.0023;
k_deg_basal = 0.000096;
k_deg_PHD = 0.0022;
KH = 10.0;
nHill = 2.0;

PHD_act := O2 / (Km_O2 + O2);
reaction_HIF_syn: => HIF2a; compartment_0 * k_syn_HIF;
reaction_HIF_deg: HIF2a => ; compartment_0 * (k_deg_basal + k_deg_PHD * PHD_act) * HIF2a;

f_HIF := HIF2a^nHill / (KH^nHill + HIF2a^nHill);
k_syn_R_hypoxia_adjusted = 955.4;
reaction_hypoxia_syn: => species_1; compartment_0 * k_syn_R_hypoxia_adjusted * f_HIF;
"""
full_model = ant_str.replace('\nend', hypoxia_module + '\nend')

def hif_ss(O2):
    PHD = O2 / (8.0 + O2)
    return 0.0023 / (0.000096 + 0.0022 * PHD)

def egfr_ss(HIF2a, rxn28_v=100.0):
    fh = HIF2a**2 / (10.0**2 + HIF2a**2)
    return (rxn28_v + 955.4 * fh) / 0.00125

HIF2a_norm = hif_ss(21.0)
HIF2a_hyp  = hif_ss(1.0)
EGFR_norm  = egfr_ss(HIF2a_norm)
EGFR_hyp   = egfr_ss(HIF2a_hyp)
EGFR_amp   = egfr_ss(HIF2a_norm, rxn28_v=400.0)

def sim_erk_peak(O2, HIF2a_IC, egfr_IC, rxn28_v=100.0):
    r = te.loada(full_model)
    r.O2 = O2
    r.HIF2a = HIF2a_IC
    r['species_1'] = egfr_IC
    if rxn28_v != 100.0:
        r.reaction_28_v = rxn28_v
    res = r.simulate(0, 60, 400, selections=['time', '[species_10]'])
    return np.max(res['[species_10]'])

peak_norm = sim_erk_peak(21.0, HIF2a_norm, EGFR_norm)
peak_hyp  = sim_erk_peak(1.0,  HIF2a_hyp,  EGFR_hyp)
peak_amp  = sim_erk_peak(21.0, HIF2a_norm, EGFR_amp, rxn28_v=400.0)

print(f"Normoxia Peak ERK: {peak_norm:.0f}")
print(f"Hypoxia Peak ERK: {peak_hyp:.0f}")
print(f"Gene Amp Peak ERK: {peak_amp:.0f}")
