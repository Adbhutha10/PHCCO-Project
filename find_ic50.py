import tellurium as te
import numpy as np
from scipy.optimize import root_scalar

with open('623.ant', 'r') as f:
    ant_str = f.read()

custom_modules = """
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

// --- CUSTOM PHARMACOKINETIC DRUG MODULE ---
const species $Gefitinib in compartment_0;
species Gefitinib_Bound in compartment_0;
$Gefitinib = 0.0;
Gefitinib_Bound = 0.0;

k_on_gef = 100.0;
k_off_gef = 0.005;

reaction_drug_bind:   species_1 + $Gefitinib => Gefitinib_Bound; compartment_0 * k_on_gef * species_1 * Gefitinib;
reaction_drug_unbind: Gefitinib_Bound => species_1 + $Gefitinib;  compartment_0 * k_off_gef * Gefitinib_Bound;
"""
full_model = ant_str.replace('\nend', custom_modules + '\nend')

SIM_END   = 60
SIM_STEPS = 500

def hif_ss(O2):
    PHD = O2 / (8.0 + O2)
    return 0.0023 / (0.000096 + 0.0022 * PHD)

def egfr_ss(HIF2a, rxn28_v=100.0):
    fh = HIF2a**2 / (10.0**2 + HIF2a**2)
    return (rxn28_v + 955.4 * fh) / 0.00125

def get_peak_erk(condition, dose):
    r = te.loada(full_model)
    if condition == 'Normoxia':
        pass 
    elif condition == 'Amplification':
        r.reaction_28_v = 400.0
        r['species_1'] = egfr_ss(hif_ss(21.0), 400.0)
    elif condition == 'Hypoxia':
        r.O2 = 1.0
        r.HIF2a = hif_ss(1.0)
        r['species_1'] = egfr_ss(hif_ss(1.0))
        
    r.Gefitinib = dose
    res = r.simulate(0, SIM_END, SIM_STEPS, ['time', '[species_10]'])
    return np.max(res['[species_10]'])

peak_norm_0 = get_peak_erk('Normoxia', 0.0)
peak_amp_0  = get_peak_erk('Amplification', 0.0)
peak_hyp_0  = get_peak_erk('Hypoxia', 0.0)

def objective(log_dose, condition, peak_0):
    val = get_peak_erk(condition, 10**log_dose)
    frac = (val / peak_0) * 100.0
    return frac - 50.0

try:
    res_norm = root_scalar(objective, args=('Normoxia', peak_norm_0), bracket=[-4, 4])
    print(f"Normoxia IC50: {10**res_norm.root:.4f}")
except Exception as e:
    print(f"Normoxia err: {e}")

try:
    res_amp = root_scalar(objective, args=('Amplification', peak_amp_0), bracket=[-4, 4])
    print(f"Gene Amplification (4x EGFR) IC50: {10**res_amp.root:.4f}")
except Exception as e:
    print(f"Amplification err: {e}")

try:
    res_hyp = root_scalar(objective, args=('Hypoxia', peak_hyp_0), bracket=[-4, 4])
    print(f"Hypoxia (1% O2) IC50: {10**res_hyp.root:.4f}")
except Exception as e:
    print(f"Hypoxia err: {e}")
