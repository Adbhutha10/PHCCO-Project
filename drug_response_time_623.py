import tellurium as te
import numpy as np
import matplotlib.pyplot as plt

# 1. Load the 623 Antimony string
with open('623.ant', 'r') as f:
    ant_str = f.read()

# 2. Inject proper Hypoxia + PK modules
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

k_on_gef = 0.01;
k_off_gef = 0.005;

reaction_drug_bind:   species_1 + $Gefitinib => Gefitinib_Bound; compartment_0 * k_on_gef * species_1 * Gefitinib;
reaction_drug_unbind: Gefitinib_Bound => species_1 + $Gefitinib;  compartment_0 * k_off_gef * Gefitinib_Bound;
"""
full_model = ant_str.replace('\nend', custom_modules + '\nend')

# 3. Simulate Time-Course
SIM_TIME = 60
STEPS = 600
DRUG_DOSE = 2.0

# Analytical SS calculations to prevent "pathway exhaustion" during pre-simulation
def hif_ss(O2):
    PHD = O2 / (8.0 + O2)
    return 0.0023 / (0.000096 + 0.0022 * PHD)

def egfr_ss(HIF2a, rxn28_v=100.0):
    fh = HIF2a**2 / (10.0**2 + HIF2a**2)
    return (rxn28_v + 955.4 * fh) / 0.00125

def sim_drug_time(condition_type):
    r = te.loada(full_model)
    
    if condition_type == 'Normoxia':
        pass # Starts natively with 80,000 receptors
    elif condition_type == 'Amplification':
        r.reaction_28_v = 400.0
        r['species_1'] = egfr_ss(hif_ss(21.0), 400.0)
    elif condition_type == 'Hypoxia':
        r.O2 = 1.0
        r.HIF2a = hif_ss(1.0)
        r['species_1'] = egfr_ss(hif_ss(1.0))
        
    r.Gefitinib = DRUG_DOSE
    res = r.simulate(0, SIM_TIME, STEPS, ['time', '[species_10]'])
    return res['time'], res['[species_10]']

print(f"Simulating Continuous Drug Response (Dose = {DRUG_DOSE})...")
t_n, e_n = sim_drug_time('Normoxia')
t_a, e_a = sim_drug_time('Amplification')
t_h, e_h = sim_drug_time('Hypoxia')

# 4. Plotting
plt.figure(figsize=(9, 6))
plt.plot(t_n, e_n, label='Normoxia (Drug Sensitive)', color='steelblue', linewidth=2.5)
plt.plot(t_a, e_a, label='Gene Amplification (4×EGFR)', color='darkorange', linewidth=2.5, linestyle='--')
plt.plot(t_h, e_h, label='Hypoxia (1% O₂)', color='crimson', linewidth=2.5)

plt.xlabel('Time (minutes)', fontsize=12)
plt.ylabel('Active ERK (molecules/cell)', fontsize=12)
plt.title(f'Continuous Drug Treatment Response (Gefitinib = {DRUG_DOSE} a.u.)', fontsize=14, pad=15)
plt.legend(fontsize=11)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('drug_response_time_623.png', dpi=300)
print("Saved drug_response_time_623.png")
