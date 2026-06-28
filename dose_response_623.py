import tellurium as te
import numpy as np
import matplotlib.pyplot as plt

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

// INCREASED k_on_gef massively so it can competitively out-bind EGF ligand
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

print("Calculating untreated baselines...")
peak_norm_0 = get_peak_erk('Normoxia', 0.0)
peak_amp_0  = get_peak_erk('Amplification', 0.0)
peak_hyp_0  = get_peak_erk('Hypoxia', 0.0)

doses = np.logspace(-2, 3, 20)
fracs_norm, fracs_amp, fracs_hyp = [], [], []

print(f"Running dose-response over {len(doses)} doses...")
for dose in doses:
    fracs_norm.append((get_peak_erk('Normoxia', dose) / peak_norm_0) * 100.0)
    fracs_amp.append((get_peak_erk('Amplification', dose) / peak_amp_0) * 100.0)
    fracs_hyp.append((get_peak_erk('Hypoxia', dose) / peak_hyp_0) * 100.0)

plt.figure(figsize=(9, 6))
plt.plot(doses, fracs_norm, marker='o', color='steelblue', label='Normoxia (Drug Sensitive)', linewidth=2)
plt.plot(doses, fracs_amp,  marker='s', color='darkorange', label='Amplification (4x EGFR)', linewidth=2, linestyle='--')
plt.plot(doses, fracs_hyp,  marker='^', color='crimson',    label='Hypoxia (1% O₂)',         linewidth=2)

plt.axhline(50, color='gray', linestyle=':', alpha=0.7)
plt.text(0.012, 52, 'IC50 Threshold', color='gray', fontsize=11)

plt.xscale('log')
plt.xlabel('Gefitinib Dose (Log Scale)', fontsize=14)
plt.ylabel('Peak ERK Fraction (% of Untreated)', fontsize=14)
plt.title('Gefitinib IC50 Shift Curve (Resistance Profile)', fontsize=16, fontweight='bold', pad=15)
plt.legend(fontsize=12)
plt.grid(True, alpha=0.5)
plt.tight_layout()
plt.savefig('dose_response_623_fixed.svg')
print("Saved dose_response_623_fixed_high_res.svg")

# --- Create a completely separate zoomed-in graph ---
fig2, ax2 = plt.subplots(figsize=(7, 5))
ax2.plot(doses, fracs_norm, marker='o', color='steelblue', label='Normoxia', linewidth=3, markersize=8)
ax2.plot(doses, fracs_amp,  marker='s', color='darkorange', label='Amplification', linewidth=3, linestyle='--', markersize=8)
ax2.plot(doses, fracs_hyp,  marker='^', color='crimson',    label='Hypoxia',         linewidth=3, markersize=8)

ax2.axhline(50, color='black', linestyle='--', linewidth=2, alpha=0.7)
ax2.text(5.5, 50.5, 'IC50 Threshold (50%)', color='black', fontsize=12, fontweight='bold')

ax2.set_xscale('log')
ax2.set_xlim(5, 50)
ax2.set_ylim(35, 65)

ax2.set_xlabel('Gefitinib Dose (Log Scale)', fontsize=14)
ax2.set_ylabel('Peak ERK Fraction (%)', fontsize=14)
ax2.set_title('Zoomed View: IC50 Crossings', fontsize=16, fontweight='bold', pad=15)

ax2.tick_params(axis='both', which='major', labelsize=12)
ax2.legend(fontsize=12, loc='lower left')
ax2.grid(True, alpha=0.4)

plt.tight_layout()
plt.savefig('dose_response_623_zoom.svg')
print("Saved dose_response_623_zoom.svg")
