import tellurium as te
import numpy as np
import matplotlib.pyplot as plt

# ─────────────────────────────────────────────────────────────────────────────
# DRUG WASHOUT EXPERIMENT DESIGN
#
# 3 phases (model time in MINUTES):
#   Phase 1 [0 → 30 min]:   No drug  — observe EGF-stimulated ERK baseline
#   Phase 2 [30 → 150 min]: Drug ON  — observe ERK suppression (2-hour treatment)
#   Phase 3 [150 → 450 min]: Drug OFF — observe ERK recovery (5-hour washout)
# ─────────────────────────────────────────────────────────────────────────────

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
// Physical binding mechanism with correct k_on and k_off to show true recovery physics!
const species $Gefitinib in compartment_0;
species Gefitinib_Bound in compartment_0;
$Gefitinib = 0.0;
Gefitinib_Bound = 0.0;

k_on_gef = 100.0;
k_off_gef = 0.005;

reaction_drug_bind:   species_1 + $Gefitinib => Gefitinib_Bound; compartment_0 * k_on_gef * species_1 * Gefitinib;
reaction_drug_unbind: Gefitinib_Bound => species_1 + $Gefitinib;  compartment_0 * k_off_gef * Gefitinib_Bound;
reaction_drug_complex_deg: Gefitinib_Bound => ; compartment_0 * 0.00125 * Gefitinib_Bound;
"""
full_model = ant_str.replace('\nend', custom_modules + '\nend')

# ─── Analytical steady states to prevent pathway exhaustion ───────────────────
def hif_ss(O2):
    PHD = O2 / (8.0 + O2)
    return 0.0023 / (0.000096 + 0.0022 * PHD)

def egfr_ss(HIF2a, rxn28_v=100.0):
    fh = HIF2a**2 / (10.0**2 + HIF2a**2)
    return (rxn28_v + 955.4 * fh) / 0.00125

# ─── Experiment parameters ────────────────────────────────────────────────────
DRUG_DOSE    = 10.0     # Proper IC50 dose so suppression is strong
T_BASELINE   = 30       # minutes
T_TREAT_END  = 150      # minutes
T_TOTAL      = 450      # minutes
STEPS_BASE   = 150
STEPS_TREAT  = 600
STEPS_WASH   = 1500

def simulate_washout(condition_type):
    r = te.loada(full_model)

    if condition_type == 'Normoxia':
        pass # default
    elif condition_type == 'Amplification':
        r.reaction_28_v = 400.0
        r['species_1'] = egfr_ss(hif_ss(21.0), 400.0)
    elif condition_type == 'Hypoxia':
        r.O2 = 1.0
        r.HIF2a = hif_ss(1.0)
        r['species_1'] = egfr_ss(hif_ss(1.0))

    sel = ['time', '[species_10]']

    # Phase 1: No drug — baseline ERK
    r.Gefitinib = 0.0
    res1 = r.simulate(0, T_BASELINE, STEPS_BASE, selections=sel)

    # Phase 2: Drug ON — ERK suppression
    r.Gefitinib = DRUG_DOSE
    res2 = r.simulate(T_BASELINE, T_TREAT_END, STEPS_TREAT, selections=sel)

    # Phase 3: Drug OFF — ERK recovery (washout)
    r.Gefitinib = 0.0
    res3 = r.simulate(T_TREAT_END, T_TOTAL, STEPS_WASH, selections=sel)

    t   = np.concatenate([res1['time'],        res2['time'][1:],        res3['time'][1:]])
    erk = np.concatenate([res1['[species_10]'], res2['[species_10]'][1:], res3['[species_10]'][1:]])
    return t / 60.0, erk   # convert minutes → hours

print("Simulating Normoxia...")
t_norm, erk_norm = simulate_washout('Normoxia')
print("Simulating Gene Amplification...")
t_amp,  erk_amp  = simulate_washout('Amplification')
print("Simulating Hypoxia...")
t_hyp,  erk_hyp  = simulate_washout('Hypoxia')

# ─── Phase boundaries in hours ───
T_BASE_h  = T_BASELINE  / 60
T_TREAT_h = T_TREAT_END / 60
T_TOT_h   = T_TOTAL     / 60

# ─── Plotting ─────────────────────────────────────────────────────────────────
fig, axs = plt.subplots(2, 1, figsize=(11, 8), sharex=True)

# ── Panel 1: Drug profile ──
drug_t = [0, T_BASE_h, T_BASE_h, T_TREAT_h, T_TREAT_h, T_TOT_h]
drug_v = [0, 0, DRUG_DOSE, DRUG_DOSE, 0, 0]
axs[0].fill_between(drug_t, 0, drug_v, step='post', color='mediumpurple', alpha=0.25)
axs[0].step(drug_t, drug_v, where='post', color='mediumpurple', linewidth=2.5)
axs[0].set_ylabel('[Gefitinib] (a.u.)', fontsize=11)
axs[0].set_title('Drug Treatment Profile', fontsize=12)
axs[0].annotate('Drug ON', xy=(T_BASE_h + 0.05, DRUG_DOSE * 0.95), fontsize=10, color='mediumpurple')
axs[0].annotate('Washout', xy=(T_TREAT_h + 0.05, DRUG_DOSE * 0.95), fontsize=10, color='steelblue')
axs[0].set_ylim(-1, DRUG_DOSE * 1.2)
axs[0].grid(True, alpha=0.3)

for ax in axs:
    ax.axvline(T_BASE_h,  color='gray', linestyle=':', linewidth=1.2, alpha=0.7)
    ax.axvline(T_TREAT_h, color='gray', linestyle=':', linewidth=1.2, alpha=0.7)

# ── Panel 2: ERK dynamics ──
axs[1].plot(t_norm, erk_norm, label='Normoxia',                   color='steelblue',   linewidth=2)
axs[1].plot(t_amp,  erk_amp,  label='Gene Amplification (4×EGFR)', color='darkorange',  linewidth=2, linestyle='--')
axs[1].plot(t_hyp,  erk_hyp,  label='Hypoxia (1% O₂)',            color='crimson',     linewidth=2)
axs[1].axvspan(T_BASE_h, T_TREAT_h, color='mediumpurple', alpha=0.07, label='Treatment window')

axs[1].set_ylabel('Active ERK (molecules/cell)', fontsize=11)
axs[1].set_xlabel('Time (hours)', fontsize=11)
axs[1].set_title('ERK Recovery after Gefitinib Washout — 623 Model', fontsize=12)
axs[1].legend(fontsize=10)
axs[1].grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('drug_washout_623_fixed.png', dpi=300)
print("Saved drug_washout_623_fixed.png")
