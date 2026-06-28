import tellurium as te
import numpy as np
import matplotlib.pyplot as plt

# ─────────────────────────────────────────────────────────────────────────────
# HYPOXIA VALIDATION PLOT — 3 panels
#
# Panel 1 (LEFT):   HIF-2α stabilization over 48 h
#                   Starts at analytical SS so lines show near-stable dynamics
# Panel 2 (MIDDLE): Free EGFR receptor levels WITHOUT EGF (72-hour pre-EGF sim)
#                   Shows HIF2a → EGFR upregulation clearly
# Panel 3 (RIGHT):  ERK transient (0–60 min) after EGF stimulation
#                   Starting from each condition's pre-equilibrated EGFR level
#
# This structure tells the biological story:
#   Hypoxia stabilises HIF2a  →  HIF2a drives more EGFR synthesis
#   →  More EGFR  →  Stronger ERK response despite Gefitinib
# ─────────────────────────────────────────────────────────────────────────────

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

# ─── Analytical HIF2a steady states ──────────────────────────────────────────
Km_O2_, k_syn_HIF_ = 8.0, 0.0023
k_deg_basal_, k_deg_PHD_ = 0.000096, 0.0022
KH_, nHill_, k_synR_hyp_ = 10.0, 2.0, 955.4
reaction_28_v0_, k_deg1_ = 100.0, 0.00125

def hif_ss(O2):
    PHD = O2 / (Km_O2_ + O2)
    return k_syn_HIF_ / (k_deg_basal_ + k_deg_PHD_ * PHD)

def egfr_ss(HIF2a, rxn28_v=reaction_28_v0_):
    fh = HIF2a**nHill_ / (KH_**nHill_ + HIF2a**nHill_)
    return (rxn28_v + k_synR_hyp_ * fh) / k_deg1_

HIF2a_norm_SS = hif_ss(21.0)           # ≈ 1.36 a.u.
HIF2a_hyp_SS  = hif_ss(1.0)            # ≈ 6.76 a.u.
EGFR_norm_SS  = egfr_ss(HIF2a_norm_SS)     # ≈ 93,900 molecules
EGFR_hyp_SS   = egfr_ss(HIF2a_hyp_SS)     # ≈ 319,700 molecules
EGFR_amp_SS   = egfr_ss(HIF2a_norm_SS, rxn28_v=400.0)  # ≈ 333,900 molecules

print(f"HIF2a SS — Norm: {HIF2a_norm_SS:.3f}  |  Hyp: {HIF2a_hyp_SS:.3f}")
print(f"EGFR SS  — Norm: {EGFR_norm_SS:.0f}  |  Hyp: {EGFR_hyp_SS:.0f}  |  Amp: {EGFR_amp_SS:.0f}")

# ─────────────────────────────────────────────────────────────────────────────
# PANEL 1: HIF-2α stabilization
#   Start HIF2a near (but not at) SS to show converging dynamics.
#   Use O2-driven kinetics; show 48 hours.
# ─────────────────────────────────────────────────────────────────────────────
SIM_HIF_END   = 48 * 60    # 48 hours in minutes
SIM_HIF_STEPS = 1000

# Normoxia HIF2a
r_norm_hif = te.loada(full_model)
r_norm_hif.O2    = 21.0
r_norm_hif.HIF2a = 1.0          # start at initial value (not SS) to show dynamics
res_norm_hif = r_norm_hif.simulate(0, SIM_HIF_END, SIM_HIF_STEPS,
                                   selections=['time', 'HIF2a'])

# Hypoxia HIF2a
r_hyp_hif = te.loada(full_model)
r_hyp_hif.O2    = 1.0
r_hyp_hif.HIF2a = 1.0           # start same IC to show divergence
res_hyp_hif = r_hyp_hif.simulate(0, SIM_HIF_END, SIM_HIF_STEPS,
                                  selections=['time', 'HIF2a'])

t_hif_h = res_norm_hif['time'] / 60.0   # → hours

print("Panel 1 (HIF2a) done.")

# ─────────────────────────────────────────────────────────────────────────────
# PANEL 2: Free EGFR WITHOUT EGF stimulation (receptor pool buildup)
#   EGF ($species_25) is set to 0 so receptors accumulate without EGF depletion.
#   HIF2a starts at analytical SS so EGFR rises driven by hypoxia module.
# ─────────────────────────────────────────────────────────────────────────────
SIM_EGFR_END   = 72 * 60    # 72 hours — enough to see most of the EGFR rise
SIM_EGFR_STEPS = 1500

def sim_egfr_noeGF(O2, HIF2a_IC, rxn28_v=100.0):
    r = te.loada(full_model)
    r.O2    = O2
    r.HIF2a = HIF2a_IC
    # Disable EGF (boundary species — set to 0 so free EGFR doesn't collapse)
    r['species_25'] = 0.0
    if rxn28_v != 100.0:
        r.reaction_28_v = rxn28_v
    res = r.simulate(0, SIM_EGFR_END, SIM_EGFR_STEPS,
                     selections=['time', 'species_1'])
    return res['time'] / 60.0, res['species_1']

print("Running Panel 2 EGFR simulations (no EGF)...")
t_egfr_h, egfr_norm = sim_egfr_noeGF(21.0, HIF2a_norm_SS)
_,               egfr_hyp  = sim_egfr_noeGF(1.0,  HIF2a_hyp_SS)
_,               egfr_amp  = sim_egfr_noeGF(21.0, HIF2a_norm_SS, rxn28_v=400.0)
print("Panel 2 (Free EGFR) done.")

# ─────────────────────────────────────────────────────────────────────────────
# PANEL 3: ERK transient after EGF stimulation
#   Each condition starts from its pre-equilibrated EGFR steady state.
#   species_25 (EGF) restored to its model default (10002000) for stimulation.
# ─────────────────────────────────────────────────────────────────────────────
SIM_ERK_END   = 60     # 60 minutes — capture full ERK transient
SIM_ERK_STEPS = 400

def sim_erk_from_SS(O2, HIF2a_IC, egfr_IC, rxn28_v=100.0):
    r = te.loada(full_model)
    r.O2    = O2
    r.HIF2a = HIF2a_IC
    r['species_1'] = egfr_IC
    if rxn28_v != 100.0:
        r.reaction_28_v = rxn28_v
    # EGF is at boundary value (10002000) by default — stimulation starts t=0
    res = r.simulate(0, SIM_ERK_END, SIM_ERK_STEPS,
                     selections=['time', '[species_10]'])
    return res['time'], res['[species_10]']

print("Running Panel 3 ERK simulations...")
t_erk, erk_norm_p3 = sim_erk_from_SS(21.0, HIF2a_norm_SS, EGFR_norm_SS)
_,     erk_hyp_p3  = sim_erk_from_SS(1.0,  HIF2a_hyp_SS,  EGFR_hyp_SS)
_,     erk_amp_p3  = sim_erk_from_SS(21.0, HIF2a_norm_SS, EGFR_amp_SS, rxn28_v=400.0)
print("Panel 3 (ERK transient) done.")

# ─────────────────────────────────────────────────────────────────────────────
# PLOTTING
# ─────────────────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))
fig.suptitle('Hypoxia/Amplification Resistance Mechanism — EGFR/ERK Model (623)',
             fontsize=16, fontweight='bold', y=1.05)

# ── Panel 1: HIF-2α ──────────────────────────────────────────────────────────
ax1 = axes[0]
ax1.plot(t_hif_h, res_norm_hif['HIF2a'],
         color='steelblue',  linewidth=2.5, label='Normoxia (21% O₂)')
ax1.plot(t_hif_h, res_hyp_hif['HIF2a'],
         color='crimson', linewidth=2.5, linestyle='--', label='Hypoxia (1% O₂)')
ax1.axhline(HIF2a_norm_SS, color='steelblue', linestyle=':', alpha=0.5,
            label=f'Norm SS ≈ {HIF2a_norm_SS:.2f}')
ax1.axhline(HIF2a_hyp_SS,  color='crimson',   linestyle=':', alpha=0.5,
            label=f'Hyp SS ≈ {HIF2a_hyp_SS:.2f}')
ax1.set_xlabel('Time (hours)', fontsize=13)
ax1.set_ylabel('HIF-2α (a.u.)', fontsize=13)
ax1.set_title('HIF-2α Stabilization', fontsize=14, fontweight='bold')
ax1.legend(fontsize=11)
ax1.grid(True, alpha=0.5)

# ── Panel 2: Free EGFR (no EGF) ──────────────────────────────────────────────
ax2 = axes[1]
ax2.plot(t_egfr_h, egfr_norm, color='steelblue',  linewidth=2.5, label='Normoxia')
ax2.plot(t_egfr_h, egfr_hyp,  color='crimson',    linewidth=2.5, linestyle='--', label='Hypoxia (1% O₂)')
ax2.plot(t_egfr_h, egfr_amp,  color='darkorange', linewidth=2.5, linestyle=':', label='Gene Amplification (4×)')
ax2.axhline(EGFR_norm_SS, color='steelblue',  linestyle=':', alpha=0.4)
ax2.axhline(EGFR_hyp_SS,  color='crimson',    linestyle=':', alpha=0.4)
ax2.axhline(EGFR_amp_SS,  color='darkorange', linestyle=':', alpha=0.4)
# Annotate SS values
ax2.annotate(f'~{EGFR_hyp_SS/1000:.0f}k',   xy=(70, EGFR_hyp_SS * 1.02),  fontsize=11, color='crimson')
ax2.annotate(f'~{EGFR_amp_SS/1000:.0f}k',   xy=(70, EGFR_amp_SS * 0.88),  fontsize=11, color='darkorange')
ax2.annotate(f'~{EGFR_norm_SS/1000:.0f}k',  xy=(70, EGFR_norm_SS * 1.02), fontsize=11, color='steelblue')
ax2.set_xlabel('Time (hours, pre-EGF)', fontsize=13)
ax2.set_ylabel('Free EGFR (molecules/cell)', fontsize=13)
ax2.set_title('EGFR Upregulation (Pre-EGF Stimulation)', fontsize=14, fontweight='bold')
ax2.legend(fontsize=11)
ax2.grid(True, alpha=0.5)

# ── Panel 3: ERK transient ────────────────────────────────────────────────────
ax3 = axes[2]
ax3.plot(t_erk, erk_norm_p3, color='steelblue',  linewidth=2.5, label='Normoxia')
ax3.plot(t_erk, erk_hyp_p3,  color='crimson',    linewidth=2.5, linestyle='--', label='Hypoxia (1% O₂)')
ax3.plot(t_erk, erk_amp_p3,  color='darkorange', linewidth=2.5, linestyle=':', label='Gene Amplification (4×)')
ax3.set_xlabel('Time (minutes, post-EGF)', fontsize=13)
ax3.set_ylabel('Active ERK (molecules/cell)', fontsize=13)
ax3.set_title('ERK Transient Response to EGF', fontsize=14, fontweight='bold')
ax3.legend(fontsize=11)
ax3.grid(True, alpha=0.5)

# --- Add an inset to zoom in exactly on the peak to show the 1k difference ---
axins = ax3.inset_axes([0.48, 0.40, 0.48, 0.48])
axins.plot(t_erk, erk_norm_p3, color='steelblue',  linewidth=2.5)
axins.plot(t_erk, erk_hyp_p3,  color='crimson',    linewidth=2.5, linestyle='--')
axins.plot(t_erk, erk_amp_p3,  color='darkorange', linewidth=2.5, linestyle=':')
axins.set_xlim(6.5, 7.5)
axins.set_ylim(566800, 567200)
axins.tick_params(axis='both', which='major', labelsize=9)
axins.grid(True, alpha=0.3)
axins.set_title('Zoom: 1k Peak Difference', fontsize=10, pad=3)
ax3.indicate_inset_zoom(axins, edgecolor="black", alpha=0.3)

plt.tight_layout()
plt.savefig('hypoxia_623_final_clean.svg', bbox_inches='tight')
print("\nSaved hypoxia_623_final_clean_high_res.svg")
