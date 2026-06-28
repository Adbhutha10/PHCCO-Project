import tellurium as te
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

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
reaction_drug_complex_deg: Gefitinib_Bound => ; compartment_0 * 0.00125 * Gefitinib_Bound;
"""
full_model = ant_str.replace('\nend', custom_modules + '\nend')

def hif_ss(O2):
    PHD = O2 / (8.0 + O2)
    return 0.0023 / (0.000096 + 0.0022 * PHD)

def egfr_ss(HIF2a, rxn28_v=100.0):
    fh = HIF2a**2 / (10.0**2 + HIF2a**2)
    return (rxn28_v + 955.4 * fh) / 0.00125

def sim_panel(O2_level, drug_dose):
    r = te.loada(full_model)
    r.O2 = O2_level
    r.HIF2a = hif_ss(O2_level)
    r['species_1'] = egfr_ss(hif_ss(O2_level))
    r.Gefitinib = drug_dose
    res = r.simulate(0, 240, 600, ['time', '[species_10]', 'HIF2a'])
    return res

print("Running 4 conditions...")
res1 = sim_panel(21.0, 0.0)
res2 = sim_panel(21.0, 10.0)
res3 = sim_panel(1.0, 0.0)
res4 = sim_panel(1.0, 10.0)

fig, axes = plt.subplots(2, 2, figsize=(14, 10))

def plot_res(ax, res, title, add_inset=False):
    ax.plot(res['time'], res['[species_10]'], color='red', label='ErkActive', linewidth=2)
    ax.set_xlabel('Time (min)', fontsize=11)
    ax.set_ylabel('ERK Active (molecules/cell)', fontsize=11)
    ax.set_title(title, fontweight='bold', fontsize=12)
    ax.set_ylim(0, 600000)
    
    ax2 = ax.twinx()
    ax2.plot(res['time'], res['HIF2a'], color='green', label='HIF-2α', linewidth=2, linestyle='--')
    ax2.set_ylabel('HIF-2α Level (a.u.)', fontsize=11)
    ax2.set_ylim(0, 8) 
    
    if ax == axes[0,0]:
        lines, labels = ax.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        ax.legend(lines + lines2, labels + labels2, loc='upper right')

    if add_inset:
        # Create an inset axes to zoom in on the steady state tail
        axins = ax.inset_axes([0.45, 0.40, 0.4, 0.4])
        axins.plot(res['time'], res['[species_10]'], color='red', linewidth=2)
        axins.set_xlim(50, 240)
        axins.set_ylim(0, 45000)
        axins.tick_params(axis='both', which='major', labelsize=9)
        axins.grid(True, alpha=0.3)
        axins.set_title('Zoom: Steady State', fontsize=10, pad=3)
        # Draw the zoom lines indicating where the inset is magnifying
        ax.indicate_inset_zoom(axins, edgecolor="black", alpha=0.3)

plot_res(axes[0,0], res1, '1) Normoxia (O2 = 21%), Gefitinib = 0', add_inset=True)
plot_res(axes[0,1], res2, '2) Normoxia (O2 = 21%), Gefitinib = 10.0', add_inset=True)
plot_res(axes[1,0], res3, '3) Hypoxia (O2 = 1%), Gefitinib = 0', add_inset=True)
plot_res(axes[1,1], res4, '4) Hypoxia (O2 = 1%), Gefitinib = 10.0', add_inset=True)

plt.tight_layout()
plt.savefig('drug_response_4panel_623.png', dpi=300)
print("Saved drug_response_4panel_623.png")
