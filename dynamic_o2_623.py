import tellurium as te
import numpy as np
import matplotlib.pyplot as plt

# 1. Load the original 623 Antimony string
with open('623.ant', 'r') as f:
    ant_str = f.read()

# 2. Append the custom Hypoxia Module and Chronic EGF Setting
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

// --- FIX: CHRONIC LOW-DOSE EGF ---
// A massive EGF bolus instantly destroys the free receptor pool, causing the Free EGFR flatline.
// By holding a chronic low-dose EGF (e.g., in a bioreactor), we allow both the Free EGFR pool 
// to accumulate AND the ERK signal to dynamically track it!
species_25 := 100.0;
"""
full_model = ant_str.replace('\nend', hypoxia_module + '\nend')

def run_dynamic_simulation(frequency_hours, total_hours=48):
    t_all = []
    hif_all = []
    erk_all = []
    rec_all = []
    
    r = te.loada(full_model)
    
    total_seconds = total_hours * 3600
    step_seconds = frequency_hours * 3600
    num_steps = int(total_seconds / step_seconds)
    
    current_time = 0.0
    current_o2 = 21.0
    
    for i in range(num_steps):
        r.O2 = current_o2
        
        res = r.simulate(current_time, current_time + step_seconds, 150, 
                         selections=['time', 'HIF2a', '[species_10]', '[species_1]'])
        
        if i == 0:
            t_all.extend(res['time'])
            hif_all.extend(res['HIF2a'])
            erk_all.extend(res['[species_10]'])
            rec_all.extend(res['[species_1]'])
        else:
            t_all.extend(res['time'][1:])
            hif_all.extend(res['HIF2a'][1:])
            erk_all.extend(res['[species_10]'][1:])
            rec_all.extend(res['[species_1]'][1:])
            
        current_o2 = 1.0 if current_o2 == 21.0 else 21.0
        current_time += step_seconds
        
    return np.array(t_all) / 3600.0, np.array(hif_all), np.array(erk_all), np.array(rec_all)

frequencies = [1.0, 6.0, 24.0] 
results = {}
for freq in frequencies:
    print(f"Simulating frequency: {freq} hours")
    t, hif, erk, rec = run_dynamic_simulation(freq, total_hours=120)
    results[freq] = (t, hif, erk, rec)

fig, axes = plt.subplots(len(frequencies), 3, figsize=(16, 4 * len(frequencies)))

for i, freq in enumerate(frequencies):
    t, hif, erk, rec = results[freq]
    
    axes[i, 0].plot(t, hif, color='purple', linewidth=2)
    axes[i, 0].set_title(f'HIF-2α ({freq}hr Flicker)', fontsize=12)
    axes[i, 0].set_ylabel('HIF-2α (a.u.)', fontsize=11)
    axes[i, 0].grid(True)
    
    axes[i, 1].plot(t, rec, color='green', linewidth=2)
    axes[i, 1].set_title(f'Free EGFR ({freq}hr Flicker)', fontsize=12)
    axes[i, 1].set_ylabel('Molecules/cell', fontsize=11)
    axes[i, 1].grid(True)
    
    # Explicitly label the ERK plot to avoid scale confusion
    axes[i, 2].plot(t, erk, color='red', linewidth=2)
    axes[i, 2].set_title(f'Active ERK ({freq}hr Flicker)\n(Chronic Low-Dose EGF)', fontsize=12)
    axes[i, 2].set_ylabel('ERK (molecules)', fontsize=11)
    axes[i, 2].grid(True)
    
    for j in range(3):
        axes[i, j].set_xlabel('Time (hours)', fontsize=11)
        
        # Ensure the axes don't clip tightly around 0 if the values are low
        ymin, ymax = axes[i, j].get_ylim()
        if ymin > 0: axes[i, j].set_ylim(bottom=0)

plt.tight_layout()
plt.savefig('dynamic_o2_623_labeled.svg')
print("Saved dynamic_o2_623_labeled.svg")
