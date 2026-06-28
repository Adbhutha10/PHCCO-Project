import tellurium as te
import numpy as np
import matplotlib.pyplot as plt
from SALib.sample import morris as salib_morris
from SALib.analyze import morris as analyze_morris

# 1. Load Model
with open('623.ant', 'r') as f:
    ant_str = f.read()

hypoxia_module = """
// --- CUSTOM HYPOXIA MODULE ---
species HIF2a in compartment_0;
HIF2a = 1.0;
O2 = 1.0; // HYPOXIA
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
// A massive 10M EGF bolus instantly destroys the free receptor pool at t=0,
// making the AUC dominated by the initial spike before Hypoxia even turns on.
// A chronic low-dose EGF allows the AUC to properly reflect the steady-state 
// temporal filtering sensitivity over the full 48 hours!
species_25 := 100.0;
"""
full_model = ant_str.replace('\nend', hypoxia_module + '\nend')

# 2. Define SALib Problem
problem = {
    'num_vars': 6,
    'names': ['Km_O2', 'k_syn_HIF', 'k_deg_basal', 'k_deg_PHD', 'KH', 'nHill'],
    'bounds': [
        [4.0, 12.0],        # Km_O2 (nominal 8.0)
        [0.001, 0.004],     # k_syn_HIF (nominal 0.0023)
        [0.00005, 0.0002],  # k_deg_basal (nominal 0.000096)
        [0.001, 0.004],     # k_deg_PHD (nominal 0.0022)
        [5.0, 20.0],        # KH (nominal 10.0)
        [1.0, 4.0]          # nHill (nominal 2.0)
    ]
}

# 3. Generate Samples
print("Generating SALib Morris samples...")
N_samples = 100
param_values = salib_morris.sample(problem, N=N_samples, num_levels=4, optimal_trajectories=None)
print(f"Total simulations to run: {len(param_values)}")

# 4. Simulation Wrapper
r_model = te.loada(full_model)

# Calculate Normoxia Baseline AUC (with chronic EGF)
r_model.resetAll()
r_model.O2 = 21.0
res_base = r_model.simulate(0, 48*60, 500, selections=['time', '[species_10]'])   # 48h in minutes
baseline_auc = np.trapezoid(res_base['[species_10]'], res_base['time'])
print(f"Baseline Normoxia ERK AUC (Chronic EGF): {baseline_auc:.2e}")

def evaluate_model(params):
    r_model.resetAll()
    r_model.O2 = 1.0 # Evaluate under Hypoxia
    r_model.Km_O2 = params[0]
    r_model.k_syn_HIF = params[1]
    r_model.k_deg_basal = params[2]
    r_model.k_deg_PHD = params[3]
    r_model.KH = params[4]
    r_model.nHill = params[5]
    
    try:
        # Simulate 48 hours
        res = r_model.simulate(0, 48*60, 500, selections=['time', '[species_10]'])
        auc = np.trapezoid(res['[species_10]'], res['time'])
        # Normalize to Fold-Change over Baseline Normoxia
        return auc / baseline_auc
    except Exception as e:
        return 0.0

# 5. Run Evaluations
Y = np.zeros([param_values.shape[0]])
for i, X in enumerate(param_values):
    Y[i] = evaluate_model(X)
    if (i+1) % 100 == 0:
        print(f"Completed {i+1} / {len(param_values)} simulations...")

# 6. Analyze Results
print("Analyzing results...")
Si = analyze_morris.analyze(problem, param_values, Y, conf_level=0.95, print_to_console=False)

# 7. Plotting
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))

mu_star = Si['mu_star']
sigma = Si['sigma']
names = problem['names']

# Sort by mu_star descending
sorted_indices = np.argsort(mu_star)[::-1]
sorted_names = [names[i] for i in sorted_indices]
sorted_mu_star = [mu_star[i] for i in sorted_indices]
sorted_sigma = [sigma[i] for i in sorted_indices]

# Panel 1: Bar Chart
x_pos = np.arange(len(sorted_names))
ax1.bar(x_pos, sorted_mu_star, yerr=sorted_sigma, align='center', alpha=0.8, ecolor='black', capsize=10, color='skyblue')
ax1.set_ylabel('$\mu^*$ (Fold-Change Influence on ERK)', fontsize=11)
ax1.set_xticks(x_pos)
ax1.set_xticklabels(sorted_names, rotation=45, ha='right', fontsize=11)
ax1.set_title('Morris $\mu^*$ Values (Main Effects)\n(Chronic Low-Dose EGF)', fontsize=12)
ax1.yaxis.grid(True)

# Panel 2: Scatter Plot
ax2.scatter(mu_star, sigma, color='darkred', s=100, alpha=0.7)
for i, name in enumerate(names):
    ax2.annotate(name, (mu_star[i], sigma[i]), xytext=(5, 5), textcoords='offset points', fontsize=11)

mid_mu = np.median(mu_star)
mid_sigma = np.median(sigma)
ax2.axvline(x=mid_mu, color='gray', linestyle='--', alpha=0.5)
ax2.axhline(y=mid_sigma, color='gray', linestyle='--', alpha=0.5)

ax2.set_xlabel('$\mu^*$ (Influence / Linearity)', fontsize=11)
ax2.set_ylabel('$\sigma$ (Non-linear / Interactions)', fontsize=11)
ax2.set_title('Morris Scatter Plot ($\mu^*$ vs $\sigma$)\n(Chronic Low-Dose EGF)', fontsize=12)
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('sensitivity_analysis_623_fixed.svg')
print("Saved sensitivity_analysis_623_fixed.svg")
