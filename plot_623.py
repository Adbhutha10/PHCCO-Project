import tellurium as te
import matplotlib.pyplot as plt

# Load the 623 model from Antimony string
with open('623.ant', 'r') as f:
    ant_str = f.read()
r = te.loada(ant_str)

# The 623 model time is natively in MINUTES (confirmed by diagnostic).
# COPASI also runs it in minutes. Simulate 0 → 60 minutes directly.
result = r.simulate(0, 60, 500, selections=['time', '[species_10]'])

plt.figure(figsize=(10, 6))
plt.plot(result['time'], result['[species_10]'],
         label='Normal Cell (ErkActive)', color='blue', linewidth=2)
plt.title('ERK Transient Activation (BIOMD0000000623)', fontsize=14, fontweight='bold')
plt.xlabel('Time (minutes)', fontsize=12)
plt.ylabel('Concentration', fontsize=12)
plt.legend(fontsize=11)
plt.grid(True, alpha=0.5)
plt.tight_layout()
plt.savefig('erk_transient_623.svg')
print("Successfully generated erk_transient_623.svg")
