import glob

files = [
    'simulate_623_hypoxia_clean.py', 
    'sensitivity_623.py', 
    'plot_623.py', 
    'dynamic_o2_623.py', 
    'drug_washout_623_egfr.py', 
    'drug_response_6panel_623.py', 
    'dose_response_623.py'
]

for f in files:
    try:
        content = open(f, 'r', encoding='utf-8').read()
        
        # Replace _high_res.png', dpi=1000
        content = content.replace("_high_res.png', dpi=1000", ".svg'")
        content = content.replace('_high_res.png", dpi=1000', '.svg"')
        
        # Replace _zoom.png', dpi=1000
        content = content.replace("_zoom.png', dpi=1000", "_zoom.svg'")
        
        # Replace .png', dpi=300
        content = content.replace(".png', dpi=300", ".svg'")
        
        # General replacements for any leftover pngs being saved
        content = content.replace(".png'", ".svg'")
        content = content.replace('.png"', '.svg"')
        
        with open(f, 'w', encoding='utf-8') as out:
            out.write(content)
        print(f"Updated {f}")
    except Exception as e:
        print(f"Error on {f}: {e}")
