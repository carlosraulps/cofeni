import sys
import os
import glob
import matplotlib.pyplot as plt
import numpy as np

# --- 1. SETUP & PORTABILITY ---
target_dir = sys.argv[1] if len(sys.argv) > 1 else "."
print(f"Processing directory: {target_dir}")

def get_path(filename):
    return os.path.join(target_dir, filename)

# --- 2. READ POSCAR TITLE ---
poscar_path = get_path("POSCAR")
system_title = "Unknown System"
if os.path.exists(poscar_path):
    with open(poscar_path, 'r') as f:
        first_line = f.readline().strip()
        if first_line:
            system_title = first_line
            print(f"System identified from POSCAR: {system_title}")

# --- 3. READ KLABELS (X-axis) ---
k_labels = []
k_locs = []
klabels_path = get_path("KLABELS")

if os.path.exists(klabels_path):
    with open(klabels_path, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) == 2:
                try:
                    coord = float(parts[1])
                    label = parts[0]
                    if label.upper() in ["G", "GAMMA"]: label = r'$\Gamma$'
                    k_labels.append(label)
                    k_locs.append(coord)
                except ValueError: continue

# --- 4. LOAD STANDARD BANDS ---
try:
    data_up = np.loadtxt(get_path("REFORMATTED_BAND_UP.dat"))
    data_dw = np.loadtxt(get_path("REFORMATTED_BAND_DW.dat"))
    k_path = data_up[:, 0]
    bands_up = data_up[:, 1:]
    bands_dw = data_dw[:, 1:]
except OSError:
    print("Error: REFORMATTED_BAND files not found. Run VASPKIT task 211 first.")
    sys.exit(1)

# ==========================================
# PLOT 1: STANDARD LINE PLOT
# ==========================================
print("Generating Standard Plot...")
fig, ax = plt.subplots(figsize=(6, 8))

for i in range(bands_up.shape[1]):
    ax.plot(k_path, bands_up[:, i], c='red', lw=1.0, alpha=0.8, label='Spin Up' if i==0 else "")
    ax.plot(k_path, bands_dw[:, i], c='blue', lw=1.0, alpha=0.8, ls='--', label='Spin Down' if i==0 else "")

# Formatting
if k_locs:
    ax.set_xticks(k_locs)
    ax.set_xticklabels(k_labels)
    for xc in k_locs: ax.axvline(x=xc, c='k', lw=0.5)

ax.axhline(0, c='gray', ls=':', lw=1)
ax.set_xlim(min(k_path), max(k_path))
ax.set_ylim(-4, 4) # Adjust energy range
ax.set_ylabel(r'$E - E_F$ (eV)')
ax.set_title(f'{system_title} - Standard Bands')
ax.legend(loc='upper right')

plt.savefig(get_path("band_structure_std.png"), dpi=300, bbox_inches='tight')
plt.close()


# ==========================================
# PLOT 2: FAT BANDS (Projected)
# ==========================================
# Find all PBAND files
pband_files_up = glob.glob(os.path.join(target_dir, "PBAND_*_UP.dat"))

if not pband_files_up:
    print("No PBAND files found. Skipping Fat Bands.")
else:
    print(f"Found projected bands for: {[os.path.basename(f) for f in pband_files_up]}")
    
    # We will make ONE plot with all components overlayed
    fig, ax = plt.subplots(figsize=(8, 10))
    
    # Define colors for different elements (add more if needed)
    colors = ['red', 'blue', 'green', 'orange', 'purple', 'cyan']
    
    # Plot faint background lines first
    for i in range(bands_up.shape[1]):
        ax.plot(k_path, bands_up[:, i], c='gray', lw=0.5, alpha=0.3)
        ax.plot(k_path, bands_dw[:, i], c='gray', lw=0.5, alpha=0.3)

    # Loop through found elements
    for idx, pfile in enumerate(pband_files_up):
        # Extract Element Name (e.g., PBAND_Co_UP.dat -> Co)
        fname = os.path.basename(pfile)
        element = fname.split('_')[1] 
        
        # Load UP and DOWN data
        # Note: PBAND format usually: K Energy s py pz px dxy ... tot (Last column is usually Total)
        # We assume the LAST column is the total projection for that atom
        pb_up = np.loadtxt(pfile)
        pb_dw = np.loadtxt(pfile.replace("_UP.dat", "_DW.dat"))
        
        # Flatten for scatter plot
        # We need to reshape: (k_points * num_bands)
        k_flat = np.tile(pb_up[:, 0], bands_up.shape[1])
        
        # Extract energies (Column 1 is Energy in PBAND)
        # WARNING: VASPKIT PBAND structure is [K-Path, Energy, ...orbitals..., Total]
        # Let's verify columns. Usually Col 0 is K, Col 1 is Energy. The last Col is Total.
        
        e_flat_up = pb_up[:, 1] # Energy is usually col 1
        w_flat_up = pb_up[:, -1] # Last column is total weight
        
        e_flat_dw = pb_dw[:, 1]
        w_flat_dw = pb_dw[:, -1]
        
        # Normalize weights for marker size (Adjust 'scale' to make dots bigger/smaller)
        scale = 20 
        
        color = colors[idx % len(colors)]
        
        # Plot Scatter (Fat Bands)
        # Spin UP (Solid circles)
        ax.scatter(pb_up[:, 0], e_flat_up, s=w_flat_up*scale, c=color, 
                   alpha=0.6, label=f'{element} (Up)', edgecolors='none')
                   
        # Spin DOWN (Empty circles or different marker)
        # Usually fat bands are messy if we plot both spins with weights. 
        # Let's plot Spin Down as triangles to differentiate
        ax.scatter(pb_dw[:, 0], e_flat_dw, s=w_flat_dw*scale, c=color, 
                   marker='v', alpha=0.6, label=f'{element} (Down)')

    # Formatting
    if k_locs:
        ax.set_xticks(k_locs)
        ax.set_xticklabels(k_labels)
        for xc in k_locs: ax.axvline(x=xc, c='k', lw=0.5)

    ax.axhline(0, c='gray', ls=':')
    ax.set_xlim(min(k_path), max(k_path))
    ax.set_ylim(-4, 4)
    ax.set_ylabel(r'$E - E_F$ (eV)')
    ax.set_title(f'{system_title} - Projected Fat Bands')
    
    # Custom Legend
    lgnd = ax.legend(loc='upper right', markerscale=1.0)
    # Fix legend marker sizes so they look visible even if weights are small
    for handle in lgnd.legend_handles:
        handle._sizes = [30]

    plt.savefig(get_path("band_structure_fat.png"), dpi=300, bbox_inches='tight')
    print(f"Fat Band plot saved to {get_path('band_structure_fat.png')}")
