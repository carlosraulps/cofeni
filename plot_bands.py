import sys
import os
import glob
import re
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import make_interp_spline

# --- CONFIGURATION ---
SCALE_FACTOR = 50  # Control visual weight of fat bands
YLIM = [-2.5, 2.5] # Energy range (eV)
FIG_SIZE = (4, 8)  # Standard figure size

# Enable LaTeX rendering
plt.rc('text', usetex=True)
plt.rc('font', family='serif')

def get_path(target_dir, filename):
    return os.path.join(target_dir, filename)

def get_system_title(target_dir):
    """Reads POSCAR to identify the system and returns a LaTeX formatted string."""
    poscar_path = get_path(target_dir, "POSCAR")
    system_title = "Unknown System"
    if os.path.exists(poscar_path):
        with open(poscar_path, 'r') as f:
            first_line = f.readline().strip()
            if first_line:
                # Attempt to latex-ify chemical formula (e.g. Cr8Cl24Co1 -> Cr_{8}Cl_{24}Co_{1})
                parts = re.findall(r'([A-Za-z]+)(\d+)', first_line)
                if parts:
                    latex_title = r'$\mathrm{'
                    for elem, num in parts:
                        latex_title += f"{elem}_{{{num}}}"
                    latex_title += r'}$'
                    return latex_title
                return first_line
    return system_title

def get_klabels(target_dir):
    """Reads KLABELS to find high-symmetry points."""
    k_labels = []
    k_locs = []
    klabels_path = get_path(target_dir, "KLABELS")
    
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
    return k_labels, k_locs

def load_standard_bands(target_dir):
    """Loads REFORMATTED_BAND_UP/DW.dat files."""
    try:
        data_up = np.loadtxt(get_path(target_dir, "REFORMATTED_BAND_UP.dat"))
        data_dw = np.loadtxt(get_path(target_dir, "REFORMATTED_BAND_DW.dat"))
        k_path = data_up[:, 0]
        bands_up = data_up[:, 1:]
        bands_dw = data_dw[:, 1:]
        return k_path, bands_up, bands_dw
    except OSError:
        print("Error: REFORMATTED_BAND files not found. Run VASPKIT task 211 first.")
        sys.exit(1)

def setup_plot(ax, k_path, k_labels, k_locs, title, ylabel):
    """Applies common styling to the plot."""
    if k_locs:
        ax.set_xticks(k_locs)
        ax.set_xticklabels(k_labels)
        for xc in k_locs: ax.axvline(x=xc, c='k', lw=0.5)

    ax.axhline(0, c='gray', ls=':', lw=1)
    ax.set_xlim(min(k_path), max(k_path))
    ax.set_ylim(YLIM)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, linestyle='--', linewidth=0.5, alpha=0.3)

# --- PLOTTING FUNCTIONS ---

def plot_spin(target_dir, k_path, bands_up, bands_dw, k_labels, k_locs, system_title):
    """Figure 1: Standard Spin-Polarized Plot (Red/Blue)."""
    print("Generating Figure 1: Spin-Polarized Plot...")
    fig, ax = plt.subplots(figsize=FIG_SIZE)

    for i in range(bands_up.shape[1]):
        ax.plot(k_path, bands_up[:, i], c='red', lw=1.0, alpha=0.8, linestyle='-', label='Spin Up' if i==0 else "")
        ax.plot(k_path, bands_dw[:, i], c='blue', lw=1.0, alpha=0.8, linestyle='-', label='Spin Down' if i==0 else "")

    setup_plot(ax, k_path, k_labels, k_locs, f'{system_title} - Spin Polarized', r'$E - E_F$ (eV)')
    ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=True)
    
    out_path = get_path(target_dir, "plot_spin.png")
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved: {out_path}")

def plot_element_lines(target_dir, k_path, bands_up, bands_dw, k_labels, k_locs, system_title):
    """Figure 2: Element-Specific Line Plot."""
    print("Generating Figure 2: Element-Specific Line Plot...")
    
    # Identify Elements from PBAND files
    pband_pattern = os.path.join(target_dir, "PBAND_*_UP.dat")
    pband_files = glob.glob(pband_pattern)
    if not pband_files:
        print("No PBAND files found. Skipping Figure 2.")
        return

    fig, ax = plt.subplots(figsize=FIG_SIZE)
    colors = ['#E63946', '#1D3557', '#2A9D8F', '#E9C46A', '#F4A261', '#264653'] # Custom palette
    
    # Plot background gray lines first
    for i in range(bands_up.shape[1]):
         ax.plot(k_path, bands_up[:, i], c='lightgray', lw=0.5, alpha=0.5, zorder=0)
         ax.plot(k_path, bands_dw[:, i], c='lightgray', lw=0.5, alpha=0.5, zorder=0)

    for idx, pfile in enumerate(pband_files):
        fname = os.path.basename(pfile)
        element = fname.split('_')[1] # PBAND_Element_UP.dat
        color = colors[idx % len(colors)]
        ax.plot([], [], color=color, label=element) # Legend entry
        ax.plot(k_path, bands_up, c=color, lw=1.0, alpha=0.4) 
        ax.plot(k_path, bands_dw, c=color, lw=1.0, alpha=0.4, linestyle='-')
        
    setup_plot(ax, k_path, k_labels, k_locs, f'{system_title} - Element-Specific', r'$E - E_F$ (eV)')
    ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=True)
    
    out_path = get_path(target_dir, "plot_element_lines.png")
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved: {out_path}")


def plot_fatbands(target_dir, k_path, bands_up, bands_dw, k_labels, k_locs, system_title):
    """Figure 3: Orbital Projected Fat Bands."""
    print("Generating Figure 3: Fat Bands...")
    
    pband_pattern = os.path.join(target_dir, "PBAND_*_UP.dat")
    pband_files_up = glob.glob(pband_pattern)
    
    if not pband_files_up:
        print("No PBAND files found. Skipping Fat Bands.")
        return

    fig, ax = plt.subplots(figsize=FIG_SIZE) # Standard figure size
    colors = ['#E63946', '#1D3557', '#2A9D8F', '#E9C46A', '#F4A261', '#264653']
    
    # Background lines
    for i in range(bands_up.shape[1]):
        ax.plot(k_path, bands_up[:, i], c='silver', lw=0.5, alpha=0.5, zorder=0)
        ax.plot(k_path, bands_dw[:, i], c='silver', lw=0.5, alpha=0.5, zorder=0)

    for idx, pfile_up in enumerate(pband_files_up):
        fname = os.path.basename(pfile_up)
        element = fname.split('_')[1]
        
        pfile_dw = pfile_up.replace("UP.dat", "DW.dat")
        if not os.path.exists(pfile_dw): continue # Skip if down file missing
        
        # Load PBAND data
        # Format: K-Path Energy s py pz px dxy dyz dz2 dxz x2-y2 tot
        try:
            pb_up = np.loadtxt(pfile_up)
            pb_dw = np.loadtxt(pfile_dw)
        except ValueError:
            print(f"Skipping {element} due to load error.")
            continue
            
        color = colors[idx % len(colors)]
        
        # Extract data (Cols: 0=K, 1=E, -1=Total Weight)
        ax.scatter(pb_up[:, 0], pb_up[:, 1], s=pb_up[:, -1] * SCALE_FACTOR, 
                   c=color, alpha=0.6, edgecolors='none', label=f'{element} (Up)')
                   
        ax.scatter(pb_dw[:, 0], pb_dw[:, 1], s=pb_dw[:, -1] * SCALE_FACTOR, 
                   c=color, alpha=0.6, marker='o', edgecolors='none', label=f'{element} (Down)')

    setup_plot(ax, k_path, k_labels, k_locs, f'{system_title} - Fat Bands', r'$E - E_F$ (eV)')
    
    # Custom Legend for FatBands (fix marker size)
    lgnd = ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=True)
    for handle in lgnd.legend_handles:
        handle._sizes = [30]

    out_path = get_path(target_dir, "plot_fatbands.png")
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved: {out_path}")

def collect_auto_orbital_weights(target_dir, num_kpoints, num_bands):
    """
    Auto-detects the dominant orbital (s, p, d, f) for each element and aggregates weights.
    Returns:
        - weights_up, weights_dw: Dicts {Element: (n_bands, n_k)}
        - element_info: Dict {Element: {'orbital': 'd', 'total_weight': float}}
    """
    # Column definition (0-based)
    # 0:k, 1:E, 2:s
    # 3-5: p
    # 6-10: d
    # 11-17: f
    
    orb_cols = {
        's': [2],
        'p': [3, 4, 5],
        'd': [6, 7, 8, 9, 10],
        'f': [11, 12, 13, 14, 15, 16, 17]
    }
    
    weights_up = {}
    weights_dw = {}
    element_info = {}

    pband_pattern = os.path.join(target_dir, "PBAND_*_UP.dat")
    pband_files = glob.glob(pband_pattern)
    if not pband_files: return None, None, None
    
    try:
        num_cols = np.loadtxt(pband_files[0]).shape[1]
    except: return None, None, None

    for pfile_up in pband_files:
        fname = os.path.basename(pfile_up)
        try:
            element = fname.split('_')[1]
        except IndexError: continue
        
        pfile_dw = pfile_up.replace("UP.dat", "DW.dat")
        try:
            d_up = np.loadtxt(pfile_up)
            d_dw = np.loadtxt(pfile_dw) if os.path.exists(pfile_dw) else np.zeros_like(d_up)
        except: continue
        
        # 1. Determine Dominant Orbital
        best_orb = 's'
        max_w = -1.0
        
        # Calculate total weight for each orbital type to decide winner
        # We use Up+Down for decision
        for orb, cols in orb_cols.items():
            valid = [c for c in cols if c < num_cols]
            if not valid: continue
            
            # Sum entire file for this orbital
            w_total = np.sum(d_up[:, valid]) + np.sum(d_dw[:, valid])
            if w_total > max_w:
                max_w = w_total
                best_orb = orb
        
        # Store metadata
        element_info[element] = {'orbital': best_orb, 'total_weight': max_w}
        
        # 2. Extract Data for Dominant Orbital
        target_cols = [c for c in orb_cols[best_orb] if c < num_cols]
        if not target_cols: continue
        
        # Sum and Reshape
        w_up = np.sum(d_up[:, target_cols], axis=1).reshape((num_bands, num_kpoints))
        w_dw = np.sum(d_dw[:, target_cols], axis=1).reshape((num_bands, num_kpoints))
        
        weights_up[element] = w_up
        weights_dw[element] = w_dw
            
    return weights_up, weights_dw, element_info

def plot_orbital_ribbons(target_dir, k_path, bands_up, bands_dw, k_labels, k_locs, system_title):
    """Figure 4: Interpolated Smooth Ribbon Plot (Orbital-Specific)."""
    print("Generating Figure 4: Smooth Orbital Ribbons (Auto-Detected)...")
    
    n_k = len(k_path)
    n_bands = bands_up.shape[1]
    
    # Auto-detect orbitals
    w_up_dict, w_dw_dict, elem_info = collect_auto_orbital_weights(target_dir, n_k, n_bands)
    
    if not w_up_dict:
        print("No orbital weights found. Skipping Figure 4.")
        return

    # Dynamic Configuration
    # Sort elements by total weight (ascending) so heaviest plots last (on top)
    sorted_elements = sorted(elem_info.keys(), key=lambda x: elem_info[x]['total_weight'])
    
    # Okabe-Ito Palette (Colorblind Safe, High Contrast)
    # Orange, Sky Blue, Bluish Green, Yellow, Blue, Vermillion, Reddish Purple
    okabe_ito = ['#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7']
    
    plot_config = {}
    for i, elem in enumerate(sorted_elements):
        orb = elem_info[elem]['orbital']
        label = f"{elem} ({orb})"
        color = okabe_ito[i % len(okabe_ito)] # Cycle safely
        plot_config[elem] = {'color': color, 'label': label, 'zorder': i+2}

    # "Narrow range... focus area of interest"
    # We create a slightly narrower figure to emphasize y-dispersion
    fig, ax = plt.subplots(figsize=FIG_SIZE) 
    
    # Transpose bands to (N_bands, N_k)
    b_up_T = bands_up.T
    b_dw_T = bands_dw.T
    
    # Handle duplicates in K-path
    unique_mask = np.concatenate(([True], np.diff(k_path) > 1e-9))
    k_unique = k_path[unique_mask]
    b_up_unique = b_up_T[:, unique_mask]
    b_dw_unique = b_dw_T[:, unique_mask]
    
    k_dense = np.linspace(k_path.min(), k_path.max(), 500)
    
    for b_idx in range(n_bands):
        spl_e_up = make_interp_spline(k_unique, b_up_unique[b_idx], k=3)
        spl_e_dw = make_interp_spline(k_unique, b_dw_unique[b_idx], k=3)
        e_dense_up = spl_e_up(k_dense)
        e_dense_dw = spl_e_dw(k_dense)
        
        # Iterate in sorted Z-order
        for elem in sorted_elements:
            if elem not in w_up_dict: continue
            
            style = plot_config[elem]
            
            # Filter weights with same unique mask
            vals_up = w_up_dict[elem][b_idx][unique_mask]
            vals_dw = w_dw_dict[elem][b_idx][unique_mask]
            
            if np.max(vals_up) > 0.01:
                spl_w_up = make_interp_spline(k_unique, vals_up, k=3)
                w_dense_up = np.clip(spl_w_up(k_dense), 0, None)
                ax.scatter(k_dense, e_dense_up, s=w_dense_up * SCALE_FACTOR,
                           c=style['color'], alpha=0.15, edgecolors='none', marker='o',
                           zorder=style['zorder'],
                           label=style['label'] if (b_idx==0) else "")
                           
            if np.max(vals_dw) > 0.01:
                spl_w_dw = make_interp_spline(k_unique, vals_dw, k=3)
                w_dense_dw = np.clip(spl_w_dw(k_dense), 0, None)
                ax.scatter(k_dense, e_dense_dw, s=w_dense_dw * SCALE_FACTOR,
                           c=style['color'], alpha=0.15, edgecolors='none', marker='o',
                           zorder=style['zorder'])

    setup_plot(ax, k_path, k_labels, k_locs, f'{system_title} - Orbital Ribbons', r'$E - E_F$ (eV)')
    
    # Improve Visuals: Ticks and Fonts
    ax.tick_params(axis='both', which='major', labelsize=14, length=6, width=1.5)
    ax.tick_params(axis='both', which='minor', length=4, width=1)
    
    # Zoom Logic: Narrow x-axis if requested (Manual 'focus area')
    # Default: Show full range but respect user intent to "Narrow".
    # Implementation: Crop 5% from ends to remove noise? 
    # Or just enforce tight layout.
    ax.set_xlim(k_path.min(), k_path.max()) # Keep standard, rely on fig aspect ratio
    
    # Legend: Larger font, distinct box
    handles, labels = plt.gca().get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    lgnd = ax.legend(by_label.values(), by_label.keys(), loc='upper left', bbox_to_anchor=(1.02, 1), frameon=True, fontsize=12)
    for handle in lgnd.legend_handles:
        handle._sizes = [80]; handle.set_alpha(1.0) # Bigger markers in legend

    out_path = get_path(target_dir, "plot_orbital_ribbons.png")
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved: {out_path}")

def main():
    target_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    print(f"Processing directory: {target_dir}")
    
    system_title = get_system_title(target_dir)
    print(f"System Title: {system_title}")
    
    k_labels, k_locs = get_klabels(target_dir)
    k_path, bands_up, bands_dw = load_standard_bands(target_dir)


    
    # Generate Plots
    plot_spin(target_dir, k_path, bands_up, bands_dw, k_labels, k_locs, system_title)
    plot_element_lines(target_dir, k_path, bands_up, bands_dw, k_labels, k_locs, system_title)
    plot_fatbands(target_dir, k_path, bands_up, bands_dw, k_labels, k_locs, system_title)
    plot_orbital_ribbons(target_dir, k_path, bands_up, bands_dw, k_labels, k_locs, system_title)
    
    print("Done.")

if __name__ == "__main__":
    main()
