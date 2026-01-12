# CrCl3 Doped for HER (Hydrogen Evolution Reaction)

This repository contains Density Functional Theory (DFT) calculation files and analysis scripts for CrCl3 doped with transition metals (Co, Fe, Ni). The study investigates the electronic properties of these systems in the context of their potential as catalysts for the Hydrogen Evolution Reaction (HER).

## Project Overview

The project utilizes a 2x2x1 supercell of CrCl3 (Cr8Cl24) as the base material, with one Co, Fe, or Ni atom replacing a Cr atom or being adsorbed (ad-atom) as per the system configuration.

### System Specifications
- **Base Material:** CrCl3 (Monolayer/Bulk)
- **Supercell:** 2x2x1
- **Dopants:** Cobalt (Co), Iron (Fe), Nickel (Ni)
- **Methodology:** Density Functional Theory (DFT) using VASP (Vienna Ab initio Simulation Package)

## Repository Structure

The repository is organized by dopant, with specific subdirectories for different types of calculations:

```text
.
├── CrCl3_2x2x1_ad_Co_relaxed.vasp  # Relaxed structure for Co-doped CrCl3
├── CrCl3_2x2x1_ad_Fe_relaxed.vasp  # Relaxed structure for Fe-doped CrCl3
├── CrCl3_2x2x1_ad_Ni_relaxed.vasp  # Relaxed structure for Ni-doped CrCl3
├── crcl3-co/                       # Calculations for Co-doped system
│   ├── static-scf/                 # Static Self-Consistent Field (SCF) files
│   └── bands/                      # Band structure calculation files
├── crcl3-fe/                       # Calculations for Fe-doped system
│   ├── static-scf/
│   └── bands/
├── crcl3-ni/                       # Calculations for Ni-doped system
│   ├── static-scf/
│   └── bands/
└── plot_bands.py                   # Script for visualizing band structures
```

### Calculation Workflow

1.  **Structural Relaxation:** Initial structures are relaxed to their ground state (found in the root directory as `.vasp` files).
2.  **Static SCF:** Performed in the `static-scf` directories to obtain the converged charge density and electronic ground state.
3.  **Band Structure:** Performed in the `bands` directories using the charge density from the SCF step to calculate eigenvalues along high-symmetry k-paths.

## Data Analysis and Visualization

### Band Structure Plotting
The `plot_bands.py` script is a comprehensive visualization tool that generates four distinct plot types:
1.  **Spin Polarized Plot (Figure 1):** Traditional energy vs k-path showing Up (red) and Down (blue) spin channels.
2.  **Element-Specific Lines (Figure 2):** Color-codes bands based on elemental identity.
3.  **Projected "Fat" Bands (Figure 3):** Uses scatter counts to represent orbital weights, allowing analysis of hybridization.
4.  **Orbital Ribbon Plots (Figure 4):** Publication-quality plots using cubic spline interpolation to generate smooth, glowing "ribbons" for specific orbitals.

#### Core Features
- **Specific Orbital Mapping:** Automatically sums relevant orbitals for key elements (e.g., d-orbitals for Cr/Co, p-orbitals for Cl).
- **Publication Ready:** Uses `FIG_SIZE = (4, 8)` for a narrow, vertical layout typical of electronic structure publications.
- **Auto-Styling:** Reads structure information from `POSCAR` to generate LaTeX-formatted titles like $Cr_{8}Cl_{24}Co_{1}$ and symmetry markers from `KLABELS`.
- **Flexible Range:** Default energy window set to `YLIM = [-2.5, 2.5]` eV relative to the Fermi level.

#### Requirements
- Python 3.x
- NumPy, SciPy (for splines), Matplotlib
- LaTeX installation (highly recommended for font rendering)

#### Usage
To generate plots for a specific system, navigate to its `bands` directory and run:
```bash
python ../../plot_bands.py .
```
*Note: Ensure that VASPKIT (task 211) has been used to generate the necessary `REFORMATTED_BAND_*.dat` and `PBAND_*.dat` files.*

## Input Parameters (Typical)
- **INCAR:** SPIN polarized (ISPIN=2), DFT+U (LDAU=True) for transition metals, and Projection settings for fat bands.
- **KPOINTS:** Gamma-centered mesh for SCF; High-symmetry path for bands.
- **POTCAR:** PAW_PBE potentials for Cr, Cl, and the dopants (Co, Fe, Ni).

## Author
[Carlos R. Primo S.] - ABC Research Group
