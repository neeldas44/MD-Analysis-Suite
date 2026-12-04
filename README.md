GROMACS Post-Processing GUI
Automated MM-PBSA/GBSA Pipeline
# MD Analysis Suite

Cross-platform GUI & batch post-processing pipeline for GROMACS equilibrium MD and MM-PBSA/GBSA free energy calculations.

## Downloads (Zero Python Required)
Download the standalone binary for your OS from **Releases**:
- **Windows:** MD_Analysis_Suite-Windows-x64.exe
- **Linux:** MD_Analysis_Suite-Linux-x64 (chmod +x MD_Analysis_Suite-Linux-x64 && ./MD_Analysis_Suite-Linux-x64)
- **macOS:** MD_Analysis_Suite-macOS-arm64.zip

## Self-Contained Architecture (v1.0.1)
- **12 Embedded Analysis, Contact, Plotting & Reporting Engines:** Run 100% standalone inside the executable with zero external Python or GROMACS installation required.
- **1-Click MM-PBSA & GROMACS Engine Setup ([Setup MM-PBSA Engine]):** Built-in cross-platform bootstrapper (mmpbsa_bootstrap.py) that automatically provisions **WSL2 + Ubuntu** (on Windows) and installs **Micromamba + gmx_MMPBSA + gromacs** into ~/.md_analysis_suite across Windows, Linux, and macOS (with automatic Rosetta osx-64 fallback on Apple Silicon).
