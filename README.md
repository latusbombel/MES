# Overview
This repository contains implementations of the Finite Element Method (MES) applied to physical problems. The projects focus on building numerical solvers from scratch, from mesh generation to solving the resulting systems of equations. 
# Technical Stack
C++: Core numerical engine and matrix assembly.

Gauss-Legendre: Custom quadrature implementation for numerical integration.

Python: Post-processing and data visualization (Matplotlib).

# MES (Metoda Elementów Skończonych / Finite Element Method)

Repository containing C++ implementations, Python plotting scripts, reference materials, and numerical simulation outputs for 1D and 2D Finite Element Method (FEM / MES) labs and projects.

## Repository Structure

* **`lab1/`**: 1D FEM implementation and analysis (`main.cpp`, `gauss_leg.cpp`, `gauss_leg.h`, `test.cpp`), Python visualization and data-cleaning scripts (`plot.py`, `plot1.py`, `czyszczenie.py`), data files (`energie.dat`, `wekt_wlas.dat`, `macierz_O.dat`, `macierz_S.dat`, `poukladane_dane.csv`), plots (`Energia.png`, `psi.png`), and reference PDFs (`lab3_mes1d.pdf`, `bshader,+fulltext.pdf`).
* **`lab2/`**: Multi-task FEM modules (`zad1.cpp`, `zad2.cpp`, `functions.cpp`, `functions.h`, `gauss_leg.cpp`, `gauss_leg.h`, `makefile`), Python plotting scripts (`plot_zad1.py`, `plot_zad2.py`), task assignment (`Zadania FEM.pdf`), and output directories (`wyniki_zad1/` with text outputs and `wynik.png`; `wyniki_zad2/` with simulation data and GIF animations).
* **`metody obliczeniowe 2/lab1/`**: Computational Methods 2 — Lab 1 code (`lab1.cpp`), plotting script (`plot.py`), reference material (`itm2021.pdf`, `Pliki.zip`), `.dat` outputs (`s.dat`, `u0.dat`, `u_0.dat`–`u_14.dat`), and generated plots (`D_n_convergence.png`, `s.png`, `u0.png`, `u_n.png`).
* **`metody obliczeniowe 2/lab2/`**: Computational Methods 2 — Lab 2 implementations (`zad2.cpp`, `kappa.cpp`, `solveGeneralized.cpp`), plotting script (`plot.py`), reference PDF (`rw.pdf`), datasets and archives (`E_*.dat`, `K_beta_*.dat`, `S_*.dat`, `psi_11.dat`, `psi.zip`), and generated plots (`Ek_d.png`, `dE0_dEsum.png`, `delta_E.png`, `kappa_beta.png`, `psi.png`).
* **`metody obliczeniowe 2/lab3/`**: Quadratic FEM for the Poisson problem (`zad3.cpp`, `zadanie_poisson_mes_kwadratowe.pdf`), plotting script (`plot.py`), CSV/DAT results (`wezly_N*.csv`, `geste_N*.csv`, `tabela_energii.csv`, `U.dat`), and plots (`wykresy_N5.png`, `wykresy_N10.png`, `wykresy_N20.png`).
* **`metody obliczeniowe 2/lab4/`**: Quadratic FEM for the harmonic oscillator (`zadanie.cpp`, `zadanie_oscylator_harmoniczny_mes_kwadratowe.pdf`), plotting script (`plot.py`), CSV outputs (`psi_dense*.csv`, `dpsi_dense*.csv`, `tabela_*.csv`, `wyniki.zip`), and plots (`f_wlasne.png`, `pochodna.png`, `zad1do3.png`).
* **`metody obliczeniowe 2/lab5/`**: Time-dependent FEM studies (`zad.cpp`, `zczasem.pdf`), plotting scripts (`plot.py`, `plot2.py`), result files (`result1.dat`, `result2.dat`, `result6.dat`, `result24.dat`, `result48.dat`, `wyniki.zip`), and figures (`zad1.png`–`zad4b.png`).
* **`metody obliczeniowe 2/projekt/`**: 2D FEM project (`zad.cpp`, `zad2.cpp`, `mes2d.pdf`, `mes2d_II.pdf`), plotting scripts (`plot.py`, `plot2.py`), simulation outputs (`psi.dat`, `v.dat`, `T.dat`, `E.dat`, `c.dat`, `11.dat`, `19.dat`), wave/potential figures (`potencjal_2D.png`, `funkcje_falowe_V*.png`, `f_fal_x0_v*.png`), and cross-section plots (`przekroj_*.png`).
* **`polecenie.txt`**: Short assignment/instruction note at the repository root.

## Tools & Formats Used

* **Languages & Build**: C++ source/header files, `makefile`, and prebuilt binaries/object files (`.exe`, `.o`) alongside `.vscode` configuration files.
* **Visualization & Data**: Python (`plot.py` scripts) generating `.png` charts and `.gif` animations from `.csv`, `.dat`, and `.txt` outputs.
* **Documentation**: Course task and theory PDFs located within the respective lab and project folders.

## Notes

* Several folders contain compiled binaries (`.exe`, `.o`), archives (`.zip`), and large simulation outputs alongside source code. Consider adding a `.gitignore` if you plan to keep only source files and key artifacts tracked in Git.
```[cite: 1]
