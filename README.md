# Axisymmetric Steady-State Viscoelastodynamic BEM (`AXIDIN`)

This repository contains a modernized **Fortran 90** implementation of the **Axisymmetric Steady-State Viscoelastodynamic Boundary Element Method (BEM)** in cylindrical meridian coordinates $(r, z)$, paired with **Gmsh** mesh generation and **Python (`meshio`, `numpy`, `matplotlib`)** pre- and post-processing.

Based on:
- **Carrion, R. (2000)**. *Síntese de Concentrador Acústico através de uma Formulação Axi-simétrica do Método dos Elementos de Contorno*. M.Sc. Dissertation, Faculdade de Engenharia Mecânica, UNICAMP.
- **Wang, H. C. & Banerjee, P. K. (1990)**. *Generalized axisymmetric elastodynamic analysis by boundary element method*. International Journal for Numerical Methods in Engineering, 30(1), 115–131.
- **Becker, A. A. (1992)**. *The Boundary Element Method in Engineering: A Complete Course*. McGraw-Hill.

---

## Key Features

1. **Singular-Subtraction Axisymmetric Viscoelastodynamic Formulation**:
   - Regularizes singular and quasi-singular integrals by decomposing the dynamic influence matrices into static axisymmetric Kermanidis–Cruse elliptic-integral matrices ($[H_{\text{est}}]$, $[G_{\text{est}}]$) plus smooth circumferential integrals of the difference between 3D Helmholtz-type viscoelastodynamic and 3D Kelvin static fundamental solutions:

     ```math
     \begin{aligned}
     [H(\omega)] &= [H_{\text{est}}] + \int_S \int_0^{2\pi} \bigl([T_{3\text{D}}^*(\omega)] - [T_{3\text{D}}^*]_{\text{est}}\bigr)\, r_Q \,\mathrm{d}\theta\,\mathrm{d}\Gamma \\
     [G(\omega)] &= [G_{\text{est}}] + \int_S \int_0^{2\pi} \bigl([U_{3\text{D}}^*(\omega)] - [U_{3\text{D}}^*]_{\text{est}}\bigr)\, r_Q \,\mathrm{d}\theta\,\mathrm{d}\Gamma
     \end{aligned}
     ```

   - Supports structural hysteretic damping via complex shear modulus $\mu^* = \mu(1 + 2i\eta)$.

2. **Modern Fortran 90 Architecture (`axidin.exe`)**:
   - Eliminates all legacy `COMMON` blocks (`COMMUN.FOR`) and fixed-size arrays in favor of `data_mod.f90` with dynamic memory allocation (`allocatable`).
   - Enforces 64-bit double precision (`-fdefault-real-8 -fdefault-double-8`) and `implicit none` across all modules.
   - Pre-computes Gauss–Legendre quadrature nodes/weights (`GAULEG`) and complex wave-number reciprocals (`1/ZKP_C`, `1/ZKS_C`), eliminating 6.7 billion runtime complex divisions (`__divdc3`).
   - Parallelizes the boundary element matrix assembly (`HGMATEC`) across source elements using **OpenMP** (`!$OMP PARALLEL DO`) and solves the complex system $[A]\lbrace x\rbrace = \lbrace f\rbrace$ using **LAPACK (`ZGESV`)**, achieving a **~23x speedup** (~19 seconds vs. ~452 seconds for 129 frequencies).

3. **Gmsh + Meshio Python Workflow**:
   - `barra.geo` / `barra.msh`: Axisymmetric meridian generator mesh with 64 constant boundary elements (`line`) and 350 quadrilateral domain cells (`quad`).
   - `input_data.py`: Configures material properties, frequency sweep, and boundary conditions for both benchmark problems from Chapter 4.2 of Carrion (2000):
     - `problem = 1`: Fixed-Fixed Solid Cylinder under Harmonic Axial Band Traction (Section 4.2.2).
     - `problem = 2`: Fixed-Free Solid Cylinder under Harmonic End Axial Traction (Section 4.2.1).
   - `preproc.py`: Reads `barra.msh` via `meshio`, plots `geometry.png`, and generates `axidin.dat`.
   - `posproc.py`: Parses `s129fri.dat`, `s129ffa.dat`, and `s129fm.dat`, validates resonance frequencies and axial vibration mode shapes against the exact 1D analytical solutions, and generates `result_plot.png`.

---

## Project Structure

### Fortran 90 Source Files
- `data_mod.f90`: Dynamic arrays and shared physical/geometric parameters.
- `io_mod.f90`: Unified (`axidin.dat`) and legacy (`ebff64f1.dat` + `ebff64f2.dat`) input/output routines (`INPUTEC`, `OUTPTEC`).
- `assembly_mod.f90`: Axisymmetric static (`ESTAXI`) and viscoelastodynamic (`HGMATEC`, `EXTIEDC`, `LOCIEDC`, `SF3DDAX`, `DIFSF3D`, `INTEREC`) integration routines.
- `solver_mod.f90`: Complex linear system solver (`SOLVER`) wrapping LAPACK `ZGESV`.
- `main.f90`: Main driver program (`AXIDIN`).
- `Makefile` & `build.bat`: Build scripts for Windows/MSYS2 (`gfortran`).

### Python & Mesh Files
- `barra.geo` / `barra.msh`: Gmsh geometry and mesh files.
- `input_data.py`: Problem definitions (`problem=1` and `problem=2`).
- `preproc.py`: Pre-processor (`barra.msh` $\rightarrow$ `axidin.dat`, `geometry.png`).
- `posproc.py`: Post-processor (`s129*.dat` $\rightarrow$ analytical validation table & `result_plot.png`).

---

## Compilation & Execution

```powershell
# 1. Compile the Fortran 90 solver
.\build.bat

# 2. Run Problem 1 (Fixed-Fixed Bar - Section 4.2.2)
python preproc.py --problem 1 --plot geometry.png
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
.\axidin.exe
python posproc.py --problem 1 --plot result_plot.png

# 3. Run Problem 2 (Fixed-Free Bar - Section 4.2.1)
python preproc.py --problem 2 --plot geometry_fixed_free.png
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
.\axidin.exe
python posproc.py --problem 2 --plot result_plot_fixed_free.png
```
