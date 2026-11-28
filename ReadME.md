# 🏗️ 3D Space Truss / Rod System Analysis (Stiffness Matrix, MATLAB & ANSYS FEA)

A comprehensive structural engineering study of a **3D Space Rod (Truss) System**, comparing analytical **Direct Stiffness Method (DSM)** hand calculations, automated **MATLAB** matrix assembly, and 3D **Finite Element Analysis (FEA)** in **ANSYS Workbench**.

---

## 📊 Visual Overview & FEA Simulation Results

### 1. Directional Deformations ($U_x, U_y, U_z$)

| Deformation X ($U_x$) | Deformation Y ($U_y$) | Deformation Z ($U_z$) |
| :---: | :---: | :---: |
| ![Deformation X](photo/Deformation%20X.png) | ![Deformation Y](photo/Deformation%20Y.png) | ![Deformation Z](photo/Deformation%20Z.png) |

---

### 2. Axial Forces Distribution

#### Overview of All Rods
![Axial Forces Overview](photo/Axial%20Forces.png)

#### Individual Rod Axial Forces
| Rod 1 | Rod 2 |
| :---: | :---: |
| ![Axial Force Rod 1](photo/Axial%20Force%20Rod%201.png) | ![Axial Force Rod 2](photo/Axial%20Force%20Rod%202.png) |
| **Rod 3** | **Rod 4** |
| ![Axial Force Rod 3](photo/Axial%20Force%20Rod%203.png) | ![Axial Force Rod 4](photo/Axial%20Force%20Rod%204.png) |

---

### 3. Support Reactions

#### Total Support Reactions
![Total Support Reaction](photo/Total%20Support%20Reaction.png)

#### Individual Support Reactions
| Support 1 | Support 2 |
| :---: | :---: |
| ![Support Reaction 1](photo/Support%20Reaction%201.png) | ![Support Reaction 2](photo/Support%20Reaction%202.png) |
| **Support 3** | **Support 4** |
| ![Support Reaction 3](photo/Support%20Reaction%203.png) | ![Support Reaction 4](photo/Support%20Reaction%204.png) |

---

## 🗂️ Repository Structure

```text
├── ansys/
│   └── Rod System.wbpz                             # Archived ANSYS Workbench Static Structural project
├── exel/
│   ├── Table_of_parameters.xlsx                    # Input geometry, material properties & nodal loads
│   ├── rod_system_table.xlsx                       # Element connectivity, direction cosines & local stiffness
│   └── comparison_of_solutions.xlsx                # Accuracy & error comparison (Hand vs MATLAB vs ANSYS)
├── Hand Calculation/
│   └── Hand Calculation(Stiffness Matrix).pdf      # Step-by-step Direct Stiffness Method hand derivation
├── matlab/
│   ├── data_Table.m                                # MATLAB script for parameter generation & SI conversion
│   └── rod_system.m                                # MATLAB 3D truss solver (global stiffness & post-processing)
├── photo/
│   ├── Axial Force Rod 1.png ... 4.png             # Individual rod axial force contour plots
│   ├── Axial Forces.png                            # Full truss axial force distribution
│   ├── Deformation X.png, Y.png, Z.png             # Directional displacement contour plots
│   └── Support Reaction 1.png ... 4.png & Total    # Nodal reaction force vectors at supports
└── 3D_Space_Rod_FEA_Analysis.pdf                   # Complete engineering project report
```

---

## 🔬 Methodology & Workflow

1. **Analytical Direct Stiffness Method (`Hand Calculation/Hand Calculation(Stiffness Matrix).pdf`)**
   * Computed element lengths, direction cosines ($\cos\alpha, \cos\beta, \cos\gamma$), and $6 \times 6$ local-to-global stiffness matrices $[K^{(e)}]$.
   * Assembled the global stiffness matrix $[K]$, applied boundary conditions (pinned supports), and solved the linear system $[K]\{U\} = \{F\}$ for unknown nodal displacements, axial rod forces, and support reactions.

2. **MATLAB Matrix Solver (`matlab/rod_system.m` & `matlab/data_Table.m`)**
   * Automated the computation of input parameters, transformation matrices, global stiffness assembly, nodal displacements, internal element forces, and equilibrium checks.

3. **3D Finite Element Simulation (`ansys/Rod System.wbpz`)**
   * Modeled the 3D space truss in **ANSYS Workbench (Static Structural)** using line bodies / link elements (`LINK180`).
   * Extracted directional deformations ($U_x, U_y, U_z$), member axial forces, and reaction probes at all four supports.

4. **Cross-Verification (`exel/comparison_of_solutions.xlsx`)**
   * Verified 100% agreement across hand calculations, MATLAB numerical results, and ANSYS FEA outputs.

---

## 📄 Full Report

For complete derivations, stiffness matrices, nodal coordinates, and comparative tables, refer to the main report:
* 📘 [**3D_Space_Rod_FEA_Analysis.pdf**](3D_Space_Rod_FEA_Analysis.pdf)

---

## 🛠️ Software Requirements

* **ANSYS Workbench** (to open `Rod System.wbpz`)
* **MATLAB** (to run `data_Table.m` and `rod_system.m`)
* **Microsoft Excel** (for parameter and verification spreadsheets)