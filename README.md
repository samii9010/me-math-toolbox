# Mechanical Engineering Math Toolbox

Jupyter notebooks that connect the mathematics of a mechanical engineering degree to the engineering problems it is used for. Each notebook combines the theory, symbolic derivations with SymPy, numerical solutions with NumPy and SciPy, and plots.

## Contents

| Notebook | Topics |
|---|---|
| 01 Linear Algebra | Systems of equations, stiffness matrices, eigenvalues, modal analysis of a 3-DOF mass-spring system, LU and SVD |
| 02 Tensor Calculus | Cauchy stress tensor, principal stresses, invariants, coordinate transformations, Christoffel symbols |
| 03 Vector Calculus | Gradient, divergence and curl, visualising 2D and 3D flow fields |
| 04 Ordinary Differential Equations | Analytical solutions with SymPy, numerical integration with `solve_ivp`, phase portraits |
| 05 Partial Differential Equations | Separation of variables, method of characteristics, explicit finite-difference solver for the heat equation |
| 06 Numerical Methods | Bisection and Newton, numerical integration and differentiation, curve fitting, optimisation with constraints |
| 07 Mechanics and Applications | Mohr's circle, Euler-Bernoulli beam deflection, frequency response of a damped oscillator, isentropic compression |
| 08 Python Utilities | Plotting templates, matrix diagnostics, a base class for dynamic system simulations |

## Verification

The finite-difference heat-equation solver from notebook 05 is also available as a function in `heat_fdm.py`. The tests in `tests/` compare it with the exact separation-of-variables solution from the same notebook and check that the error falls by a factor of about four each time the grid spacing is halved, as expected for a second-order scheme.

## How to run

1. Install Python 3.8 or newer.
2. Clone this repository.
3. Install the dependencies:

   ```bash
   pip install -r requirements.txt
   ```

4. Open the notebooks:

   ```bash
   jupyter notebook
   ```

5. Run the tests:

   ```bash
   pytest
   ```
