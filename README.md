# NACA 0012 – Source Panel Method

Potential flow (inviscid, incompressible) analysis of the symmetric **NACA 0012** airfoil using the source panel method, in Python and MATLAB.

## Method
- Airfoil geometry with cosine point spacing (121 panels, including the trailing-edge panel)
- No-penetration boundary condition at each panel midpoint, solved as a linear system for the source strengths
- Tangential velocity and pressure coefficient on the surface

## Repository structure

| Path | Description |
|---|---|
| `src/` | Python and MATLAB code |
| `results/` | Plots and Cp table |
| `tests/` | Verification tests |
| `technical_report.pdf` | Technical report |
| `references.md` | References |

## Usage

Python:

```bash
pip install -r requirements.txt
python src/naca0012.py
pytest
```

MATLAB: open and run `src/naca0012.m`.

The parameters `t` (thickness), `N`, `U_inf` and `alpha_deg` (angle of attack) can be changed in the code.

## Results (zero angle of attack)

The minimum pressure coefficient is about −0.41 at x/c ≈ 0.12.

### Geometry
![Geometry](results/geometry.png)

### Source strength
![Source strength](results/source_strength.png)

### Pressure coefficient
![Cp](results/cp.png)

## Limitations
- A source-only method has no circulation, so it cannot predict lift at non-zero angle of attack. Vortex panels and the Kutta condition are needed for that.
- Viscous effects are neglected.
- Values near the blunt trailing edge are not accurate.
