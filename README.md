# Geertsma

MATLAB implementation of Geertsma's homogeneous half-space model for reservoir compaction and inflation.

## Exterior displacement and stress

```matlab
[uz,ur,szz,srr,stt,trz] = Geertsma_No_ToolBox( ...
    500,500,10,-10e6,2e9,0.25,37e9,[0 170 700],[0 1e-6 250],1);
```

The input order is `D, R, h, Delta_p, E, nu, K_mineral, Z, r, N_Layers`. Use metres and pascals. Depth increases downwards, radius increases outwards and tension is positive. Pressure change means final minus initial. The two displacements precede the four Cauchy stress increments. Rows correspond to depths and columns to radii. Use finite real doubles, positive dimensions and moduli, `D > h/2`, `0 <= nu < 0.5` and `K_mineral >= E/(3*(1-2*nu))`. The positive integer layer count defaults to one.

- `Geertsma_No_ToolBox` uses base MATLAB. Its angular quadrature handles the axis directly. Use `r = 0` there. Under loading, points satisfying both `D-h/2 <= Z <= D+h/2` and `r <= R` receive six NaNs and a warning. Zero pressure change or zero Biot coupling gives six zero fields.
- `Geertsma_Symbolic_Toolbox` uses elliptic functions from Symbolic Math Toolbox with numeric inputs. It requires strictly positive radii and rejects any grid containing a point on or inside the reservoir, even at zero load. Near-axis cancellation can affect this solver. Use the base MATLAB solver on and near the axis.

Each layer represents a disc at its midpoint. Increasing the number of discs does not establish the local stress inside a finite pressurized volume. Leave masked values unfilled. These solvers do not provide interior effective stress or one-sided interface limits.

## Correction and validation status

The base solver now computes compaction from pressure and material properties. Both solvers include the Biot coefficient in stress, use each layer's own radial contribution, accumulate shear with the corrected image term and return up to six fields in order. Earlier results can change in magnitude and sign.

AI assisted in identifying and implementing these corrections and preparing the synthetic regression tests. The review included OpenAI GPT-6.3 Astra (persistent reasoning). The maintainer has not independently validated these changes manually.

On 26 December 2026, both AI-assisted automated regression suites passed in MATLAB Online R2026b Update 2 (26.2.0.3468271). The base MATLAB suite passed all 32 reference rows. The Symbolic Math Toolbox suite passed all 12 shared off-axis rows. These results cover the synthetic cases and domain checks described below.

Run the checks separately from the repository root.

```matlab
verifyGeertsma()             % Base MATLAB, 32 reference rows
verifyGeertsma('symbolic')   % Optional toolbox, 12 off-axis rows
```

Both suites compare six fields for the same 12 exterior cases and check output order, grid orientation, layer sums and domain handling. The base suite adds 20 analytic-axis or Bessel reference cases. Its mask test intentionally issues one `Geertsma:SheetMask` warning. A missing toolbox produces `SKIP`. Only an explicit `PASS` counts for the requested suite.

The legacy files `Geertsma_Checklist.m`, `Geertsma_Exact.m`, `Geertsma_Example.m` and `SupportFunctions/` remain unchanged. The example clears the workspace, interpolates fields and can export a figure. Its plots across the source region are unsuitable for evaluating the exterior solution. The solvers and regression checks require none of these scripts or helpers.

Author: 

	Filipe Borges 
    
Update History:

	- 14/11/2018: Added code to calculate Heuman Lambda Function (end of main code).
    - 23/11/2024: Update plot display

References:

    Fjær, E., R. M. Holt, A. Raaen, R. Risnes, and P. Horsrud,
       2008, Petroleum related rock mechanics: Elsevier, 53.

    Geertsma, J., 1973, A basic theory of subsidence due to
      reservoir compaction: the homogeneous case: Verhandelingen
      Kon. Ned. Geol. Mijnbouwk. Gen, 28, 43-62.

    https://medium.com/@FilipeBorgesBR/modelling-reservoir-induced-displacement-using-geertsmas-equation-in-matlab-db6decb3debc
