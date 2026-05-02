# Modelling and Analysis

## 3.1 Stress-Strain Behaviour

The stress-strain model was developed to represent the compressive material behaviour of circular concrete columns under four confinement conditions in a controlled and directly comparable way. The purpose of the modelling was not only to draw four curves, but to define a consistent constitutive framework for:

- unconfined concrete,
- concrete confined by transverse steel only,
- concrete confined by FRP only,
- concrete confined by both transverse steel and FRP.

All four curves in `stress_strain_models.png` were generated using the same basic section geometry and material data. Only the confinement mechanism was changed between cases. This keeps the comparison focused on the effect of confinement rather than changes in section size, reinforcement layout, or plotting scale.

The stress-strain envelopes were generated in `plot_stress_strain_models.py`. The companion OpenSees script, `stress_strain_ZBH.tcl`, was used as a monotonic material-level numerical check using a zero-length element. The Python plot reports compression stress and compression strain as positive values. In OpenSees, compression follows the usual negative sign convention.

### Common Section and Material Definition

The model uses a circular reinforced concrete column section. The same geometry is adopted for all four stress-strain cases.

| Parameter | Symbol | Value |
|---|---:|---:|
| Gross diameter | `D` | 200 mm |
| Concrete cover | `c` | 25 mm |
| Tie diameter | `dst` | 10 mm |
| Tie spacing | `s` | 60 mm |
| Number of longitudinal bars | `nbars` | 6 |
| Longitudinal bar diameter | `dsl` | 7 mm |
| Unconfined concrete strength | `fco` | 30 MPa |
| Strain at unconfined peak stress | `eps_co` | 0.002 |
| Concrete elastic modulus | `Ec = 5000 sqrt(fco)` | 27386 MPa |
| Transverse steel yield strength | `fyt` | 450 MPa |
| Steel elastic modulus | `Est` | 200000 MPa |
| Ultimate steel strain | `eults` | 0.10 |
| FRP elastic modulus | `Ef` | 90000 MPa |
| FRP ultimate stress | `fultf` | 900 MPa |
| FRP ultimate strain | `eps_fu = fultf/Ef` | 0.010 |
| FRP thickness | `tf` | 0.50 mm |
| FRP volumetric ratio used in the plotted note | `rho_f` | 0.5% |

The effective confined concrete core diameter for the steel-confined calculation is:

```text
dc = D - 2c - dst
dc = 200 - 2(25) - 10
dc = 140 mm
```

The transverse steel confinement effectiveness factor is:

```text
ke = (1 - s / (2dc))^2
ke = (1 - 60 / (2 x 140))^2
ke = 0.617
```

For the Mander steel-confined case, the transverse reinforcement ratio used in the script is:

```text
rho_s = 0.0067
fyh = 450 MPa
```

The effective lateral confining pressure is calculated as:

```text
fl = 0.5 ke rho_s fyh
fl = 0.931 MPa
```

### Unconfined Concrete Model

The unconfined concrete curve is used as the reference compression envelope. It is generated using a Popovics-Saenz type stress-strain relationship for the ascending branch.

For concrete strain `eps`, unconfined strength `fco`, peak strain `eps_co`, and elastic modulus `Ec`, the normalized strain is:

```text
x = eps / eps_co
```

The secant modulus at peak stress is:

```text
Esec = fco / eps_co
```

The Popovics shape parameter is:

```text
r = Ec / (Ec - Esec)
```

The compressive stress is then:

```text
sigma_c = fco x r / (r - 1 + x^r)
```

The values used in the Python implementation are:

```text
fco = 30 MPa
eps_co = 0.002
Ec = 27386 MPa
```

The Python curve is built in three parts:

```text
0 <= eps <= 0.0025
```

Popovics-Saenz ascending branch.

```text
0.0025 < eps <= 0.0105
```

Exponential softening branch, calibrated to connect the peak-region stress to the residual branch.

```text
0.0105 < eps <= 0.040
```

Low residual branch using the same residual function used in the SM descending branch.

### Steel-Confined Concrete Model

The steel-confined concrete curve is based on the Mander confinement formulation. The confined concrete strength is calculated from the unconfined concrete strength and the effective lateral pressure provided by the transverse steel.

The confined concrete strength is:

```text
fcc = fco[-1.254 + 2.254 sqrt(1 + 7.94 fl/fco) - 2 fl/fco]
```

The corresponding strain at peak confined stress is:

```text
eps_cc = eps_co[1 + 5(fcc/fco - 1)]
```

Using:

```text
fco = 30 MPa
eps_co = 0.002
fl = 0.931 MPa
```

the model gives:

```text
fcc = 36.01 MPa
eps_cc = 0.00400
```

The ascending branch is generated using the same Popovics equation, but with `fcc` and `eps_cc` replacing `fco` and `eps_co`. This gives:

```text
x = eps / eps_cc
Esec = fcc / eps_cc
r = Ec / (Ec - Esec)
sigma_c = fcc x r / (r - 1 + x^r)
```

The Python implementation generates this branch from:

```text
0 <= eps <= eps_cc
```

After the peak, the stress is reduced using a monotonic decay branch. The post-peak branch is numerically connected to the mSM steel-governed residual branch at approximately:

```text
eps = 0.0122
```

This connection is used to keep the steel-confined envelope continuous with the calibrated post-peak stress range used for the combined confinement comparison.

### FRP-Confined Concrete Model

The FRP-only curve represents concrete confined externally by FRP without including the additional contribution of internal steel confinement in the material envelope. In the Python implementation, this case is named the SM model.

The ascending branch is defined as:

```text
sigma_c = 30[1 - exp(-eps/0.0011)] + 11(eps/0.0105)^0.8
```

for:

```text
0 <= eps <= 0.0105
```

The peak point is assigned directly as:

```text
sigma_c = 41 MPa
eps = 0.0105
```

At the FRP-controlled transition strain, a vertical stress reduction is introduced:

```text
eps = 0.0105
sigma_c: 41 MPa -> 2.2 MPa
```

The descending branch is then:

```text
sigma_c = 2.2 exp[-(eps - 0.0105)/0.006]
```

for:

```text
eps >= 0.0105
```

The FRP material parameters associated with this model are:

```text
Ef = 90000 MPa
fultf = 900 MPa
eps_fu = fultf / Ef = 0.010
tf = 0.50 mm
```

### Combined Steel and FRP Confined Concrete Model

The combined confinement curve is the mSM model. It represents a concrete core confined by both internal transverse steel and external FRP.

The ascending branch is:

```text
sigma_c = 41[1 - exp(-eps/0.0014)] + 8 sqrt(eps/0.012)
```

for:

```text
0 <= eps <= 0.012
```

The peak point is assigned directly as:

```text
sigma_c = 49 MPa
eps = 0.012
```

At the post-peak transition, a vertical stress reduction is introduced:

```text
eps = 0.012
sigma_c: 49 MPa -> 31.5 MPa
```

The descending branch is:

```text
sigma_c = 15 + 16.5 exp[-(eps - 0.012)/0.016]
```

for:

```text
0.012 <= eps <= 0.039
```

At the ultimate strain limit used in the plot, the curve is terminated by a vertical drop:

```text
eps = 0.039
sigma_c -> 0 MPa
```

This gives the complete mSM envelope used in the plotted comparison.

### Python Plot Generation Procedure

The figure is generated by defining a separate strain array and stress array for each material model:

```text
msm_envelope()
sm_envelope()
mander_envelope()
popovics_envelope()
```

Each function returns:

```text
strain array
stress array
```

The arrays are then plotted on the same axes:

```text
x-axis: strain, eps [-]
y-axis: stress, sigma [MPa]
```

The plotting limits are:

```text
0.00 <= eps <= 0.04
0 <= sigma <= 50 MPa
```

The output figure is saved as:

```text
stress_strain_models.png
```

The figure uses a common plotting style, common axis range, and common units for all four cases so that the material envelopes are directly comparable.

### OpenSees Material-Level Analysis

The OpenSees script `stress_strain_ZBH.tcl` performs a monotonic uniaxial compression material test. The analysis uses a two-node zero-length element so that the response of the material model can be obtained without introducing member geometry, boundary-condition effects, second-order effects, or section interaction effects.

The model builder is:

```text
model BasicBuilder -ndm 1 -ndf 1
```

The zero-length element is:

```text
element zeroLength 1 1 2 -mat materialTag -dir 1
```

Node 1 is fixed and node 2 is loaded in displacement control. The monotonic compression increment is:

```text
dStrain = -0.00005
numSteps = 800
```

The static analysis settings are:

```text
constraints Plain
numberer Plain
system BandGeneral
test NormDispIncr 1.0e-8 100
algorithm Newton
integrator DisplacementControl 2 1 dStrain
analysis Static
```

For each material case, OpenSees records the element force and the imposed nodal displacement:

```text
recorder Element -file caseName.out -ele 1 force
recorder Node -file caseName_strain.out -node 2 -dof 1 disp
```

The output files are:

```text
msm.out
msm_strain.out
sm.out
sm_strain.out
mander.out
mander_strain.out
popovics.out
popovics_strain.out
```

The mSM and SM material cases are defined using:

```text
uniaxialMaterial ConcreteZBH_smoothed
```

The parameters passed into `ConcreteZBH_smoothed` include:

```text
fc0, ec0, Ec
Est, fyt, eults
s, As_t
Ef, eultf, tf
D, Ds, As_l
kg_f, ks_s, ks_f
opt_steel
```

where:

```text
As_t = 0.25 pi dst^2
Ds = D - 2c
As_l = nbars x 0.25 pi dsl^2
eultf = eff fultf / Ef
```

The reference Mander and Popovics material cases are represented with simplified `Concrete01` definitions in the OpenSees material test:

```text
uniaxialMaterial Concrete01 $IDmander   -39.0 -0.004 0.0 -0.012
uniaxialMaterial Concrete01 $IDpopovics -32.0 -0.002 0.0 -0.008
```

### Modelling Scope

The stress-strain analysis is a material-level compression model. It does not include full column boundary conditions, flexure, shear, slenderness, eccentric loading, cyclic degradation, bond-slip, or member instability. Those effects are outside the scope of this material-envelope generation step.

The analysis isolates the constitutive compression response by applying the same monotonic strain-controlled loading path to each material model. The resulting envelopes are then used as the modelling basis for comparing unconfined, steel-confined, FRP-confined, and combined steel-FRP confined concrete behaviour.
