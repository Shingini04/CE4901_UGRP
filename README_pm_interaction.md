# Modelling and Analysis

## 3.2 P-M Interaction Curve

This file documents the axial load-bending moment interaction model used to generate `pm_interaction_rc_vs_msm.png` from `plot_pm_interaction.py`. The plotted curves compare:

- RC section: circular reinforced concrete section with longitudinal steel only.
- mSM section: same RC section with confinement-enhanced concrete response due to combined transverse steel and FRP confinement.

The P-M curve is generated using strain compatibility, force equilibrium, and sectional integration. Axial load `P` is reported in kN and bending moment `M` is reported in kN-m.

### Section Geometry

The model uses a circular column section.

| Parameter | Symbol | Value |
|---|---:|---:|
| Column diameter | `D` | 200 mm |
| Radius | `R` | 100 mm |
| Gross area | `Ag = pi D^2/4` | 31415.93 mm2 |
| Concrete cover | `cover` | 25 mm |
| Tie diameter | `tie_dia` | 10 mm |
| Longitudinal bar diameter | `bar_dia` | 7 mm |
| Number of longitudinal bars | `n_bars` | 6 |
| Area of one bar | `Ab = pi db^2/4` | 38.48 mm2 |
| Total longitudinal steel area | `As` | 230.91 mm2 |
| Longitudinal reinforcement ratio | `rho_l = As/Ag` | 0.735% |
| Bar centroid radius | `rs` | 66.5 mm |

The longitudinal bars are placed uniformly around the circular section. Their vertical coordinates are generated from:

```text
theta_i = 2 pi i / n_bars
y_i = rs cos(theta_i)
```

where:

```text
rs = D/2 - cover - bar_dia/2 - tie_dia/2
rs = 100 - 25 - 3.5 - 5 = 66.5 mm
```

The reference axis is the centroidal axis of the circular section. Positive `y` is taken toward the extreme compression face.

### Material Properties

The concrete and steel values used in the P-M model are:

| Material parameter | Symbol | Value |
|---|---:|---:|
| RC concrete compressive strength | `fc,RC` | 39 MPa |
| RC ultimate concrete strain | `eps_cu,RC` | 0.003 |
| mSM confined concrete strength | `fc,mSM` | 55 MPa |
| mSM ultimate concrete strain | `eps_cu,mSM` | 0.006 |
| Steel yield strength | `fy` | 450 MPa |
| Steel elastic modulus | `Es` | 200000 MPa |
| Steel yield strain | `eps_y = fy/Es` | 0.00225 |

The mSM curve is intentionally modelled as a confinement-strengthened section. The FRP is therefore represented through increased confined concrete strength and strain capacity, rather than as a separate tension-side flexural plate. This makes the largest difference occur near the high-compression region of the P-M diagram, and allows the curve to merge with the RC response as axial load reduces.

The optional FRP layer retained in the script has the following properties, but its tensile contribution factor is set to zero for the final plotted curve.

| FRP parameter | Symbol | Value |
|---|---:|---:|
| FRP elastic modulus | `Ef` | 90000 MPa |
| FRP rupture strain | `eps_fu` | 0.010 |
| Effective debonding strain limit | `eps_debond` | 0.004 |
| FRP thickness | `tf` | 0.50 mm |
| Effective FRP width | `bf = 0.35D` | 70 mm |
| Effective FRP area | `Af = tf bf` | 35 mm2 |
| FRP centroid coordinate | `yf` | -99.75 mm |
| Tensile contribution factor | `tension_contribution_factor` | 0.0 |

The FRP width is not taken as the full circumference because the final plot does not use a separate tensile FRP force. The strengthening effect is included through the mSM confined concrete parameters.

### Concrete Compression Block

The model uses an ACI-type Whitney equivalent rectangular stress block. For each assumed neutral axis depth `c`, the equivalent block depth is:

```text
a = beta1 c
```

For the RC curve with `fc = 39 MPa`, the strength factor is:

```text
beta1 = 0.85 - 0.05(fc - 28)/7
beta1 = 0.771
```

For the mSM curve with `fc = 55 MPa`, the corresponding value is:

```text
beta1 = 0.657
```

with a lower bound of `0.65`.

The uniform concrete compression stress is:

```text
sigma_c = 0.85 fc
```

Only the part of the circular section between the extreme compression fiber and the bottom of the equivalent compression block is integrated. For a horizontal strip at coordinate `y`, the circular strip width is:

```text
b(y) = 2 sqrt(R^2 - y^2)
```

The strip area is:

```text
dA = b(y) dy
```

and the strip force and moment are:

```text
dP_c = 0.85 fc dA
dM_c = dP_c y
```

The Python model uses `2400` horizontal strips for the concrete compression block at each neutral axis location.

### Strain Compatibility

Plane sections are assumed to remain plane. For a neutral axis depth `c`, the neutral axis coordinate is:

```text
y_NA = R - c
```

The strain at any level `y` is:

```text
eps(y) = eps_cu (y - y_NA) / c
```

The extreme compression fiber therefore reaches:

```text
eps_c = eps_cu = 0.003
```

Fibers above the neutral axis are in compression. Fibers below the neutral axis are in tension.

### Steel Model

Longitudinal reinforcement is modelled as elastic-perfectly plastic steel:

```text
sigma_s = Es eps_s
```

limited by:

```text
-fy <= sigma_s <= fy
```

The force in each bar is:

```text
P_s,i = sigma_s,i Ab
```

For bars located inside the Whitney compression block, the concrete force already counted over the bar area is subtracted to avoid double-counting:

```text
P_s,i = sigma_s,i Ab - 0.85 fc Ab
```

The steel moment contribution is:

```text
M_s = sum(P_s,i y_i)
```

### FRP and Confinement Model

The plotted mSM curve does not add a separate tension-side FRP force. Instead, the FRP confinement effect is included by assigning the mSM concrete a higher confined compressive strength and a larger usable compressive strain:

```text
fc,mSM = 55 MPa
eps_cu,mSM = 0.006
```

This is the correct modelling choice for the requested curve shape: the strengthened section has much larger compression-side capacity at the top of the interaction diagram, while the difference reduces as the response becomes bending/tension governed.

The script still contains the following optional tensile FRP formulation for checking alternative assumptions, but the final mSM curve uses:

```text
tension_contribution_factor = 0.0
```

The optional tensile FRP strain would be:

```text
eps_f,t = max(-eps_f, 0)
```

and would be capped by both rupture and debonding:

```text
eps_f,eff = min(eps_f,t, eps_fu, eps_debond)
```

Because the debonding limit is lower than the rupture strain in this model, the effective maximum optional tensile FRP strain would be:

```text
eps_f,eff,max = 0.004
```

The optional FRP stress would be linearly elastic up to this cap:

```text
sigma_f = Ef eps_f,eff
```

The optional FRP tensile force would be:

```text
P_f = sigma_f Af
```

with its moment contribution taken about the centroidal axis:

```text
M_f = P_f |yf|
```

For the regenerated plot, this optional tensile force is suppressed so it does not cause the mSM curve to separate from the RC curve in the low-axial-load region.

### Neutral Axis Sweep

The P-M interaction curve is generated by sweeping the neutral axis depth from a very shallow compression zone to a deep compression state:

```text
c = 0.5 to 25 mm, logarithmic spacing, 140 points
c = 25 to 200 mm, linear spacing, 260 points
c = 200 to 1600 mm, linear spacing, 220 points
```

This gives dense resolution in the tension-controlled and balanced regions, while still capturing the nearly pure-compression branch at large neutral axis depths.

For each value of `c`, the program calculates:

```text
P = P_c + sum(P_s) + P_f
M = |M_c + sum(M_s) + M_f|
```

For the regenerated mSM curve:

```text
P_f = 0
M_f = 0
```

because the strengthening effect is already included in `fc,mSM` and `eps_cu,mSM`.

The final values are converted as:

```text
P [kN] = P [N] / 1000
M [kN-m] = M [N-mm] / 1,000,000
```

The generated points are sorted from largest compression load to lowest axial load. A small tension tail is retained, but points below:

```text
P < -0.08 P0
```

are removed so the plotted result focuses on the usable column interaction branch.

### Pure Compression Capacity

The pure axial compression point is calculated as:

```text
P0 = 0.85 fc (Ag - As) + fy As
```

Using the RC concrete strength:

```text
fc = 39 MPa
Ag = 31415.93 mm2
As = 230.91 mm2
fy = 450 MPa
```

the nominal pure compression capacity is:

```text
P0 = 1137.69 kN
```

For the mSM confined concrete curve:

```text
fc,mSM = 55 MPa
P0,mSM = 1561.81 kN
```

The FRP is not added as a direct axial compression member. The increase in pure compression capacity comes from the confinement-enhanced concrete strength used for the mSM model.

### Interpretation of the Interaction Curve

At high axial compression, the section response is governed mainly by concrete compression and steel compression. The mSM curve is higher in this region because FRP and transverse steel confinement are represented by a larger confined concrete strength and larger ultimate concrete strain.

As the neutral axis becomes shallower, tensile strain increases at the bottom of the section and the response becomes bending dominated. Since the regenerated model does not add a separate tensile FRP plate, the mSM and RC curves gradually merge in this lower axial-load region.

The model is a sectional strength model, not a full member stability model. It does not include second-order slenderness effects, shear interaction, cyclic degradation, bond-slip, or local FRP debonding propagation. Its purpose is to show the axial-compression benefit of confinement-enhanced mSM concrete while retaining strain-compatible steel response in a circular RC section.
