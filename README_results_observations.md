# Results and Observations

## Stress-Strain Response

Figure 4 compares the compressive stress-strain envelopes for unconfined concrete, steel-confined concrete, FRP-confined concrete, and combined steel-FRP confined concrete. The curves were generated using the same circular column geometry and material framework, so the numerical differences are attributed to the confinement model.

| Model | Confinement condition | Peak stress | Strain at peak stress | Ultimate/plotted strain |
|---|---|---:|---:|---:|
| Popovics-Saenz | Unconfined concrete | 30.00 MPa | 0.00200 | 0.04000 |
| Mander | Steel confinement only | 36.01 MPa | 0.00400 | 0.01220 |
| SM | FRP confinement only | 41.00 MPa | 0.01050 | 0.03800 |
| mSM | Steel + FRP confinement | 49.00 MPa | 0.01200 | 0.03900 |

The steel-confined Mander model increases the peak compressive stress from `30.00 MPa` to `36.01 MPa`, which is a `20.0%` increase over the unconfined Popovics-Saenz reference. The strain at peak stress also increases from `0.00200` to `0.00400`, giving approximately a `100%` increase in peak strain.

The FRP-only SM model reaches a peak stress of `41.00 MPa` at a strain of `0.01050`. Relative to the unconfined concrete model, this corresponds to a `36.7%` increase in peak stress and a `425%` increase in strain at peak stress.

The combined mSM model gives the largest compressive envelope. Its peak stress is `49.00 MPa` at a strain of `0.01200`. Compared with unconfined concrete, this is a `63.3%` increase in peak stress and approximately a `500.7%` increase in strain at peak stress.

Compared with the steel-confined Mander model, the mSM model increases the peak stress from `36.01 MPa` to `49.00 MPa`, giving a `36.1%` increase. The strain at peak stress increases from `0.00400` to `0.01200`, which is approximately a `199.8%` increase.

Compared with the FRP-only SM model, the mSM model increases peak stress from `41.00 MPa` to `49.00 MPa`, giving a `19.5%` increase. The strain at peak stress increases from `0.01050` to `0.01200`, which is a `14.3%` increase.

The mSM curve includes the FRP rupture transition and the subsequent backbone response. In the plotted envelope, the mSM curve reaches `49.00 MPa` at `0.01200` strain, drops to `31.50 MPa` at the same strain level, and then follows the residual steel-governed branch up to `0.03900` strain before termination.

## P-M Interaction Response

Figure 6 shows the axial load-bending moment interaction response of the circular RC column for two cases: the conventional steel-only RC section and the mSM-strengthened section. The mSM curve uses confinement-enhanced concrete properties to represent the combined action of transverse steel and external FRP.

| Quantity | Steel-only RC | mSM strengthened | Increase |
|---|---:|---:|---:|
| Pure axial capacity, `P0` | 1137.69 kN | 1561.81 kN | 37.3% |
| Maximum moment capacity, `Mmax` | 24.34 kN-m | 33.37 kN-m | 37.1% |
| Axial load at `Mmax` | 518.75 kN | 707.57 kN | 36.4% |

At the pure compression end of the interaction diagram, the axial capacity increases from `1137.69 kN` for the steel-only section to `1561.81 kN` for the mSM section. This is an increase of `424.12 kN`, or `37.3%`.

The maximum moment capacity increases from `24.34 kN-m` to `33.37 kN-m`, which is an increase of `9.03 kN-m`, or `37.1%`. The axial load corresponding to the maximum moment point also increases from `518.75 kN` to `707.57 kN`.

The moment capacity at selected axial load levels is:

| Axial load level | Axial load | RC moment | mSM moment | Increase |
|---|---:|---:|---:|---:|
| `0.90 P0,RC` | 1023.92 kN | 8.27 kN-m | 29.61 kN-m | 257.9% |
| `0.75 P0,RC` | 853.27 kN | 17.70 kN-m | 32.61 kN-m | 84.3% |
| `0.50 P0,RC` | 568.85 kN | 24.21 kN-m | 32.80 kN-m | 35.5% |
| `0.25 P0,RC` | 284.42 kN | 21.69 kN-m | 24.99 kN-m | 15.2% |
| `0.10 P0,RC` | 113.77 kN | 14.92 kN-m | 16.29 kN-m | 9.2% |
| `0.00 P0,RC` | 0.00 kN | 8.38 kN-m | 8.69 kN-m | 3.7% |

The largest separation between the RC and mSM curves occurs in the compression-dominated region. At `0.90 P0,RC`, the moment capacity increases from `8.27 kN-m` to `29.61 kN-m`. This is a gain of `21.34 kN-m`, or `257.9%`.

At `0.50 P0,RC`, the moment capacity increases from `24.21 kN-m` to `32.80 kN-m`, giving a `35.5%` increase. This shows that the mSM curve still provides a larger interaction envelope in the intermediate axial load range.

At lower axial load values, the difference becomes much smaller. At `0.10 P0,RC`, the increase is only `9.2%`, and at `P = 0 kN`, the increase is `3.7%`. This indicates that the confinement contribution is much less dominant in the tension-controlled/flexure-dominated region.

## Conclusion Pointers

1. The `ConcreteZBH`/mSM response captures dual confinement from steel and FRP, reaching `49.00 MPa` compared with `36.01 MPa` for steel-only confinement and `41.00 MPa` for FRP-only confinement.

2. The mSM peak stress is `63.3%` higher than the unconfined Popovics-Saenz peak stress of `30.00 MPa`.

3. The mSM strain at peak stress is `0.01200`, which is about `500.7%` higher than the unconfined peak strain of `0.00200`.

4. Compared with the steel-confined Mander model, mSM increases peak stress by `36.1%` and peak strain by about `199.8%`.

5. Compared with the FRP-only SM model, mSM increases peak stress by `19.5%` and peak strain by `14.3%`.

6. The mSM envelope captures the FRP rupture transition at `0.01200` strain, where stress reduces from `49.00 MPa` to `31.50 MPa`.

7. In the P-M interaction curve, pure axial capacity increases from `1137.69 kN` for steel-only RC to `1561.81 kN` for the mSM section, a `37.3%` increase.

8. Maximum moment capacity increases from `24.34 kN-m` to `33.37 kN-m`, giving a `37.1%` increase.

9. At `0.50 P0,RC = 568.85 kN`, the moment capacity increases from `24.21 kN-m` to `32.80 kN-m`, corresponding to a `35.5%` increase.

10. At low axial load, the gain becomes small: at `P = 0 kN`, the moment increases only from `8.38 kN-m` to `8.69 kN-m`, or `3.7%`, because confinement is less mobilized in the tension-controlled region.

Note: the current Figure 6 P-M plot compares steel-only RC with the mSM strengthened section. A separate FRP-only P-M curve would be required to quantify pure axial capacity relative to FRP-only confinement at section level.
