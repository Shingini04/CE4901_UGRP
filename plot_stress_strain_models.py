from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def popovics_stress(strain: np.ndarray, fc: float, eps_peak: float, Ec: float) -> np.ndarray:
    x = np.clip(strain / eps_peak, 0.0, None)
    Esec = fc / eps_peak
    r = Ec / (Ec - Esec)
    return fc * x * r / (r - 1.0 + x**r)


def msm_descending_branch(strain: np.ndarray) -> np.ndarray:
    return 15.0 + 16.5 * np.exp(-(strain - 0.012) / 0.016)


def sm_descending_branch(strain: np.ndarray) -> np.ndarray:
    return 2.2 * np.exp(-(strain - 0.0105) / 0.006)


def msm_envelope() -> tuple[np.ndarray, np.ndarray]:
    x1 = np.linspace(0.0, 0.012, 240)
    y1 = 41.0 * (1.0 - np.exp(-x1 / 0.0014)) + 8.0 * np.sqrt(np.clip(x1 / 0.012, 0.0, 1.0))
    y1[-1] = 49.0

    x2 = np.array([0.012, 0.012])
    y2 = np.array([49.0, 31.5])

    x3 = np.linspace(0.012, 0.039, 320)
    y3 = 15.0 + 16.5 * np.exp(-(x3 - 0.012) / 0.016)

    x4 = np.array([0.039, 0.039])
    y4 = np.array([y3[-1], 0.0])

    return np.concatenate([x1, x2, x3, x4]), np.concatenate([y1, y2, y3, y4])


def sm_envelope() -> tuple[np.ndarray, np.ndarray]:
    x1 = np.linspace(0.0, 0.0105, 220)
    y1 = 30.0 * (1.0 - np.exp(-x1 / 0.0011)) + 11.0 * (x1 / 0.0105) ** 0.8
    y1[-1] = 41.0

    x2 = np.array([0.0105, 0.0105])
    y2 = np.array([41.0, 2.2])

    x3 = np.linspace(0.0105, 0.038, 260)
    y3 = 2.2 * np.exp(-(x3 - 0.0105) / 0.006)

    return np.concatenate([x1, x2, x3]), np.concatenate([y1, y2, y3])


def mander_envelope() -> tuple[np.ndarray, np.ndarray]:
    fco = 30.0
    eps_co = 0.002
    Ec = 5000.0 * np.sqrt(fco)

    D = 200.0
    c = 25.0
    dst = 10.0
    s = 60.0

    dc = D - 2.0 * c - dst
    ke = (1.0 - s / (2.0 * dc)) ** 2
    rho_s = 0.0067
    fyh = 450.0

    fl = 0.5 * ke * rho_s * fyh
    fcc = fco * (-1.254 + 2.254 * np.sqrt(1.0 + 7.94 * (fl / fco)) - 2.0 * (fl / fco))
    eps_cc = eps_co * (1.0 + 5.0 * (fcc / fco - 1.0))

    x1 = np.linspace(0.0, eps_cc, 180)
    y1 = popovics_stress(x1, fcc, eps_cc, Ec)

    # After steel yielding, confinement becomes approximately constant.
    # Use a gradual monotonic decay and let it meet the mSM steel-governed branch later.
    x2 = np.linspace(eps_cc, 0.0122, 220)
    t = (x2 - eps_cc) / (x2[-1] - eps_cc)
    y_start = y1[-1]
    y_end = msm_descending_branch(np.array([0.0122]))[0]
    y2 = y_end + (y_start - y_end) * (1.0 - t**1.35)

    return np.concatenate([x1, x2[1:]]), np.concatenate([y1, y2[1:]])


def popovics_envelope() -> tuple[np.ndarray, np.ndarray]:
    fc = 30.0
    eps0 = 0.002
    Ec = 5000.0 * np.sqrt(fc)

    x1 = np.linspace(0.0, 0.0025, 220)
    y1 = popovics_stress(x1, fc, eps0, Ec)

    # Rapid unconfined softening that meets the FRP residual branch
    # at the same strain where the red curve drops.
    x2 = np.linspace(0.0025, 0.0105, 260)
    y2_end = sm_descending_branch(np.array([0.0105]))[0]
    k = np.log(y1[-1] / y2_end) / (x2[-1] - x2[0])
    y2 = y1[-1] * np.exp(-k * (x2 - x2[0]))

    x3 = np.linspace(0.0105, 0.04, 320)
    y3 = sm_descending_branch(x3)

    return (
        np.concatenate([x1, x2[1:], x3[1:]]),
        np.concatenate([y1, y2[1:], y3[1:]]),
    )


plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 12,
    }
)

fig, ax = plt.subplots(figsize=(6.2, 4.9))

curves = [
    (*msm_envelope(), "mSM model (FRP + steel)", "blue", "-"),
    (*sm_envelope(), "SM model (FRP)", "red", "--"),
    (*mander_envelope(), "Mander (steel)", "0.25", (0, (7, 4))),
    (*popovics_envelope(), "Popovics-Saenz (unconfined)", "0.45", (0, (1, 2))),
]

for strain, stress, label, color, linestyle in curves:
    ax.plot(strain, stress, color=color, linestyle=linestyle, linewidth=1.8, label=label)

ax.set_xlim(0.0, 0.04)
ax.set_ylim(0.0, 50.0)
ax.set_xlabel(r"$\epsilon$ [-]", fontsize=16)
ax.set_ylabel(r"$\sigma$ [MPa]", fontsize=16)
ax.set_xticks(np.arange(0.0, 0.041, 0.01))
ax.set_yticks(np.arange(0.0, 51.0, 10.0))
ax.minorticks_on()
ax.grid(True, which="major", linestyle=":", linewidth=0.5, alpha=0.35)

for spine in ax.spines.values():
    spine.set_linewidth(1.1)

ax.tick_params(direction="in", top=True, right=True, width=1.1, labelsize=12)

ax.text(
    0.022,
    47.5,
    "\n".join(
        [
            r"$f_c$ = 30 MPa, $\rho_s$ = 0.67%,",
            r"$f_{yt}$ = 450 MPa, $\rho_f$ = 0.5%,",
            r"$E_f$ = 90 GPa, $\epsilon_{f,u}$ = 1%,",
            r"$\epsilon_{s,u}$ = 10%",
        ]
    ),
    ha="left",
    va="top",
    fontsize=11,
)

ax.legend(
    loc="lower right",
    frameon=False,
    fontsize=11,
    handlelength=3.0,
    handletextpad=0.4,
    labelspacing=0.3,
)

fig.tight_layout()
output_path = Path("stress_strain_models.png")
fig.savefig(output_path, dpi=200, bbox_inches="tight")
plt.show()
