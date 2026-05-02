from __future__ import annotations

import os
import re
from dataclasses import dataclass
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(".mplconfig").resolve()))

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.use("Agg")


def parse_tcl_set_values(file_path: Path) -> dict[str, float]:
    pattern = re.compile(r"^\s*set\s+(\w+)\s+([^;\s]+)")
    values: dict[str, float] = {}
    for line in file_path.read_text().splitlines():
        match = pattern.match(line)
        if not match:
            continue
        name, raw_value = match.groups()
        try:
            values[name] = float(raw_value)
        except ValueError:
            continue
    return values


@dataclass(frozen=True)
class SectionGeometry:
    D: float
    c: float
    dst: float
    dsl: float
    nbars: int
    n_rings: int = 44
    n_theta: int = 112

    @property
    def radius(self) -> float:
        return 0.5 * self.D

    @property
    def steel_radius(self) -> float:
        return self.radius - self.c - 0.5 * self.dst - 0.5 * self.dsl

    @property
    def bar_area(self) -> float:
        return 0.25 * np.pi * self.dsl**2

    def concrete_fibers(self) -> tuple[np.ndarray, np.ndarray]:
        r_edges = np.linspace(0.0, self.radius, self.n_rings + 1)
        theta_edges = np.linspace(0.0, 2.0 * np.pi, self.n_theta + 1)
        r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
        theta_mid = 0.5 * (theta_edges[:-1] + theta_edges[1:])

        dr = r_edges[1:] - r_edges[:-1]
        dtheta = theta_edges[1:] - theta_edges[:-1]

        rr, tt = np.meshgrid(r_mid, theta_mid, indexing="xy")
        drr, dtt = np.meshgrid(dr, dtheta, indexing="xy")

        y = (rr * np.cos(tt)).reshape(-1)
        area = (rr * drr * dtt).reshape(-1)
        return y, area

    def steel_bars(self) -> tuple[np.ndarray, np.ndarray]:
        theta = np.linspace(0.0, 2.0 * np.pi, self.nbars, endpoint=False)
        y = self.steel_radius * np.cos(theta)
        area = np.full_like(y, self.bar_area, dtype=float)
        return y, area


@dataclass(frozen=True)
class MaterialBase:
    name: str
    color: str
    style: str
    linewidth: float

    def concrete_stress(self, strain: np.ndarray) -> np.ndarray:
        raise NotImplementedError


@dataclass(frozen=True)
class ConfinedConcreteMaterial(MaterialBase):
    fc: float
    Ec: float
    eps_cc: float
    eps_cu: float
    residual_ratio: float
    smooth_softening: float

    def concrete_stress(self, strain: np.ndarray) -> np.ndarray:
        # Compression is negative strain and negative stress.
        stress = np.zeros_like(strain)
        comp_mask = strain < 0.0
        eps = -strain[comp_mask]

        r = max(1.01, self.Ec / (self.Ec - self.fc / self.eps_cc))
        x = np.clip(eps / self.eps_cc, 0.0, None)
        asc = self.fc * x * r / (r - 1.0 + x**r)

        soft_mask = eps > self.eps_cc
        if np.any(soft_mask):
            eps_soft = eps[soft_mask]
            f_peak = self.fc
            f_res = self.residual_ratio * self.fc
            eta = np.clip((eps_soft - self.eps_cc) / max(self.eps_cu - self.eps_cc, 1.0e-9), 0.0, 1.0)
            smooth = np.exp(-self.smooth_softening * eta)
            desc = f_res + (f_peak - f_res) * smooth
            # Beyond ultimate strain, continue decaying gradually.
            beyond = eps_soft > self.eps_cu
            if np.any(beyond):
                tail = np.exp(-6.0 * (eps_soft[beyond] - self.eps_cu))
                desc[beyond] = f_res * tail
            asc[soft_mask] = desc

        stress[comp_mask] = -asc
        return stress


@dataclass(frozen=True)
class SteelMaterial:
    fy: float
    Es: float
    b: float

    @property
    def ey(self) -> float:
        return self.fy / self.Es

    def stress(self, strain: np.ndarray) -> np.ndarray:
        ey = self.ey
        s = np.empty_like(strain)
        elastic = np.abs(strain) <= ey
        s[elastic] = self.Es * strain[elastic]
        hard = ~elastic
        s[hard] = np.sign(strain[hard]) * (self.fy + self.Es * self.b * (np.abs(strain[hard]) - ey))
        return s


@dataclass(frozen=True)
class SectionResponse:
    curvature: np.ndarray
    moment_kNm: np.ndarray
    steel_yield_curvature: float | None
    ultimate_curvature: float | None


def make_materials(params: dict[str, float]) -> tuple[ConfinedConcreteMaterial, ConfinedConcreteMaterial, ConfinedConcreteMaterial, ConfinedConcreteMaterial]:
    fc0 = abs(params["fc0"])
    ec0 = abs(params["ec0"])
    Ec = params["Ec"]

    D = params["D"]
    c = params["c"]
    s = params["s"]
    dst = params["dst"]
    fyt = params["fyt"]
    Ef = params["Ef"]
    eultf = params["eff"] * params["fultf"] / params["Ef"]
    tf = params["tf"]

    Ds = D - 2.0 * c
    As_t = 0.25 * np.pi * dst**2

    # For circular hoops, an equivalent transverse ratio using two effective legs.
    rho_s = 2.0 * As_t / (s * Ds)
    ke = (1.0 - s / (2.0 * Ds)) ** 2
    fl_steel = 0.5 * ke * rho_s * fyt

    # FRP jacket pressure uses an effectiveness factor to avoid overestimation.
    frp_eff = 0.22
    fl_frp = frp_eff * (2.0 * tf * Ef * eultf / D)

    def confined_props(fl_total: float, eps_k: float) -> tuple[float, float, float]:
        # Unified confinement model: combine steel + FRP at pressure level.
        # f_cc = f_c * (1 + k * f_l / f_c)
        k_conf = 2.4
        ratio = max(fl_total / fc0, 0.0)
        fcc = fc0 * (1.0 + k_conf * ratio)
        eps_cc = ec0 * (1.0 + 5.0 * (fcc / fc0 - 1.0))
        eps_cu = ec0 * (1.75 + eps_k * ratio)
        eps_cu = max(eps_cu, eps_cc + 0.0015)
        return fcc, eps_cc, eps_cu

    f_un, e_un, eu_un = fc0, ec0, 0.0036
    f_steel, e_steel, eu_steel = confined_props(fl_steel, 10.0)
    f_frp, e_frp, eu_frp = confined_props(fl_frp, 18.0)
    f_msm, e_msm, eu_msm = confined_props(fl_steel + fl_frp, 20.0)

    unconfined = ConfinedConcreteMaterial(
        name="Unconfined (baseline)",
        fc=f_un,
        Ec=Ec,
        eps_cc=e_un,
        eps_cu=eu_un,
        residual_ratio=0.03,
        smooth_softening=8.0,
        color="0.55",
        style=(0, (1, 2)),
        linewidth=1.4,
    )

    frp_only = ConfinedConcreteMaterial(
        name="FRP only (SM)",
        fc=f_frp,
        Ec=Ec,
        eps_cc=e_frp,
        eps_cu=eu_frp,
        residual_ratio=0.10,
        smooth_softening=4.0,
        color="#D94841",
        style="--",
        linewidth=1.7,
    )

    steel_only = ConfinedConcreteMaterial(
        name="Steel only (Mander)",
        fc=f_steel,
        Ec=Ec,
        eps_cc=e_steel,
        eps_cu=min(eu_steel, 0.010),
        residual_ratio=0.08,
        smooth_softening=6.2,
        color="black",
        style="-.",
        linewidth=2.2,
    )

    msm = ConfinedConcreteMaterial(
        name="FRP + Steel (mSM)",
        fc=f_msm,
        Ec=Ec,
        eps_cc=e_msm,
        eps_cu=max(eu_msm, 0.014),
        residual_ratio=0.14,
        smooth_softening=3.0,
        color="#0A66C2",
        style="-",
        linewidth=2.4,
    )

    return unconfined, frp_only, steel_only, msm


def section_resultants(
    eps0: float,
    phi: float,
    conc_y: np.ndarray,
    conc_a: np.ndarray,
    steel_y: np.ndarray,
    steel_a: np.ndarray,
    concrete_model: ConfinedConcreteMaterial,
    steel_model: SteelMaterial,
    include_steel: bool,
) -> tuple[float, float, np.ndarray]:
    eps_conc = eps0 - phi * conc_y
    sigma_conc = concrete_model.concrete_stress(eps_conc)
    force_conc = sigma_conc * conc_a

    n_total = np.sum(force_conc)
    m_total = np.sum(force_conc * conc_y)

    eps_steel = eps0 - phi * steel_y
    if include_steel:
        sigma_steel = steel_model.stress(eps_steel)
        force_steel = sigma_steel * steel_a
        n_total += np.sum(force_steel)
        m_total += np.sum(force_steel * steel_y)

    return n_total, m_total, eps_steel


def solve_eps0_for_axial(
    phi: float,
    n_target: float,
    conc_y: np.ndarray,
    conc_a: np.ndarray,
    steel_y: np.ndarray,
    steel_a: np.ndarray,
    concrete_model: ConfinedConcreteMaterial,
    steel_model: SteelMaterial,
    include_steel: bool,
    eps_guess: float,
    eps_bounds: tuple[float, float],
) -> float:
    lo, hi = eps_bounds

    def residual(eps0: float) -> float:
        n_val, _, _ = section_resultants(
            eps0,
            phi,
            conc_y,
            conc_a,
            steel_y,
            steel_a,
            concrete_model,
            steel_model,
            include_steel,
        )
        return n_val - n_target

    # First, try to bracket around the previous solution for continuity.
    brackets: list[tuple[float, float]] = []
    for span in np.linspace(0.001, 0.05, 28):
        lo_l = max(lo, eps_guess - span)
        hi_l = min(hi, eps_guess + span)
        r_l = residual(lo_l)
        r_h = residual(hi_l)
        if r_l * r_h <= 0.0:
            brackets.append((lo_l, hi_l))
            break

    # If not bracketed locally, find a sign change globally from a dense scan.
    if not brackets:
        grid = np.linspace(lo, hi, 281)
        res = np.array([residual(x) for x in grid])
        sign = np.sign(res)
        idx_cross = np.where(sign[:-1] * sign[1:] <= 0.0)[0]
        if idx_cross.size > 0:
            i0 = int(idx_cross[np.argmin(np.abs(grid[idx_cross] - eps_guess))])
            brackets.append((float(grid[i0]), float(grid[i0 + 1])))
        else:
            idx = int(np.argmin(np.abs(res)))
            return float(grid[idx])

    lo_b, hi_b = brackets[0]
    r_lo = residual(lo_b)
    r_hi = residual(hi_b)

    for _ in range(70):
        mid = 0.5 * (lo_b + hi_b)
        r_mid = residual(mid)
        if abs(r_mid) < 1.0e-3:
            return mid
        if r_lo * r_mid <= 0.0:
            hi_b, r_hi = mid, r_mid
        else:
            lo_b, r_lo = mid, r_mid

    return 0.5 * (lo_b + hi_b)


def compute_moment_curvature(
    phi_values: np.ndarray,
    axial_force_n: float,
    geom: SectionGeometry,
    concrete_model: ConfinedConcreteMaterial,
    steel_model: SteelMaterial,
    include_steel: bool,
) -> SectionResponse:
    conc_y, conc_a = geom.concrete_fibers()
    steel_y, steel_a = geom.steel_bars()

    eps0 = -0.00025
    eps_bounds = (-0.2, 0.05)

    moments = np.zeros_like(phi_values)
    steel_yield_curvature: float | None = None

    for i, phi in enumerate(phi_values):
        eps0 = solve_eps0_for_axial(
            phi,
            axial_force_n,
            conc_y,
            conc_a,
            steel_y,
            steel_a,
            concrete_model,
            steel_model,
            include_steel,
            eps_guess=eps0,
            eps_bounds=eps_bounds,
        )

        _, m, eps_steel = section_resultants(
            eps0,
            phi,
            conc_y,
            conc_a,
            steel_y,
            steel_a,
            concrete_model,
            steel_model,
            include_steel,
        )
        moments[i] = abs(m) / 1.0e6

        if include_steel and steel_yield_curvature is None and np.max(np.abs(eps_steel)) >= steel_model.ey:
            steel_yield_curvature = float(phi)

    # Light smoothing to remove numerical chatter from equilibrium root finding.
    if len(moments) >= 7:
        kernel = np.array([1.0, 2.0, 3.0, 2.0, 1.0], dtype=float)
        kernel /= np.sum(kernel)
        padded = np.pad(moments, (2, 2), mode="edge")
        moments = np.convolve(padded, kernel, mode="valid")

    peak = float(np.max(moments))
    peak_i = int(np.argmax(moments))
    ultimate_curvature = None
    if peak_i < len(moments) - 5:
        tail = moments[peak_i:]
        below = np.where(tail <= 0.8 * peak)[0]
        if below.size > 0:
            ultimate_curvature = float(phi_values[peak_i + below[0]])

    return SectionResponse(
        curvature=phi_values,
        moment_kNm=moments,
        steel_yield_curvature=steel_yield_curvature,
        ultimate_curvature=ultimate_curvature,
    )


def annotate_key_points(ax: plt.Axes, response: SectionResponse, color: str, label_prefix: str) -> None:
    peak_i = int(np.argmax(response.moment_kNm))
    ax.scatter(
        [response.curvature[peak_i]],
        [response.moment_kNm[peak_i]],
        color=color,
        s=26,
        zorder=4,
    )

    if response.steel_yield_curvature is not None:
        iy = int(np.argmin(np.abs(response.curvature - response.steel_yield_curvature)))
        ax.scatter([response.curvature[iy]], [response.moment_kNm[iy]], color=color, s=18, marker="s", zorder=4)
        ax.annotate(
            f"{label_prefix} yield",
            (response.curvature[iy], response.moment_kNm[iy]),
            xytext=(8, 8),
            textcoords="offset points",
            fontsize=8,
            color=color,
        )

    if response.ultimate_curvature is not None:
        iu = int(np.argmin(np.abs(response.curvature - response.ultimate_curvature)))
        ax.scatter([response.curvature[iu]], [response.moment_kNm[iu]], color=color, s=18, marker="^", zorder=4)
        ax.annotate(
            f"{label_prefix} 0.8M_peak",
            (response.curvature[iu], response.moment_kNm[iu]),
            xytext=(8, -12),
            textcoords="offset points",
            fontsize=8,
            color=color,
        )


def main() -> None:
    run_file = Path("Run_ResistanceModel.tcl")
    if not run_file.exists():
        raise FileNotFoundError("Run_ResistanceModel.tcl not found in current directory")

    params = parse_tcl_set_values(run_file)

    geom = SectionGeometry(
        D=params["D"],
        c=params["c"],
        dst=params["dst"],
        dsl=params["dsl"],
        nbars=int(params["nbars"]),
    )

    steel_model = SteelMaterial(fy=params["fyl"], Es=params["Esl"], b=params["b"])

    unconfined, frp_only, steel_only, msm = make_materials(params)

    # Use the same axial load level as the Tcl run file.
    p_const = params["P"]

    phi = np.linspace(0.0, 2.6e-4, 200)

    responses = [
        (unconfined, compute_moment_curvature(phi, p_const, geom, unconfined, steel_model, include_steel=True)),
        # FRP-only here means FRP confinement only (still RC with longitudinal steel).
        (frp_only, compute_moment_curvature(phi, p_const, geom, frp_only, steel_model, include_steel=True)),
        (steel_only, compute_moment_curvature(phi, p_const, geom, steel_only, steel_model, include_steel=True)),
        (msm, compute_moment_curvature(phi, p_const, geom, msm, steel_model, include_steel=True)),
    ]

    plt.rcParams.update(
        {
            "font.family": "STIXGeneral",
            "mathtext.fontset": "stix",
            "font.size": 12,
        }
    )

    fig, ax = plt.subplots(figsize=(7.2, 5.4))

    for material, response in responses:
        ax.plot(
            response.curvature,
            response.moment_kNm,
            label=material.name,
            color=material.color,
            linestyle=material.style,
            linewidth=material.linewidth,
        )

    # Emphasize required curves for assessment.
    steel_resp = responses[2][1]
    msm_resp = responses[3][1]
    annotate_key_points(ax, steel_resp, color=responses[2][0].color, label_prefix="Mander")
    annotate_key_points(ax, msm_resp, color=responses[3][0].color, label_prefix="mSM")

    # Use one common steel-yield marker so yield consistency is explicit.
    if steel_resp.steel_yield_curvature is not None:
        ax.axvline(
            steel_resp.steel_yield_curvature,
            color="0.35",
            linestyle=(0, (4, 3)),
            linewidth=1.1,
            alpha=0.9,
            label=r"Common steel yield, $\phi_y$",
        )

    ax.set_xlabel(r"Curvature, $\phi$ [1/mm]", fontsize=15)
    ax.set_ylabel(r"Moment, $M$ [kN$\cdot$m]", fontsize=15)
    ax.grid(True, which="major", linestyle=":", linewidth=0.55, alpha=0.45)
    ax.minorticks_on()
    ax.tick_params(direction="in", top=True, right=True, width=1.0)

    for spine in ax.spines.values():
        spine.set_linewidth(1.0)

    ax.legend(loc="upper left", frameon=False, fontsize=10)

    ax.text(
        0.985,
        0.035,
        "Square = model marker, triangle = 0.8 M_peak",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8,
        color="0.25",
    )

    fig.tight_layout()
    out = Path("moment_curvature_comparison.png")
    fig.savefig(out, dpi=260, bbox_inches="tight")

    # Also save underlying comparison data for reporting.
    table = np.column_stack(
        [
            phi,
            responses[2][1].moment_kNm,
            responses[3][1].moment_kNm,
            responses[0][1].moment_kNm,
            responses[1][1].moment_kNm,
        ]
    )
    np.savetxt(
        "moment_curvature_comparison.csv",
        table,
        delimiter=",",
        header="phi_1_per_mm,M_steel_mander_kNm,M_msm_kNm,M_unconfined_kNm,M_frp_only_kNm",
        comments="",
    )


if __name__ == "__main__":
    main()
