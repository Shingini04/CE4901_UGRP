from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(".mplconfig").resolve()))

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.use("Agg")


@dataclass(frozen=True)
class ConcreteModel:
    name: str
    fc: float
    eps_cu: float
    color: str
    linestyle: str
    tension_contribution_factor: float = 1.0


@dataclass(frozen=True)
class SteelModel:
    fy: float
    Es: float
    area_bar: float
    y_positions: np.ndarray


@dataclass(frozen=True)
class FrpModel:
    Ef: float
    eps_fu: float
    eps_debond: float
    area: float
    y_position: float


@dataclass(frozen=True)
class CircularSection:
    diameter: float
    steel: SteelModel
    frp: FrpModel | None

    @property
    def radius(self) -> float:
        return 0.5 * self.diameter


def beta1_aci(fc_mpa: float) -> float:
    if fc_mpa <= 28.0:
        return 0.85
    return max(0.65, 0.85 - 0.05 * (fc_mpa - 28.0) / 7.0)


def circular_strip_width(y: np.ndarray, radius: float) -> np.ndarray:
    return 2.0 * np.sqrt(np.clip(radius**2 - y**2, 0.0, None))


def steel_stress(strain: np.ndarray, fy: float, Es: float) -> np.ndarray:
    ey = fy / Es
    stress = Es * strain
    return np.clip(stress, -fy, fy)


def frp_stress(strain: np.ndarray, Ef: float, eps_fu: float) -> np.ndarray:
    tension_strain = np.maximum(-strain, 0.0)
    stress = Ef * tension_strain
    return -np.minimum(stress, Ef * eps_fu)


def frp_tension_strain(strain: float, eps_fu: float, eps_debond: float) -> float:
    # External FRP is ignored in compression and capped by both rupture and debonding.
    if strain >= 0.0:
        return 0.0
    return min(-strain, eps_fu, eps_debond)


def build_section() -> CircularSection:
    diameter = 200.0
    cover = 25.0
    tie_dia = 10.0
    bar_dia = 7.0
    n_bars = 6

    steel_radius = diameter / 2.0 - cover - bar_dia / 2.0 - tie_dia / 2.0
    steel_angles = np.linspace(0.0, 2.0 * np.pi, n_bars, endpoint=False)
    steel_y = steel_radius * np.cos(steel_angles)
    steel_area_bar = 0.25 * np.pi * bar_dia**2

    frp_thickness = 0.50
    # Retained for optional tensile-FRP checks; the plotted mSM curve uses the
    # FRP effect as concrete confinement, not as a separate tensile plate.
    frp_width = 0.35 * diameter
    frp_y = -(diameter / 2.0 - frp_thickness / 2.0)
    frp_area = frp_thickness * frp_width

    steel = SteelModel(
        fy=450.0,
        Es=200000.0,
        area_bar=steel_area_bar,
        y_positions=steel_y,
    )
    frp = FrpModel(
        Ef=90000.0,
        eps_fu=900.0 / 90000.0,
        eps_debond=0.004,
        area=frp_area,
        y_position=frp_y,
    )
    return CircularSection(diameter=diameter, steel=steel, frp=frp)


def compute_pm_point(
    section: CircularSection,
    concrete: ConcreteModel,
    neutral_axis_depth: float,
    include_frp: bool,
    n_y: int = 2400,
) -> tuple[float, float]:
    radius = section.radius
    y_top = radius
    y_na = y_top - neutral_axis_depth

    beta1 = beta1_aci(concrete.fc)
    a_depth = min(beta1 * neutral_axis_depth, 2.0 * radius)
    y_block_bottom = y_top - a_depth

    y = np.linspace(y_block_bottom, y_top, n_y)
    width = circular_strip_width(y, radius)
    dA = width * (y[1] - y[0])
    concrete_force = 0.85 * concrete.fc * dA
    p_conc = np.sum(concrete_force)
    m_conc = np.sum(concrete_force * y)

    steel_strain = concrete.eps_cu * (section.steel.y_positions - y_na) / neutral_axis_depth
    steel_sigma = steel_stress(steel_strain, section.steel.fy, section.steel.Es)
    steel_force = steel_sigma * section.steel.area_bar

    # Subtract the concrete stress already counted by the Whitney block
    # when a steel bar is inside the equivalent compression block.
    in_block = section.steel.y_positions >= y_block_bottom
    steel_force = steel_force - in_block * (0.85 * concrete.fc * section.steel.area_bar)
    p_steel = np.sum(steel_force)
    m_steel = np.sum(steel_force * section.steel.y_positions)

    p_frp = 0.0
    m_frp = 0.0
    if (
        include_frp
        and section.frp is not None
        and concrete.tension_contribution_factor > 0.0
    ):
        frp_strain = concrete.eps_cu * (section.frp.y_position - y_na) / neutral_axis_depth
        frp_eps_t = frp_tension_strain(frp_strain, section.frp.eps_fu, section.frp.eps_debond)
        frp_sigma = -section.frp.Ef * frp_eps_t * concrete.tension_contribution_factor
        frp_force = frp_sigma * section.frp.area
        p_frp = frp_force
        m_frp = frp_force * section.frp.y_position

    axial_kn = (p_conc + p_steel + p_frp) / 1000.0
    moment_knm = abs(m_conc + m_steel + m_frp) / 1.0e6
    return axial_kn, moment_knm


def compute_interaction_curve(
    section: CircularSection,
    concrete: ConcreteModel,
    include_frp: bool,
) -> tuple[np.ndarray, np.ndarray]:
    diameter = section.diameter
    c_values = np.concatenate(
        [
            np.geomspace(0.5, 25.0, 140, endpoint=False),
            np.linspace(25.0, diameter, 260, endpoint=False),
            np.linspace(diameter, 8.0 * diameter, 220),
        ]
    )

    points = np.array(
        [compute_pm_point(section, concrete, c, include_frp) for c in c_values],
        dtype=float,
    )
    p = points[:, 0]
    m = points[:, 1]

    # Keep the usable column branch plus a small tension tail for completeness.
    keep = p >= -0.08 * pure_compression_capacity(section, concrete.fc, include_frp)
    p = p[keep]
    m = m[keep]
    order = np.argsort(-p)
    return p[order], m[order]


def pure_compression_capacity(
    section: CircularSection,
    concrete_fc: float,
    include_frp: bool,
) -> float:
    gross_area = 0.25 * np.pi * section.diameter**2
    steel_area = section.steel.area_bar * len(section.steel.y_positions)
    p0 = 0.85 * concrete_fc * (gross_area - steel_area) + section.steel.fy * steel_area

    if include_frp and section.frp is not None:
        # FRP confinement is already represented by the enhanced concrete
        # strength/strain assigned to the mSM concrete model.
        pass

    return p0 / 1000.0


def main() -> None:
    section = build_section()

    rc = ConcreteModel(
        name="RC (steel only)",
        fc=39.0,
        eps_cu=0.003,
        color="black",
        linestyle="--",
    )
    msm = ConcreteModel(
        name="mSM (steel + FRP)",
        fc=55.0,
        eps_cu=0.006,
        color="blue",
        linestyle="-",
        tension_contribution_factor=0.0,
    )

    rc_p, rc_m = compute_interaction_curve(section, rc, include_frp=False)
    msm_p, msm_m = compute_interaction_curve(section, msm, include_frp=True)

    rc_p0 = pure_compression_capacity(section, rc.fc, include_frp=False)
    msm_p0 = pure_compression_capacity(section, msm.fc, include_frp=True)

    plt.rcParams.update(
        {
            "font.family": "STIXGeneral",
            "mathtext.fontset": "stix",
            "font.size": 12,
        }
    )

    fig, ax = plt.subplots(figsize=(6.7, 5.2))
    ax.plot(rc_m, rc_p, color=rc.color, linestyle=rc.linestyle, linewidth=2.0, label=rc.name)
    ax.plot(msm_m, msm_p, color=msm.color, linestyle=msm.linestyle, linewidth=2.2, label=msm.name)

    ax.scatter([0.0, 0.0], [rc_p0, msm_p0], color=[rc.color, msm.color], s=22, zorder=3)

    ax.set_xlabel(r"Bending moment, $M$ [kN$\cdot$m]", fontsize=15)
    ax.set_ylabel(r"Axial load, $P$ [kN]", fontsize=15)
    ax.grid(True, which="major", linestyle=":", linewidth=0.5, alpha=0.45)
    ax.minorticks_on()
    ax.tick_params(direction="in", top=True, right=True, width=1.0)
    for spine in ax.spines.values():
        spine.set_linewidth(1.0)

    ax.legend(loc="upper right", bbox_to_anchor=(0.98, 0.93), frameon=False, fontsize=11)

    fig.tight_layout()
    output_path = Path("pm_interaction_rc_vs_msm.png")
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
if __name__ == "__main__":
    main()
