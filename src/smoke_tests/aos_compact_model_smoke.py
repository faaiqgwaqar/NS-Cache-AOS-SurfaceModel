#!/usr/bin/env python3
"""Smoke-check the C++ AOS compact model against the calibrated notebook equations."""

import math
import pathlib
import subprocess
import tempfile


SRC_DIR = pathlib.Path(__file__).resolve().parents[1]

POINTS = [
    (-0.2, 1.0),
    (0.15, 1.0),
    (0.5, 0.1),
    (1.0, 1.0),
    (1.5, 1.0),
    (1.1, 1.0),
]

Q = 1.602e-19
K = 1.380649e-23
T = 300.0
T0 = 400.0
EPS0 = 8.854e-12
EPS_S = EPS0 * 10
NU0_T0 = 1.0
VFB = 0.15
W = 1e-6
L = 2e-6
NT = 1e17
EF0 = 0.0
COX = 8.854e-12 * 21 / 5e-9
C_OVERLAP = 30e-18

V0_MOB = -1.5
VP_MOB = -1.0
K_VRH = 15.0
K_PERC = 35.0
EXP_VRH = 2 * ((T0 / T) - 1)
EXP_PERC = 0.3

V_NORM = 2 * K * T0 / Q
PHI_T = K * T / Q
Z = T / T0
GAMMA_PRODUCT = (math.pi * Z) / math.sin(math.pi * Z)
GTA = math.sqrt(Q * EPS_S * NT * (K * T0 / Q) * GAMMA_PRODUCT * math.exp(EF0 / (K * T0))) / COX
GT = math.sqrt(Q * EPS_S * NU0_T0 * NT * (K * T / Q) * math.exp(EF0 / (K * T))) / COX

S_FACTOR = 2.0
PHI_S_REF = 0.15
I_FLOOR = 1e-17


def mobility_eff(vgs):
    base_vrh = max(vgs - V0_MOB, 1e-9)
    base_perc = max(vgs - VP_MOB, 1e-9)
    mu_vrh_cm = K_VRH * (base_vrh ** EXP_VRH)
    mu_perc_cm = K_PERC * (base_perc ** EXP_PERC)
    return ((mu_vrh_cm * mu_perc_cm) / (mu_vrh_cm + mu_perc_cm)) * 1e-4


MU_REF = mobility_eff(max(VFB, 0))
I0_LEAK = (W / L) * MU_REF * math.sqrt((Q * EPS_S * NT) / (2 * PHI_S_REF)) * (PHI_T ** 2)


def limexp(value):
    return math.exp(min(max(value, -50.0), 50.0))


def xg(vgs):
    return (vgs - VFB) / V_NORM


def xn(vds):
    return vds / V_NORM


def xi(vgs, vds):
    val_xg = xg(vgs)
    val_xn = xn(vds)
    if val_xg <= 0:
        return val_xg

    gta_norm = GTA / V_NORM
    arg_log = max(val_xg / gta_norm, 1e-12)
    term_inside_sqrt = (val_xg + 1) ** 2 + 2 * val_xn + 2 * math.log(arg_log)
    if term_inside_sqrt < 0:
        return val_xg
    return val_xg * (math.sqrt(term_inside_sqrt) - val_xg - 1)


def phi_s(vgs, vch, max_iter=20, tol=1e-8):
    if vgs < VFB:
        return vgs - VFB

    x = xi(vgs, vch)
    gta_n = GTA / V_NORM
    gt_n = GT / V_NORM
    val_xg = xg(vgs)
    val_xn = xn(vch)

    for _ in range(max_iter):
        exp_deep = limexp(x - val_xn)
        exp_tail = limexp((x - val_xn) * (T0 / T))
        f = (val_xg - x) - (gta_n * exp_deep) - (gt_n * exp_tail)
        df = -1 - (gta_n * exp_deep) - (gt_n * (T0 / T) * exp_tail)
        d2f = -(gta_n * exp_deep) - (gt_n * (T0 / T) ** 2 * exp_tail)
        if abs(df) < 1e-12:
            break
        correction = (f / df) * (1 + (d2f * f) / (2 * df ** 2))
        x -= correction
        if abs(correction) < tol:
            break
    return x * V_NORM


def drift_current(vgs, vds):
    phi_ss = phi_s(vgs, 0.0)
    phi_sd = phi_s(vgs, vds)
    a1 = vgs - VFB - phi_ss
    b1 = vgs - VFB - phi_sd
    bracket_term = 2 * PHI_T * (phi_sd - phi_ss) - 0.5 * (b1 ** 2 - a1 ** 2)
    return max(mobility_eff(vgs) * (W / L) * COX * bracket_term, 0.0)


def leakage_current(vgs, vds):
    exponent = vgs / (S_FACTOR * PHI_T)
    saturation_term = 1 - math.exp(-vds / PHI_T)
    return I0_LEAK * math.exp(exponent) * saturation_term + I_FLOOR


def drain_current(vgs, vds):
    return leakage_current(vgs, vds) if vgs < VFB else drift_current(vgs, vds)


def charges(vgs, vds):
    if vgs < VFB:
        return 0.0, 0.0
    phi_ss = phi_s(vgs, 0.0)
    phi_sd = phi_s(vgs, vds)
    a1 = vgs - VFB - phi_ss
    b1 = vgs - VFB - phi_sd
    charge_sum = a1 + b1
    if charge_sum < 1e-12:
        return 0.0, 0.0

    qg_num = 2 * (a1 ** 2 + b1 ** 2 + a1 * b1)
    qg = W * L * COX * (qg_num / (3 * charge_sum))
    qd_num = 2 * (2 * a1 ** 3 + 4 * a1 ** 2 * b1 + 6 * a1 * b1 ** 2 + 3 * b1 ** 3)
    qd = W * L * COX * (qd_num / (15 * charge_sum ** 2))
    return qg, qd


def capacitances(vgs, vds):
    delta = 1e-3
    qg_0, _ = charges(vgs, vds)
    qg_d, _ = charges(vgs, vds + delta)
    cgd_intrinsic = -(qg_d - qg_0) / delta
    qg_g, _ = charges(vgs + delta, vds)
    cgg = (qg_g - qg_0) / delta
    cgs = cgg - cgd_intrinsic + C_OVERLAP
    cgd = cgd_intrinsic + C_OVERLAP
    if vgs < VFB:
        return C_OVERLAP, C_OVERLAP
    return cgs, cgd


def build_probe(tmpdir):
    probe = pathlib.Path(tmpdir) / "aos_probe.cpp"
    probe.write_text(
        """
#include "AOSFETCompactModel.h"
#include <iomanip>
#include <iostream>

int main() {
\tAOSFETCompactModel model;
\tconst double points[][2] = {
\t\t{-0.2, 1.0},
\t\t{0.15, 1.0},
\t\t{0.5, 0.1},
\t\t{1.0, 1.0},
\t\t{1.5, 1.0},
\t\t{1.1, 1.0},
\t};

\tstd::cout << std::setprecision(17);
\tfor (const auto &point : points) {
\t\tdouble vgs = point[0];
\t\tdouble vds = point[1];
\t\tAOSFETCompactModel::Capacitances caps = model.CalculateCapacitances(vgs, vds);
\t\tstd::cout << vgs << " " << vds << " "
\t\t\t\t<< model.Mobility(vgs) << " "
\t\t\t\t<< model.SurfacePotential(vgs, vds) << " "
\t\t\t\t<< model.CalculateDrainCurrent(vgs, vds) << " "
\t\t\t\t<< caps.gateSource << " " << caps.gateDrain << "\\n";
\t}
\treturn 0;
}
""",
        encoding="utf-8",
    )
    binary = pathlib.Path(tmpdir) / "aos_probe"
    subprocess.check_call([
        "g++",
        "-std=c++11",
        "-Wall",
        "-I",
        str(SRC_DIR),
        str(probe),
        str(SRC_DIR / "AOSFETCompactModel.cpp"),
        "-o",
        str(binary),
    ])
    return binary


def main():
    with tempfile.TemporaryDirectory() as tmpdir:
        binary = build_probe(tmpdir)
        rows = subprocess.check_output([str(binary)], text=True).strip().splitlines()

    max_rel_error = 0.0
    fields = ("mobility", "surface_potential", "drain_current", "cgs", "cgd")
    for row in rows:
        vgs, vds, cpp_mu, cpp_phi, cpp_ids, cpp_cgs, cpp_cgd = [float(value) for value in row.split()]
        py_values = (
            mobility_eff(vgs),
            phi_s(vgs, vds),
            drain_current(vgs, vds),
            *capacitances(vgs, vds),
        )
        for field, expected, actual in zip(fields, py_values, (cpp_mu, cpp_phi, cpp_ids, cpp_cgs, cpp_cgd)):
            rel_error = abs(actual - expected) / max(abs(expected), 1e-30)
            max_rel_error = max(max_rel_error, rel_error)
            if rel_error > 1e-9:
                raise SystemExit(
                    f"Mismatch for {field} at Vgs={vgs}, Vds={vds}: "
                    f"expected {expected:.17e}, got {actual:.17e}, rel={rel_error:.3e}"
                )

    print(f"AOS compact model smoke check passed. max relative error = {max_rel_error:.3e}")


if __name__ == "__main__":
    main()
