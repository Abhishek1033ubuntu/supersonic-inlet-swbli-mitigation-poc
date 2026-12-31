import json
import os
import numpy as np


def ram_brayton_baseline(label, Mach, pi_d_base, loss_pct, mass_proxy,
                         T_t4_K=1650.0, pi_c=6.0, eta_c=0.86, eta_t=0.89,
                         gamma=1.37, cp=1080.0):
    T_amb, P_amb = 225.0, 25.0
    V0 = Mach * np.sqrt(1.4 * 287.0 * T_amb)
    pi_d = pi_d_base * (1.0 - loss_pct / 100.0)
    T_t2 = T_amb * (1.0 + 0.2 * (Mach ** 2))
    P_t2 = P_amb * ((1.0 + 0.2 * (Mach ** 2)) ** 3.5) * pi_d
    T_t3 = T_t2 * (1.0 + (pi_c ** ((gamma - 1.0) / gamma) - 1.0) / eta_c)
    P_t3 = P_t2 * pi_c
    P_t4 = P_t3 * 0.96
    tau_c = T_t3 / T_t2
    f_air = max(0.0, (T_t4_K - T_t3) / (43e6 * 0.98 - T_t4_K))
    tau_t = 1.0 - (1.0 / ((1.0 + f_air) * eta_t)) * (tau_c - 1.0)
    T_t5 = T_t4_K * tau_t
    P_t5 = P_t4 * (tau_t ** (gamma / (gamma - 1.0)))
    pr_noz = max(1.0, P_t5 / P_amb)
    T_8 = T_t5 * (pr_noz ** (-(gamma - 1.0) / gamma))
    V_e = np.sqrt(max(0.0, 2.0 * cp * (T_t5 - T_8)))
    spec_thrust = (1.0 + f_air) * V_e - V0
    tsfc = (f_air / max(spec_thrust, 1e-3)) * 1e6
    return {
        "regime": label,
        "Mach": float(Mach),
        "loss_pct": float(loss_pct),
        "pi_d": float(round(pi_d, 4)),
        "P_t2_kPa": float(round(P_t2, 1)),
        "spec_thrust_N_per_kgs": float(round(spec_thrust, 1)),
        "tsfc_mg_Ns": float(round(tsfc, 2)),
        "mass_adj_thrust": float(round(spec_thrust / (1.0 + 0.35 * mass_proxy), 1)),
    }


def ram_brayton_vbp(label, Mach, pi_d_base, loss_pct, mass_proxy,
                    bypass_ratio=0.20, pi_c=4.2, T_t4_K=1750.0,
                    eta_c=0.87, eta_t=0.90, gamma_c=1.40, gamma_h=1.34,
                    cp_c=1005.0, cp_h=1180.0, qr_fuel=43.2e6,
                    ab_temp_K=None, eta_ab=0.92, pi_ab=0.95):
    T_amb, P_amb = 216.65, 11.6
    V0 = Mach * np.sqrt(1.4 * 287.0 * T_amb)

    pi_d = pi_d_base * (1.0 - loss_pct / 100.0)
    T_t2 = T_amb * (1.0 + 0.2 * (Mach ** 2))
    P_t2 = P_amb * ((1.0 + 0.2 * (Mach ** 2)) ** 3.5) * pi_d

    alpha = float(np.clip(bypass_ratio, 0.0, 0.65))
    core_frac = 1.0 - alpha

    pi_c_eff = max(1.15, pi_c * (1.0 - 0.18 * alpha))
    T_t3 = T_t2 * (1.0 + (pi_c_eff ** ((gamma_c - 1.0) / gamma_c) - 1.0) / eta_c)
    P_t3 = P_t2 * pi_c_eff

    P_t4 = P_t3 * 0.96
    f_core = max(0.0, (cp_h * T_t4_K - cp_c * T_t3) / (eta_ab * qr_fuel - cp_h * T_t4_K))
    tau_t = float(np.clip(1.0 - (cp_c * (T_t3 - T_t2)) / ((1.0 + f_core) * cp_h * T_t4_K * eta_t), 0.45, 0.98))
    T_t5 = T_t4_K * tau_t
    P_t5 = P_t4 * (tau_t ** (gamma_h / (gamma_h - 1.0)))

    P_t_bp = P_t2 * (1.0 - 0.04 * alpha)
    T_t_bp = T_t2

    m_tot_norm = core_frac * (1.0 + f_core) + alpha
    P_t6 = (core_frac * (1.0 + f_core) * P_t5 + alpha * P_t_bp) / m_tot_norm * 0.97
    T_t6 = (core_frac * (1.0 + f_core) * T_t5 + alpha * T_t_bp) / m_tot_norm

    if ab_temp_K is None:
        T_t7, f_ab, P_t7 = T_t6, 0.0, P_t6 * 0.985
    else:
        T_t7 = max(T_t6, ab_temp_K)
        f_ab = max(0.0, (cp_h * (T_t7 - T_t6)) / (eta_ab * qr_fuel - cp_h * T_t7))
        P_t7 = P_t6 * pi_ab

    pr_noz = max(1.0, P_t7 / P_amb)
    T_8 = T_t7 * (pr_noz ** (-(gamma_h - 1.0) / gamma_h))
    V_e = np.sqrt(max(0.0, 2.0 * cp_h * 0.96 * (T_t7 - T_8)))

    f_total = core_frac * f_core + f_ab
    spec_thrust = m_tot_norm * V_e - V0
    tsfc = (f_total / max(spec_thrust, 1e-3)) * 1e6
    out = {
        "regime": label,
        "Mach": float(Mach),
        "bypass_alpha": float(round(alpha, 2)),
        "loss_pct": float(loss_pct),
        "pi_d": float(round(pi_d, 4)),
        "P_t7_kPa": float(round(P_t7, 1)),
        "T_t6_K": float(round(T_t6, 1)),
        "V_e_ms": float(round(V_e, 1)),
        "spec_thrust_N_per_kgs": float(round(spec_thrust, 1)),
        "tsfc_mg_Ns": float(round(tsfc, 1)),
        "mass_adj_thrust": float(round(spec_thrust / (1.0 + 0.35 * mass_proxy), 1)),
    }
    return out


def main(data_dir="data"):
    os.makedirs(data_dir, exist_ok=True)

    # 1. Handoff cycle_deck (merge with buzz_audit if present)
    handoff_path = os.path.join(data_dir, "swbli_v10_cycle_handoff.json")
    payload = {}
    if os.path.exists(handoff_path):
        with open(handoff_path, "r", encoding="utf-8") as f:
            payload = json.load(f)
    payload["cycle_deck"] = [
        ram_brayton_baseline("M2.8 Rigid Base",      2.8, 0.72, 0.00, 0.000),
        ram_brayton_baseline("M2.8 V10 Zone-Cooled", 2.8, 0.72, 4.93, 0.078),
        ram_brayton_baseline("M3.2 Rigid Base",      3.2, 0.62, 0.00, 0.000),
        ram_brayton_baseline("M3.2 V10 Zone-Cooled", 3.2, 0.62, 5.95, 0.078),
        ram_brayton_baseline("M3.6 Rigid Base",      3.6, 0.52, 0.00, 0.000),
        ram_brayton_baseline("M3.6 V10 Zone-Cooled", 3.6, 0.52, 6.19, 0.078),
    ]
    with open(handoff_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    # 2. AB + Variable-Bypass cycle
    ab_rows = [
        ram_brayton_vbp("M2.8 Rigid (AB+VBP 0.20)",      2.8, 0.72, 0.00, 0.000, bypass_ratio=0.20, pi_c=4.2, ab_temp_K=2150.0),
        ram_brayton_vbp("M2.8 V10 Cooled (AB+VBP 0.20)", 2.8, 0.72, 4.93, 0.078, bypass_ratio=0.20, pi_c=4.2, ab_temp_K=2150.0),
        ram_brayton_vbp("M3.2 Rigid (AB+VBP 0.35)",      3.2, 0.62, 0.00, 0.000, bypass_ratio=0.35, pi_c=3.2, ab_temp_K=2150.0),
        ram_brayton_vbp("M3.2 V10 Cooled (AB+VBP 0.35)", 3.2, 0.62, 5.95, 0.078, bypass_ratio=0.35, pi_c=3.2, ab_temp_K=2150.0),
        ram_brayton_vbp("M3.6 Rigid (AB+VBP 0.45)",      3.6, 0.52, 0.00, 0.000, bypass_ratio=0.45, pi_c=2.4, ab_temp_K=2150.0),
        ram_brayton_vbp("M3.6 V10 Cooled (AB+VBP 0.45)", 3.6, 0.52, 6.19, 0.078, bypass_ratio=0.45, pi_c=2.4, ab_temp_K=2150.0),
    ]
    with open(os.path.join(data_dir, "swbli_v10_ab_vbp_cycle.json"), "w", encoding="utf-8") as f:
        json.dump(ab_rows, f, indent=2)

    # 3. Dry-cruise Mach 2.8 VBP sweep + AB reference
    dry_rows = []
    for alpha in [0.00, 0.20, 0.35, 0.50]:
        dry_rows.append(ram_brayton_vbp(f"Dry Rigid (a={alpha:.2f})", 2.8, 0.72, 0.00, 0.000, bypass_ratio=alpha, ab_temp_K=None))
        dry_rows.append(ram_brayton_vbp(f"Dry V10   (a={alpha:.2f})", 2.8, 0.72, 4.93, 0.078, bypass_ratio=alpha, ab_temp_K=None))
    dry_rows.append(ram_brayton_vbp("AB  Rigid (a=0.20)", 2.8, 0.72, 0.00, 0.000, bypass_ratio=0.20, ab_temp_K=2150.0))
    dry_rows.append(ram_brayton_vbp("AB  V10   (a=0.20)", 2.8, 0.72, 4.93, 0.078, bypass_ratio=0.20, ab_temp_K=2150.0))
    with open(os.path.join(data_dir, "swbli_v10_dry_m28_vbp.json"), "w", encoding="utf-8") as f:
        json.dump(dry_rows, f, indent=2)

    print("Saved cycle JSON files in:", data_dir)


if __name__ == "__main__":
    main()
