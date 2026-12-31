import json
import os
import numpy as np


def run_multiphysics_v10(arm="balanced_zone_cooled_135x", Mach=3.2, p_ratio=4.0,
                         T_face_K=1220.0, thermal_bias_K=25.0, k_anchor=0.60,
                         area_scale=1.35, duration=0.25, dt=1e-4, seed=42):
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, duration, dt)
    n = len(t)

    q_dyn = (Mach ** 2) * (p_ratio / 2.5)
    f_buzz = 85.0 * (2.5 / max(Mach, 1.1))
    f_mode = 420.0
    amp_p = 0.08 * q_dyn
    amp_f = 0.025 * (Mach / 2.0)

    turb = rng.normal(0.0, 1.0, n)
    for i in range(1, n):
        turb[i] = 0.85 * turb[i - 1] + 0.15 * turb[i]
    forcing = amp_p * (0.7 * np.sin(2 * np.pi * f_buzz * t) +
                       0.35 * np.sin(2 * np.pi * f_mode * t)) + amp_f * turb

    if arm == "rigid":
        cfg = dict(tau_mult=1.00, bleed=0.00, k_w=0.00, zeta=0.040, c_rel=0.040,
                   k_rel=1.00, damping_gain=0.00, t_gate=900.0, mass=0.000,
                   k_anchor=0.00, spread_eff=0.00, channel_cool=0.00,
                   cool_penalty=0.00, trim_gain=0.0, d_alpha_1e6=2.2,
                   E_GPa=180.0, joint_cap_MPa=180.0, dp_kpa=18.0)
    else:
        eff_area = 1.0 + 0.72 * np.log1p(max(0.0, area_scale - 1.0))
        cfg = dict(tau_mult=0.76, bleed=0.10, k_w=-0.08, zeta=0.105, c_rel=0.045,
                   k_rel=1.00, damping_gain=0.28, t_gate=900.0,
                   mass=0.072 + 0.018 * (area_scale - 1.0),
                   k_anchor=k_anchor,
                   spread_eff=min(0.65, 0.40 * eff_area),
                   channel_cool=min(0.55, 0.35 * eff_area),
                   cool_penalty=0.014 + 0.006 * max(0.0, area_scale - 1.0),
                   trim_gain=0.15, d_alpha_1e6=1.1,
                   E_GPa=230.0, joint_cap_MPa=260.0, dp_kpa=28.0)

    base_drop = (180.0 * cfg["spread_eff"]) + (260.0 * cfg["channel_cool"])
    raw_sub = max(350.0, T_face_K - base_drop + thermal_bias_K)
    trim_delta_K = 0.0
    trim_penalty_pct = 0.0
    if cfg["trim_gain"] > 0.0 and raw_sub > 875.0:
        over = min(120.0, raw_sub - 875.0)
        trim_delta_K = cfg["trim_gain"] * over
        trim_penalty_pct = 0.004 * over
    T_subskin_K = max(350.0, raw_sub - trim_delta_K)
    delta_T_through = max(0.0, T_face_K - T_subskin_K)

    sma_active = T_subskin_K <= cfg["t_gate"]
    eff_d = cfg["damping_gain"] if sma_active else 0.0

    tau_s = 0.004 * cfg["tau_mult"]
    omega_n = 2.0 * np.pi * f_mode
    scale_f = 1.0 / (omega_n ** 2) * 1e5

    x_s = np.zeros(n)
    w_hat = np.zeros(n)
    w_hat_dot = np.zeros(n)
    z_d = 0.0
    mount_force = np.zeros(n)
    thermal_drift = max(0.0, (T_subskin_K - 850.0) / 500.0) * 0.02

    bleed_eff = np.full(n, cfg["bleed"])
    for i in range(n - 1):
        bleed_eff[i] = 0.0 if arm == "rigid" else (0.20 if abs(x_s[i]) > 0.18 else 0.07)
        dz = eff_d * w_hat_dot[i] - 12.0 * z_d * (abs(w_hat_dot[i]) + 0.05)
        z_d += dz * dt
        p_coup = (forcing[i] * (1.0 - 0.35 * bleed_eff[i]) + 0.35 * x_s[i]) * scale_f
        w_ddot = p_coup - 2.0 * cfg["zeta"] * w_hat_dot[i] - cfg["k_rel"] * w_hat[i] - 0.05 * z_d
        w_hat_dot[i + 1] = w_hat_dot[i] + w_ddot * dt
        w_hat[i + 1] = w_hat[i] + w_hat_dot[i + 1] * dt
        dx_s = (forcing[i] * (1.0 - bleed_eff[i]) + cfg["k_w"] * w_hat[i]
                + thermal_drift * (1.0 - 0.5 * bleed_eff[i]) - (1.0 + cfg["k_anchor"]) * x_s[i]) / tau_s
        x_s[i + 1] = x_s[i] + dx_s * dt
        mount_force[i + 1] = cfg["k_rel"] * w_hat[i + 1] + cfg["c_rel"] * w_hat_dot[i + 1] - 0.25 * z_d

    mount_rms = float(np.sqrt(np.mean(mount_force ** 2)))
    sigma_cte_MPa = 0.15 * (cfg["d_alpha_1e6"] * 1e-3) * delta_T_through * cfg["E_GPa"]
    sigma_mech_MPa = 45.0 * mount_rms
    sigma_joint_MPa = sigma_cte_MPa + sigma_mech_MPa
    joint_margin_pct = 100.0 * (cfg["joint_cap_MPa"] - sigma_joint_MPa) / cfg["joint_cap_MPa"]

    p_eff_pct = float(18.0 * np.mean(bleed_eff) + 100.0 * cfg["cool_penalty"] + trim_penalty_pct)
    channel_dp_debit_pct = 0.0 if arm == "rigid" else (0.025 * cfg["dp_kpa"] * area_scale)

    return {
        "x_s_rms": float(np.sqrt(np.mean(x_s ** 2))),
        "mount_rms": mount_rms,
        "buzz_coupling_rms": float(np.sqrt(np.mean((forcing * x_s) ** 2))),
        "T_subskin_K": float(T_subskin_K),
        "sma_active": bool(sma_active),
        "sigma_joint_MPa": float(sigma_joint_MPa),
        "joint_cap_MPa": float(cfg["joint_cap_MPa"]),
        "joint_margin_pct": float(joint_margin_pct),
        "total_loss_pct": float(p_eff_pct + channel_dp_debit_pct),
    }


def main(out_path="data/swbli_v10_multiphysics_audit.json"):
    cases = [
        ("Mach 2.8 Cruise", 2.8, 3.4, 1050.0, 0.0),
        ("Mach 3.2 +25K Bias", 3.2, 4.0, 1220.0, 25.0),
        ("Mach 3.6 +50K Bias", 3.6, 4.6, 1340.0, 50.0),
    ]
    report = []
    for name, M, pr, Tf, bias in cases:
        rr = run_multiphysics_v10("rigid", M, pr, Tf, bias, k_anchor=0.0, area_scale=1.0)
        rm = run_multiphysics_v10("balanced_zone_cooled_135x", M, pr, Tf, bias, k_anchor=0.60, area_scale=1.35)
        dx = 100.0 * (rm["x_s_rms"] - rr["x_s_rms"]) / rr["x_s_rms"]
        dm = 100.0 * (rm["mount_rms"] - rr["mount_rms"]) / rr["mount_rms"]
        db = 100.0 * (rm["buzz_coupling_rms"] - rr["buzz_coupling_rms"]) / rr["buzz_coupling_rms"]
        row = {
            "case": name,
            "dx_s_pct": float(dx),
            "dmount_pct": float(dm),
            "dbuzz_pct": float(db),
            "T_subskin_K": float(rm["T_subskin_K"]),
            "sma_active": bool(rm["sma_active"]),
            "sigma_joint_MPa": float(rm["sigma_joint_MPa"]),
            "joint_cap_MPa": float(rm["joint_cap_MPa"]),
            "joint_margin_pct": float(rm["joint_margin_pct"]),
            "total_loss_pct": float(rm["total_loss_pct"]),
            "rigid_joint_margin_pct": float(rr["joint_margin_pct"]),
        }
        report.append(row)
        print(f"{name:20s} | dx={dx:+6.2f}% | dm={dm:+6.2f}% | buzz={db:+6.2f}% | "
              f"T_sub={rm['T_subskin_K']:.1f}K ({rm['sma_active']}) | "
              f"joint={rm['sigma_joint_MPa']:.1f}/{rm['joint_cap_MPa']:.0f}MPa ({rm['joint_margin_pct']:+.1f}%) | "
              f"loss={rm['total_loss_pct']:.2f}%")

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)


if __name__ == "__main__":
    main()
