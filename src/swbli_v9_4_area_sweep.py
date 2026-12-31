import json
import numpy as np


def run_swbli_v9_4(arm="area_scaled_zone_cooled", Mach=2.8, p_ratio=3.4, T_face_K=1050.0,
                   friction_gain=1.0, coupling_gain=0.35, k_anchor=0.60,
                   thermal_bias_K=0.0, area_scale=1.35, duration=0.25,
                   dt=1e-4, seed=42):
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, duration, dt)
    n = len(t)

    q_dyn = (Mach ** 2) * (p_ratio / 2.5)
    f_buzz = 85.0 * (2.5 / max(Mach, 1.1))
    f_mode = 420.0
    amp_p = 0.08 * q_dyn
    amp_f = 0.025 * friction_gain * (Mach / 2.0)

    turb = rng.normal(0.0, 1.0, n)
    for i in range(1, n):
        turb[i] = 0.85 * turb[i - 1] + 0.15 * turb[i]
    forcing = amp_p * (0.7 * np.sin(2 * np.pi * f_buzz * t) +
                       0.35 * np.sin(2 * np.pi * f_mode * t)) + amp_f * turb

    if arm == "rigid":
        cfg = dict(tau_mult=1.00, bleed=0.00, k_w=0.00, zeta=0.040, c_rel=0.040,
                   k_rel=1.00, damping_gain=0.00, t_gate=900.0, mass=0.000,
                   k_anchor=0.00, spread_eff=0.00, channel_cool=0.00,
                   cool_penalty=0.00, trim_gain=0.0)
    else:
        eff_area = 1.0 + 0.72 * np.log1p(max(0.0, area_scale - 1.0))
        cfg = dict(tau_mult=0.76, bleed=0.10, k_w=-0.08, zeta=0.105, c_rel=0.045,
                   k_rel=1.00, damping_gain=0.28, t_gate=900.0,
                   mass=0.072 + 0.018 * (area_scale - 1.0),
                   k_anchor=k_anchor,
                   spread_eff=min(0.65, 0.40 * eff_area),
                   channel_cool=min(0.55, 0.35 * eff_area),
                   cool_penalty=0.014 + 0.006 * max(0.0, area_scale - 1.0),
                   trim_gain=0.15)

    base_drop = (180.0 * cfg["spread_eff"]) + (260.0 * cfg["channel_cool"])
    raw_sub = max(350.0, T_face_K - base_drop + thermal_bias_K)
    trim_delta_K = 0.0
    trim_penalty_pct = 0.0
    if cfg["trim_gain"] > 0.0 and raw_sub > 875.0:
        over = min(120.0, raw_sub - 875.0)
        trim_delta_K = cfg["trim_gain"] * over
        trim_penalty_pct = 0.004 * over
    T_subskin_K = max(350.0, raw_sub - trim_delta_K)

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
    thermal_drift = max(0.0, (T_subskin_K - 850.0) / 500.0) * 0.02 * friction_gain

    bleed_eff = np.full(n, cfg["bleed"])
    for i in range(n - 1):
        bleed_eff[i] = 0.0 if arm == "rigid" else (0.20 if abs(x_s[i]) > 0.18 else 0.07)
        dz = eff_d * w_hat_dot[i] - 12.0 * z_d * (abs(w_hat_dot[i]) + 0.05)
        z_d += dz * dt
        p_coup = (forcing[i] * (1.0 - 0.35 * bleed_eff[i]) + coupling_gain * x_s[i]) * scale_f
        w_ddot = p_coup - 2.0 * cfg["zeta"] * w_hat_dot[i] - cfg["k_rel"] * w_hat[i] - 0.05 * z_d
        w_hat_dot[i + 1] = w_hat_dot[i] + w_ddot * dt
        w_hat[i + 1] = w_hat[i] + w_hat_dot[i + 1] * dt
        dx_s = (forcing[i] * (1.0 - bleed_eff[i]) + cfg["k_w"] * w_hat[i]
                + thermal_drift * (1.0 - 0.5 * bleed_eff[i]) - (1.0 + cfg["k_anchor"]) * x_s[i]) / tau_s
        x_s[i + 1] = x_s[i] + dx_s * dt
        mount_force[i + 1] = cfg["k_rel"] * w_hat[i + 1] + cfg["c_rel"] * w_hat_dot[i + 1] - 0.25 * z_d

    return {
        "T_subskin_K": float(T_subskin_K),
        "sma_active": bool(sma_active),
        "x_s_rms": float(np.sqrt(np.mean(x_s ** 2))),
        "mount_rms": float(np.sqrt(np.mean(mount_force ** 2))),
        "p_eff_pct": float(18.0 * np.mean(bleed_eff) + 100.0 * cfg["cool_penalty"] + trim_penalty_pct),
        "mass": float(cfg["mass"]),
    }


def main():
    print("=== Area-Scale Sweep (M=2.8, T_face=1050 K, k_anchor=0.60) ===")
    for s in [1.00, 1.15, 1.25, 1.35, 1.50]:
        r0 = run_swbli_v9_4(thermal_bias_K=0.0, area_scale=s)
        rp = run_swbli_v9_4(thermal_bias_K=25.0, area_scale=s)
        r50 = run_swbli_v9_4(thermal_bias_K=50.0, area_scale=s)
        print(f"area={s:.2f}x | mass={r0['mass']:.3f} | P_eff={r0['p_eff_pct']:.2f}% | "
              f"0K:{r0['T_subskin_K']:.1f}K({r0['sma_active']}) | "
              f"+25K:{rp['T_subskin_K']:.1f}K({rp['sma_active']}) | "
              f"+50K:{r50['T_subskin_K']:.1f}K({r50['sma_active']})")

    rng = np.random.default_rng(909)
    dx_arr, dm_arr, sma_arr, peff_arr = [], [], [], []
    for _ in range(100):
        M = rng.uniform(2.2, 3.5)
        pr = rng.uniform(2.6, 4.2)
        Tf = rng.uniform(900.0, 1320.0)
        fg = rng.uniform(0.8, 1.35)
        cg = rng.uniform(0.20, 0.50)
        bias = rng.uniform(-25.0, 50.0)
        rr = run_swbli_v9_4("rigid", M, pr, Tf, fg, cg, k_anchor=0.0, thermal_bias_K=bias, area_scale=1.35)
        ra = run_swbli_v9_4("area_scaled_zone_cooled", M, pr, Tf, fg, cg, k_anchor=0.60, thermal_bias_K=bias, area_scale=1.35)
        dx_arr.append((ra["x_s_rms"] - rr["x_s_rms"]) / rr["x_s_rms"])
        dm_arr.append((ra["mount_rms"] - rr["mount_rms"]) / rr["mount_rms"])
        sma_arr.append(1.0 if ra["sma_active"] else 0.0)
        peff_arr.append(ra["p_eff_pct"])

    dx_arr, dm_arr = np.array(dx_arr), np.array(dm_arr)
    mc = {
        "dx_mean_pct": float(100 * dx_arr.mean()),
        "dx_worst_pct": float(100 * dx_arr.max()),
        "dx_worse_rate_pct": float(100 * (dx_arr > 0).mean()),
        "dm_mean_pct": float(100 * dm_arr.mean()),
        "dm_worst_pct": float(100 * dm_arr.max()),
        "dm_worse_rate_pct": float(100 * (dm_arr > 0).mean()),
        "sma_active_rate_pct": float(100 * np.mean(sma_arr)),
        "peff_mean_pct": float(np.mean(peff_arr)),
    }
    print("\n=== 100-Shot Monte Carlo (1.35x, -25K to +50K Bias) ===")
    print(json.dumps(mc, indent=2))


if __name__ == "__main__":
    main()
