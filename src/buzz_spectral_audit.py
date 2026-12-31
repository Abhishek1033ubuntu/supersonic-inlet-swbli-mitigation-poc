import json
import os
import numpy as np


def buzz_phase_audit(Mach=2.8, p_ratio=3.4, T_face_K=1050.0, thermal_bias_K=0.0,
                     k_anchor=0.60, area_scale=1.35, duration=0.25, dt=1e-4, seed=42):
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

    def sim_arm(is_rigid):
        tau_mult = 1.00 if is_rigid else 0.76
        k_w = 0.00 if is_rigid else -0.08
        zeta = 0.040 if is_rigid else 0.105
        k_rel = 1.00
        damping_gain = 0.00 if is_rigid else 0.28
        ka = 0.00 if is_rigid else k_anchor
        eff_area = 1.0 if is_rigid else (1.0 + 0.72 * np.log1p(max(0.0, area_scale - 1.0)))
        spread_eff = 0.0 if is_rigid else min(0.65, 0.40 * eff_area)
        channel_cool = 0.0 if is_rigid else min(0.55, 0.35 * eff_area)

        raw_sub = max(350.0, T_face_K - (180.0 * spread_eff + 260.0 * channel_cool) + thermal_bias_K)
        trim_delta = 0.0 if is_rigid else (0.15 * min(120.0, max(0.0, raw_sub - 875.0)))
        T_sub = max(350.0, raw_sub - trim_delta)
        eff_d = damping_gain if (not is_rigid and T_sub <= 900.0) else 0.0

        tau_s = 0.004 * tau_mult
        omega_n = 2.0 * np.pi * f_mode
        scale_f = 1.0 / (omega_n ** 2) * 1e5

        x_s = np.zeros(n)
        w_hat = np.zeros(n)
        w_hat_dot = np.zeros(n)
        z_d = 0.0
        thermal_drift = max(0.0, (T_sub - 850.0) / 500.0) * 0.02

        for i in range(n - 1):
            bleed = 0.0 if is_rigid else (0.20 if abs(x_s[i]) > 0.18 else 0.07)
            dz = eff_d * w_hat_dot[i] - 12.0 * z_d * (abs(w_hat_dot[i]) + 0.05)
            z_d += dz * dt
            p_coup = (forcing[i] * (1.0 - 0.35 * bleed) + 0.35 * x_s[i]) * scale_f
            w_ddot = p_coup - 2.0 * zeta * w_hat_dot[i] - k_rel * w_hat[i] - 0.05 * z_d
            w_hat_dot[i + 1] = w_hat_dot[i] + w_ddot * dt
            w_hat[i + 1] = w_hat[i] + w_hat_dot[i + 1] * dt
            dx_s = (forcing[i] * (1.0 - bleed) + k_w * w_hat[i]
                    + thermal_drift * (1.0 - 0.5 * bleed) - (1.0 + ka) * x_s[i]) / tau_s
            x_s[i + 1] = x_s[i] + dx_s * dt
        return x_s, T_sub

    xr, _ = sim_arm(True)
    xm, T_sub = sim_arm(False)

    freqs = np.fft.rfftfreq(n, d=dt)
    band = np.abs(freqs - f_buzz) <= 15.0
    e_r = float(np.sum(np.abs(np.fft.rfft(xr))[band] ** 2))
    e_m = float(np.sum(np.abs(np.fft.rfft(xm))[band] ** 2))

    return {
        "f_buzz_hz": float(f_buzz),
        "T_sub_K": float(T_sub),
        "power_transfer_delta_pct": float(100.0 * (np.mean(forcing * xm) - np.mean(forcing * xr)) / max(abs(np.mean(forcing * xr)), 1e-12)),
        "rms_prod_delta_pct": float(100.0 * (np.sqrt(np.mean((forcing * xm) ** 2)) - np.sqrt(np.mean((forcing * xr) ** 2))) / max(np.sqrt(np.mean((forcing * xr) ** 2)), 1e-12)),
        "buzz_band_energy_delta_pct": float(100.0 * (e_m - e_r) / max(e_r, 1e-12)),
    }


def main(out_path="data/swbli_v10_cycle_handoff.json"):
    audit = buzz_phase_audit()
    print("BUZZ_AUDIT:", json.dumps(audit, indent=2))
    if os.path.exists(out_path):
        with open(out_path, "r", encoding="utf-8") as f:
            payload = json.load(f)
    else:
        payload = {}
    payload["buzz_audit"] = audit
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)


if __name__ == "__main__":
    main()
