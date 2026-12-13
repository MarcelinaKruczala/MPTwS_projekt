import numpy as np
from src.constants import ureg, RIVER, ECOLI, NORMS


def compute_courant_numbers(dx, dt, river=RIVER):
    Ca = (river.U * dt / dx).to_base_units()
    Cd = (river.D * dt / dx**2).to_base_units()
    return Ca, Cd


def run_quickest_simulation(
    dx,
    dt,
    sim_duration,
    x_meas=2000.0 * ureg.meter,
    solar_hours=None,
    solar_I_Wm2=None,
    start_hour=10.0,
    constant_I=None,
    river=RIVER,
    bacteria=ECOLI,
    norms=NORMS,
    stop_when_clean=False,
):
    Ca_q, Cd_q = compute_courant_numbers(dx, dt, river)
    Ca = float(Ca_q.magnitude)
    Cd = float(Cd_q.magnitude)

    dx_m = dx.to("meter").magnitude
    dt_s = dt.to("second").magnitude
    L_in_m = river.L_in.to("meter").magnitude
    L_out_m = river.L_out.to("meter").magnitude
    L_m = L_in_m + L_out_m
    A_m2 = river.A.to("meter**2").magnitude
    M_cfu = bacteria.initial_load.to("CFU").magnitude
    x_meas_m = x_meas.to("meter").magnitude

    k_d_s = bacteria.k_d.to("1/second").magnitude
    k_s_m2_J = bacteria.k_s.to("meter**2 / joule").magnitude

    thresh_suff_m3 = norms.sufficient.to("CFU / meter**3").magnitude
    thresh_exel_m3 = norms.excellent.to("CFU / meter**3").magnitude

    nx = int(round(L_m / dx_m)) + 1
    nt = int(round(sim_duration.to("second").magnitude / dt_s))

    w_j1 = Cd * (1 - Ca) - (Ca / 6) * (Ca**2 - 3 * Ca + 2)
    w_j0 = -(Cd * (2 - 3 * Ca) - (Ca / 2) * (Ca**2 - 2 * Ca - 1))
    w_jm1 = Cd * (1 - 3 * Ca) - (Ca / 2) * (Ca**2 - Ca - 2)
    w_jm2 = Cd * Ca + (Ca / 6) * (Ca**2 - 1)

    C = np.zeros(nx)
    C_next = np.zeros(nx)

    idx_in = max(1, int(round(L_in_m / dx_m)))
    C[idx_in] = M_cfu / (A_m2 * dx_m)

    idx_meas = int(round((L_in_m + x_meas_m) / dx_m))

    wyniki_t = []
    wyniki_C_meas = []
    C_max_x = C.copy()

    dist_suff_m = 0.0
    dist_exel_m = 0.0
    passed_900 = False

    for n in range(nt):
        t_s = n * dt_s
        wyniki_t.append(t_s)
        wyniki_C_meas.append(C[idx_meas] if idx_meas < nx else 0.0)

        if constant_I is not None:
            I_t = constant_I.to("watt / meter**2").magnitude
        elif solar_hours is not None and solar_I_Wm2 is not None:
            current_hour = (start_hour + t_s / 3600.0) % 24.0
            I_t = float(np.interp(current_hour, solar_hours, solar_I_Wm2))
        else:
            I_t = 0.0

        k_t = k_d_s + k_s_m2_J * I_t
        decay_factor = np.exp(-k_t * dt_s)

        C_next[0] = 0.0
        C_next[1] = C[1] + w_j1 * C[2] + w_j0 * C[1] + w_jm1 * C[0]
        C_next[2:-1] = (
            C[2:-1]
            + w_j1 * C[3:]
            + w_j0 * C[2:-1]
            + w_jm1 * C[1:-2]
            + w_jm2 * C[:-3]
        )
        C_next[-1] = 0.0

        C = C_next * decay_factor
        C_max_x = np.maximum(C_max_x, C)

        peak_idx = int(np.argmax(C))
        peak_val = C[peak_idx]
        peak_x_m = max(0.0, peak_idx * dx_m - L_in_m)

        if peak_val > thresh_suff_m3:
            dist_suff_m = peak_x_m
            dist_exel_m = peak_x_m
        elif peak_val > thresh_exel_m3:
            passed_900 = True
            dist_exel_m = peak_x_m
        else:
            if stop_when_clean:
                break

    x_grid = (np.arange(nx) * dx_m - L_in_m) * ureg.meter
    t_arr = np.array(wyniki_t) * ureg.second
    C_meas_q = (np.array(wyniki_C_meas) * ureg.CFU / ureg.meter**3).to("CFU / deciliter")
    C_max_q = (C_max_x * ureg.CFU / ureg.meter**3).to("CFU / deciliter")

    return {
        "t": t_arr,
        "C_meas": C_meas_q,
        "x": x_grid,
        "C_max": C_max_q,
        "Ca": Ca_q,
        "Cd": Cd_q,
        "dist_900": dist_suff_m * ureg.meter,
        "dist_500": dist_exel_m * ureg.meter,
    }


def analytical_solution(
    x,
    t,
    constant_I=0.0 * ureg.watt / ureg.meter**2,
    river=RIVER,
    bacteria=ECOLI,
):
    x_m = x.to("meter").magnitude
    t_s = np.asarray(t.to("second").magnitude, dtype=float)
    U_ms = river.U.to("meter/second").magnitude
    D_m2s = river.D.to("meter**2/second").magnitude
    A_m2 = river.A.to("meter**2").magnitude
    M_cfu = bacteria.initial_load.to("CFU").magnitude

    k_d_s = bacteria.k_d.to("1/second").magnitude
    k_s_m2_J = bacteria.k_s.to("meter**2 / joule").magnitude
    I_Wm2 = constant_I.to("watt / meter**2").magnitude
    k_total = k_d_s + k_s_m2_J * I_Wm2

    C = np.zeros_like(t_s)
    mask = t_s > 0
    tm = t_s[mask]
    C[mask] = (M_cfu / (A_m2 * np.sqrt(4.0 * np.pi * D_m2s * tm))) * np.exp(
        -((x_m - U_ms * tm) ** 2) / (4.0 * D_m2s * tm) - k_total * tm
    )
    return (C * ureg.CFU / ureg.meter**3).to("CFU / deciliter")


def compute_error_metrics(c_num, c_ana):
    diff = (c_num - c_ana).to("CFU / deciliter")
    mae = np.mean(np.abs(diff.magnitude)) * diff.units
    rmse = np.sqrt(np.mean(diff.magnitude**2)) * diff.units
    return {"MAE": mae, "RMSE": rmse}

def run_convergence_analysis(
    dx_list,
    dt_base,
    sim_duration,
    x_meas=2000.0 * ureg.meter,
    river=RIVER,
    bacteria=ECOLI,
):
    results = []
    for dx in dx_list:
        ratio = float((dx / dx_list[-1]).to_base_units().magnitude)
        dt = dt_base * ratio
        res = run_quickest_simulation(
            dx=dx,
            dt=dt,
            sim_duration=sim_duration,
            x_meas=x_meas,
            constant_I=0.0 * ureg.watt / ureg.meter**2,
            river=river,
            bacteria=bacteria,
        )
        c_ana = analytical_solution(
            x=x_meas,
            t=res["t"],
            constant_I=0.0 * ureg.watt / ureg.meter**2,
            river=river,
            bacteria=bacteria,
        )
        err = compute_error_metrics(res["C_meas"], c_ana)
        results.append({
            "dx": dx,
            "dt": dt,
            "Ca": res["Ca"],
            "Cd": res["Cd"],
            "RMSE": err["RMSE"],
            "MAE": err["MAE"],
        })
    return results


def run_stability_analysis(
    dx,
    dt_list,
    sim_duration,
    x_meas=2000.0 * ureg.meter,
    river=RIVER,
    bacteria=ECOLI,
):
    results = []
    for dt in dt_list:
        res = run_quickest_simulation(
            dx=dx,
            dt=dt,
            sim_duration=sim_duration,
            x_meas=x_meas,
            constant_I=0.0 * ureg.watt / ureg.meter**2,
            river=river,
            bacteria=bacteria,
        )
        c_val = res["C_meas"].magnitude
        is_stable = bool(
            np.all(np.isfinite(c_val))
            and np.min(c_val) >= -1.0
            and np.max(c_val) < 1e9
        )
        results.append({
            "dt": dt,
            "Ca": res["Ca"],
            "Cd": res["Cd"],
            "t": res["t"],
            "C_meas": res["C_meas"],
            "stable": is_stable,
        })
    return results