#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_eq18.py
==============
Verification for Eq. (18) of Team 2608346 (2026 MCM Problem A):

    V_i[k+1] = V_i[k] * exp(-dt/tau_i[k])
             + I[k] * R_i[k] * (1 - exp(-dt/tau_i[k])),   tau_i = R_i C_i

The claim tested here is that Eq. (18) is the *exact* solution of the linear
RC-branch ODE over one sampling interval under a zero-order-hold (ZOH)
assumption, not a finite-difference approximation.

Tests
-----
A. tau consistency of Table 3 (tau vs R*C).
B. Constant coefficients: Eq. (18) is independent of dt (no truncation error).
C. Time-varying R(T(t)): Eq. (18) is first-order accurate in dt (ZOH error),
   and remains stable where explicit Euler diverges.
D. Linear stability function: a = exp(-x) vs g_E = 1 - x.
E. Steady state V -> I*R and the dt -> 0 limit (consistency with the ODE).
F. Invariance of tau under the capacity-scaling rule R ~ 1/k, C ~ k.

Only numpy is required. Outputs: data/*.csv, results/verification.json.
"""

import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
RES = os.path.join(HERE, "results")
os.makedirs(DATA, exist_ok=True)
os.makedirs(RES, exist_ok=True)

# ----------------------------------------------------------------------------
# Parameters (Table 3 of the paper)
# ----------------------------------------------------------------------------
T_REF = 298.15          # K
BETA = 4160.25          # K, Arrhenius coefficient
R1_REF = 0.0092         # ohm
C1 = 583.81             # F
TAU1_REF = 5.364        # s (as printed)
R2_REF = 0.0074         # ohm
C2 = 5838.05            # F
TAU2_REF = 43.28        # s (as printed)
Q_REF = 4500.0          # mAh
Q_SOURCE = 2000.0       # mAh, baseline 18650 cell


def R_of_T(T_C, R_ref=R1_REF):
    """Arrhenius resistance, Eq. (4) of the paper. T in Celsius."""
    return R_ref * np.exp(BETA * (1.0 / (T_C + 273.15) - 1.0 / T_REF))


def current_profile(t):
    """Piecewise-constant discharge profile with period 1800 s."""
    ph = t % 1800.0
    if ph < 600.0:
        return 0.5
    if ph < 1200.0:
        return 2.0
    return 0.2


def T_profile(t):
    """Slow thermal cycling between 10 C and 40 C (period 2400 s)."""
    return 25.0 + 15.0 * np.sin(2.0 * np.pi * t / 2400.0)


# ----------------------------------------------------------------------------
# Solvers
# ----------------------------------------------------------------------------
def exact_step(V, dt, R, C, I):
    """Eq. (18): exact ZOH solution of C dV/dt = I - V/R."""
    a = np.exp(-dt / (R * C))
    return a * V + (1.0 - a) * R * I


def euler_step(V, dt, R, C, I):
    """Explicit Euler for the same ODE (the naive alternative)."""
    return V + dt * (-V / (R * C) + I / C)


def run_scheme(dt, t_end, step, T_func, V0=0.0, C=C1, R_ref=R1_REF):
    """Run a one-step scheme on the scalar RC branch, freezing R at t_k."""
    n = int(round(t_end / dt))
    V = V0
    out = np.empty(n + 1)
    out[0] = V
    for k in range(n):
        t = k * dt
        R = R_of_T(T_func(t), R_ref)
        V = step(V, dt, R, C, current_profile(t))
        out[k + 1] = V
    return np.linspace(0.0, t_end, n + 1), out


def closed_form_constant(t_end, dt, T_C=25.0, V0=0.0, C=C1, R_ref=R1_REF):
    """Exact solution for piecewise-constant I and constant R, sampled at dt."""
    R = R_of_T(T_C, R_ref)
    tau = R * C
    n = int(round(t_end / dt))
    V = V0
    out = np.empty(n + 1)
    out[0] = V
    for k in range(n):
        t = k * dt
        I = current_profile(t)
        a = np.exp(-dt / tau)
        V = a * V + (1.0 - a) * R * I
        out[k + 1] = V
    return np.linspace(0.0, t_end, n + 1), out


def rk4_reference(t_end, dt, T_func, V0=0.0, C=C1, R_ref=R1_REF):
    """
    High-accuracy reference for the *time-varying* problem
    dV/dt = -V/(R(T(t)) C) + I(t)/C, with RK4 at small dt.
    Integration is restarted at every current discontinuity (multiples of 600 s).
    """
    breaks = [float(x) for x in range(0, int(t_end) + 1, 600)]
    times, vals = [0.0], [V0]
    V = V0
    t = 0.0
    while t < t_end - 1e-12:
        t_next = min(t + dt, t_end)
        # do not step across a current discontinuity
        for b in breaks:
            if t < b - 1e-12 < t_next:
                t_next = b

        def f(tt, vv):
            R = R_of_T(T_func(tt), R_ref)
            return -vv / (R * C) + current_profile(tt) / C

        h = t_next - t
        k1 = f(t, V)
        k2 = f(t + 0.5 * h, V + 0.5 * h * k1)
        k3 = f(t + 0.5 * h, V + 0.5 * h * k2)
        k4 = f(t + h, V + h * k3)
        V = V + h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
        t = t_next
        times.append(t)
        vals.append(V)
    return np.asarray(times), np.asarray(vals)


def sample_at(times, values, grid):
    """Interpolate a reference trajectory onto `grid` (linear, O(dt^2))."""
    return np.interp(grid, times, values)


# ----------------------------------------------------------------------------
# Test B: constant coefficients -> Eq. (18) is exact at any dt
# ----------------------------------------------------------------------------
def test_constant():
    t_end = 3600.0
    # fine closed-form reference (independent of the recursion at coarse dt)
    t_ref, v_ref = closed_form_constant(t_end, 0.001)

    rows = []
    for dt in [0.5, 1.0, 5.0, 10.0, 20.0]:
        t, v = run_scheme(dt, t_end, exact_step, lambda tt: 25.0)
        # compare at the scheme's own nodes; interpolating a coarse trajectory
        # would add O(dt^2) interpolation error and hide the exactness.
        ref_nodes = np.interp(t, t_ref, v_ref)
        err = np.max(np.abs(v - ref_nodes))
        rows.append({"dt": dt, "max_abs_error_vs_closed_form": float(err)})

    return {
        "reference": "closed-form piecewise-exponential at dt=1 ms, T=25 C, tau1=5.364 s",
        "max_error_over_all_dt": float(max(r["max_abs_error_vs_closed_form"] for r in rows)),
        "runs": rows,
    }


# ----------------------------------------------------------------------------
# Test C/D: time-varying R(T(t)) -> first-order ZOH error; Euler may blow up
# ----------------------------------------------------------------------------
def test_ltv():
    t_end = 3600.0
    t_ref, v_ref = rk4_reference(t_end, 0.005, T_profile)

    rows = []
    for dt in [0.25, 0.5, 1.0, 2.0, 5.0, 10.0]:
        t, v = run_scheme(dt, t_end, exact_step, T_profile)
        err = np.abs(v - np.interp(t, t_ref, v_ref))
        te, ve = run_scheme(dt, t_end, euler_step, T_profile)
        err_e = np.abs(ve - np.interp(te, t_ref, v_ref))
        rows.append({
            "dt": dt,
            "exact_max_error": float(err.max()),
            "exact_rms_error": float(np.sqrt(np.mean(err ** 2))),
            "euler_max_error": float(err_e.max()),
            "euler_diverged": bool(err_e.max() > 1.0),
        })

    # observed order from consecutive dt pairs (exact scheme)
    orders = []
    for a, b in zip(rows[:-1], rows[1:]):
        if a["exact_max_error"] > 0:
            orders.append(float(np.log(a["exact_max_error"] / b["exact_max_error"])
                                / np.log(a["dt"] / b["dt"])))
    return {"reference": "RK4, dt=5 ms", "runs": rows,
            "observed_orders": orders,
            "median_order": float(np.median(orders))}


# ----------------------------------------------------------------------------
# Test D: stability functions
# ----------------------------------------------------------------------------
def test_stability():
    out = []
    for x in [0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
        a = float(np.exp(-x))
        g = 1.0 - x
        out.append({
            "dt_over_tau": x,
            "amplification_exact": a,
            "amplification_euler": g,
            "euler_stable": bool(abs(g) < 1.0),
            "euler_sign_negative": bool(g < 0.0),
        })
    return out


# ----------------------------------------------------------------------------
# Test E: steady state and consistency limit
# ----------------------------------------------------------------------------
def test_limits():
    R = R_of_T(25.0)
    C = C1
    I = 2.0
    tau = R * C
    # start far from equilibrium, integrate 20 tau
    V = 0.0
    dt = 0.01
    for _ in range(int(20 * tau / dt)):
        V = exact_step(V, dt, R, C, I)
    steady_err = abs(V - I * R)

    # one-step derivative at very small dt vs analytic RHS
    V0 = 0.3
    dt = 1e-6
    num = (exact_step(V0, dt, R, C, I) - V0) / dt
    ana = -V0 / (R * C) + I / C
    return {
        "steady_state_V": float(V),
        "I_times_R": float(I * R),
        "steady_state_abs_error": float(steady_err),
        "derivative_numeric": float(num),
        "derivative_analytic": float(ana),
        "derivative_abs_error": float(abs(num - ana)),
    }


# ----------------------------------------------------------------------------
# Test F: capacity scaling leaves tau invariant
# ----------------------------------------------------------------------------
def test_scaling():
    k = Q_REF / Q_SOURCE
    tau_before = R1_REF * C1
    R_after, C_after = R1_REF / k, C1 * k
    tau_after = R_after * C_after
    return {
        "k": float(k),
        "tau_before": float(tau_before),
        "tau_after": float(tau_after),
        "relative_difference": float(abs(tau_after - tau_before) / tau_before),
    }


# ----------------------------------------------------------------------------
# Data for the figures
# ----------------------------------------------------------------------------
def write_figures_data(t_end=300.0, t_step=100.0):
    """
    Fig. 1 data: a single current step 0.5 A -> 2 A at t=100 s.
    The continuous reference and the dt=1 s / dt=5 s schemes are written on a
    1 s grid; the dt=10 s schemes are written on their own 10 s nodes so that
    no interpolation artefact is mistaken for scheme error.
    """
    R = R_of_T(25.0)
    C, tau = C1, R * C1

    def I_step(t):
        return 0.5 if t < t_step else 2.0

    # exact continuous solution for the 0.5 A -> 2 A step
    def v_exact(t):
        if t <= t_step:
            a = np.exp(-t / tau)
            return (1.0 - a) * R * 0.5
        v100 = (1.0 - np.exp(-t_step / tau)) * R * 0.5
        a = np.exp(-(t - t_step) / tau)
        return a * v100 + (1.0 - a) * R * 2.0

    grid = np.arange(0.0, t_end + 0.5, 1.0)
    vref = np.array([v_exact(t) for t in grid])

    # exact recursion at dt = 1 s and 5 s (nodes coincide with the 1 s grid)
    def rec(dt):
        n = int(round(t_end / dt))
        v, out = 0.0, [0.0]
        for k in range(n):
            t = k * dt
            a = np.exp(-dt / tau)
            v = a * v + (1.0 - a) * R * I_step(t)
            out.append(v)
        return np.arange(0.0, t_end + 0.5, dt), np.array(out)

    t1, v1 = rec(1.0)
    t10, v10 = rec(10.0)

    # explicit Euler at dt = 10 s
    ve, out = 0.0, [0.0]
    for k in range(int(t_end / 10.0)):
        t = k * 10.0
        ve = ve + 10.0 * (-ve / tau + I_step(t) / C)
        out.append(ve)
    ve = np.array(out)

    with open(os.path.join(DATA, "step_response.csv"), "w", encoding="utf-8") as f:
        f.write("t,V_ref,V_dt1\n")
        for i, tt in enumerate(grid):
            f.write("{:.1f},{:.9f},{:.9f}\n".format(tt, vref[i], v1[i]))

    with open(os.path.join(DATA, "step_response_dt10.csv"), "w", encoding="utf-8") as f:
        f.write("t,V_dt10,V_euler_dt10\n")
        for i, tt in enumerate(t10):
            f.write("{:.1f},{:.9f},{:.9f}\n".format(tt, v10[i], ve[i]))

    # Fig. 2: log-log convergence of the ZOH error under time-varying R(T)
    t_rk, v_rk = rk4_reference(3600.0, 0.005, T_profile)
    with open(os.path.join(DATA, "convergence.csv"), "w", encoding="utf-8") as f:
        f.write("dt,err_max\n")
        for dt in [0.25, 0.5, 1.0, 2.0, 5.0, 10.0]:
            t, v = run_scheme(dt, 3600.0, exact_step, T_profile)
            err = float(np.max(np.abs(v - np.interp(t, t_rk, v_rk))))
            f.write("{:.2f},{:.6e}\n".format(dt, err))

    # Euler errors on the same grid, for the comparison curve
    with open(os.path.join(DATA, "convergence_euler.csv"), "w", encoding="utf-8") as f:
        f.write("dt,err_max\n")
        for dt in [0.25, 0.5, 1.0, 2.0, 5.0, 10.0]:
            te, ve = run_scheme(dt, 3600.0, euler_step, T_profile)
            err = float(np.max(np.abs(ve - np.interp(te, t_rk, v_rk))))
            f.write("{:.2f},{:.6e}\n".format(dt, min(err, 1.0e3)))

    # Fig. 3: stability functions
    x = np.linspace(0.0, 5.0, 501)
    with open(os.path.join(DATA, "stability.csv"), "w", encoding="utf-8") as f:
        f.write("x,a_exact,g_euler\n")
        for xx in x:
            f.write("{:.4f},{:.9f},{:.9f}\n".format(xx, np.exp(-xx), 1.0 - xx))


# ----------------------------------------------------------------------------
def main():
    tau1 = R1_REF * C1
    tau2 = R2_REF * C2
    results = {
        "paper": "Team 2608346, 2026 MCM Problem A",
        "equation": "V_i[k+1] = V_i[k] exp(-dt/tau_i[k]) + I[k] R_i[k] (1-exp(-dt/tau_i[k]))",
        "parameters": {
            "R1_ref": R1_REF, "C1": C1, "tau1_printed": TAU1_REF,
            "R2_ref": R2_REF, "C2": C2, "tau2_printed": TAU2_REF,
            "beta": BETA, "T_ref": T_REF,
        },
        "tau_check": {
            "tau1_from_RC": float(tau1),
            "tau1_relative_error": float(abs(tau1 - TAU1_REF) / TAU1_REF),
            "tau2_from_RC": float(tau2),
            "tau2_relative_error": float(abs(tau2 - TAU2_REF) / TAU2_REF),
        },
        "constant_coefficients": test_constant(),
        "time_varying": test_ltv(),
        "stability": test_stability(),
        "limits": test_limits(),
        "scaling": test_scaling(),
    }
    write_figures_data()
    with open(os.path.join(RES, "verification.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    print(json.dumps({
        "tau_check": results["tau_check"],
        "constant_max_error": results["constant_coefficients"]["max_error_over_all_dt"],
        "ltv_median_order": results["time_varying"]["median_order"],
        "ltv_runs": results["time_varying"]["runs"],
        "limits": results["limits"],
        "scaling": results["scaling"],
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
