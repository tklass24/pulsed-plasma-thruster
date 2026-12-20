import os
import numpy as np
import scipy.integrate as integrate
import matplotlib.pyplot as plt

output_dir = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------------------
# 1. PPT Physical & Circuit Parameters (15 J Parallel-Plate Baseline)
# ---------------------------------------------------------------------------
# Energy Storage Capacitor
C = 12.0e-6          # Capacitance: 12 µF
V0 = 1600.0          # Charge Voltage: 1.6 kV
E0 = 0.5 * C * V0**2 # Stored Energy: ~15.36 Joules

# Circuit Parasitics
L0 = 45.0e-9         # Initial loop inductance: 45 nH (parasitic + breech)
R0 = 25.0e-3         # Circuit + plasma resistance: 25 mOhm

# Electrode Geometry (Parallel Plate)
h = 25.0e-3          # Electrode separation (height): 25 mm
w = 25.0e-3          # Electrode width: 25 mm
L_elec = 60.0e-3     # Electrode length: 60 mm

# Inductance gradient (L') in Henries per meter
# Formula for parallel plate geometry: L' ≈ mu_0 * (h / w)
mu_0 = 4.0 * np.pi * 1e-7
L_prime = mu_0 * (h / w) # ≈ 1.257 µH/m (adjusted for edge effects: ~0.5 - 0.7 µH/m)
L_prime_eff = 0.55e-6    # 0.55 µH/m effective inductance gradient

# Propellant & Mass ablation parameters
# Solid Teflon (PTFE) ablation: ~6.2 µg per pulse for a ~15.4 J discharge
mass_per_pulse_ug = 6.2  # micrograms
m_plasma = mass_per_pulse_ug * 1e-9 # kg

print("Pulsed Plasma Thruster Baseline Parameters:")
print(f"Stored Energy: {E0:.2f} J at {V0:.0f} V ({C*1e6:.1f} µF)")
print(f"Electrode Dimensions: {h*1e3:.0f} mm separation x {w*1e3:.0f} mm width x {L_elec*1e3:.0f} mm length")
print(f"Effective L': {L_prime_eff*1e6:.3f} µH/m")

# ---------------------------------------------------------------------------
# 2. Coupled Electrodynamic & Circuit Differential Equations
# ---------------------------------------------------------------------------
# State vector y = [q, I, x, v]
# q: capacitor charge (C)
# I: discharge current (A) = -dq/dt
# x: plasma sheet position (m)
# v: plasma velocity (m/s) = dx/dt
#
# dI/dt = [ (V - R*I - L' * v * I) / (L0 + L' * x) ]
# dv/dt = (0.5 * L' * I^2) / m_plasma

def ppt_ode(t, y):
    q, I, x, v = y

    # Voltage on capacitor
    V_c = q / C

    # Current loop inductance
    L_total = L0 + L_prime_eff * max(x, 0.0)

    # Back-EMF from moving plasma sheet: dL/dt * I = L' * v * I
    # Circuit equation: V_c - R0 * I - (L_total * dI/dt + L' * v * I) = 0
    dI_dt = (V_c - R0 * I - L_prime_eff * v * I) / L_total

    dq_dt = -I

    # Plasma acceleration from Lorentz force: F = 0.5 * L' * I^2
    F_lorentz = 0.5 * L_prime_eff * (I**2)
    dv_dt = F_lorentz / m_plasma if x <= L_elec else 0.0 # Force drops after leaving muzzle
    dx_dt = v

    return [dq_dt, dI_dt, dx_dt, dv_dt]

# ---------------------------------------------------------------------------
# 3. Numerical Integration (Microsecond timescale)
# ---------------------------------------------------------------------------
t_span = (0, 8.0e-6) # 8 microseconds
t_eval = np.linspace(0, 8.0e-6, 2000)
y0 = [C * V0, 0.0, 0.0, 0.0]

sol = integrate.solve_ivp(ppt_ode, t_span, y0, t_eval=t_eval, method='RK45', rtol=1e-6, atol=1e-8)

t_us = sol.t * 1e6
q_vals = sol.y[0]
I_kA = sol.y[1] / 1000.0 # kA
x_mm = sol.y[2] * 1000.0 # mm
v_kms = sol.y[3] / 1000.0 # km/s

# Compute instantaneous Lorentz force and impulse bit
F_lorentz_N = 0.5 * L_prime_eff * (sol.y[1]**2)
# Zero out force after plasma exits electrodes
F_lorentz_N[sol.y[2] > L_elec] = 0.0

# Impulse Bit: Integral of Force over time (µN·s)
impulse_bit_uNs = integrate.trapezoid(F_lorentz_N, sol.t) * 1e6

# Peak Current and Frequency
I_peak_kA = np.max(np.abs(I_kA))
v_exhaust_kms = v_kms[-1]
Isp_eff = (v_exhaust_kms * 1000.0) / 9.80665

print("\n--- Simulation Results ---")
print(f"Peak Discharge Current: {I_peak_kA:.2f} kA")
print(f"Ringing Period: ~{2 * np.pi * np.sqrt(L0 * C) * 1e6:.2f} µs")
print(f"Impulse Bit (I_bit): {impulse_bit_uNs:.1f} µN·s")
print(f"Plasma Exhaust Velocity: {v_exhaust_kms:.1f} km/s")
print(f"Calculated Specific Impulse (Isp): {Isp_eff:.0f} seconds")

# ---------------------------------------------------------------------------
# 4. Generate Dashboard Figures
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(15, 10), facecolor='#090d16')
plt.rcParams['text.color'] = '#e2e8f0'
plt.rcParams['axes.labelcolor'] = '#cbd5e1'
plt.rcParams['xtick.color'] = '#94a3b8'
plt.rcParams['ytick.color'] = '#94a3b8'

gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.25)

# Plot 1: Discharge Current Waveform (Underdamped Ringing)
ax1 = fig.add_subplot(gs[0, 0])
ax1.set_facecolor('#111827')
ax1.plot(t_us, I_kA, color='#38bdf8', linewidth=2.5, label='Discharge Current $I(t)$')
ax1.axhline(0, color='#64748b', linestyle=':', linewidth=1)
ax1.set_title('Discharge Current Waveform (Underdamped LCR)', fontsize=12, fontweight='bold', color='#38bdf8')
ax1.set_xlabel('Time (µs)')
ax1.set_ylabel('Current (kiloamperes)')
ax1.set_xlim(0, 8.0)
ax1.grid(True, linestyle='--', alpha=0.25, color='#475569')
ax1.legend(loc='upper right', facecolor='#0f172a', edgecolor='#334155')

# Plot 2: Instantaneous Lorentz Force
ax2 = fig.add_subplot(gs[0, 1])
ax2.set_facecolor('#111827')
ax2.plot(t_us, F_lorentz_N, color='#ec4899', linewidth=2.5, label='Lorentz Force $F(t) = \\frac{1}{2} L\' I^2$')
ax2.set_title(f'Lorentz Acceleration Force (Peak: {np.max(F_lorentz_N):.1f} N)', fontsize=12, fontweight='bold', color='#ec4899')
ax2.set_xlabel('Time (µs)')
ax2.set_ylabel('Force (Newtons)')
ax2.set_xlim(0, 8.0)
ax2.grid(True, linestyle='--', alpha=0.25, color='#475569')
ax2.legend(loc='upper right', facecolor='#0f172a', edgecolor='#334155')

# Plot 3: Plasma Sheet Position along Electrodes
ax3 = fig.add_subplot(gs[1, 0])
ax3.set_facecolor('#111827')
ax3.plot(t_us, x_mm, color='#10b981', linewidth=2.5, label='Plasma Sheet Position $x(t)$')
ax3.axhline(y=L_elec*1e3, color='#ef4444', linestyle='--', linewidth=1.5, label=f'Electrode Muzzle ({L_elec*1e3:.0f} mm)')
ax3.set_title('Plasma Sheet Trajectory Down Muzzle', fontsize=12, fontweight='bold', color='#10b981')
ax3.set_xlabel('Time (µs)')
ax3.set_ylabel('Position along Channel (mm)')
ax3.set_xlim(0, 8.0)
ax3.set_ylim(0, 75.0)
ax3.grid(True, linestyle='--', alpha=0.25, color='#475569')
ax3.legend(loc='lower right', facecolor='#0f172a', edgecolor='#334155')

# Plot 4: Plasma Velocity Acceleration
ax4 = fig.add_subplot(gs[1, 1])
ax4.set_facecolor('#111827')
ax4.plot(t_us, v_kms, color='#f59e0b', linewidth=2.5, label='Exhaust Velocity $v(t)$')
ax4.set_title(f'Exhaust Velocity (Final: {v_exhaust_kms:.1f} km/s | Isp: ~{Isp_eff:.0f} s)', fontsize=12, fontweight='bold', color='#f59e0b')
ax4.set_xlabel('Time (µs)')
ax4.set_ylabel('Velocity (km/s)')
ax4.set_xlim(0, 8.0)
ax4.grid(True, linestyle='--', alpha=0.25, color='#475569')
ax4.legend(loc='lower right', facecolor='#0f172a', edgecolor='#334155')

plt.suptitle(f'15-Joule Pulsed Plasma Thruster Simulation Baseline\n'
             f'Propellant: Solid PTFE | Peak Current: {I_peak_kA:.2f} kA | Impulse Bit: {impulse_bit_uNs:.1f} µN·s | Isp: ~{Isp_eff:.0f} s',
             fontsize=14, fontweight='bold', color='#f8fafc', y=0.98)

fig_path = os.path.join(output_dir, "ppt_sim_results.png")
plt.savefig(fig_path, dpi=200, bbox_inches='tight', facecolor=fig.get_facecolor())
print(f"Simulation dashboard plot saved to {fig_path}")
