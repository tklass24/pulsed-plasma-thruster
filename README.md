# Pulsed Plasma Thruster (PPT) — Baseline Simulation & CAD

An independent electric propulsion project modeling and designing a compact, breech-fed parallel-plate **Pulsed Plasma Thruster (PPT)** using solid PTFE (Teflon) propellant.

By using a solid propellant bar instead of pressurized gas tanks, valves, plumbing, or hollow cathodes, the architecture aims to serve as a low-cost, rugged, drop-in propulsion concept for CubeSats and small-satellite constellations.

![PPT Simulation Results](ppt_sim_results.png)

## Baseline Specifications & Simulation Results

Simulated via coupled LCR circuit and electromagnetic Lorentz-acceleration ODEs (`simulate_ppt.py`, RK45 integration over 8 µs):

| Parameter | Baseline Value | Notes |
| :--- | :--- | :--- |
| **Stored Energy ($E_0$)** | 15.36 J | 12.0 µF capacitor charged to 1,600 V |
| **Initial Loop Inductance ($L_0$)** | 45 nH | Parasitic + breech inductance |
| **Circuit + Plasma Resistance ($R_0$)** | 25 mΩ | Lumped discharge resistance |
| **Electrode Geometry** | 25 mm × 25 mm × 60 mm | Parallel-plate separation × width × length |
| **Effective Inductance Gradient ($L'$)** | 0.550 µH/m | Adjusted from ideal parallel-plate value for edge effects |
| **Ablated Mass per Shot** | 6.2 µg | Solid PTFE propellant |
| **Peak Discharge Current** | 19.13 kA | Underdamped ringing waveform |
| **Ringing Period** | ~4.62 µs | $2\pi\sqrt{L_0 C}$ |
| **Impulse Bit ($I_{\text{bit}}$)** | 134.2 µN·s | Integrated Lorentz force per pulse |
| **Exhaust Velocity ($v_e$)** | 21.6 km/s | Final plasma sheet velocity |
| **Specific Impulse ($I_{\text{sp}}$)** | 2,207 s | Effective single-pulse estimate |

## Governing Equations

State vector: $y = [q, I, x, v]$

- **Circuit equation with motional back-EMF:**
  $$\frac{dq}{dt} = -I, \qquad \frac{dI}{dt} = \frac{q/C - R_0 I - L' v I}{L_0 + L' x}$$
- **Electromagnetic Lorentz force and plasma sheet acceleration ($x \le L_{\text{elec}}$):**
  $$F(t) = \frac{1}{2} L' I^2, \qquad \frac{dv}{dt} = \frac{F(t)}{m_{\text{plasma}}}, \qquad \frac{dx}{dt} = v$$

## Repository Contents

- `simulate_ppt.py` — Coupled LCR + Lorentz plasma sheet simulation and dashboard plot generator.
- `ppt_sim_results.png` — Four-panel plot of discharge current, Lorentz force, plasma sheet position, and exhaust velocity.
- `generate_ppt_cad.py` — Parametric CadQuery script that exports STEP/STL geometry for the electrodes, PTFE fuel bar, insulating side walls, pusher plate, backplate, and low-inductance busbars (outputs go to `cad/`, ignored by git).
- `requirements.txt` — Python dependencies.

## Quickstart

```bash
pip install -r requirements.txt
python simulate_ppt.py
```

This prints the baseline summary to the terminal and regenerates `ppt_sim_results.png`.

To generate the parametric CAD files (optional):

```bash
pip install cadquery
python generate_ppt_cad.py
```

## Roadmap

- [x] Baseline 1D coupled LCR/Lorentz simulation (`simulate_ppt.py`)
- [x] Parametric parallel-plate CAD model (`generate_ppt_cad.py`)
- [ ] Benchtop high-voltage charging & trigger spark testing
- [ ] Vacuum ignition test & plume/current diagnostics
- [ ] Correlation of measured current waveforms and impulse bit against simulation
- [ ] Miniaturized power-processing unit (PPU) and small-satellite integration study
