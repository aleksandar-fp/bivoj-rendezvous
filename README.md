# Asteroid Mission Design & Trajectory Optimization

**Preliminary Rendezvous Mission to Near-Earth Asteroid 5797 Bivoj**  
Aleksandar Franchini Petrovic — BSc Candidate in Aerospace Engineering, Politecnico di Milano  
[Technical Report (PDF)](REPORT.pdf) · [MATLAB Code](Code/) · [Figures](Figures/)

---

This repository presents the preliminary design of a rendezvous mission to the near-Earth asteroid **5797 Bivoj**, implemented in MATLAB. The analysis relies on the two-body problem, impulsive maneuvers, and the patched-conics model.

The mission is organized into three phases:
1. **Geocentric transfer:** transfer from the initial injection orbit to the departure parking orbit.
2. **Interplanetary transfer:** design and optimization of the direct heliocentric transfer orbit to 5797 Bivoj (Figure 1), complemented by a Monte Carlo dispersion analysis.
3. **Hyperbolic trajectories:** Earth-departure hyperbola and asteroid-arrival capture analysis.

<p align="center">
  <img src="Figures/figure_s2.3.png" alt="Optimal Earth-5797 Bivoj heliocentric transfer trajectory" width="76%">
  <br>
  <em>Figure 1: Optimal Earth–5797 Bivoj heliocentric transfer trajectory (Δv = 7.186 km/s, Δt = 65.18 days).</em>
</p>

## 1. Geocentric Transfer

A baseline transfer was first designed using classical orbital maneuvers to establish a benchmark. A tailored solution was then developed to exploit the specific geometry of the initial and parking orbits.

Because the two orbits nearly intersect with favorable alignment at closest approach, the transfer reduces to a near-single-impulse maneuver. A small correction burn at apoapsis (≈ 0.2% of the total cost) injects the spacecraft onto a transfer orbit in the initial orbital plane that intersects the parking orbit, where the main insertion impulse completes the transfer. This strategy requires $\Delta v = 1.821\text{ km/s}$ and $\Delta t = 2.79\text{ h}$, reducing $\Delta v$ by 59.4% and flight time by 79.7% relative to the classical sequence. Applying the direct-transfer optimization framework of Section 2 to this geocentric problem yields a global minimum of $\Delta v \approx 1.81\text{ km/s}$, confirming that the geometric solution lies close to the theoretical optimum.

<p align="center">
  <img src="Figures/figure_s1.6.png" alt="Near-single-impulse geocentric transfer" width="72%">
  <br>
  <em>Figure 2: Near-single-impulse transfer from the initial orbit to the parking orbit.</em>
</p>

## 2. Interplanetary Direct Transfer

### 2.1 Problem Formulation & Phasing

The relative phasing between Earth and 5797 Bivoj is anchored to their predicted close approach on 9 January 2092, which closely matches the minimum geometric separation between the two Keplerian orbits. Selecting an Earth departure true anomaly $\theta_{e,1}$ ahead of this epoch uniquely fixes the asteroid's initial position via backward Keplerian propagation.

For a given departure epoch, the transfer orbit is parameterized by the asteroid's arrival anomaly $\theta_{a,2}$ and the transfer argument of periapsis $\omega_t$. The design problem reduces to the constrained nonlinear program:

$$\min_{\theta_{a,2}, \omega_t} \Delta v(\theta_{a,2}, \omega_t) \qquad \text{subject to} \qquad \Delta T(\theta_{a,2}, \omega_t) = 0, \qquad 0 < e_t(\theta_{a,2}, \omega_t) < 1.$$

### 2.2 Existence Certification & Two-Stage Solver

In orbital-element space, non-elliptic regions ($e_t \le 0$ or $e_t \ge 1$) and domain singularities fragment the parameter space. Consequently, $\Delta T = 0$ does not define a globally connected manifold over which a constrained optimizer can be cold-started, nor is the existence of a feasible root guaranteed around an arbitrary initial guess. The problem is therefore solved in two stages:

* **Stage 1 — Existence certification and warm-start:** For a representative departure anomaly, fixing a trial arrival anomaly isolates the admissible elliptic interval $0 < e_t < 1$ in $\omega_t$ (Figure 3) and identifies the minimum-cost basin within it (Figure 4). Over a neighborhood of arrival anomalies, the reduced optimal-delay function $\Delta\tilde{T}(\theta_{a,2})$ is constructed: for each $\theta_{a,2}$, a derivative-free search selects the $\omega_t$ minimizing $\Delta v$ and evaluates the resulting arrival-time delay. A zero crossing of $\Delta\tilde{T}(\theta_{a,2})$ (Figure 5) constructively establishes that an admissible $\Delta T = 0$ solution exists inside the elliptic domain and provides a strictly interior starting point.
* **Stage 2 — Local SQP refinement:** Once existence is certified and a feasible interior point is available, the constraint manifold is locally smooth. Sequential Quadratic Programming (`fmincon`) refines $(\theta_{a,2}, \omega_t)$ to machine-precision rendezvous and first-order Karush–Kuhn–Tucker (KKT) optimality.

<table>
  <tr>
    <td align="center" width="50%">
      <img src="Figures/figure_a.1.png" alt="Transfer eccentricity over argument of periapsis" width="100%">
      <br>
      <em>Figure 3: Transfer eccentricity e<sub>t</sub>(ω<sub>t</sub>) identifying the admissible elliptic interval (0 &lt; e<sub>t</sub> &lt; 1).</em>
    </td>
    <td align="center" width="50%">
      <img src="Figures/figure_a.2.png" alt="Transfer cost across admissible elliptic interval" width="100%">
      <br>
      <em>Figure 4: Transfer cost Δv(ω<sub>t</sub>) across the admissible elliptic interval.</em>
    </td>
  </tr>
</table>

<p align="center">
  <img src="Figures/figure_a.3.png" alt="Reduced optimal-delay function showing zero crossing" width="68%">
  <br>
  <em>Figure 5: Reduced optimal-delay function across arrival anomalies θ<sub>a,2</sub>; the zero crossing certifies the existence of an admissible ΔT = 0 solution.</em>
</p>

### 2.3 Launch-Window Scan & Optimal Transfer

Repeating the two-stage solver across discrete departure anomalies yields the launch-window cost profile in Figure 6. The minimum-cost direct transfer (shown in Figure 1) departs on 6 December 2091 and reaches 5797 Bivoj on 9 February 2092 ($\Delta t = 65.18\text{ days}$), requiring $\Delta v = 7.186\text{ km/s}$. At the optimum, SQP converges with timing residual $\lvert\Delta T\rvert = 7.45 \times 10^{-9}\text{ s}$, first-order KKT optimality residual of $3.57 \times 10^{-7}$, and Lagrange multiplier $\lambda_{\Delta T} = +3.64 \times 10^{-2}\text{ (km/s)/day}$.

<p align="center">
  <img src="Figures/figure_s2.2.png" alt="Optimal heliocentric transfer cost across departure anomalies" width="72%">
  <br>
  <em>Figure 6: Optimal heliocentric transfer cost Δv across Earth departure anomalies θ<sub>e,1</sub>.</em>
</p>

### 2.4 Monte Carlo Dispersion & Tail-Risk Verification

Because 5797 Bivoj has negligible gravity, it provides no natural capture assistance, so small departure execution errors propagate into large arrival miss distances over the 65.18-day cruise. To evaluate robustness, $N = 10{,}000$ realizations of the departure burn are simulated with zero-mean Gaussian execution errors ($1\sigma$ magnitude error 0.5%, isotropic $1\sigma$ pointing error $0.2^\circ$) and propagated nonlinearly via Kepler's equation.

Correction requirements are assessed for a single mid-course burn at 50% of the flight time. Computing the $3 \times 3$ sensitivity Jacobian along the nominal trajectory by central finite differences gives the first-order corrective velocity vector for each realization (Figure 7):

$$\Delta\mathbf{v}_{\text{TCM}} = -J^{-1}\Delta\mathbf{r}_2, \qquad J = \frac{\partial\mathbf{r}_2}{\partial\mathbf{v}_{\text{mid}}}.$$

Uncompensated miss distances average $1.30 \times 10^5\text{ km}$ ($3.08 \times 10^5\text{ km}$ at the 99th percentile). Sizing the mid-course reserve at the 99th percentile requires $\Delta v_{99} = 103.68\text{ m/s}$ (1.44% of the deterministic heliocentric cost), with expected shortfall $\mathrm{ES_{99}} = 113.37\text{ m/s}$.

<p align="center">
  <img src="Figures/figure_s2.4.png" alt="Monte Carlo distributions of miss distance and mid-course correction budget" width="95%">
  <br>
  <em>Figure 7: Monte Carlo distributions (N = 10,000) of uncompensated arrival miss distance (left) and mid-course correction budget Δv<sub>TCM</sub> (right).</em>
</p>

## 3. Hyperbolic Trajectories

### 3.1 Earth-Departure Hyperbola

The departure hyperbolic excess velocity vector from Section 2 ($v_\infty = 3.481\text{ km/s}$) is rotated from the heliocentric ecliptic frame into the geocentric equatorial inertial frame. With the escape trajectory parameterized by the maneuver point along the parking orbit, each candidate position defines a $3 \times 3$ nonlinear system relating hyperbolic eccentricity, injection true anomaly, and asymptotic true anomaly, solved via `fsolve` to match the required departure asymptote. Scanning across the parking orbit identifies the minimum-cost injection burn at $\Delta v = 3.940\text{ km/s}$ (Figure 8).

<p align="center">
  <img src="Figures/figure_s3.2.png" alt="Geocentric parking orbit and optimized Earth-departure hyperbola" width="72%">
  <br>
  <em>Figure 8: Geocentric parking orbit and optimized Earth-departure hyperbola.</em>
</p>

### 3.2 Asteroid-Arrival Hyperbola

At arrival ($v_\infty = 3.705\text{ km/s}$), the spacecraft inserts into a circular capture orbit at periapsis radius $r_p$. Because 5797 Bivoj has negligible mass ($\mu \approx 4.47 \times 10^{-9}\text{ km}^3/\text{s}^2$), it satisfies $\mu / r_p \ll v_\infty^2$ across the operational capture range.

In the asymptotic limit $\mu / r_p \to 0$, the hyperbolic relations yield zero turning angle $(\delta \to 0)$, infinite eccentricity $(e_h \to \infty)$, and a capture impulse converging directly to the arrival excess speed:

$$\Delta v = \sqrt{v_\infty^2 + \frac{2\mu}{r_p}} - \sqrt{\frac{\mu}{r_p}} \quad \xrightarrow{\mu / r_p \to 0} \quad v_\infty = 3.705\text{ km/s}.$$

The capture cost is therefore asymptotically independent of $r_p$, reducing arrival to an unassisted deep-space rendezvous.

### Total Patched-Conic Budget

| Mission Component | Δv [km/s]  | Notes |
| :--- | :---: | :--- |
| Earth-departure injection | 3.940 | Optimized from geocentric parking orbit |
| Asteroid capture insertion | 3.705 | Asymptotic limit ($\Delta v \to v_\infty$) |
| **Deterministic patched-conic budget** | **7.645** | 65.18-day cruise ($7.186\text{ km/s}$ heliocentric baseline) |
| Mid-course correction reserve ($\Delta v_{99}$) | 0.104 | 99th percentile ($N = 10{,}000$; $\mathrm{ES_{99}} = 113.37\text{ m/s}$) |
| **Total mission budget** | **7.749** | Deterministic budget + 99th-percentile TCM margin |

## Repository Structure & Usage

```text
bivoj-rendezvous/
├── Code/
│   ├── functions/               # Orbital mechanics and propagation utilities
│   ├── section1_project1.m      # Geocentric transfer: classical maneuver sequence
│   ├── section1_project2.m      # Geocentric transfer: near-single-impulse transfer
│   ├── section2.m               # Direct heliocentric transfer (two-stage SQP/KKT solver)
│   ├── section2_montecarlo.m    # Monte Carlo dispersion and TCM reserve sizing
│   ├── section3_project1.m      # Earth-departure hyperbola optimization
│   └── section3_project2.m      # Asteroid-arrival hyperbola and capture analysis
├── Figures/                     # Trajectory plots and numerical diagnostics
├── REPORT.pdf                   # Complete technical report and derivations
└── README.md
