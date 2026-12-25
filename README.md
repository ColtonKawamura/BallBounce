For the ball and paper sheet experiment, the anomalous height may be the result of a reflected wave from the initial impact.

This simulation provides an idealized model to help isolate this as the main effect.
Instead of paper sheets and a ball, we idealize the system as a 1D chain of particles
with damped harmonic contacts, impacted by a single free particle under gravity.

The following parameters can be tuned to investigate this effect:

- $\hat{m} = \frac{m_b}{m_c}$ =  ratio of ball to chain mass
- $\hat{k} = \frac{k_b}{k_c}$ = spring constant of the ball
- $\hat{d} = \frac{d_b}{d_c}$ diameter ratio of ball to chain
- $N$ = number of particles (already dimensionless)
- $\hat{\gamma} = \frac{\gamma}{\sqrt{k_c\, m_c}}$ 
	- When $\hat{\gamma} >1$ means overdamped springs.
- $\hat{v} = \frac{v_0}{d\sqrt{\frac{k_c}{m_c}}}$ =
	- When $\hat{v}>1$, means that the kinetic energy from impact is greater than potential energy of the spring.

$$
\hat{v} = \frac{v_0}{d\sqrt{\frac{k_c}{m_c}}} \rightarrow \hat{v}^2 = \frac{v_0^2\,m}{d^2k}
$$

- $\hat{g} = \frac{g}{d_c^2\frac{k_c}{m_c}}$ 
	- When $\hat{g}>1$, means that the gravity is stronger than force to full compress the chain spring

$$
\hat{g} = \frac{g}{d^2\frac{k_c}{m_c}} = \frac{gm}{d_ck_c}
$$

- $e$ = coefficient of restitution (dimensionless)
- $\tau$  = contact time (time -TBD)


# Results with Appropriate Physical Parameters

With parameters that match those in the lab:

- $\hat{m}= 20$; the mass of the ball is much more than the mass of the paper-cells.
- $\hat{\gamma} = [.0006, 0023]$; damping should be included, but is not a dominating factor
- $\hat{v}= .1$; impact kinetic energy is 10% of the potential energy of the springs.
- $\hat{g} = 0$; gravity is not a significant factor of the experiment

We get the following curves:

<img width="696" height="931" alt="image" src="https://github.com/user-attachments/assets/3f6a4664-25a7-4aa4-8e47-0e833925171f" />

The actual visualization of the simulations are shown in the following video.

- **White circles**  
  Default state for all particles: no special event has occurred yet.

- **Yellow circle (particle 2, just below the ball)**  
  Turns yellow when the **reflected wave is predicted to arrive back at the top** of the stack (based on the measured travel time to the bottom). This highlights the moment when energy carried by the wave reaches the upper contact again.

- **Red circle (bottom particle)**  
  Turns red once the **wave first reaches and compresses the bottom contact**. This marks the moment the initial impact pulse has traversed the entire stack.

- **Cyan circle (ball)**  
  The ball turns cyan after it has **lost contact with the stack** (gap larger than one diameter plus a small tolerance). This visually marks the onset of rebound / free flight.

https://github.com/user-attachments/assets/db07f7d6-c86a-4d45-a3be-91061ca162a0

# Pressure Effect

Decreasing pressure effectively decreases spring constant of the paper-air cell. Because effective damping and spring constant are coupled

$$
\hat{\gamma} = \frac{\gamma}{\sqrt{k_c\, m_c}}
$$

decreasing $k_c$ would also cause a decrease in $\hat{\gamma}$. Plotting this explicit, we see,

<img width="693" height="926" alt="image" src="https://github.com/user-attachments/assets/cac70222-5204-4038-a43f-682acd66ee27" />

this causes a shift in peak to lower $N$ as well as decreasing overall restitution. 




## Higher-order matching tests

Does a second or third restitution maximum appear when the contact lasts two or three acoustic round trips through the chain? Two scans test this: the chain size $N$ at a fixed ball, and the ball mass at a fixed $N$. The acoustic round trip through the chain is $t_r = 2(N-1)\,d/c$, $\Lambda_\text{turn} = t_r/(t_\text{turn} - t_\text{first})$ (round trip over compression time) and $\Lambda_\text{first} = t_r/(t_\text{open} - t_\text{first})$ (round trip over the first continuous contact).

| File | What it does | Output |
| --- | --- | --- |
| `src/sim1d.m` | Simulates one impact. Returns the `info` struct with the timing output (`tFirst`, `tTurn`, `tOpen`, `tRoundTrip`, among others); the options `scalTimeStepMax`, `earlyStop` and `verbose` cap the time step, stop once the wave has reached the bottom and contact is lost, and print progress. The `trace` output holds the time histories of the ball velocity, top gap and contact forces. | `info`, `trace` |
| `src/sweepRestitution.m` | Runs `sim1d` over a grid of settings and collects one table row per run. | table, one row per run |
| `src/jobHigherKNscan.m` | Chain-size scan over $N = 3$ to 60 at a fixed ball, for several spring and damping settings, among them the four of the Supplemental Material's model figure, and two time steps. | `data/higherK/Nscan.csv` |
| `src/jobHigherKMscan.m` | Ball-mass scan at fixed $N = 20$, 40 and 80, for four damping settings and two time steps. | `data/higherK/mscan.csv` |
| `src/jobHigherKTraces.m` | Force traces on the ball through single impacts for three ball masses and two damping settings. | `data/higherK/traces.csv` |
| `julia/higherK/report.jl` | Prints the peak tables for both scans. | peak tables |
| `julia/higherK/figure_common.jl` | Paths, colors, print text size and helpers shared by the figure scripts and reports below. | |
| `julia/higherK/fig_comb.jl` | Draws $e$ minus its running median against $1/\Lambda_\text{turn}$ for the ball-mass scan at $N = 20$, with the maxima ringed, $1/\Lambda_\text{turn} = k$ dashed and $1/\Lambda_\text{turn} = n/2 + t_p/(2t_r)$ dotted. A pulse-push is the push the ball gets each time the pulse returns to the top of the chain; $n$ counts them before the ball leaves, and $t_p$ is how long the last one lasts. | `figures/higherK/higherK_comb.png` |
| `julia/higherK/fig_pulse_push.jl` | Draws the force on the ball and its speed through pulse-push 2 from the force traces ($N = 40$, ball mass 90.75, `dampHat = 0.0025`), with the push duration $t_p$ marked. | `figures/higherK/higherK_pulse_push.png` |
| `julia/higherK/report_series.jl` | Prints, for each comb maximum, the last pulse-push $n$, how long after it the ball leaves, the first contact over the compression time, and $1/\Lambda_\text{turn}$ against $n/2 + t_p/(2t_r)$. Then lists, for every case of the ball-mass scan, the maxima that pass the same rule and their heights above the running median. | tables |
| `julia/higherK/fig_e_of_n.jl` | Draws $e(N)$ for $N = 3$ to 20 for the three weakly damped settings of the Supplemental Material's model figure, in that figure's colors and circle sizes (blue to red as the spring ratio grows, larger circles for more damping) on a logarithmic $N$ axis, with each main maximum and the additional maximum at $N = 6$ filled. Also prints the maxima of the softer setting `springHat = 1`, `dampHat = 0.006`, where the ball touches the chain once. | `figures/higherK/higherK_e_of_N.png` |
| `julia/higherK/report_dissipation.jl` | Prints the maxima of $e(N)$ for the four settings of the Supplemental Material's model figure, the $N$ at which each has $e$ between 0.39 and 0.71 (the range measured on $80\ \mathrm{g\,m^{-2}}$ paper), and the comb maxima scaled to the measured main maximum at $N = 58$. | tables |
| `julia/higherK/figures.jl` | Draws the scan curves and the force traces. | `figures/higherK/` |
| `test/testSim1dDefaults.m` and `test/testSweepRestitution.m` | Tests of the `sim1d` defaults and options and of the sweep runner. | pass/fail checks |
| `julia/higherK/test/runtests.jl` | Tests of the analysis functions and the figure helpers. | test summary |

Rerun from the repository root with MATLAB R2026b and Julia 1.12:

```bash
matlab -batch "addpath('src'); jobHigherKNscan"
matlab -batch "addpath('src'); jobHigherKMscan"
matlab -batch "addpath('src'); jobHigherKTraces"
julia --project=julia/higherK -e 'using Pkg; Pkg.instantiate()'
julia --project=julia/higherK julia/higherK/report.jl
julia --project=julia/higherK julia/higherK/fig_comb.jl
julia --project=julia/higherK julia/higherK/fig_pulse_push.jl
julia --project=julia/higherK julia/higherK/report_series.jl
julia --project=julia/higherK julia/higherK/fig_e_of_n.jl
julia --project=julia/higherK julia/higherK/report_dissipation.jl
julia --project=julia/higherK julia/higherK/figures.jl
matlab -batch "addpath('src'); addpath('test'); testSim1dDefaults"
matlab -batch "addpath('src'); addpath('test'); testSweepRestitution"
julia --project=julia/higherK julia/higherK/test/runtests.jl
```

Each `fig_*.jl` script writes the screen version, a dark PNG, by default, and the print version, a light PDF with 10 pt text when printed 246 pt wide, with the argument `light`. Two runs give byte-identical files. The figures and reports write the damping `dampHat` as $\hat\zeta$, as the paper does.

The three MATLAB jobs took about 21 s, 53 s and 14 s of wall time, and each rerun reproduces its CSV byte for byte (the runs are deterministic).

A row has $e = \mathrm{NaN}$ when the ball never gets clear of an undamped chain, or when the wave is too damped to compress the bottom contact by 0.05 diameters (for example the most damped setting, `dampHat = 0.03`, at $N$ of 52 and above); the analysis skips those rows.

