# Numerical method and verification

The governing equation is c dT/dt = d/dx(k dT/dx) + q, with constant-in-time piecewise material properties. For a unit-area control volume i, the heat capacity is C_i = c_i dx_i and the source power is Q_i = q_i dx_i. Adjacent cells exchange heat through conductance G = 1/(dx_i/(2 k_i) + dx_j/(2 k_j)). This is a series-resistance formulation; equal widths recover harmonic interpolation. Interior fluxes appear with opposite signs in the adjacent cell balances.

At a fixed-temperature boundary the half-cell conductance is 2 k/dx; fixed inward flux directly enters the forcing vector. The resulting semidiscrete system is C dT/dt = -K T + f, with positive diagonal capacities and symmetric tridiagonal K. A theta step solves (C/dt + theta K) T_new = (C/dt - (1-theta) K) T_old + f. Theta = 1 for backward Euler and 1/2 for Crank-Nicolson. The tridiagonal factors are reused across the fixed timesteps. Reported balance residual compares the change in stored sensible energy against the integrated source and boundary power with the corresponding theta weighting.

## Verification

- Insulated uniform temperature: stays constant without sources.
- Uniform source: temperature rises by q t/c.
- Composite steady state: heat flux equals temperature difference divided by total series resistance.
- Insulated homogeneous slab: T = 300 + 10 exp(-pi^2 t) cos(pi x) for diffusivity 1 and length 1. Compare cell-center temperatures to this analytical solution with simultaneous mesh and timestep refinement. This benchmark measures spatial convergence with temporal error reduced by dt proportional to dx^2.

The reference case treats cell-center values as pointwise approximations; results are not validation of real materials. Floating-point roundoff, extreme conductance ratios and time integration errors remain possible.

Further reading: FUSS spatial discretization notes, https://open-hydra.github.io/FUSS/theory/numerics/ (interface conductivity and series thermal resistance).
