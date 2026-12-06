# Configurable cyclone CFD

Axisymmetric, time-dependent, constant-density hydrostatic boundary-layer model in cylindrical coordinates. It advances radial and azimuthal momentum, including Coriolis, imposed pressure gradient, cylindrical curvature, nonlinear upwind advection, and anisotropic eddy viscosity. Vertical velocity is diagnosed from conservative annular continuity, with an impermeable lower boundary.

## Run

From the repository root:

```bash
python -m pip install numpy scipy matplotlib
python GFD-NKUA/cyclone_cfd.py --write-config cyclone.json
python GFD-NKUA/cyclone_cfd.py --config cyclone.json --output cyclone_results
python GFD-NKUA/cyclone_cfd.py --self-test
```

Edit cyclone.json before running. All dimensional inputs use SI units except duration (hours). Initial state: rest or balanced. Ground: no-slip or free-slip. Set nonlinear=false for the linear benchmark. Radius, height, pressure, core radius, Coriolis, density, viscosities, grid and time step are configurable. The present implementation requires positive f and Av, nonnegative Ah and a low-pressure centre.

Outputs: compressed time snapshots of u_r, u_theta and w (radius by height), area-mean upper velocity, flux residual and diagnostic plots.

For an optional local interactive interface:

```bash
python -m pip install streamlit
streamlit run GFD-NKUA/cyclone_app.py
```

## Model choices and limitations

- The linear radial pressure gradient is regularised over a configurable central core; its integral preserves the specified pressure difference. Therefore the exact assignment's constant gradient benchmark differs slightly from the smoothed configuration.
- Upper horizontal velocities are prescribed from gradient-wind balance (geostrophic in linear mode); vertical flow at the top is open and diagnosed. Radial outer boundary uses zero radial gradients. There is no prescribed Ekman transport.
- Time integration uses first-order upwind advection, explicit horizontal diffusion, coupled implicit vertical diffusion and Coriolis. Radial divergence uses annular fluxes. The time step is reduced for explicit stability.
- The model is a reduced hydrostatic, prescribed-pressure CFD model, not a fully coupled nonhydrostatic Navier–Stokes weather model. It has no thermodynamics, buoyancy, moisture or turbulence closure beyond specified eddy viscosities.
- The included self-test compares a linear column and mean pumping with Ekman theory, checks global flux closure, zero forcing and free-slip cases. Flux closure alone is not independent validation because w is diagnosed from continuity. Grid and time convergence and sensitivity to core and open boundaries remain necessary before research use.

For the original idealised exercise: U_g = 13.8889 m/s, delta = 600 m, area-mean w = 1.38889 cm/s. These are analytical references, not measured simulation output.
