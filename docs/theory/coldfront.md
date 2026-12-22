# Cold front tracking in the reservoir

## Introduction

pyfastwell traces the cold front evolution in the reservoir in 2D. It uses the inflow and outflow of the well segments calculated by the AEM model, together with the reservoir properties and the thermal properties of the fluid.

The cold front tracking is based on the following assumptions:

- The reservoir is homogeneous and isotropic
- The flow is steady state
- The cold front is sharp (no thermal diffusion in the reservoir, nor heat exchange with the over- and underburden)
- The cold front is tracked in 2D

The thermal front moves with velocity $\lambda \mathbf{u}$, where $\mathbf{u}$ is the Darcy flux and $\lambda = \rho_w c_w / (\rho c)_{bulk}$ is the ratio of the volumetric heat capacity of the injected brine and of the bulk reservoir.

Two cold front tracers are available through `WellFastModel.run_coldfront`:

| method | class | description |
|---|---|---|
| `'dgk'` (default) | `ColdfrontDGK` in `pyfastwell.wellflow.coldfront_dgk` | streamline time-of-flight (Datta-Gupta & King, 2007) in the analytic velocity field |
| `'rk'` | `Coldfront` in `pyfastwell.wellflow.coldfront` | legacy method: Runge-Kutta advection of front tracers in a velocity field interpolated from a regular grid, kept for comparison |

```python
fastmodel.run_coldfront(simyears=30, rockdens=2700.0, rockcap=1000.0, porosity=0.21)               # default, DGK
fastmodel.run_coldfront(simyears=30, rockdens=2700.0, rockcap=1000.0, porosity=0.21, method='rk')  # legacy grid RK
fastmodel.plot_coldfront(outdir='output')
```

## Streamline time-of-flight method (default)

The default cold front tracer follows the streamline and time-of-flight approach of Datta-Gupta & King (2007), and does not use a velocity grid:

- The Darcy flux is evaluated analytically from the well segments. Vertical segments are point sources and segments with a horizontal projection are uniform line sources.
- Streamlines are launched from a contour around the injectors. They are integrated with the thermal time-of-flight $\tau$ as independent variable, $d\mathbf{x}/d\tau = \lambda \mathbf{u}$, where the time-of-flight along a streamline is $\tau(s) = \int_0^s ds' / (\lambda |\mathbf{u}(s')|)$. All streamlines start at $\tau_0 = A H / (\lambda Q)$, the time at which the injected volume $Q$ fills the launch contour of area $A$ (reservoir thickness $H$).
- By default (`launch='hull'`) the launch contour is the convex hull of the injector legs, enlarged by `r0` = 1 m. This avoids the stagnation points and sharp drainage divides between the legs of multilateral wells. The region inside the hull is assumed to be cooled at $\tau_0$, e.g. 1.2 years for the 3-legged multilateral at 400 m³/h (Figure 3). For vertical and single horizontal wells the hull is identical to the contour at `r0` around the injector. If a producer lies within the hull, separate hulls are used per injector. With `launch='buffer'` the streamlines are launched directly from the contour at `r0` around the injector legs.
- All streamlines are integrated together in one vectorised adaptive Dormand-Prince 8(5,3) scheme, DOP853 (Prince & Dormand, 1981; Hairer et al., 1993), each with its own step size. The coefficients are taken from SciPy (Virtanen et al., 2020). Steps land exactly on the requested output times. At other times, the position is obtained by cubic Hermite interpolation between integration points, using the positions and velocities at both ends of the step (Hairer et al., 1993; Shampine, 1985).
- The cold front at time $t$ is the iso-line $\tau = t$, so fronts at several times (argument `times`) come from a single trace. Streamlines are added adaptively wherever neighbouring front points are more than `maxlength` apart. After thermal breakthrough, streamlines that have reached a producer contribute the producer location to the front.
- With `launch='buffer'`, stagnation points occur between the legs of multilateral wells, and fluid injected by one leg can flow through a neighbouring leg (line sources). Streamlines launched on either side of a dividing streamline end up far apart, however close their launch points are. Where neighbouring streamlines launched less than $10^{-5}$ of the contour length apart still have front points more than `maxlength` apart, the cooled region is not closed with a straight chord between the front points. Instead it is bounded by the two streamline paths, which follow the dividing streamline. The cooled region is then the union of the regions swept by each connected group of streamlines (bounded by its outer streamline paths, its front points and the launch contour). Narrow uncooled slivers of native brine can remain along the dividing streamlines.
- `breakthrough_years` gives the earliest arrival of the cold front at a producer, and `time_of_flight(x, y)` computes the forward time-of-flight at arbitrary points by tracing upstream to the launch contour.

The method only uses published, well-established algorithms: streamline time-of-flight (Datta-Gupta & King, 2007), Dormand-Prince Runge-Kutta integration (Dormand & Prince, 1980; Prince & Dormand, 1981) and Hermite interpolation.

### Verification with the Gringarten & Sauty doublet solution

For a doublet without regional flow and without heat conduction, the result is verified against the analytic solution of Gringarten & Sauty (1975). The checks are the front position (time-of-flight, relative error < 1e-7), the cooled area (volume balance $A = \lambda Q t / H$ before breakthrough) and the breakthrough time $t_b = \pi H L^2 / (3 \lambda Q)$.

![Figure 1](../images/dc1dwell_skin0_coldfront_dgk.png) *FIGURE 1: Cold fronts from streamline time-of-flight (filled) for the DC1D doublet, compared with the Gringarten & Sauty isochrones (dashed) and the legacy grid-based Runge-Kutta front at 100 years (dotted). This figure can be reproduced with the unittest in test_coldfront_dgk.py*

### Comparison with the legacy grid-based Runge-Kutta method

The legacy method (`method='rk'`) samples the velocity on a regular grid of `ncell` x `ncell` cells (extending `gridrange` beyond the injectors) and advects the points of the initial injector polygon with RK45 integration. Its accuracy is limited by the grid interpolation close to the wells, where the velocity varies as 1/r, and by the number of front points, which is fixed by the initial polygon (`maxlength` refers to the initial polygon edge length). It provides the front at one time only and does not detect thermal breakthrough.

For the DC1D doublet (Figure 1) both methods agree within 0.5% in cooled area at 100 years. For the vertical doublet example the legacy method underestimates the cooled area by about 4%, because its front at 30 years only has 15 points. Typical run times (DGK with `maxlength` = 5 m and 5 output times, legacy RK with default settings and 1 output time):

| case | legacy grid RK | DGK |
|---|---|---|
| DC1D vertical doublet, 100 years | 0.8-2.3 s | 0.19 s |
| vertical doublet, 30 years | 0.2-0.4 s | 0.10 s |
| horizontal doublet, 30 years | 0.5-0.6 s | 0.24 s |
| multilateral doublet with 3 legs, 30 years | 0.5-0.6 s | 0.06 s (`launch='buffer'`: 0.44 s) |

## Cold front tracking for a vertical well doublet

An example of cold front tracking for a vertical well doublet is shown in the figure below.
It is based on the benchmark case described in the [AEM benchmark](aemmodel/aem_benchmark.md) section.

![Figure 2](../images/inputXYZvertical_coldfront.png) *FIGURE 2: Cold front evolution in the reservoir for a vertical well doublet, at 5 equidistant times up to 30 years. This figure can be reproduced with the corresponding unittest in test_fastmodel.py for the well trajectory input from inputXYZvertical.yml*

## Cold front tracking for a multi-lateral well doublet

An example of cold front tracking for a multi-lateral well doublet is shown in the figure below.

![Figure 3](../images/inputsMultilateral3legsDetailed_coldfront.png) *FIGURE 3: Cold front evolution in the reservoir for a multi-lateral well doublet with 3 legs, at 5 equidistant times up to 30 years, with streamlines launched from the convex hull around the injector legs (default). This figure can be reproduced with the corresponding unittest in test_fastmodel.py for the well trajectory input from inputsMultilateral3legsDetailed.yml*

## Cold front tracking for a horizontal well doublet

An example of cold front tracking for a horizontal well doublet is shown in the figure below.

![Figure 4](../images/inputsDetailedTNOhor_coldfront.png) *FIGURE 4: Cold front evolution in the reservoir for a horizontal well doublet, at 5 equidistant times up to 30 years. This figure can be reproduced with the corresponding unittest in test_fastmodel.py for the well trajectory input from inputsDetailedTNOhor.yml*

## References

- Datta-Gupta, A. & King, M.J. (2007). Streamline Simulation: Theory and Practice. SPE Textbook Series Vol. 11.
- Dormand, J.R. & Prince, P.J. (1980). A family of embedded Runge-Kutta formulae. Journal of Computational and Applied Mathematics 6(1), 19-26.
- Gringarten, A.C. & Sauty, J.P. (1975). A theoretical study of heat extraction from aquifers with uniform regional flow. JGR 80(35), 4956-4962.
- Hairer, E., Nørsett, S.P. & Wanner, G. (1993). Solving Ordinary Differential Equations I: Nonstiff Problems, 2nd ed. Springer Series in Computational Mathematics 8, Springer, Berlin. (Describes the DOP853 code, its 5th- and 3rd-order error estimators and step-size control, and dense output by Hermite interpolation.)
- Prince, P.J. & Dormand, J.R. (1981). High order embedded Runge-Kutta formulae. Journal of Computational and Applied Mathematics 7(1), 67-75.
- Shampine, L.F. (1985). Interpolation for Runge-Kutta methods. SIAM Journal on Numerical Analysis 22(5), 1014-1027.
- Virtanen, P. et al. (2020). SciPy 1.0: Fundamental algorithms for scientific computing in Python. Nature Methods 17, 261-272.