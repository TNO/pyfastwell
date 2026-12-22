"""
Cold front tracing based on streamlines and time-of-flight (Datta-Gupta & King, 2007).

The thermal front is obtained from the (thermal) time-of-flight along streamlines that are
launched from the injectors in the analytic (superposition) velocity field of the well
segments. In contrast to :mod:`pyfastwell.wellflow.coldfront` no velocity grid is used:
the velocity is evaluated analytically from point sources (vertical segments) and uniform
line sources (segments with a horizontal projection), which avoids interpolation errors close
to the wells where the velocity varies as 1/r.

Thermal time-of-flight
----------------------
For a sharp front without heat conduction (Lauwerier / Gringarten & Sauty assumptions), the
thermal front moves with velocity :math:`\\lambda \\, \\mathbf{u}`, where :math:`\\mathbf{u}`
is the Darcy flux and :math:`\\lambda = \\rho_w c_w / (\\rho c)_{bulk}`. The thermal
time-of-flight along a streamline is

.. math::  \\tau(s) = \\int_0^s \\frac{ds'}{\\lambda |\\mathbf{u}(s')|}

and the cold front at time :math:`t` is the iso-surface :math:`\\tau = t`.

Streamlines are integrated with :math:`\\tau` as independent variable
(:math:`d\\mathbf{x}/d\\tau = \\lambda \\mathbf{u}`). All streamlines are integrated simultaneously
with a vectorized adaptive Dormand-Prince 8(5,3) scheme (DOP853 coefficients), each streamline with
its own step size. Steps are aligned with the requested output times, so the front positions at these
times are integration nodes; at other times the position is obtained by cubic Hermite interpolation
between nodes. Streamlines are adaptively added (bisection of
the launch position) where neighbouring front points are further apart than ``maxlength``.
Streamlines that reach a producer before time :math:`t` contribute the producer location to the
front (swept region connected to the producer, i.e. after thermal breakthrough).

The forward time-of-flight at arbitrary points can be computed by tracing upstream
(:meth:`ColdfrontDGK.time_of_flight`), see e.g. Shahvali et al. (2012).

References
----------
- Datta-Gupta, A. & King, M.J. (2007). Streamline Simulation: Theory and Practice.
  SPE Textbook Series Vol. 11.
- Gringarten, A.C. & Sauty, J.P. (1975). A theoretical study of heat extraction from aquifers
  with uniform regional flow. JGR 80(35), 4956-4962.
- Shahvali, M., Mallison, B., Wei, K., Gross, H. (2012). An alternative to streamlines for flow
  diagnostics on structured and unstructured grids. SPE Journal 17(3), 768-778.
- Prince, P.J. & Dormand, J.R. (1981). High order embedded Runge-Kutta formulae. J. Comput. Appl.
  Math. 7(1), 67-75.
- Hairer, E., Norsett, S.P. & Wanner, G. (1993). Solving Ordinary Differential Equations I:
  Nonstiff Problems, 2nd ed. Springer (DOP853 and dense output by Hermite interpolation).
- Shampine, L.F. (1985). Interpolation for Runge-Kutta methods. SIAM J. Numer. Anal. 22(5),
  1014-1027.
"""

import os

import numpy as np
import matplotlib.pyplot as plt
import shapely
from scipy.integrate import DOP853
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union
from shapely.plotting import patch_from_polygon
from shapely.validation import make_valid

import pywellgeo.well_data.water_properties as watprop


def thermal_lambda(
    tinj: float,
    salinity: float,
    pressure: float,
    rockdens: float = 2700.0,
    rockcap: float = 1000.0,
    porosity: float = 0.21,
) -> float:
    """
    Ratio of the volumetric heat capacity of the injected brine and the bulk reservoir.

    Parameters
    ----------
    tinj : Injection temperature in C.

    salinity : Salinity in ppm.

    pressure : Pressure in Pa used for the brine density.

    rockdens : Rock density in kg/m3.

    rockcap : Rock heat capacity in J/(kg K).

    porosity : Porosity (fraction).

    Returns
    -------
    lambda (-), the thermal front velocity is lambda times the Darcy flux.
    """
    brinedens = watprop.density(pressure, tinj, salinity * 1e-6)
    brinecap = watprop.heatcapacity(tinj, salinity * 1e-6)
    bulkvolcap = porosity * brinedens * brinecap + (1 - porosity) * rockdens * rockcap
    return brinedens * brinecap / bulkvolcap


def gringarten_sauty_breakthrough(L: float, H: float, Q: float, lam: float) -> float:
    """
    Thermal breakthrough time of a doublet without regional flow and heat conduction
    (Gringarten & Sauty, 1975): :math:`t_b = \\pi H L^2 / (3 \\lambda Q)`.

    Parameters
    ----------
    L : Well spacing at reservoir level in m.

    H : Reservoir thickness in m.

    Q : Flow rate in m3/s.

    lam : Ratio of brine and bulk volumetric heat capacity.

    Returns
    -------
    breakthrough time in seconds of operation.
    """
    return np.pi * H * L ** 2 / (3.0 * lam * Q)


def gringarten_sauty_tof(x, y, xinj, yinj, xprod, yprod, H, Q, lam):
    """
    Analytic thermal time-of-flight from the injector to (x, y) for a doublet without
    regional flow and without heat conduction (Gringarten & Sauty, 1975; Bear & Jacobs, 1965).

    With the injector at -a and the producer at +a, the complex potential is
    :math:`\\Omega = Q/(2 \\pi H) \\ln((z+a)/(z-a)) = Q/(2 \\pi H)(u + i \\psi)` and the
    time-of-flight along a streamline (constant :math:`\\psi`) becomes

    .. math:: \\tau = \\frac{2 \\pi H a^2}{\\lambda Q} \\int_{-\\infty}^{u}
              \\frac{du'}{(\\cosh u' - \\cos \\psi)^2}

    which is evaluated in closed form.

    Parameters
    ----------
    x, y : Coordinates (scalars or arrays) in m.

    xinj, yinj : Injector location in m.

    xprod, yprod : Producer location in m.

    H : Reservoir thickness in m.

    Q : Flow rate in m3/s.

    lam : Ratio of brine and bulk volumetric heat capacity.

    Returns
    -------
    thermal time-of-flight in seconds of operation (same shape as x).
    """
    zi = complex(xinj, yinj)
    zp = complex(xprod, yprod)
    a = 0.5 * abs(zp - zi)
    rot = np.conj((zp - zi) / abs(zp - zi))
    z = (np.asarray(x, dtype=float) + 1j * np.asarray(y, dtype=float) - 0.5 * (zi + zp)) * rot
    omega = np.log((z + a) / (z - a))
    u = omega.real
    c = np.cos(omega.imag)
    s = np.tanh(0.5 * u)
    alpha = 1.0 - c
    beta = 1.0 + c
    ab = alpha * beta
    with np.errstate(divide='ignore', invalid='ignore'):
        sq = np.sqrt(np.where(ab > 0, ab, 1.0))
        ratio = np.sqrt(np.where(ab > 0, beta / np.where(alpha > 0, alpha, 1.0), 1.0))
        j1 = np.arctan(s * ratio) / sq
        j1m = np.arctan(-ratio) / sq
        f = 2.0 / np.where(ab > 0, ab, 1.0) * (c * j1 + s / (alpha + beta * s ** 2))
        fm = 2.0 / np.where(ab > 0, ab, 1.0) * (c * j1m - 1.0 / (alpha + beta))
        integral = f - fm
        # limits for streamlines along the axis (sin(psi) = 0)
        lim_between = 0.5 * ((s - s ** 3 / 3.0) + 2.0 / 3.0)
        lim_outside = 0.5 * (-1.0 / (3.0 * s ** 3) + 1.0 / s) + 1.0 / 3.0
    small = ab < 1e-12
    integral = np.where(small & (c < 0), lim_between, integral)
    integral = np.where(small & (c > 0), np.where(s < 0, lim_outside, np.inf), integral)
    return 2.0 * np.pi * H * a ** 2 / (lam * Q) * integral


def _seg_distance(z, z1, z2):
    """Distance of points z (shape (n,)) to segments z1-z2 (shape (m,)), returns (n, m)."""
    z = np.asarray(z, dtype=complex)[..., None]
    d = z2 - z1
    dd = np.abs(d) ** 2
    with np.errstate(divide='ignore', invalid='ignore'):
        t = np.where(dd > 0, ((z - z1) * np.conj(d)).real / np.where(dd > 0, dd, 1.0), 0.0)
    t = np.clip(t, 0.0, 1.0)
    return np.abs(z - (z1 + t * d))


def _hermite(z0, f0, z1, f1, h, s):
    """Cubic Hermite interpolation between (z0, f0) and (z1, f1) over step h at fraction s."""
    s2 = s * s
    s3 = s2 * s
    return (2 * s3 - 3 * s2 + 1) * z0 + (s3 - 2 * s2 + s) * h * f0 + (3 * s2 - 2 * s3) * z1 + (s3 - s2) * h * f1


class _Streamline:
    """Streamline nodes (tau, z, dz/dtau) in complex coordinates, and positions at the output times."""
    __slots__ = ('s', 'tau0', 'tau_end', 'reason', 't', 'z', 'f', 'zt')

    def __init__(self, s, tau0, tau_end, reason, t, z, f, zt):
        self.s = s
        self.tau0 = tau0
        self.tau_end = tau_end
        self.reason = reason
        self.t = t
        self.z = z
        self.f = f
        self.zt = zt

    @property
    def path(self) -> np.ndarray:
        return np.array([self.z.real, self.z.imag])

    @property
    def end(self) -> np.ndarray:
        return np.array([self.z[-1].real, self.z[-1].imag])

    def zpos(self, tau: float) -> complex:
        t = self.t
        if tau <= t[0] or len(t) == 1:
            return self.z[0]
        if tau >= t[-1]:
            return self.z[-1]
        i = min(np.searchsorted(t, tau, side='right') - 1, len(t) - 2)
        h = t[i + 1] - t[i]
        return _hermite(self.z[i], self.f[i], self.z[i + 1], self.f[i + 1], h, (tau - t[i]) / h)

    def position(self, tau: float) -> np.ndarray:
        zc = self.zpos(tau)
        return np.array([zc.real, zc.imag])

    def path_until(self, tau: float) -> np.ndarray:
        """Complex path nodes from the launch point up to time tau (end point interpolated)."""
        k = np.searchsorted(self.t, tau, side='right')
        zp = self.z[:max(k, 1)]
        if 0 < k < len(self.t):
            zp = np.append(zp, self.zpos(tau))
        return zp


class ColdfrontDGK:

    def __init__(
        self,
        elements: list,
        H: float,
        lam: float,
        simyears: float = 30,
        times: list = None,
        loadhours: float = 8760,
        maxlength: float = 20,
        r0: float = 1.0,
        launch: str = 'hull',
        nseed: int = 72,
        max_refine: int = 12,
        max_streamlines: int = 5000,
        rtol: float = 1e-8,
        atol: float = 1e-6,
        verbose: bool = False,
    ):
        """
        Cold front tracing with streamlines and thermal time-of-flight (Datta-Gupta & King, 2007).

        Parameters
        ----------
        elements : List of well elements (x1, y1, x2, y2, Q) at reservoir level, with Q the flow rate
                   in m3/s (positive for injection, negative for production). Elements with
                   x1,y1 == x2,y2 are treated as point sources, others as uniform line sources.

        H : Reservoir thickness in m.

        lam : Ratio of brine and bulk volumetric heat capacity (thermal retardation).

        simyears : Number of simulation years (maximum time traced).

        times : Times in years for which the cold front is stored. Defaults to 5 equidistant times up
                to simyears.

        loadhours : Annual operating hours.

        maxlength : Maximum distance in m between neighbouring front points (adaptive refinement).

        r0 : Radius in m of the launch contour around the injectors, and capture radius of the
             producers.

        launch : Launch contour of the streamlines. 'hull' (default) uses the convex hull of the
                 injector contour (radius r0 around all injector legs), which avoids the stagnation
                 points and sharp drainage divides between the legs of multilateral wells. The hull
                 is assumed cooled at the time the injected volume fills it. 'buffer' launches
                 directly from the contour at radius r0 around the injector legs.

        nseed : Initial number of streamlines per injector contour.

        max_refine : Maximum number of refinement passes.

        max_streamlines : Maximum number of streamlines per injector contour.

        rtol, atol : Tolerances of the streamline integration (atol in m).

        verbose : Print additional info.

        Notes
        -----
        Results are stored in ``fronts`` (dict of years to shapely geometry of the cooled region),
        ``streamlines`` (per injector contour) and ``breakthrough_years`` (earliest arrival of the
        thermal front at a producer, np.inf if not reached within the traced time).
        """
        self.H = H
        self.lam = lam
        self.simyears = simyears
        self.loadhours = loadhours
        self.maxlength = maxlength
        self.split_ds = 1e-5
        self.r0 = r0
        self.launch = launch
        self.rtol = rtol
        self.atol = atol
        self.verbose = verbose
        self.sec_per_year = loadhours * 3600.0
        if times is None:
            times = np.linspace(0, simyears, 6)[1:]
        self.times = np.sort(np.asarray(times, dtype=float))
        self.tmax = max(simyears, self.times[-1]) * self.sec_per_year
        self._tout = np.unique(np.append(self.times * self.sec_per_year, self.tmax))
        self._itimes = np.searchsorted(self._tout, self.times * self.sec_per_year)

        self._set_elements(elements)
        self._set_contours()

        self.streamlines = []
        for icont in range(len(self.contours)):
            self.streamlines.append(self._trace_contour(icont, nseed, max_refine, max_streamlines))

        self.fronts = {t: self.front_polygon(t) for t in self.times}
        self.breakthrough_years = self._breakthrough() / self.sec_per_year
        if verbose:
            n = sum(len(sl) for sl in self.streamlines)
            print(f"ColdfrontDGK: {n} streamlines, lambda {lam:.4f}, "
                  f"breakthrough {self.breakthrough_years:.2f} years")

    @classmethod
    def from_wellres(
        cls,
        wellres,
        flowrate: float,
        tinj: float,
        salinity: float,
        rockdens: float = 2700,
        rockcap: float = 1000,
        porosity: float = 0.21,
        **kwargs,
    ):
        """
        Create the cold front model from the AEM well model (WiTNO), consistent with
        :class:`pyfastwell.wellflow.coldfront.Coldfront`.

        Parameters
        ----------
        wellres : Well and reservoir model (WiTNO) with solved segment strengths.

        flowrate : Flow rate in m3/h.

        tinj : Injection temperature in C.

        salinity : Salinity in ppm.

        rockdens : Rock density in kg/m3.

        rockcap : Rock heat capacity in J/(kg K).

        porosity : Porosity (fraction).

        kwargs : Additional arguments passed to :class:`ColdfrontDGK`.

        Returns
        -------
        ColdfrontDGK instance.
        """
        H = wellres.ztop - wellres.zbottom
        lam = thermal_lambda(tinj, salinity, -wellres.ztop * 9.81 * 1060, rockdens, rockcap, porosity)
        wlist = wellres.wlist
        qL = np.array([wlist['res'][i] * wlist['L'][i] for i in range(len(wlist))])
        scaleflow = (flowrate / 3600) / np.sum(np.maximum(qL, 0))
        elements = []
        for i in range(len(wlist)):
            xs = wlist['xs'][i]
            xe = wlist['xe'][i]
            elements.append((xs[0], xs[1], xe[0], xe[1], qL[i] * scaleflow))
        return cls(elements, H, lam, **kwargs)

    # ------------------------------------------------------------------ velocity field

    def _set_elements(self, elements, tol=1e-3):
        points = {}
        lines = []
        self.inj_lines = []
        self.prod_lines = []
        for x1, y1, x2, y2, q in elements:
            if q == 0:
                continue
            (self.inj_lines if q > 0 else self.prod_lines).append((x1, y1, x2, y2))
            z1 = complex(x1, y1)
            z2 = complex(x2, y2)
            if abs(z2 - z1) < tol:
                zm = 0.5 * (z1 + z2)
                key = (round(zm.real / tol), round(zm.imag / tol))
                zq = points.get(key, (zm, 0.0))
                points[key] = (zq[0], zq[1] + q)
            else:
                lines.append((z1, z2, q))
        pts = [p for p in points.values() if p[1] != 0]
        f = 1.0 / (2 * np.pi * self.H)
        self._zp = np.array([p[0] for p in pts], dtype=complex)
        self._qp = np.array([p[1] for p in pts], dtype=float)
        self._z1 = np.array([l[0] for l in lines], dtype=complex)
        self._z2 = np.array([l[1] for l in lines], dtype=complex)
        self._ql = np.array([l[2] for l in lines], dtype=float)
        dl = self._z2 - self._z1
        self._cp = f * self._qp
        self._cl = f * self._ql / np.abs(dl) * np.conj(dl / np.abs(dl)) if len(lines) else np.zeros(0, complex)
        # all elements as segments (points have z1 == z2) for distance calculations
        self._ez1 = np.concatenate([self._zp, self._z1])
        self._ez2 = np.concatenate([self._zp, self._z2])
        self._eq = np.concatenate([self._qp, self._ql])
        self.qinj = np.sum(self._eq[self._eq > 0])
        self.qprod = -np.sum(self._eq[self._eq < 0])

    def velocity(self, x, y) -> tuple:
        """
        Darcy flux (m/s) from the analytic superposition of point and line sources.

        Parameters
        ----------
        x, y : Coordinates in m (scalars or arrays).

        Returns
        -------
        tuple (vx, vy) of Darcy flux components in m/s.
        """
        v = self._cvel(np.asarray(x, dtype=float) + 1j * np.asarray(y, dtype=float))
        return v.real, v.imag

    def _cvel(self, z):
        z = np.asarray(z, dtype=complex)[..., None]
        w = np.zeros(z.shape[:-1], dtype=complex)
        if len(self._zp):
            w = w + np.sum(self._cp / (z - self._zp), axis=-1)
        if len(self._z1):
            w = w + np.sum(self._cl * np.log((z - self._z1) / (z - self._z2)), axis=-1)
        return np.conj(w)

    # ------------------------------------------------------------------ launch contours

    @staticmethod
    def _seg_geom(z1, z2):
        if z1 == z2:
            return Point(z1.real, z1.imag)
        return LineString([(z1.real, z1.imag), (z2.real, z2.imag)])

    def _set_contours(self):
        geoms = [self._seg_geom(z1, z2).buffer(self.r0, quad_segs=64)
                 for z1, z2, q in zip(self._ez1, self._ez2, self._eq) if q > 0]
        union = unary_union(geoms)
        polys = list(union.geoms) if union.geom_type == 'MultiPolygon' else [union]
        if self.launch == 'hull':
            prod = unary_union([self._seg_geom(z1, z2).buffer(self.r0)
                                for z1, z2, q in zip(self._ez1, self._ez2, self._eq) if q < 0])
            hull = union.convex_hull
            if prod.is_empty or not hull.intersects(prod):
                polys = [hull]
            else:
                # producer inside the overall hull: hull per connected injector, unless it contains a producer
                hulls = [p.convex_hull if not p.convex_hull.intersects(prod) else p for p in polys]
                merged = unary_union(hulls)
                polys = list(merged.geoms) if merged.geom_type == 'MultiPolygon' else [merged]
        elif self.launch != 'buffer':
            raise ValueError(f"Unknown launch contour '{self.launch}', use 'hull' or 'buffer'")
        self.contours = []
        for pol in polys:
            pol = Polygon(pol.exterior)
            if not pol.exterior.is_ccw:
                pol = Polygon(list(pol.exterior.coords)[::-1])
            qc = 0.0
            for j, (z1, z2, q) in enumerate(zip(self._ez1, self._ez2, self._eq)):
                if q > 0 and pol.intersects(LineString([(z1.real, z1.imag), (z2.real, z2.imag)]) if z1 != z2 else Point(z1.real, z1.imag)):
                    qc += q
            tau0 = pol.area * self.H / (self.lam * qc)
            self.contours.append({'polygon': pol, 'ring': pol.exterior, 'length': pol.exterior.length,
                                  'q': qc, 'tau0': tau0})

    # ------------------------------------------------------------------ streamline tracing

    def _integrate(self, z0, t0, sign, sink_mask, tout, maxiter=200000, inside=None):
        """
        Vectorized adaptive DOP853 integration of dz/dtau = sign * lam * u(z) for all start points z0,
        each with its own step size. Steps are aligned with the output times tout (sorted, last is the
        end time). Integration stops when a point gets within r0 of an element in sink_mask, or, if
        given, when inside(z) is True.

        Returns
        -------
        status (1 end time reached, 2 captured by sink, 3 failed), final tau, final z,
        positions at tout (n, nt) and nodes (list of (tau, z, dz/dtau) arrays per streamline).
        """
        A, B, E3, E5, ns = DOP853.A, DOP853.B, DOP853.E3, DOP853.E5, DOP853.n_stages
        tout = np.asarray(tout, dtype=float)
        n = len(z0)
        nt = len(tout)
        lam = sign * self.lam
        sz1 = self._ez1[sink_mask]
        sz2 = self._ez2[sink_mask]
        r0 = self.r0

        def rhs(zz):
            return lam * self._cvel(zz)

        def sink_dist(zz):
            return _seg_distance(zz, sz1, sz2).min(axis=1)

        if inside is None:
            def inside(zz):
                return sink_dist(zz) < r0
            has_sink = len(sz1) > 0
        else:
            has_sink = True

        t = np.broadcast_to(np.asarray(t0, dtype=float), (n,)).copy()
        z = np.asarray(z0, dtype=complex).copy()
        f = rhs(z)
        h = 0.01 * r0 / np.maximum(np.abs(f), 1e-300)
        iout = np.searchsorted(tout, t, side='right')
        zt = np.where(tout[None, :] <= t[:, None], z[:, None], np.nan + 0j)
        status = np.where(iout >= nt, 1, 0)
        rec = [(np.arange(n), t.copy(), z.copy(), f.copy())]
        K = None
        for _ in range(maxiter):
            a = np.flatnonzero(status == 0)
            if len(a) == 0:
                break
            ta, za, fa, ha = t[a], z[a], f[a], h[a]
            dt_out = tout[iout[a]] - ta
            hit = ha >= dt_out
            hc = np.minimum(ha, dt_out)
            K = np.empty((ns + 1, len(a)), dtype=complex)
            K[0] = fa
            with np.errstate(all='ignore'):
                for s in range(1, ns):
                    K[s] = rhs(za + hc * (A[s, :s] @ K[:s]))
                znew = za + hc * (B @ K[:ns])
                fnew = rhs(znew)
                K[ns] = fnew
                scale = self.atol + self.rtol * np.maximum(np.abs(za), np.abs(znew))
                e5 = np.abs((E5 @ K) / scale) ** 2
                e3 = np.abs((E3 @ K) / scale) ** 2
                denom = e5 + 0.01 * e3
                err = np.where(denom > 0, hc * e5 / np.sqrt(np.where(denom > 0, denom, 1.0) * 2), 0.0)
                err = np.where(np.isfinite(err) & np.isfinite(znew) & np.isfinite(fnew), err, np.inf)
                fac = 0.9 * err ** (-1.0 / 8.0)
            acc = err < 1
            h_acc = hc * np.minimum(10.0, fac)
            h_acc = np.where(hit, np.maximum(ha, h_acc), h_acc)
            hnew = np.where(acc, h_acc, hc * np.clip(fac, 0.2, 1.0))
            h[a] = hnew
            failed = ~acc & (hnew < 1e-14 * np.maximum(np.abs(ta), 1.0))
            status[a[failed]] = 3
            if not acc.any():
                continue
            ia = a[acc]
            told, zold, fold, hs = ta[acc], za[acc], fa[acc], hc[acc]
            zn, fn, hitk = znew[acc], fnew[acc], hit[acc]
            tn = np.where(hitk, tout[iout[ia]], told + hs)
            cap = inside(zn) if has_sink else np.zeros(len(ia), dtype=bool)
            if cap.any():
                # first crossing of the capture radius within the step (cubic Hermite + bisection)
                c = np.flatnonzero(cap)
                lo = np.zeros(len(c))
                hi = np.ones(len(c))
                for _ in range(50):
                    mid = 0.5 * (lo + hi)
                    inside_mid = inside(_hermite(zold[c], fold[c], zn[c], fn[c], hs[c], mid))
                    hi = np.where(inside_mid, mid, hi)
                    lo = np.where(inside_mid, lo, mid)
                zn[c] = _hermite(zold[c], fold[c], zn[c], fn[c], hs[c], hi)
                with np.errstate(all='ignore'):
                    fn[c] = rhs(zn[c])
                tn[c] = told[c] + hi * hs[c]
            t[ia] = tn
            z[ia] = zn
            f[ia] = fn
            rec.append((ia, tn, zn.copy(), fn.copy()))
            ih = ia[hitk & ~cap]
            zt[ih, iout[ih]] = z[ih]
            iout[ih] += 1
            status[ih[iout[ih] >= nt]] = 1
            ic = ia[cap]
            status[ic] = 2
        status[status == 0] = 3
        # positions after capture (or failure) remain at the end point
        zt = np.where(np.isnan(zt), z[:, None], zt)

        idx = np.concatenate([r[0] for r in rec])
        order = np.lexsort((np.concatenate([r[1] for r in rec]), idx))
        tt = np.concatenate([r[1] for r in rec])[order]
        zz = np.concatenate([r[2] for r in rec])[order]
        ff = np.concatenate([r[3] for r in rec])[order]
        split = np.cumsum(np.bincount(idx, minlength=n))[:-1]
        nodes = list(zip(np.split(tt, split), np.split(zz, split), np.split(ff, split)))
        return status, t, z, zt, nodes

    def _trace_batch(self, icont: int, s, tout=None) -> list:
        cont = self.contours[icont]
        s = np.mod(np.atleast_1d(np.asarray(s, dtype=float)), cont['length'])
        xy = shapely.get_coordinates(shapely.line_interpolate_point(cont['ring'], s))
        z0 = xy[:, 0] + 1j * xy[:, 1]
        tout = self._tout if tout is None else tout
        status, tend, _, zt, nodes = self._integrate(z0, cont['tau0'], 1.0, self._eq < 0, tout)
        reasons = np.array(['', 'tmax', 'producer', 'failed'])[status]
        return [_Streamline(s[i], cont['tau0'], tend[i], reasons[i], *nodes[i], zt[i]) for i in range(len(s))]

    def _front_points(self, lines, tau):
        k = np.flatnonzero(np.isclose(self._tout, tau, rtol=1e-12, atol=0.0))
        if len(k):
            zc = np.array([sl.zt[k[0]] for sl in lines])
            return np.column_stack([zc.real, zc.imag])
        return np.array([sl.position(tau) for sl in lines])

    def _trace_contour(self, icont, nseed, max_refine, max_streamlines):
        length = self.contours[icont]['length']
        min_gap = length * 1e-7
        lines = self._trace_batch(icont, np.linspace(0, length, nseed, endpoint=False))
        for _ in range(max_refine):
            zt = np.array([sl.zt[self._itimes] for sl in lines])
            dist = np.max(np.abs(np.roll(zt, -1, axis=0) - zt), axis=1)
            s1 = np.array([sl.s for sl in lines])
            s2 = np.roll(s1, -1)
            s2 = np.where(s2 <= s1, s2 + length, s2)
            sel = (dist > self.maxlength) & (s2 - s1 > min_gap)
            if not sel.any() or len(lines) + sel.sum() > max_streamlines:
                break
            lines.extend(self._trace_batch(icont, 0.5 * (s1[sel] + s2[sel])))
            lines.sort(key=lambda sl: sl.s)
        return lines

    def _breakthrough(self, nsample: int = 17, niter: int = 6) -> float:
        best = np.inf
        tend = np.array([self.tmax])
        for icont, lines in enumerate(self.streamlines):
            taus = np.array([sl.tau_end if sl.reason == 'producer' else np.inf for sl in lines])
            if not np.isfinite(taus).any():
                continue
            i = int(np.argmin(taus))
            best = min(best, taus[i])
            n = len(lines)
            length = self.contours[icont]['length']
            s_lo = lines[(i - 1) % n].s
            s_hi = lines[(i + 1) % n].s
            if s_lo > lines[i].s:
                s_lo -= length
            if s_hi < lines[i].s:
                s_hi += length
            # bracket refinement of the fastest streamline, all samples traced in one batch
            for _ in range(niter):
                ss = np.linspace(s_lo, s_hi, nsample)
                tt = np.array([sl.tau_end if sl.reason == 'producer' else np.inf
                               for sl in self._trace_batch(icont, ss, tout=tend)])
                if not np.isfinite(tt).any():
                    break
                j = int(np.argmin(tt))
                best = min(best, tt[j])
                s_lo, s_hi = ss[max(j - 1, 0)], ss[min(j + 1, nsample - 1)]
        return best
    # ------------------------------------------------------------------ results

    def front_polygon(self, years: float):
        """
        Cold front (swept region) at a given time.

        Parameters
        ----------
        years : Time in years (<= max traced time).

        Returns
        -------
        shapely Polygon or MultiPolygon of the cooled region.
        """
        tau = years * self.sec_per_year
        pols = []
        for cont, lines in zip(self.contours, self.streamlines):
            pols.append(cont['polygon'])
            n = len(lines)
            if n < 2:
                continue
            fronts = self._front_points(lines, tau)
            zf = fronts[:, 0] + 1j * fronts[:, 1]
            s1 = np.array([sl.s for sl in lines])
            ds = np.mod(np.roll(s1, -1) - s1, cont['length'])
            gap = np.abs(np.roll(zf, -1) - zf)
            # neighbours that stay far apart although launched (almost) at the same point straddle a
            # dividing streamline (stagnation point): the swept region between them is not connected
            split = (gap > self.maxlength) & (ds < self.split_ds * cont['length'])
            launch = np.array([sl.z[0] for sl in lines])
            if not split.any():
                rings = [zf]
            else:
                # one ring per run of connected streamlines a..b: path a forward, front points,
                # path b backward and the launch points back to a
                rings = []
                starts = (np.flatnonzero(split) + 1) % n
                ends = np.roll(starts, -1)
                for a, b in zip(starts, ends):
                    idx = np.arange(a, a + np.mod(b - a - 1, n) + 1) % n
                    pa = lines[idx[0]].path_until(tau)
                    pb = lines[idx[-1]].path_until(tau)
                    rings.append(np.concatenate([pa[:-1], zf[idx], pb[-2::-1], launch[idx[-2:0:-1]]]))
            for ring in rings:
                if len(ring) < 3:
                    continue
                g = make_valid(Polygon(np.column_stack([ring.real, ring.imag])))
                pols.extend(p for p in getattr(g, 'geoms', [g]) if p.geom_type == 'Polygon' and p.area > 0)
        return unary_union(pols)

    def front_points(self, years: float) -> list:
        """
        Front points (one per streamline, ordered along the injector contour) at a given time.

        Parameters
        ----------
        years : Time in years.

        Returns
        -------
        list of arrays (n, 2) with front points, one array per injector contour, and list of
        boolean arrays indicating whether the streamline already reached a producer.
        """
        tau = years * self.sec_per_year
        pts = [self._front_points(lines, tau) for lines in self.streamlines]
        captured = [np.array([sl.reason == 'producer' and sl.tau_end <= tau for sl in lines])
                    for lines in self.streamlines]
        return pts, captured

    def front_area(self, years: float) -> float:
        """
        Area in m2 of the cooled region at a given time.
        """
        return self.front_polygon(years).area

    def time_of_flight(self, x, y) -> np.ndarray:
        """
        Forward thermal time-of-flight (time since injection when the cold front arrives) at points,
        computed by tracing upstream from each point to the injector contour.

        Parameters
        ----------
        x, y : Coordinates in m (scalars or arrays).

        Returns
        -------
        time-of-flight in years (np.inf if not reached within the simulated time).
        """
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        shape = np.broadcast(x, y).shape
        z = (np.broadcast_to(x, shape) + 1j * np.broadcast_to(y, shape)).ravel()
        out = np.full(z.shape, np.inf)
        injmask = self._eq > 0
        region = unary_union([c['polygon'] for c in self.contours])
        shapely.prepare(region)

        def in_region(zz):
            return shapely.contains_xy(region, zz.real, zz.imag)

        d = _seg_distance(z, self._ez1[injmask], self._ez2[injmask]).min(axis=1)
        # inside the launch contour: radial filling close to the injector, at most tau0
        near = np.flatnonzero(in_region(z) | (d <= self.r0))
        for i in near:
            out[i] = self.contours[self._contour_index(z[i])]['tau0'] * min(1.0, (d[i] / self.r0) ** 2)
        far = np.setdiff1d(np.arange(len(z)), near)
        if len(far):
            status, tend, zend, _, _ = self._integrate(z[far], 0.0, -1.0, injmask, [self.tmax],
                                                       inside=in_region)
            for k in np.flatnonzero(status == 2):
                out[far[k]] = tend[k] + self.contours[self._contour_index(zend[k])]['tau0']
        return out.reshape(shape) / self.sec_per_year

    def _contour_index(self, z):
        if len(self.contours) == 1:
            return 0
        p = Point(z.real, z.imag)
        return int(np.argmin([c['polygon'].distance(p) for c in self.contours]))

    def plot_coldfront(self, filename_noext: str = None, title: str = None,
                       streamlines: bool = False, ax=None):
        """
        Plot the cold front over time.

        Parameters
        ----------
        filename_noext : If provided, saves the plot to filename_noext + '_coldfront.png',
                         otherwise displays it (unless ax is provided).

        title : Plot title, if None a default title is used.

        streamlines : If True, plot the traced streamlines.

        ax : Optional matplotlib axes to plot into (no saving or showing).

        Returns
        -------
        matplotlib axes.
        """
        own = ax is None
        if own:
            fig, ax = plt.subplots()
        if streamlines:
            for lines in self.streamlines:
                for sl in lines:
                    ax.plot(sl.path[0], sl.path[1], color='grey', linewidth=0.2, zorder=1)
        cmap = plt.get_cmap('YlOrBr')
        nt = len(self.times)
        for k, t in reversed(list(enumerate(self.times))):
            geom = self.fronts[t]
            color = cmap(0.3 + 0.6 * (k + 1) / nt)
            for g in getattr(geom, 'geoms', [geom]):
                if g.geom_type != 'Polygon' or g.is_empty:
                    continue
                ax.add_patch(patch_from_polygon(g, facecolor=color, edgecolor='black', linewidth=0.5,
                                                zorder=2))
            ax.fill([], [], color=color, label=f"{t:g} years")
        for idx, (x0, y0, x1, y1) in enumerate(self.inj_lines):
            ax.plot([x0, x1], [y0, y1], color='blue', linewidth=1, marker='o', markersize=2,
                    label='Injector' if idx == 0 else None, zorder=4)
        for idx, (x0, y0, x1, y1) in enumerate(self.prod_lines):
            ax.plot([x0, x1], [y0, y1], color='red', linewidth=1, marker='o', markersize=2,
                    label='Producer' if idx == 0 else None, zorder=4)
        ax.set_xlabel('x (m)')
        ax.set_ylabel('y (m)')
        ax.set_aspect('equal')
        ax.legend(fontsize='small', loc='upper left', bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0)
        if title is None:
            title = f"Thermal Front (streamline TOF): {self.qinj * 3600:.0f} m3/h, {self.simyears} years"
        ax.set_title(title)
        if own:
            if filename_noext is not None:
                output_dir = os.path.dirname(filename_noext)
                if output_dir:
                    os.makedirs(output_dir, exist_ok=True)
                plt.savefig(filename_noext + '_coldfront.png', dpi=300, bbox_inches='tight')
            else:
                plt.show()
            plt.close()
        return ax
