import os
import unittest

import numpy as np
import matplotlib.pyplot as plt
from shapely.geometry import LineString, Polygon

from pywellgeo.well_data.dc1dwell import Dc1dwell
from pythermonomics.geothermal_economics import GeothermalEconomics
from pyfastwell.wellflow.well_fastmodel import WellFastModel
from pyfastwell.wellflow.coldfront_dgk import (ColdfrontDGK, gringarten_sauty_tof,
                                               gringarten_sauty_breakthrough)


def _axis_extent(geom, xinj, xprod):
    """Distances from the injector of the front along the doublet axis towards and away from the producer."""
    line = LineString([(xprod - 1e5 * np.sign(xinj - xprod), 0), (xinj + 1e5 * np.sign(xinj - xprod), 0)])
    xs = np.array(geom.intersection(line).coords)[:, 0]
    d = np.abs(xs - xinj)
    toward = np.sign(xs - xinj) == np.sign(xprod - xinj)
    return d[toward].max(), d[~toward].max()


class TestColdfrontDGK(unittest.TestCase):

    def check_gringarten_sauty(self, cf, xinj, yinj, xprod, yprod, rtol=1e-4):
        L = np.hypot(xprod - xinj, yprod - yinj)
        Q = cf.qinj
        sy = cf.sec_per_year
        tb = gringarten_sauty_breakthrough(L, cf.H, Q, cf.lam) / sy
        print(f"breakthrough DGK {cf.breakthrough_years:.3f} years, Gringarten & Sauty {tb:.3f} years")
        self.assertAlmostEqual(cf.breakthrough_years, tb, delta=rtol * tb)
        for t in cf.times:
            pts, captured = cf.front_points(t)
            p = pts[0][~captured[0]]
            tof = gringarten_sauty_tof(p[:, 0], p[:, 1], xinj, yinj, xprod, yprod, cf.H, Q, cf.lam) / sy
            err = np.max(np.abs(tof - t)) / t
            area = cf.front_area(t)
            area_ref = cf.lam * Q * t * sy / cf.H
            print(f"t={t:g} years: max rel. TOF error {err:.2e}, area {area:.4g} m2 "
                  f"(volume balance {area_ref:.4g} m2), captured streamlines {captured[0].sum()}")
            self.assertLess(err, rtol)
            if t < tb:
                self.assertAlmostEqual(area, area_ref, delta=1e-3 * area_ref)
            else:
                self.assertLess(area, area_ref)
        # pointwise forward time-of-flight by upstream tracing
        xp = np.array([0.5 * (xinj + xprod), xinj + 0.3 * (xprod - xinj), 0.5 * (xinj + xprod)])
        yp = np.array([0.5 * (yinj + yprod), yinj + 0.3 * (yprod - yinj), 0.5 * (yinj + yprod) + 0.3 * L])
        tof = cf.time_of_flight(xp, yp)
        ref = gringarten_sauty_tof(xp, yp, xinj, yinj, xprod, yprod, cf.H, Q, cf.lam) / sy
        np.testing.assert_allclose(tof, ref, rtol=rtol)

    def test_doublet_gringarten_sauty(self):
        a, H, Q, lam = 850.0, 70.0, 0.038, 1.35
        cf = ColdfrontDGK([(a, 0, a, 0, Q), (-a, 0, -a, 0, -Q)], H, lam, simyears=150,
                          times=[10, 50, 100, 150])
        self.check_gringarten_sauty(cf, a, 0, -a, 0)

    def test_dc1d_coldfront_gringarten_sauty(self):
        """
        Cold front for the DC1D doublet of test_fastmodel.test_DC1D_trajectory (dc1dwell_skin0),
        compared with the Gringarten & Sauty solution and the grid based Runge-Kutta Coldfront.
        """
        dc1dsettings = './input/dc1dwell_skin0.yml'
        settingfile = './input/npv_thermogis2024_138.yml'
        outdir = 'output/fastmodel/dc1d'
        dc1dwell = Dc1dwell.from_configfile(dc1dsettings)
        dc1dwell.qvol = -125 / 3600
        dc1dwell.dp = 30
        dc1dwell.calculateDP_qvol()
        economics = GeothermalEconomics.from_dc1d(settingfile, dc1dsettings, dc1dwell)
        economics.compute_economics()
        fastmodel = WellFastModel(economics, k=500, khkv=1, segmentlength=50)
        fastmodel.set_flowrate(136)
        fastmodel.compute_economics()
        dpsum = fastmodel.economics.welltrajectory.trajectoryinput.dpsum
        fastmodel.set_dP_BHP(30 - dpsum[0])
        fastmodel.compute_economics()
        fastmodel.set_k_khkv(500, 10.0, tryscale=True)
        fastmodel.compute_economics()

        simyears = 100
        rockdens, rockcap, porosity = 2700.0, 1000.0, 0.21
        fastmodel.run_coldfront(simyears=simyears, rockdens=rockdens, rockcap=rockcap, porosity=porosity,
                                maxlength=5, ncell=100, method='rk')
        rk = fastmodel.coldfront
        cf = fastmodel.run_coldfront(simyears=simyears, rockdens=rockdens, rockcap=rockcap, porosity=porosity,
                                     times=[10, 25, 50, 75, 100, 150])
        self.assertIsInstance(cf, ColdfrontDGK)
        ref = ColdfrontDGK.from_wellres(fastmodel.wi_tno, flowrate=fastmodel.flowrate,
                                        tinj=fastmodel.injection_temperature,
                                        salinity=economics.simresults.res_params.salinity,
                                        rockdens=rockdens, rockcap=rockcap, porosity=porosity,
                                        simyears=simyears, times=[10, 25, 50, 75, 100, 150])
        self.assertAlmostEqual(cf.front_area(100), ref.front_area(100), delta=1e-6 * ref.front_area(100))
        self.assertAlmostEqual(cf.lam, rk.lam, places=10)
        self.assertAlmostEqual(cf.qinj * 3600, fastmodel.flowrate, places=6)

        (xinj, yinj, _, _), = cf.inj_lines
        (xprod, yprod, _, _), = cf.prod_lines
        self.check_gringarten_sauty(cf, xinj, yinj, xprod, yprod)

        # comparison with the legacy grid based Runge-Kutta cold front (coldfront.py)
        rk_pol = Polygon(rk.result)
        dgk_pol = cf.fronts[simyears]
        area_rel = abs(rk_pol.area - dgk_pol.area) / dgk_pol.area
        rk_ext = _axis_extent(rk_pol, xinj, xprod)
        dgk_ext = _axis_extent(dgk_pol, xinj, xprod)
        sym_diff = rk_pol.symmetric_difference(dgk_pol).area / dgk_pol.area
        print(f"RK grid vs DGK at {simyears} years: area {rk_pol.area:.4g} vs {dgk_pol.area:.4g} m2 "
              f"(rel. diff {area_rel:.2%}), axis extent towards producer {rk_ext[0]:.1f} vs {dgk_ext[0]:.1f} m, "
              f"away {rk_ext[1]:.1f} vs {dgk_ext[1]:.1f} m, symmetric difference {sym_diff:.2%}")
        self.assertLess(area_rel, 0.05)
        self.assertLess(sym_diff, 0.10)

        # plot DGK fronts, the Gringarten & Sauty isochrones and the RK grid front
        fig, ax = plt.subplots()
        cf.plot_coldfront(ax=ax)
        b = dgk_pol.bounds
        pad = 300
        gx, gy = np.meshgrid(np.linspace(min(b[0], xprod) - pad, b[2] + pad, 400),
                             np.linspace(b[1] - pad, b[3] + pad, 400))
        tof = gringarten_sauty_tof(gx, gy, xinj, yinj, xprod, yprod, cf.H, cf.qinj, cf.lam) / cf.sec_per_year
        ax.contour(gx, gy, tof, levels=cf.times, colors='cyan', linewidths=0.8, linestyles='dashed', zorder=5)
        ax.plot([], [], color='cyan', linestyle='dashed', label='Gringarten & Sauty')
        xy = np.vstack([rk.result, rk.result[:1]])
        ax.plot(xy[:, 0], xy[:, 1], color='green', linewidth=1, linestyle='dotted',
                label=f'RK grid {simyears} years', zorder=6)
        ax.legend(fontsize='x-small', loc='upper left', bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0)
        ax.set_title(f"Thermal front DGK vs Gringarten & Sauty: {fastmodel.flowrate:.0f} m3/h, "
                     f"breakthrough {cf.breakthrough_years:.1f} years", fontsize='small')
        os.makedirs(outdir, exist_ok=True)
        fig.savefig(os.path.join(outdir, 'dc1dwell_skin0_coldfront_dgk.png'), dpi=300, bbox_inches='tight')
        plt.close(fig)


if __name__ == '__main__':
    unittest.main()
