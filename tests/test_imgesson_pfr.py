"""The imgesson regularization must keep suppressing the private flux region.

`Tokamak.psin_grid` mirrors the private flux region to psin > 1 so that psin > 1 means
"outside the plasma" everywhere. `generate_aniso_imgesson` instead works in the poloidal
flux itself and finds the private flux region as the pixels with rho < 1 below (or above)
the separatrix, so the mirrored field makes that region empty and switches the 10**pfx_weight
penalty off -- on DIII-D bolometers that let the divertor radiation smear through the
private flux region. The regularization therefore reads rho_pol with the private flux
region left below 1 (annulus.get_rho_pol_field_mat).
"""
import numpy as np
import pytest

from synthetic import Equilibrium
from pytomo.tokamak import Tokamak
from pytomo.core.equilibrium import FluxEquilibrium
from pytomo.core.annulus import get_rho_pol_field_mat
from pytomo.core.mat_deriv_B import get_coord, generate_aniso_imgesson


class _DivertedTok:
    """The little of a Tokamak that the flux field needs: a lower single null."""
    xmin, xmax, ymin, ymax, nx, ny = 0.95, 2.45, -1.3, 1.3, 80, 120
    radial_coordinate = 'rho_pol'
    load_equilibrium = None          # marks a machine with a flux matrix
    _shift = Tokamak._shift
    psin_grid = Tokamak.psin_grid

    def __init__(self):
        self.eq = Equilibrium(xpoint=(1.35, -1.00))
        R = np.linspace(0.9, 2.5, 161)
        Z = np.linspace(-1.35, 1.35, 271)
        psin = self.eq.psin(*np.meshgrid(R, Z, indexing='ij'), raw=True)
        Rm, Zm = self.eq.magnetic_axis
        self.equilibrium = FluxEquilibrium([0., 1.], R, Z, np.array([psin, psin]),
                                           [Rm] * 2, [Zm] * 2)


@pytest.fixture(scope='module')
def tok():
    return _DivertedTok()


def test_psin_grid_mirror_pfr(tok):
    """The private flux region is below 1 only without the mirroring."""
    mirrored = tok.psin_grid(0.5, mirror_pfr=True)
    raw = tok.psin_grid(0.5, mirror_pfr=False)
    assert mirrored.shape == raw.shape == (tok.ny, tok.nx)
    # the two differ only where the mirroring acted, and there raw < 1 < mirrored
    pfr = mirrored != raw
    assert pfr.sum() > 20, 'no private flux region found in the test equilibrium'
    assert np.all(raw[pfr] < 1) and np.all(mirrored[pfr] > 1)
    assert np.allclose(raw[~pfr], mirrored[~pfr], equal_nan=True)


def test_imgesson_suppresses_the_private_flux_region(tok):
    """The 10**pfx_weight penalty covers the private flux region, as before the flux
    matrix replaced the fitted surfaces."""
    coord = get_coord(tok)
    rho = get_rho_pol_field_mat(tok, 0.5)
    BdMat = np.float64(rho.flatten('F') > 1)
    pfx_weight = 4
    B, W = generate_aniso_imgesson(coord, rho, BdMat, danis=4, pfx_weight=pfx_weight)
    w = W.diagonal().reshape(tok.ny, tok.nx, order='F')

    mirrored_psin = tok.psin_grid(0.5, mirror_pfr=True)
    pfr = mirrored_psin != tok.psin_grid(0.5, mirror_pfr=False)   # the private flux region
    assert w[pfr].max() > 10 ** (pfx_weight - 1), 'private flux region is not suppressed'
    assert (w[pfr] > 1).sum() > 20

    # and the confined plasma is left alone
    above_xpoint = coord.ygrid > tok.eq.xpoint[1]
    assert np.all(w[above_xpoint][rho[above_xpoint] < 0.9] < 1e-6)

    # the mirrored field (psin > 1 in the private flux region) switches the penalty off
    # there: only the far-SOL term is left, orders of magnitude weaker
    mirrored = np.sqrt(np.maximum(mirrored_psin, 0))
    mirrored[np.isnan(mirrored)] = np.nanmax(mirrored)
    _, W_mirrored = generate_aniso_imgesson(coord, mirrored, BdMat, danis=4, pfx_weight=pfx_weight)
    w_mirrored = W_mirrored.diagonal().reshape(tok.ny, tok.nx, order='F')
    assert w_mirrored[pfr].sum() < w[pfr].sum() / 10
