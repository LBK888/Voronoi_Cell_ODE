def get_default_ode():
    """The manuscript's soluble Delta model; the same text as templates 3 and 5."""
    return '''import numpy as np
from scipy.spatial import Voronoi


def contact_pairs(cell_positions, max_length):
    """Cell pairs that share a finite Voronoi edge, and the edge lengths.
    Edges longer than max_length are not counted as contacts."""
    vor = Voronoi(cell_positions)
    pairs = vor.ridge_points
    ridges = np.asarray(vor.ridge_vertices)
    finite = (ridges >= 0).all(1)
    length = np.linalg.norm(vor.vertices[ridges[finite, 0]] - vor.vertices[ridges[finite, 1]], axis=1)
    pairs = pairs[finite]
    if max_length is not None:
        short = length <= max_length
        pairs = pairs[short]
        length = length[short]
    return pairs, length


def ode(Y, t, params, cell_positions):
    """Soluble Delta model, Eqs. (6)-(8).  Y columns: membrane Delta, repressor, soluble Delta.
    Dbar: contact-length-weighted mean membrane Delta of the neighbours (Eq. 6);
    Sbar: Gaussian-weighted mean soluble Delta (length scale sigma_diff_sD);
    subtraction rule: input = max(0, Dbar - K*Sbar); division rule: input = Dbar / (1 + K*Sbar);
    DAPT_inhibition scales repressor production by (1 - q) (Eq. 8).
    isolated_cells: 'hold' (the manuscript runs) keeps a cell without an eligible contact
    constant for the step; 'zero_input' updates it with zero contact input.
    noise_ref_dT: the degradation noise has its configured amplitude at this step size and
    scales with sqrt(noise_ref_dT / dT) otherwise, so its variance per unit time does not
    depend on dT (Euler-Maruyama).  None draws the same amplitude at every step size."""
    p = params
    n = len(Y)
    D, R, S = Y[:, 0], Y[:, 1], Y[:, 2]
    pairs, w = contact_pairs(cell_positions, p['contact_max_length'])
    W = np.bincount(pairs[:, 0], w, n) + np.bincount(pairs[:, 1], w, n)
    num = np.bincount(pairs[:, 0], w * D[pairs[:, 1]], n) + np.bincount(pairs[:, 1], w * D[pairs[:, 0]], n)
    eligible = np.bincount(pairs.ravel(), minlength=n) > 0
    Dbar = np.where(eligible, num / np.where(W > 0, W, 1), 0.0)
    if p['KsD_inhib'] != 0 and np.any(S):
        dx = cell_positions[:, None, 0] - cell_positions[None, :, 0]
        dy = cell_positions[:, None, 1] - cell_positions[None, :, 1]
        g = np.exp(-(dx * dx + dy * dy) / (2 * p['sigma_diff_sD'] ** 2))
        Sbar = (g @ S) / g.sum(1)
    else:
        Sbar = np.zeros(n)
    KS = p['KsD_inhib'] * Sbar
    if p['inhibition_rule'] == 'subtraction':
        I = np.maximum(0, Dbar - KS)
    elif p['inhibition_rule'] == 'division':
        I = Dbar / (1 + KS)
    else:
        raise ValueError("inhibition_rule must be 'subtraction' or 'division'")
    P = p['betaD'] / (1 + R ** p['h'])
    isolated = p.get('isolated_cells', 'hold')
    if isolated not in ('hold', 'zero_input'):
        raise ValueError("isolated_cells must be 'hold' or 'zero_input'")
    hold = isolated == 'hold'
    active = eligible if hold else np.ones(n, dtype=bool)
    xi = np.zeros(n)
    xi[active] = np.random.randn(int(active.sum()))         # degradation noise, one draw per updated cell
    if p.get('noise_ref_dT'):
        xi = xi * np.sqrt(p['noise_ref_dT'] / p['dT'])
    dD = p['nu'] * (1 - p['sD_ratio']) * P - (1 + p['Dgr_Noise'] * (xi - 0.5)) * D
    dR = (1 - p['DAPT_inhibition']) * p['betaR'] * I ** p['m'] / (1 + I ** p['m']) - R
    dS = p['nu'] * p['sD_ratio'] * P - p['KsD_Dgr'] * S
    dY = np.zeros_like(Y)
    dY[:, 0] = dD
    dY[:, 1] = dR
    dY[:, 2] = dS
    if hold:
        dY[~eligible] = 0
    Y_new = np.clip(Y + dY * p['dT'], 0, None)                  # concentrations stay non-negative
    return (Y_new - Y) / p['dT']
'''
