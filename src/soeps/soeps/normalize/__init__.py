from hashlib import sha256
from re import I
from typing import Optional, Tuple
import numpy as np

import numpy.typing as npt
import scipy


rs = np.random.RandomState(42)


def calc_sf(
        Y: np.ma.MaskedArray,
        grouping: Optional[dict]=None,
        q: Tuple[float, float]=(0.05, 0.55),
        max_iter: int=50,
    ) -> Tuple[np.ma.MaskedArray, np.ma.MaskedArray, npt.NDArray, int]:
    """
    Calculate scaling factors of samples (columns in `Y`) that uses low-variance rows

    `Y`: numpy.ma.MaskedArray

    `grouping` can be None (all samples are treated as replicates) or a dict where keys are ignored and values are iterables of column indices, indicating replicates of the same condition
    
    `q` indicates the quantiles which are considered in the "in-set" (set of genes used to normalize)
    """

    if grouping is None:
        grouping = {
            i: [i]
            for i in range(Y.shape[1])
        }

    # First, perform a naive scaling
    offsets = np.array([
        np.median(v.compressed())
        for v in Y.T
    ])
    stds = np.array([
        np.std(v.compressed(), ddof=1)
        for v in Y.T
    ])
    
    # hold onto "naive scaling" to return later
    Ycn = (Y - offsets) / stds

    # define the normalizing set of genes
    normset = np.ones(len(Y), dtype="bool")
    # for the purpose of cycle detection, track which "sets of normalizing genes" have been used before
    def hash_array(a: npt.NDArray):
        csum = sha256()
        csum.update(a.tobytes())
        return csum.digest()
    seen_sets = set()
    seen_sets.add(hash_array(normset))
    
    # iterate a few cycles
    Yc = Ycn.copy()
    for iiter in range(max_iter):
        offsets = np.array([
            np.median(v[normset].compressed())
            for v in Yc.T
        ])
        stds = np.array([
            np.std(v[normset].compressed(), ddof=1)
            for v in Yc.T
        ])
        # (re)do the scaling
        Yc = (Yc - offsets) / stds
        
        # calculate the variance per gene
        Yv = np.array([
            Yc[:, idxs].mean(axis=1)
            for _, idxs in sorted(grouping.items())
        ]).var(axis=0, ddof=1)
        
        assert len(Yv) == Y.shape[0]
        assert len(Yv) == len(normset)

        # use lowest variance genes are normalizing set
        normset = (
            (Yv >= np.quantile(Yv, q[0]))
            & (Yv < np.quantile(Yv, q[1]))
        )
        h = hash_array(normset)
        if h in seen_sets:
            break
        seen_sets.add(h)

    # TODO: probably some geometric-mean centering last step should be done
    # so that intensities center around 0 (for the "average sample")

    return (Yc, Ycn, normset, iiter)


def calc_hurdle_fits(
        Y: np.ma.MaskedArray,
        grouping: Optional[dict]=None,
        q: Tuple[float, float]=(0.0, 0.8),
        nbins: int=30,
) -> Tuple[dict, npt.NDArray, dict]:
    """
    *Especially evident with OOPS data: not all proteins will be detected evenly across conditions! by biology, not just "missingness" due to technical reasons!*
    *Can a Chi2 metric help identify a "stable" set of core proteins?*
    """
    if grouping is None:
        grouping = {None: list(range(Y.shape[1]))}

    MChi = np.array([
        (~Y.mask)[:, idxs].sum(axis=1)
        for k, idxs in sorted(grouping.items())
    ]).T

    # marginals
    p0 = MChi.sum(axis=0) / MChi.sum()
    p1 = MChi.sum(axis=1) / MChi.sum()
    # "expected"
    E = MChi.sum() * np.outer(p1, p0)
    assert np.isclose(E.sum(), MChi.sum())
    # Chi2 metric
    MChi_s = np.nan_to_num(((MChi - E) ** 2) / E).sum(axis=1)

    w_non_variable_present_genes = (
        (MChi_s >= np.quantile(MChi_s, q[0]))
        & (MChi_s < np.quantile(MChi_s, q[1]))
    )
    # Need to deal with discretization effects (in nr of samples)
    # causing w_non_variable_present_genes.sum() to not be precisely proportional to (q[1] - q[0])
    while True:
        _n_delta = int(w_non_variable_present_genes.size * (q[1] - q[0]) - w_non_variable_present_genes.sum())
        if _n_delta == 0:
            break
        if _n_delta > 0:
            w_non_variable_present_genes[rs.permutation(w_non_variable_present_genes.size)[:_n_delta]] = True
        else:
            w_non_variable_present_genes[rs.permutation(w_non_variable_present_genes.size)[:_n_delta]] = False
        
        w_non_variable_present_genes[Y.mask.all(axis=1)] = False

    assert w_non_variable_present_genes.any()
    assert w_non_variable_present_genes.mean() < 1.0
    assert w_non_variable_present_genes.mean() > 0.0
    assert not Y[w_non_variable_present_genes].mean(axis=1).mask.any()

    # Perform sigmoid curve fit
    fits = {}

    # Define quantiles on (mean) expression axis 
    _x: npt.NDArray = np.quantile(
        Y[w_non_variable_present_genes].mean(axis=1).filled(np.nan),
        np.linspace(0, 1, nbins + 1, endpoint=False),
    )
    # interpolate x coords:
    _xdata = (_x[:-1] + _x[1:]) / 2
    _ydatas = dict()

    for k, idxs in sorted(grouping.items()):
        # get average levels in this condition
        m = Y[w_non_variable_present_genes][:, idxs].mean(axis=1)
        # project onto x-axis
        vw = np.digitize(m, _x, right=False)
            
        # handle cases where all replicates in this condition have missing data
        w = ~m.mask

        for isample in idxs:
            # calculate "missingness" for each quantile (defined by xaxis above)
            _ydata = np.array([
                Y.mask[w_non_variable_present_genes][:, isample][
                    w & (vw == (ibin + 1))
                ].mean()
                for ibin in np.arange(nbins)
            ])
            _ydatas[isample] = _ydata

            # let scipy run the curve fit
            popt, pcov = scipy.optimize.curve_fit(
                scipy.stats.logistic.sf,
                _xdata[1:],
                _ydata[1:],
                p0=(0., 1.),
                # TODO: better heuristics?
                bounds=([-7., 1/7.], [7., 7.]),
                maxfev=100_000,
            )
            fits[isample] = popt

    assert len(fits) == Y.shape[1]
    return (fits, _xdata, _ydatas)


__all__ = ["calc_sf", "calc_hurdle_fits"]
