import numpy as np
from matplotlib import pyplot as plt
import colorcet as cc
from formulaic import Formula, ModelMatrix
from formulaic.transforms.contrasts import C, TreatmentContrasts
import pandas as pd
import pymc as pm


# TODO: break into submodels?


def setup_model_matrix(sample_subset, formula_str=None) -> ModelMatrix:
    C_cl = C(sample_subset["crosslinked"], TreatmentContrasts(base='no'))
    C_torin = C(sample_subset["torin"], TreatmentContrasts(base='no'))
    C_act = C(sample_subset['activated'], TreatmentContrasts(base='no'))
    C_libtype = C(sample_subset['library_type'], TreatmentContrasts(base='fullproteome'))
    C_batch = C(sample_subset['batch'], TreatmentContrasts(base='batch_2022_DDA'))

    if formula_str is None:
        formula_str = '~ 0 + C_batch * C_libtype * C_crosslinked * C_activated * C_torin'
    
    model_formula = Formula(formula_str)
    model_matrix = model_formula.get_model_matrix(
        sample_subset,
        context={"C_batch": C_batch, "C_libtype": C_libtype, "C_crosslinked": C_cl, "C_activated": C_act, "C_torin": C_torin},
        ensure_full_rank=True
    )

    return model_matrix


def plot_model_matrix(model_matrix: ModelMatrix, sample_subset: pd.DataFrame, ax=None):
    if ax is None:
        ax = plt.gca()

    M = np.asarray(model_matrix)

    ax.pcolormesh(
        M,
        vmin=-1 * max(abs(M.ravel())), vmax=max(abs(M.ravel())),
        cmap=cc.cm.bkr,
        lw=1., edgecolor='black',
    )

    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xticks(np.arange(M.shape[1]) + 0.5)
    ax.set_xticklabels(model_matrix.model_spec.column_names, rotation=90, ha="center", va="top")
    ax.set_yticks(np.arange(M.shape[0]) + 0.5)
    ax.set_yticklabels(sample_subset['sample_name'], ha="right")

    return ax


def setup_pymc_model(sample_names, tau_hat, offsets, scales, hurdle_offsets, hurdle_scales, model_matrix):
    M = np.asarray(model_matrix)
    assert (M[:, 0] == 1.).all(), "Model assumes an intercept in the first column"

    V = np.power(10., offsets)  # dummy data
    coords = {
        "coef": model_matrix.model_spec.column_names,
        "samples": sample_names,
    }
    with pm.Model(check_bounds=False, coords=coords) as mdl:
        # single-gene data
        data = pm.MutableData("data", V, dims=("samples", ))
        
        # TODO: gene-wise dispersions? GP?
        # TODO: is copying to ConstantData really necessary? Warning messages (about caching) persist anyway
        M = pm.ConstantData("M", M, dims=("samples", "coef"))

        # latent abundance part
        # break apart into intercept (modeled as Normal) and coefficients (modeled as Laplace)
        latent_abundance = pm.Deterministic("A", pm.math.concatenate([
            pm.Normal("A_intercept", 0., 1., shape=(1, )),
            pm.Laplace("A_coeffs", 0., 0.5, shape=(M.shape[1] - 1, ))
        ], axis=0), dims=("coef", ))

        S = pm.Deterministic("S", (latent_abundance * M).sum(axis=1))

        # Yeh but what if we take tau and psi as distributions??
        psi = pm.Deterministic(
            "psi",
            pm.math.clip(pm.invlogit(
                hurdle_scales * (S - hurdle_offsets)
            ), 1e-4, 1. - 1e-4),
        )

        # lognormal abundance part
        obs = pm.HurdleLogNormal(
            "obs",
            mu=pm.Deterministic("mu", np.log(10) * (offsets + scales * S)),
            tau=pm.Gamma("tau", mu=pm.ConstantData("tau_l", (1e-6 + tau_hat)), sigma=1.),
            psi=psi,
            observed=data,
        )

    return mdl


__all__ = ['setup_model_matrix', 'plot_model_matrix', 'setup_pymc_model']
