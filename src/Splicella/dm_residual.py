import numpy as np
import pandas as pd
import anndata
import scanpy as sc

from scipy import sparse
from scipy.special import gammaln
from scipy.optimize import minimize

import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

import warnings
warnings.simplefilter(action='ignore', category=FutureWarning)



def _to_dense(x):
    if sparse.issparse(x):
        return x.toarray()
    return np.asarray(x)

def get_dirimulti_residual(estimator, alpha_layer, adat, 
                           metacell=None, layer=None, estimator_from_meta=False):
    """
    Compute Dirichlet-multinomial expectation / variance / residual layers
    for each state (cell type) in estimator.celltypes.

    Parameters
    ----------
    estimator : CellTypeDirichletAlphaEstimator
        Fitted estimator object.
    alpha_layer : np.ndarray or None
        Shape (n_celltype, n_isoform), row order must match estimator.celltypes.
        If None, estimator.alpha_layer is used.
    adat : AnnData
        AnnData to evaluate residuals on.
    metacell : array-like or None
        Optional grouping vector for pseudobulk / metacell aggregation.

    Returns
    -------
    adat_ : AnnData
        Copy of input AnnData with added layers:
        - 'N'
        - f'Expect_{state}'
        - f'Var_{state}'
        - f'Residual_{state}'
    """

    def _get_matrix(adata_obj, layer_key=None):
        x = adata_obj.layers[layer_key] if layer_key is not None else adata_obj.X
        return x

    def _slice_to_dense(mat, col_idx):
        x = mat[:, col_idx]
        x = _to_dense(x)
        if x.ndim == 1:
            x = x[:, None]
        return x

    states = list(estimator.celltypes)
    gene_col = estimator.gene_col

    if alpha_layer is None:
        if estimator.alpha_layer is None:
            raise ValueError("alpha_layer is None and estimator.alpha_layer is not available. Run fit() first.")
        alpha_layer = estimator.alpha_layer

    alpha_layer = np.asarray(alpha_layer, dtype=float)

    if alpha_layer.shape[0] != len(states):
        raise ValueError(
            f"alpha_layer row mismatch: got {alpha_layer.shape[0]}, expected {len(states)} "
            f"(same order as estimator.celltypes)."
        )

    if alpha_layer.shape[1] != estimator.adata.n_vars:
        raise ValueError(
            f"alpha_layer column mismatch: got {alpha_layer.shape[1]}, expected {estimator.adata.n_vars} "
            f"(same order as estimator.adata.var_names)."
        )

    if gene_col not in adat.var.columns:
        raise ValueError(f"{gene_col!r} not found in adat.var")

    # ---- prepare working AnnData and input count layer ----
    if layer is None:
        layer = estimator.layer
        
    if metacell is None:
        adat_ = adat.copy()
        count_layer_key = layer
    else:
        if len(metacell) != adat.n_obs:
            raise ValueError("Length of metacell must equal adat.n_obs")

        adat_ = adat.copy()
        adat_.obs = adat_.obs.copy()
        adat_.obs["metacell"] = pd.Categorical(np.asarray(metacell))

        # scanpy.get.aggregate(..., func="sum") -> output layer name is 'sum'
        adat_ = sc.get.aggregate(
            adat_,
            by="metacell",
            layer=layer,
            func="sum",
        )
        count_layer_key = "sum"

    # sc.get.aggregate stores each aggregation result in a layer named by the
    # function, and uses the passed `layer` as the aggregation source, or `X`
    # if no layer is provided. :contentReference[oaicite:1]{index=1}
    counts_mat = _get_matrix(adat_, count_layer_key)

    # ---- align alpha_layer columns to current adat_.var_names ----
    ref_vars = pd.Index(estimator.adata.var_names)
    #if estimator_from_meta:
    #    adat_ = adat_[:, ref_vars]
    cur_vars = pd.Index(adat_.var_names)

    col_idx = ref_vars.get_indexer(cur_vars)

    if np.any(col_idx < 0):
        missing = cur_vars[col_idx < 0].tolist()
        preview = missing[:10]
        raise ValueError(
            "Some adat_.var_names are not present in estimator.adata.var_names. "
            f"Examples: {preview}"
        )

    alpha_aligned = alpha_layer[:, col_idx]

    # ---- gene -> isoform indices on current AnnData ----
    gene_to_isoidx_all = {
        gene: np.asarray(idx, dtype=int)
        for gene, idx in adat_.var.groupby(gene_col, observed=False).indices.items()
    }

    gene_to_isoidx_multi = {
        gene: idx
        for gene, idx in gene_to_isoidx_all.items()
        if len(idx) >= 2
    }

    # ---- N layer: for each isoform column, repeat the gene-level total count ----
    N_layer = np.zeros(adat_.shape, dtype=float)

    for gene, iso_idx in gene_to_isoidx_all.items():
        data = _slice_to_dense(counts_mat, iso_idx)   # shape: n_obs x n_iso_gene
        N = data.sum(axis=1, keepdims=True)           # shape: n_obs x 1
        N_layer[:, iso_idx] = N

    adat_.layers["N"] = N_layer

    # ---- state-specific residuals ----
    for state_idx, state in enumerate(states):
        expect_layer = np.full(adat_.shape, np.nan, dtype=float)
        var_layer = np.full(adat_.shape, np.nan, dtype=float)
        residual_layer = np.full(adat_.shape, np.nan, dtype=float)

        for gene, iso_idx in gene_to_isoidx_multi.items():
            data = _slice_to_dense(counts_mat, iso_idx)               # n_obs x K
            alpha = np.asarray(alpha_aligned[state_idx, iso_idx], dtype=float)  # K,

            # alpha not estimated / invalid -> skip
            if (not np.all(np.isfinite(alpha))) or np.any(alpha <= 0):
                continue

            alpha0 = alpha.sum()
            if not np.isfinite(alpha0) or alpha0 <= 0:
                continue

            p = alpha / alpha0                                        # K,
            N = N_layer[:, iso_idx]                                   # n_obs x K

            expect = N * p.reshape(1, -1)
            var = expect * (1.0 - p.reshape(1, -1)) * (N + alpha0) / (1.0 + alpha0)
            std = np.sqrt(var)

            with np.errstate(divide="ignore", invalid="ignore"):
                residual = (data - expect) / std

            residual[~np.isfinite(residual)] = np.nan

            expect_layer[:, iso_idx] = expect
            var_layer[:, iso_idx] = var
            residual_layer[:, iso_idx] = residual

        adat_.layers[f"Expect_{state}"] = expect_layer
        adat_.layers[f"Var_{state}"] = var_layer
        adat_.layers[f"Residual_{state}"] = residual_layer

    return adat_



def fit_isoform_residual_celltype_lm(
    adat_res,
    reference_state,
    celltype_col="celltype",
    gene_col="gene_name",
    residual_layer=None,
    count_layer="sum",
    N_layer="N",
    compare_states=None,
    min_gene_total=1,
    min_obs_per_group=3,
    fdr_alpha=0.05,
    min_delta_usage=0.05,
    robust_cov="HC3",
    store_uns=True,
    uns_prefix="isoform_residual_lm",
):
    """
    set reference celltype as control &
    fitting OLS of isoform residual ~ celltype for each isoform.

    Parameters
    ----------
    adat_res : AnnData
        get_dirimulti_residual result
    reference_state : str
        baseline  celltype
    celltype_col : str
        metacell celltype column of adat_res.obs
    gene_col : str
        gene ID column of adat_res.var
    residual_layer : str or None
        if None; "Residual_{reference_state}"
    count_layer : str
        usage count layer. "sum" for metacell
    N_layer : str
        gene total count layer ("N")
    compare_states : list or None
        comparing tcelltypes. if None, all except target celltype 
    min_gene_total : int
        filter for gene total count
    min_obs_per_group : int
        reference / target minimum number of cell
    fdr_alpha : float
        FDR threshold
    min_delta_usage : float
        average usage difference threshold
    robust_cov : str or None
        recommend "HC3". OLS SE if None.
    """

    if residual_layer is None:
        residual_layer = f"Residual_{reference_state}"

    if celltype_col not in adat_res.obs.columns:
        raise ValueError(f"{celltype_col!r} not found in adat_res.obs")
    if gene_col not in adat_res.var.columns:
        raise ValueError(f"{gene_col!r} not found in adat_res.var")
    if residual_layer not in adat_res.layers:
        raise ValueError(f"{residual_layer!r} not found in adat_res.layers")
    if count_layer not in adat_res.layers:
        raise ValueError(f"{count_layer!r} not found in adat_res.layers")
    if N_layer not in adat_res.layers:
        raise ValueError(f"{N_layer!r} not found in adat_res.layers")

    celltypes = adat_res.obs[celltype_col].astype(str)
    all_states = pd.Index(sorted(celltypes.unique().tolist()))

    if reference_state not in all_states:
        raise ValueError(f"reference_state={reference_state!r} not found in {celltype_col}")

    if compare_states is None:
        compare_states = [x for x in all_states if x != reference_state]
    else:
        compare_states = [x for x in compare_states if x != reference_state]

    if len(compare_states) == 0:
        raise ValueError("No target states to compare.")

    y_mat = _to_dense(adat_res.layers[residual_layer]).astype(float)
    count_mat = _to_dense(adat_res.layers[count_layer]).astype(float)
    N_mat = _to_dense(adat_res.layers[N_layer]).astype(float)

    if y_mat.shape != count_mat.shape or y_mat.shape != N_mat.shape:
        raise ValueError("residual/count/N layer shapes must match.")

    obs_keep = celltypes.isin([reference_state] + compare_states).values
    if obs_keep.sum() == 0:
        raise ValueError("No observations left after subsetting states.")

    results = []

    for j, isoform in enumerate(adat_res.var_names):
        gene_id = str(adat_res.var.iloc[j][gene_col])

        y = y_mat[:, j]
        x_count = count_mat[:, j]
        gene_total = N_mat[:, j]

        usage = np.full_like(y, np.nan, dtype=float)
        valid_N = gene_total > 0
        usage[valid_N] = x_count[valid_N] / gene_total[valid_N]

        df = pd.DataFrame({
            "y": y,
            "usage": usage,
            "gene_total": gene_total,
            "celltype": celltypes.values,
        })

        df = df.loc[
            obs_keep
            & np.isfinite(df["y"]).values
            & np.isfinite(df["usage"]).values
            & (df["gene_total"].values >= min_gene_total)
        ].copy()

        if df.empty:
            continue

        # reference + target state
        vc = df["celltype"].value_counts()
        usable_targets = [
            s for s in compare_states
            if vc.get(reference_state, 0) >= min_obs_per_group
            and vc.get(s, 0) >= min_obs_per_group
        ]
        if len(usable_targets) == 0:
            continue

        model_states = [reference_state] + usable_targets
        df = df[df["celltype"].isin(model_states)].copy()

        cat = pd.Categorical(df["celltype"], categories=model_states, ordered=True)
        X = pd.get_dummies(cat, drop_first=True, dtype=float)
        X = sm.add_constant(X, has_constant="add")


        if X.shape[0] <= X.shape[1]:
            continue

        model = sm.OLS(df["y"].astype(float).values, X.values)
        if robust_cov is None:
            fit = model.fit()
        else:
            fit = model.fit(cov_type=robust_cov)

        coef_names = ["Intercept"] + list(X.columns[1:])
        coef_map = dict(zip(coef_names, fit.params))
        pval_map = dict(zip(coef_names, fit.pvalues))
        stderr_map = dict(zip(coef_names, fit.bse))

        ref_mask = df["celltype"].values == reference_state
        ref_mean_usage = float(df.loc[ref_mask, "usage"].mean())
        n_ref = int(ref_mask.sum())

        for target_state in usable_targets:
            tar_mask = df["celltype"].values == target_state
            n_tar = int(tar_mask.sum())

            if target_state not in coef_map:
                continue

            target_mean_usage = float(df.loc[tar_mask, "usage"].mean())
            delta_usage = target_mean_usage - ref_mean_usage

            results.append({
                "reference_state": reference_state,
                "target_state": target_state,
                gene_col: gene_id,
                "isoform": str(isoform),
                "isoform_idx": int(j),
                "effect_estimate": float(coef_map[target_state]),   # residual difference
                "stderr": float(stderr_map[target_state]),
                "pvalue": float(pval_map[target_state]),
                "delta_usage": float(delta_usage),                  # avearge isoform usage difference
                "mean_usage_ref": ref_mean_usage,
                "mean_usage_target": target_mean_usage,
                "n_ref": n_ref,
                "n_target": n_tar,
                "n_total": int(df.shape[0]),
                "residual_layer": residual_layer,
                "count_layer": count_layer,
                "N_layer": N_layer,
            })

    isoform_df = pd.DataFrame(results)

    if isoform_df.empty:
        gene_df = pd.DataFrame(columns=[
            "reference_state", "target_state", gene_col,
            "n_isoforms_tested", "n_sig_isoforms", "gene_is_DIU",
            "min_qvalue", "max_abs_delta_usage",
            "top_isoform", "top_effect_estimate", "top_delta_usage"
        ])
        return isoform_df, gene_df

    # BH-FDR for each state
    isoform_df["qvalue"] = np.nan
    for state in isoform_df["target_state"].unique():
        mask = isoform_df["target_state"] == state
        isoform_df.loc[mask, "qvalue"] = multipletests(
            isoform_df.loc[mask, "pvalue"].values,
            method="fdr_bh"
        )[1]

    isoform_df["significant"] = (
        (isoform_df["qvalue"] <= fdr_alpha) &
        (isoform_df["delta_usage"].abs() >= min_delta_usage)
    )

    def _summarize_gene(g):
        idx = g["qvalue"].astype(float).idxmin()
        return pd.Series({
            "n_isoforms_tested": int(g["isoform"].nunique()),
            "n_sig_isoforms": int(g["significant"].sum()),
            "gene_is_DIU": bool(g["significant"].any()),
            "min_qvalue": float(g["qvalue"].min()),
            "max_abs_delta_usage": float(g["delta_usage"].abs().max()),
            "top_isoform": str(g.loc[idx, "isoform"]),
            "top_effect_estimate": float(g.loc[idx, "effect_estimate"]),
            "top_delta_usage": float(g.loc[idx, "delta_usage"]),
        })

    gene_df = (
        isoform_df
        .groupby(["reference_state", "target_state", gene_col], as_index=False)
        .apply(_summarize_gene)
        .reset_index(drop=True)
    )

    if store_uns:
        adat_res.uns[f"{uns_prefix}_isoform_df_{reference_state}"] = isoform_df
        adat_res.uns[f"{uns_prefix}_gene_df_{reference_state}"] = gene_df

    return isoform_df, gene_df
