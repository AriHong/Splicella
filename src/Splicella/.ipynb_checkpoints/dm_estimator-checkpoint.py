import pandas as pd
import numpy as np
import anndata
import scanpy as sc
from tqdm import tqdm

from scipy import sparse
from scipy.special import gammaln
from scipy.optimize import minimize

class CellTypeDMEstimator:
    """
    Estimate celltype-specific Dirichlet-Multinomial alpha parameters
    for multi-isoform genes from an AnnData object.

    Expected:
    - adata: cell x isoform matrix
    - adata.obs[celltype_col]: cell type labels
    - adata.var[gene_col]: gene ID for each isoform

    Output:
    - alpha_layer: shape (n_celltype, n_isoform)
    """

    def __init__(
        self,
        adata,
        celltype_col="celltype",
        gene_col="gene_name",
        layer="total_raw",
        min_total_count=5,
        min_cells_per_gene_celltype=5,
        vg_threshold=10,
        fill_value=0.0,
        maxiter=500,
        store_in_adata=True,
        alpha_layer_key="alpha_layer",
        alpha_celltypes_key="alpha_celltypes",
        alpha_gene_df_key="alpha_layer_gene_alpha_df",
    ):
        self.adata = adata
        self.celltype_col = celltype_col
        self.gene_col = gene_col
        self.layer = layer
        self.min_total_count = min_total_count
        self.min_cells_per_gene_celltype = min_cells_per_gene_celltype
        self.vg_threshold = vg_threshold
        self.fill_value = fill_value
        self.maxiter = maxiter
        self.store_in_adata = store_in_adata
        self.alpha_layer_key = alpha_layer_key
        self.alpha_celltypes_key = alpha_celltypes_key
        self.alpha_gene_df_key = alpha_gene_df_key

        self._validate_inputs()
        self._multiplegene()

        self.X = self._get_matrix()
        self.gene_names = self.adata.var[self.gene_col].astype(str).values
        self.celltypes = self.adata.obs[self.celltype_col].cat.categories.tolist()
        self.gene_to_isoidx = self.adata.var.groupby(self.gene_col, observed=False).indices

        self.alpha_layer = None
        self.gene_alpha_df = None

    def _validate_inputs(self):
        if self.celltype_col not in self.adata.obs.columns:
            raise ValueError(f"{self.celltype_col} not found in adata.obs")
        if self.gene_col not in self.adata.var.columns:
            raise ValueError(f"{self.gene_col} not found in adata.var")
            
    def _multiplegene(self):
        gene_iso_num = pd.DataFrame(
            np.unique(self.adata.var[self.gene_col], return_counts=True)
        ).T
        multiple_gene = gene_iso_num[gene_iso_num[1] >= 2][0]
        self.adata = self.adata[:, self.adata.var[self.gene_col].isin(multiple_gene)]


    def _get_matrix(self):
        X = self.adata.layers[self.layer] if self.layer is not None else self.adata.X
        if sparse.issparse(X):
            X = X.toarray()
        else:
            X = np.asarray(X)

        if X.shape[1] != self.adata.n_vars:
            raise ValueError("Expected cell x isoform matrix with n_vars columns")

        return X

    def _gene_detect_percent_df(self):
        import scanpy as sc

        genecount_agg = sc.get.aggregate(self.adata, by=self.gene_col, layer=self.layer,  func='count_nonzero', axis=1)
        genecount_agg = sc.get.aggregate(genecount_agg, by=self.celltype_col, layer='count_nonzero', func='count_nonzero')
        
        self.gene_detect_df = pd.DataFrame(genecount_agg.layers['count_nonzero'],
                                  index=genecount_agg.obs_names,
                                  columns=genecount_agg.var_names)
    
        self.gene_detect_percent_df = self.gene_detect_df.T*100/np.unique(self.adata.obs[self.celltype_col],
                                                                  return_counts=True)[1]
        

    @staticmethod
    def _fit_dirichlet_multinomial_mle(counts, maxiter=500, init=None,
                                      alpha_min=1e-4, alpha_max=1e4):
        """
        counts: (n_samples, K) nonnegative matrix
        returns alpha_hat, optimizer_result
        """
        X = np.asarray(counts, dtype=float)

        if X.ndim != 2:
            raise ValueError("counts must be 2D")
        if np.any(X < 0):
            raise ValueError("counts must be nonnegative")
        if X.shape[1] < 2:
            raise ValueError("Need at least 2 isoforms")

        N = X.sum(axis=1)
        keep = N > 0
        X = X[keep]
        N = N[keep]

        if X.shape[0] == 0:
            raise ValueError("No nonzero-count samples")

        n, K = X.shape

        if init is None:
            init = np.full(K, fill_value=1.0)

        log_alpha_min = np.log(alpha_min)
        log_alpha_max = np.log(alpha_max)

        def neg_loglik(log_alpha):
            log_alpha = np.clip(log_alpha, log_alpha_min, log_alpha_max)
            alpha = np.exp(log_alpha)
            alpha0 = alpha.sum()

            ll = np.sum(gammaln(alpha0) - gammaln(N + alpha0))
            ll += np.sum(gammaln(X + alpha), axis=1).sum()
            ll -= n * np.sum(gammaln(alpha))

            if not np.isfinite(ll):
                return 1e100

            
            return -ll

        res = minimize(
            neg_loglik,
            x0=np.log(init),
            method="L-BFGS-B",
            options={"maxiter": maxiter},
        )

        alpha_hat = np.exp(res.x)
        return alpha_hat, res

    def fit(self, return_gene_alpha_df=True):
        """
        Run estimation and optionally store outputs in adata.uns.

        Returns
        -------
        self
        """
        n_celltype = len(self.celltypes)
        n_isoform = self.adata.n_vars

        alpha_layer = np.full(
            (n_celltype, n_isoform),
            self.fill_value,
            dtype=float,
        )

        rows = []

        celltype_values = self.adata.obs[self.celltype_col].astype(str).values

        for ct_idx, ct in enumerate(self.celltypes):
            cell_mask = celltype_values == ct
            if cell_mask.sum() == 0:
                continue

            X_ct = self.X[cell_mask, :]

            for gene, iso_idx in self.gene_to_isoidx.items():
                #if self.gene_detect_percent_df.loc[gene, ct] < self.vg_threshold:
                #    continue
                counts = X_ct[:, iso_idx]
                gene_total = counts.sum(axis=1)

                keep = gene_total >= self.min_total_count
                n_used = int(keep.sum())
                
                if n_used < self.min_cells_per_gene_celltype:
                    continue

                counts_use = counts[keep]

                try:
                    alpha_hat, opt = self._fit_dirichlet_multinomial_mle(
                        counts_use,
                        maxiter=self.maxiter,
                    )

                    alpha_layer[ct_idx, iso_idx] = alpha_hat

                    if return_gene_alpha_df:
                        for local_k, global_iso_idx in enumerate(iso_idx):
                            rows.append(
                                {
                                    "celltype": ct,
                                    "gene_id": gene,
                                    "isoform": self.adata.var_names[global_iso_idx],
                                    "isoform_idx": int(global_iso_idx),
                                    "alpha": float(alpha_hat[local_k]),
                                    "alpha_sum_gene": float(alpha_hat.sum()),
                                    "n_isoforms_gene": int(len(iso_idx)),
                                    "n_cells_used": n_used,
                                    "success": bool(opt.success),
                                }
                            )

                except Exception as e:
                    if return_gene_alpha_df:
                        for global_iso_idx in iso_idx:
                            rows.append(
                                {
                                    "celltype": ct,
                                    "gene_id": gene,
                                    "isoform": self.adata.var_names[global_iso_idx],
                                    "isoform_idx": int(global_iso_idx),
                                    "alpha": np.nan,
                                    "alpha_sum_gene": np.nan,
                                    "n_isoforms_gene": int(len(iso_idx)),
                                    "n_cells_used": n_used,
                                    "success": False,
                                    "error": str(e),
                                }
                            )

        self.alpha_layer = alpha_layer

        if return_gene_alpha_df:
            self.gene_alpha_df = pd.DataFrame(rows)
        else:
            self.gene_alpha_df = None

        if self.store_in_adata:
            self.adata.uns[self.alpha_layer_key] = self.alpha_layer.copy()
            self.adata.uns[self.alpha_celltypes_key] = np.array(
                self.celltypes, dtype=object
            )
            if self.gene_alpha_df is not None:
                self.adata.uns[self.alpha_gene_df_key] = self.gene_alpha_df

        return self

    def get_alpha_layer(self):
        if self.alpha_layer is None:
            raise ValueError("Call fit() first")
        return self.alpha_layer

    def get_celltypes(self):
        return self.celltypes

    def get_gene_alpha_df(self):
        if self.gene_alpha_df is None:
            raise ValueError("gene_alpha_df is not available. Run fit(return_gene_alpha_df=True)")
        return self.gene_alpha_df

    def get_alpha_as_dataframe(self):
        """
        Return alpha_layer as DataFrame:
        rows = celltypes, columns = isoforms
        """
        if self.alpha_layer is None:
            raise ValueError("Call fit() first")

        return pd.DataFrame(
            self.alpha_layer,
            index=self.celltypes,
            columns=self.adata.var_names,
        )



    
        