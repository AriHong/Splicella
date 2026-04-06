
from dataclasses import dataclass, asdict
from typing import Dict, List, Tuple, Optional, Sequence
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import chi2_contingency, dirichlet
from scipy.special import expit
import anndata as ad


# =========================================================
# Configuration
# =========================================================

@dataclass
class SimulationConfig:
    # Global
    seed: int = 123
    n_genes: int = 2000
    celltypes: Tuple[str, ...] = ("A", "B")
    n_cells_per_type: Dict[str, int] = None

    # Gene / isoform structure
    k_choices: Tuple[int, ...] = (2, 3, 5, 8)
    k_probs: Tuple[float, ...] = (0.35, 0.30, 0.20, 0.15)

    # Library / gene-total count
    libsize_logmean: float = 9.0
    libsize_logsd: float = 0.45

    gene_baseline_logmean: float = -5.0
    gene_baseline_logsd: float = 1.0

    # NB/Gamma-Poisson overdispersion for gene totals
    # Var(Y) = mu + mu^2 / theta_gene
    theta_gene: float = 5.0

    # Isoform DM concentration
    # alpha = conc * p, lower => more overdispersed isoform usage
    dm_concentration_mean: float = 30.0
    dm_concentration_sd: float = 8.0

    # Dropout
    gene_dropout_intercept: float = -1.4
    gene_dropout_slope: float = 1.25
    isoform_dropout_base: float = 0.02
    isoform_dropout_sparse_bonus: float = 0.15

    # DIU signal
    prop_diu_genes: float = 0.10
    diu_effect_size: str = "medium"   # small / medium / large
    diu_celltype: str = "B"

    # DEG signal
    prop_deg_genes: float = 0.00
    deg_effect_size: str = "medium"   # small / medium / large
    deg_celltype: str = "B"
    allow_deg_diu_overlap: bool = True

    # Within-celltype heterogeneity
    heterogeneity_mix_prob: float = 0.25
    heterogeneity_effect_scale: float = 0.10

    # Scenario name
    scenario: str = "null"

    def __post_init__(self):
        if self.n_cells_per_type is None:
            self.n_cells_per_type = {"A": 600, "B": 150}


# =========================================================
# Random utilities
# =========================================================

def get_rng(seed: int) -> np.random.Generator:
    return np.random.default_rng(seed)


def sample_lognormal(rng: np.random.Generator, mean_log: float, sd_log: float, size):
    return rng.lognormal(mean=mean_log, sigma=sd_log, size=size)


def gamma_poisson_nb(
    rng: np.random.Generator,
    mu: np.ndarray,
    theta: float,
) -> np.ndarray:
    """
    Gamma-Poisson mixture for NB:
      Var(Y) = mu + mu^2 / theta
    """
    if theta <= 0:
        raise ValueError("theta must be > 0")

    shape = theta
    scale = mu / theta
    lam = rng.gamma(shape=shape, scale=scale)
    return rng.poisson(lam)


def softmax(x: np.ndarray, axis: int = -1) -> np.ndarray:
    z = x - np.max(x, axis=axis, keepdims=True)
    e = np.exp(z)
    return e / e.sum(axis=axis, keepdims=True)


def clr_shift_props(
    p: np.ndarray,
    delta: np.ndarray,
) -> np.ndarray:
    """
    Composition shift in log scale:
    new_p ∝ p * exp(delta), sum to 1
    """
    q = p * np.exp(delta)
    q = q / q.sum()
    return q


# =========================================================
# Gene / isoform catalog
# =========================================================

def make_gene_catalog(cfg: SimulationConfig, rng: np.random.Generator) -> pd.DataFrame:
    gene_ids = [f"G{i:05d}" for i in range(cfg.n_genes)]
    K = rng.choice(cfg.k_choices, size=cfg.n_genes, p=cfg.k_probs)

    baseline_expr = rng.normal(cfg.gene_baseline_logmean, cfg.gene_baseline_logsd, size=cfg.n_genes)
    dm_conc = np.clip(
        rng.normal(cfg.dm_concentration_mean, cfg.dm_concentration_sd, size=cfg.n_genes),
        2.0,
        None
    )

    df = pd.DataFrame({
        "gene_name": gene_ids,
        "K": K,
        "baseline_log_expr": baseline_expr,
        "dm_concentration": dm_conc,
    })
    return df


def make_isoform_table(
    gene_df: pd.DataFrame,
    cfg: SimulationConfig,
    rng: np.random.Generator
) -> Tuple[pd.DataFrame, Dict[str, np.ndarray], Dict[str, np.ndarray]]:
    """
    Returns
    -------
    var_df:
      isoform-level metadata
    base_props:
      gene_name -> baseline isoform proportion vector
    alt_props:
      gene_name -> scenario-adjusted B-celltype proportions (or scenario-specific)
    """
    rows = []
    base_props = {}
    alt_props = {}

    for _, row in gene_df.iterrows():
        gene_id = row["gene_name"]
        k = int(row["K"])

        # baseline proportions: moderately uneven but not degenerate
        alpha0 = rng.uniform(0.8, 3.5, size=k)
        p0 = rng.dirichlet(alpha0)
        base_props[gene_id] = p0.copy()

        for j in range(k):
            rows.append({
                "gene_name": gene_id,
                "isoform_id": f"{gene_id}_I{j+1}",
                "isoform_index_within_gene": j,
                "K": k,
            })

        alt_props[gene_id] = p0.copy()

    var_df = pd.DataFrame(rows)
    var_df.index = var_df["isoform_id"].values
    return var_df, base_props, alt_props


# =========================================================
# Scenario truth generation
# =========================================================

import numpy as np


def diu_effect_size_to_shift(effect_size: str) -> float:
    table = {
        "small": 0.35,
        "medium": 0.75,
        "large": 1.25,
    }
    if effect_size not in table:
        raise ValueError(f"Unknown diu_effect_size: {effect_size}")
    return table[effect_size]


def deg_effect_size_to_logfc(effect_size: str) -> float:
    table = {
        "small": np.log(1.25),
        "medium": np.log(1.50),
        "large": np.log(2.00),
    }
    if effect_size not in table:
        raise ValueError(f"Unknown deg_effect_size: {effect_size}")
    return table[effect_size]

def assign_gene_truth(
    gene_df: pd.DataFrame,
    cfg: SimulationConfig,
    rng: np.random.Generator
) -> pd.DataFrame:
    """
    Assign gene-level truth for DIU and DEG independently.
    """
    gene_df = gene_df.copy()
    n_genes = gene_df.shape[0]

    gene_df["is_diu"] = False
    gene_df["is_deg"] = False
    gene_df["diu_effect_size"] = cfg.diu_effect_size
    gene_df["deg_effect_size"] = cfg.deg_effect_size

    # DIU genes
    n_diu = int(np.floor(n_genes * cfg.prop_diu_genes))
    if n_diu > 0:
        diu_idx = rng.choice(n_genes, size=n_diu, replace=False)
        gene_df.loc[diu_idx, "is_diu"] = True
    else:
        diu_idx = np.array([], dtype=int)

    # DEG genes
    n_deg = int(np.floor(n_genes * cfg.prop_deg_genes))
    if n_deg > 0:
        if cfg.allow_deg_diu_overlap:
            deg_idx = rng.choice(n_genes, size=n_deg, replace=False)
        else:
            candidates = np.setdiff1d(np.arange(n_genes), diu_idx)
            n_deg = min(n_deg, len(candidates))
            deg_idx = rng.choice(candidates, size=n_deg, replace=False)
        gene_df.loc[deg_idx, "is_deg"] = True

    return gene_df

def build_scenario_props(
    gene_df: pd.DataFrame,
    base_props: Dict[str, np.ndarray],
    cfg: SimulationConfig,
    rng: np.random.Generator
) -> Dict[str, Dict[str, np.ndarray]]:
    """
    Returns nested dict:
        scenario_props[celltype][gene_name] = proportion vector
    """
    scenario_props = {
        ct: {g: p.copy() for g, p in base_props.items()}
        for ct in cfg.celltypes
    }

    if cfg.scenario == "null":
        return scenario_props

    if cfg.scenario in ("power", "heterogeneity", "isoform_fairness", "diu_deg_mixed"):
        mag = diu_effect_size_to_shift(cfg.diu_effect_size)

        for _, row in gene_df.iterrows():
            gene_id = row["gene_name"]
            is_diu = bool(row["is_diu"])
            p0 = base_props[gene_id].copy()
            k = len(p0)

            if not is_diu:
                continue

            target = rng.integers(0, k)
            delta = np.full(k, -mag / max(k - 1, 1))
            delta[target] = mag

            p_alt = clr_shift_props(p0, delta)
            scenario_props[cfg.diu_celltype][gene_id] = p_alt

        return scenario_props

    raise ValueError(f"Unknown scenario: {cfg.scenario}")


# =========================================================
# Cell metadata
# =========================================================

def make_cell_metadata(cfg: SimulationConfig, rng: np.random.Generator) -> pd.DataFrame:
    rows = []
    for ct in cfg.celltypes:
        n = int(cfg.n_cells_per_type[ct])
        lib = sample_lognormal(rng, cfg.libsize_logmean, cfg.libsize_logsd, size=n)

        for i in range(n):
            rows.append({
                "cell_id": f"{ct}_cell_{i:05d}",
                "celltype": ct,
                "lib_size": lib[i],
            })

    obs = pd.DataFrame(rows)
    obs["celltype"] = pd.Categorical(obs["celltype"], categories=cfg.celltypes)
    obs.index = obs["cell_id"].values

    if cfg.scenario == "heterogeneity":
        substate = []
        for ct in obs["celltype"].values:
            if ct == cfg.deg_celltype:
                s = rng.choice(
                    ["main", "substate"],
                    p=[1.0 - cfg.heterogeneity_mix_prob, cfg.heterogeneity_mix_prob]
                )
            else:
                s = "main"
            substate.append(s)
        obs["substate"] = substate
    else:
        obs["substate"] = "main"

    return obs


# =========================================================
# Count generation
# =========================================================

def gene_detection_prob(mu_gene: np.ndarray, cfg: SimulationConfig) -> np.ndarray:
    """
    Probability a gene escapes dropout in a given cell.
    Depends on expected gene abundance.
    """
    x = np.log1p(mu_gene)
    return expit(cfg.gene_dropout_intercept + cfg.gene_dropout_slope * x)


def sample_gene_totals(
    obs: pd.DataFrame,
    gene_df: pd.DataFrame,
    cfg: SimulationConfig,
    rng: np.random.Generator
) -> np.ndarray:
    """
    Generate cell x gene total counts.
    Includes optional celltype-specific DEG.
    """
    lib = obs["lib_size"].values[:, None]  # C x 1
    base = np.exp(gene_df["baseline_log_expr"].values)[None, :]  # 1 x G

    mu = lib * base

    # Add DEG shift for target celltype
    if "is_deg" in gene_df.columns and gene_df["is_deg"].any():
        celltypes = obs["celltype"].astype(str).values
        is_target_ct = (celltypes == cfg.deg_celltype).astype(float)[:, None]

        logfc = deg_effect_size_to_logfc(cfg.deg_effect_size)
        gene_logfc = gene_df["is_deg"].astype(float).values[None, :] * logfc

        mu = mu * np.exp(is_target_ct * gene_logfc)

    y = gamma_poisson_nb(rng, mu=mu, theta=cfg.theta_gene)

    # gene-level detection/dropout
    p_det = gene_detection_prob(mu, cfg)
    detected = rng.binomial(1, p_det, size=mu.shape)
    y = y * detected

    return y


def sample_dm_counts_single_gene(
    rng: np.random.Generator,
    N: int,
    p: np.ndarray,
    concentration: float,
    cfg: SimulationConfig
) -> np.ndarray:
    """
    Dirichlet-Multinomial draw + isoform-level sparsity.
    """
    k = len(p)
    if N <= 0:
        return np.zeros(k, dtype=np.int32)

    alpha = np.maximum(p * concentration, 1e-6)
    q = rng.dirichlet(alpha)
    x = rng.multinomial(N, q)

    # Additional isoform-level dropout, stronger for rare isoforms
    rare_bonus = cfg.isoform_dropout_sparse_bonus * (p < (1.0 / (3.0 * k)))
    p_drop = np.clip(cfg.isoform_dropout_base + rare_bonus, 0, 0.95)
    mask = rng.binomial(1, 1.0 - p_drop, size=k)
    x = x * mask

    return x.astype(np.int32)


def build_isoform_count_matrix(
    obs: pd.DataFrame,
    gene_df: pd.DataFrame,
    var_df: pd.DataFrame,
    scenario_props: Dict[str, Dict[str, np.ndarray]],
    cfg: SimulationConfig,
    rng: np.random.Generator
) -> sp.csr_matrix:
    """
    Generate sparse cell x isoform count matrix.
    """
    cell_gene_totals = sample_gene_totals(obs, gene_df, cfg, rng)

    gene_to_iso_idx = (
        var_df.reset_index()
        .groupby("gene_name")["isoform_id"]
        .apply(list)
        .to_dict()
    )
    isoform_name_to_col = {name: i for i, name in enumerate(var_df.index)}

    rows, cols, vals = [], [], []
    gene_ids = gene_df["gene_name"].tolist()
    dm_conc = gene_df.set_index("gene_name")["dm_concentration"].to_dict()

    for c_idx, (_, cell) in enumerate(obs.iterrows()):
        ct = cell["celltype"]
        substate = cell["substate"]

        for g_idx, gene_id in enumerate(gene_ids):
            N = int(cell_gene_totals[c_idx, g_idx])
            if N == 0:
                continue

            p = scenario_props[ct][gene_id].copy()

            # Within-celltype heterogeneity: only in scenario 3
            if cfg.scenario == "heterogeneity" and substate == "substate" and gene_df.iloc[g_idx]["is_diu"]:
                k = len(p)
                mag = diu_effect_size_to_shift(cfg.diu_effect_size) * cfg.heterogeneity_effect_scale / 0.10
                target = rng.integers(0, k)
                delta = np.full(k, -mag / max(k - 1, 1))
                delta[target] = mag
                p = clr_shift_props(p, delta)

            x = sample_dm_counts_single_gene(
                rng=rng,
                N=N,
                p=p,
                concentration=float(dm_conc[gene_id]),
                cfg=cfg
            )

            iso_names = gene_to_iso_idx[gene_id]
            for j, iso_name in enumerate(iso_names):
                if x[j] > 0:
                    rows.append(c_idx)
                    cols.append(isoform_name_to_col[iso_name])
                    vals.append(int(x[j]))

    X = sp.csr_matrix(
        (vals, (rows, cols)),
        shape=(obs.shape[0], var_df.shape[0]),
        dtype=np.int32
    )
    return X


# =========================================================
# Main AnnData builder
# =========================================================

def simulate_isoform_adata(cfg: SimulationConfig) -> ad.AnnData:
    rng = get_rng(cfg.seed)

    gene_df = make_gene_catalog(cfg, rng)
    gene_df = assign_gene_truth(gene_df, cfg, rng)

    var_df, base_props, _ = make_isoform_table(gene_df, cfg, rng)
    scenario_props = build_scenario_props(gene_df, base_props, cfg, rng)
    obs = make_cell_metadata(cfg, rng)

    X = build_isoform_count_matrix(
        obs=obs,
        gene_df=gene_df,
        var_df=var_df,
        scenario_props=scenario_props,
        cfg=cfg,
        rng=rng
    )

    truth_cols = [
        "is_diu",
        "is_deg",
        "diu_effect_size",
        "deg_effect_size",
        "K",
        "dm_concentration",
        "baseline_log_expr",
    ]
    truth = gene_df.set_index("gene_name")[truth_cols]

    var_df = var_df.copy()
    for col in truth.columns:
        var_df[col] = var_df["gene_name"].map(truth[col].to_dict())

    adata = ad.AnnData(X=X, obs=obs.copy(), var=var_df.copy())
    #adata.uns["simulation_config"] = asdict(cfg)
    adata.uns["gene_truth"] = gene_df.copy()
    adata.uns["isoform_props"] = {
        ct: {g: scenario_props[ct][g].tolist() for g in scenario_props[ct]}
        for ct in scenario_props
    }

    return adata


# =========================================================
# Scenario wrappers
# =========================================================

def simulate_scenario_power(
    seed: int = 2,
    n_genes: int = 2000,
    n_cells_A: int = 600,
    n_cells_B: int = 600,
    k_choices: Sequence[int] = (2, 3, 5, 8),
    prop_diu_genes: float = 0.10,
    diu_effect_size: str = "medium",
    prop_deg_genes: float = 0.0,
    deg_effect_size: str = "medium",
    theta_gene: float = 5.0,
    dm_concentration_mean: float = 20.0,
) -> ad.AnnData:
    cfg = SimulationConfig(
        seed=seed,
        n_genes=n_genes,
        n_cells_per_type={"A": n_cells_A, "B": n_cells_B},
        k_choices=tuple(k_choices),
        theta_gene=theta_gene,
        dm_concentration_mean=dm_concentration_mean,
        scenario="power",
        prop_diu_genes=prop_diu_genes,
        diu_effect_size=diu_effect_size,
        prop_deg_genes=prop_deg_genes,
        deg_effect_size=deg_effect_size,
    )
    return simulate_isoform_adata(cfg)

def simulate_scenario_heterogeneity(
    seed: int = 3,
    n_genes: int = 2000,
    n_cells_A: int = 600,
    n_cells_B: int = 600,
    prop_diu_genes: float = 0.10,
    diu_effect_size: str = "medium",
    prop_deg_genes: float = 0.10,
    deg_effect_size: str = "medium",
    heterogeneity_mix_prob: float = 0.30,
    heterogeneity_effect_scale: float = 0.10,
) -> ad.AnnData:
    cfg = SimulationConfig(
        seed=seed,
        n_genes=n_genes,
        n_cells_per_type={"A": n_cells_A, "B": n_cells_B},
        scenario="heterogeneity",
        prop_diu_genes=prop_diu_genes,
        diu_effect_size=diu_effect_size,
        prop_deg_genes=prop_deg_genes,
        deg_effect_size=deg_effect_size,
        heterogeneity_mix_prob=heterogeneity_mix_prob,
        heterogeneity_effect_scale=heterogeneity_effect_scale,
    )
    return simulate_isoform_adata(cfg)

def simulate_scenario_isoform_fairness(
    seed: int = 4,
    n_genes: int = 4000,
    n_cells_A: int = 500,
    n_cells_B: int = 500,
    k_choices: Sequence[int] = (2, 3, 5, 8),
    prop_diu_genes: float = 0.10,
    diu_effect_size: str = "medium",
    prop_deg_genes: float = 0.10,
    deg_effect_size: str = "medium",
) -> ad.AnnData:
    cfg = SimulationConfig(
        seed=seed,
        n_genes=n_genes,
        n_cells_per_type={"A": n_cells_A, "B": n_cells_B},
        k_choices=tuple(k_choices),
        scenario="isoform_fairness",
        prop_diu_genes=prop_diu_genes,
        diu_effect_size=diu_effect_size,
        prop_deg_genes=prop_deg_genes,
        deg_effect_size=deg_effect_size,
    )
    return simulate_isoform_adata(cfg)


from sklearn.decomposition import PCA
from sklearn.cluster import KMeans


def isoform_to_gene_count_matrix(
    adata: ad.AnnData,
    gene_col: str = "gene_name",
) -> tuple[sp.csr_matrix, pd.Index]:
    """
    Collapse isoform counts to gene counts.

    Returns
    -------
    X_gene : csr_matrix, shape (n_cells, n_genes)
    gene_names : pd.Index
    """
    if gene_col not in adata.var.columns:
        raise ValueError(f"{gene_col} not found in adata.var")

    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)

    gene_ids = adata.var[gene_col].astype(str).values
    uniq_genes, gene_index = np.unique(gene_ids, return_inverse=True)

    rows = np.arange(adata.n_vars)
    cols = gene_index
    data = np.ones(adata.n_vars, dtype=np.int32)
    iso_to_gene = sp.csr_matrix(
        (data, (rows, cols)),
        shape=(adata.n_vars, len(uniq_genes))
    )

    X_gene = X @ iso_to_gene
    return X_gene.tocsr(), pd.Index(uniq_genes, name=gene_col)


def _log1p_cpm(
    X: sp.csr_matrix,
    scale_factor: float = 1e4,
) -> np.ndarray:
    """
    Library-size normalize gene counts, then log1p.
    Returns dense array.
    """
    X = X.tocsr()
    lib = np.asarray(X.sum(axis=1)).ravel().astype(float)
    lib[lib == 0] = 1.0
    X_norm = X.multiply(scale_factor / lib[:, None])
    return np.log1p(X_norm.toarray())


def _select_hvg_by_variance(
    X_log: np.ndarray,
    n_top_genes: int = 2000,
) -> np.ndarray:
    """
    Simple HVG selection by variance on log-normalized gene expression.
    """
    if X_log.shape[1] <= n_top_genes:
        return np.arange(X_log.shape[1])

    var = X_log.var(axis=0)
    idx = np.argsort(var)[::-1][:n_top_genes]
    return np.sort(idx)


def _split_large_clusters(
    Z: np.ndarray,
    labels: np.ndarray,
    max_size: int,
    random_state: int = 0,
) -> np.ndarray:
    """
    Split clusters larger than max_size by additional KMeans.
    """
    labels = labels.copy()
    next_label = labels.max() + 1

    while True:
        uniq = np.unique(labels)
        oversized = [lab for lab in uniq if np.sum(labels == lab) > max_size]
        if len(oversized) == 0:
            break

        lab = oversized[0]
        idx = np.where(labels == lab)[0]
        n_sub = int(np.ceil(len(idx) / max_size))

        km = KMeans(n_clusters=n_sub, random_state=random_state, n_init=10)
        sub = km.fit_predict(Z[idx])

        first = True
        for s in np.unique(sub):
            sub_idx = idx[sub == s]
            if first:
                labels[sub_idx] = lab
                first = False
            else:
                labels[sub_idx] = next_label
                next_label += 1

    return labels


def _merge_small_clusters(
    Z: np.ndarray,
    labels: np.ndarray,
    min_size: int,
) -> np.ndarray:
    """
    Merge clusters smaller than min_size into nearest cluster by centroid distance.
    """
    labels = labels.copy()

    while True:
        uniq = np.unique(labels)
        sizes = {lab: int(np.sum(labels == lab)) for lab in uniq}
        small = [lab for lab in uniq if sizes[lab] < min_size]
        if len(small) == 0:
            break

        centroids = {
            lab: Z[labels == lab].mean(axis=0)
            for lab in uniq
        }

        merged = False
        for s in small:
            candidates = [c for c in uniq if c != s]
            if len(candidates) == 0:
                continue

            dists = np.array([
                np.sum((centroids[s] - centroids[c]) ** 2)
                for c in candidates
            ])
            best = candidates[int(np.argmin(dists))]
            labels[labels == s] = best
            merged = True
            break

        if not merged:
            break

    # relabel to consecutive integers
    uniq = np.unique(labels)
    remap = {lab: i for i, lab in enumerate(uniq)}
    labels = np.array([remap[x] for x in labels], dtype=int)
    return labels


def assign_metacell_ids_pca(
    adata: ad.AnnData,
    gene_col: str = "gene_name",
    target_size: int = 15,
    min_size: int = 10,
    max_size: int = 20,
    n_top_genes: int = 2000,
    n_pcs: int = 20,
    scale_factor: float = 1e4,
    random_state: int = 0,
    prefix: str = "MC",
) -> pd.Series:
    """
    Assign metacell IDs to cells using PCA + KMeans on gene expression.

    Notes
    -----
    - Uses all cells together, ignoring celltype.
    - Uses gene expression (isoform counts collapsed to gene counts).
    - Returns only cell -> metacell_id mapping.

    Returns
    -------
    pd.Series
        index = adata.obs_names
        values = metacell_id
    """
    if target_size < 1:
        raise ValueError("target_size must be >= 1")
    if min_size < 1 or max_size < 1:
        raise ValueError("min_size and max_size must be >= 1")
    if min_size > max_size:
        raise ValueError("min_size cannot be greater than max_size")

    n_cells = adata.n_obs
    if n_cells == 0:
        return pd.Series(dtype=object, index=adata.obs_names, name="metacell_id")

    # 1) isoform -> gene count
    X_gene, gene_ids = isoform_to_gene_count_matrix(adata, gene_col=gene_col)

    # 2) normalize + log1p
    X_log = _log1p_cpm(X_gene, scale_factor=scale_factor)

    # 3) HVG selection
    hvg_idx = _select_hvg_by_variance(X_log, n_top_genes=n_top_genes)
    X_hvg = X_log[:, hvg_idx]

    # 4) PCA
    n_pcs_eff = min(n_pcs, X_hvg.shape[0] - 1, X_hvg.shape[1] - 1)
    n_pcs_eff = max(2, n_pcs_eff)
    pca = PCA(n_components=n_pcs_eff, random_state=random_state)
    Z = pca.fit_transform(X_hvg)

    # 5) initial KMeans
    if n_cells <= max_size:
        labels = np.zeros(n_cells, dtype=int)
    else:
        n_clusters = max(1, int(np.round(n_cells / target_size)))
        n_clusters = min(n_clusters, n_cells)

        km = KMeans(n_clusters=n_clusters, random_state=random_state, n_init=10)
        labels = km.fit_predict(Z)

        # 6) size correction
        labels = _split_large_clusters(
            Z=Z,
            labels=labels,
            max_size=max_size,
            random_state=random_state,
        )
        labels = _merge_small_clusters(
            Z=Z,
            labels=labels,
            min_size=min_size,
        )

    metacell_ids = pd.Series(
        [f"{prefix}_{x:05d}" for x in labels],
        index=adata.obs_names,
        name="metacell_id",
    )
    return metacell_ids
