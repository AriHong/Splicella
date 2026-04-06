import pandas as pd
import numpy as np
import scanpy as sc
import itertools


class SplicellaDPSI_pairwise:
    def __init__(self,
                 exon_anndata,
                 by='celltype',
                 include_layer='include_raw', exclude_layer='exclude_raw', total_layer='total_raw', 
                 prior = 0.5,
                 gene_name='gene_name',
                seed=42,
                ):

        self.ead = exon_anndata
        self.state = by
        self.states = self.ead.obs[self.state].cat.categories.tolist()
        self.include_layer = include_layer
        self.exclude_layer = exclude_layer
        self.total_layer = total_layer
        self.prior=prior
        self.gene_name = gene_name
        self.rng = np.random.default_rng(seed)

        if not hasattr(self.ead, 'obs') or self.state not in self.ead.obs.columns:
            raise ValueError(f"The provided by column {self.state} does not exist in the adata object.")
        
    def get_psi(self):
        """
        get PSI per exon
        """
        agg_inc = sc.get.aggregate(self.ead, by=self.state, layer=self.include_layer, func='sum')
        agg_exc = sc.get.aggregate(self.ead, by=self.state, layer=self.exclude_layer,   func='sum')
        agg_tot = sc.get.aggregate(self.ead, by=self.state, layer=self.total_layer,   func='sum')
    
        inc = agg_inc.layers['sum']
        exc = agg_exc.layers['sum']
        tot = agg_tot.layers['sum']
    
        with np.errstate(divide='ignore', invalid='ignore'):
            psi = inc / tot
        psi[(tot < self.total_group_threshold)] = np.nan
    
        self.psi_df  = pd.DataFrame(psi, index=agg_inc.obs_names, columns=agg_inc.var_names)
        self.inc_df  = pd.DataFrame(inc, index=agg_inc.obs_names, columns=agg_inc.var_names)
        self.exc_df  = pd.DataFrame(exc, index=agg_inc.obs_names, columns=agg_inc.var_names)
        self.tot_df  = pd.DataFrame(tot, index=agg_inc.obs_names, columns=agg_inc.var_names)

    def _dpsi_pair(self, stateA, stateB):
        """
        DPSI analysis:
        - aggregate exon counts in A/B
        - dpsi analysis based on beta binomial & mcmc
        """

        ia = self.inc_df.loc[stateA].astype(float).values
        sa = self.exc_df.loc[stateA].astype(float).values
        ib = self.inc_df.loc[stateB].astype(float).values
        sb = self.exc_df.loc[stateB].astype(float).values

        psia = self.psi_df.loc[stateA].astype(float).values

        totA = ia + sa
        totB = ib + sb
        totI = ia + ib
        totS = sa + sb
        tot = totA + totB

        keep = (totA >= self.total_group_threshold) & (totB >= self.total_group_threshold) & (tot >= self.total_overall_threshold)
        if keep.sum() == 0:
            return pd.DataFrame([])
        eids = self.ead.var_names
        genes = self.ead.var[self.gene_name].astype('str').values
        idx = np.where(keep)[0]
        eids = eids[idx]
        genes = genes[idx]
        ia = ia[idx]
        sa = sa[idx]
        ib = ib[idx]
        sb = sb[idx]
        psia = psia[idx]
        tot = tot[idx]
        
        psiA = self.rng.beta(ia+self.prior, sa+self.prior, size=(self.n_mc, len(eids)))
        psiB = self.rng.beta(ib+self.prior, sb+self.prior, size=(self.n_mc, len(eids)))
        dpsi = psiA - psiB

        prob_abs = (abs(dpsi) > self.delta).mean(axis=0)
        prob = (dpsi > self.delta).mean(axis=0)

        psiA_mean = psiA.mean(axis=0)
        psiB_mean = psiB.mean(axis=0)
        dpsi_mean = dpsi.mean(axis=0)
        dpsi_median = np.median(dpsi, axis=0)
        dpsi_q05 = np.quantile(dpsi, 0.05, axis=0)
        dpsi_q95 = np.quantile(dpsi, 0.95, axis=0)
        

        call = prob >= self.tau


        result = pd.DataFrame({
            'eid': eids,
            'gene': genes,
            'state': stateA,
            'state_conv': stateB,
            'psi_state': psia,
            'include_state': ia,
            'n_total': tot,
            "dpsi_mean": dpsi_mean,
            "dpsi_median": dpsi_median,
            "dpsi_q05": dpsi_q05,
            "dpsi_q95": dpsi_q95,
            "postP_abs_gt_delta": prob_abs,   # P(|Δψ| > δ)
            "postP_pos_gt_delta": prob,   # P(Δψ > δ)
            "DPSI": call
        })
        return result

    def get_dpsidf(self,
                  total_group_threshold=5,
                  total_overall_threshold=15,
                   n_mc=5000, delta=0.05, tau=0.95,
                  groups=None):

        self.total_group_threshold = total_group_threshold
        self.total_overall_threshold = total_overall_threshold
        self.n_mc = n_mc
        self.delta, self.tau = delta, tau
        self.get_psi()

        if groups is not None:
            self.states = list(set(groups) & set(self.states))

        DPSI_df = []
        for stateA, stateB in itertools.permutations(self.states, 2):
            print(f'Test between {stateA} vs {stateB}')
            ress = []
            result = self._dpsi_pair(stateA, stateB)
            DPSI_df.append(result)
            
        
        self.DPSI_df = pd.concat(DPSI_df)
    

