import pandas as pd
import numpy as np
import scanpy as sc
from scipy.stats import chi2_contingency
from statsmodels.stats.multitest import multipletests
import itertools
from tqdm import tqdm

def _make_pseudobulks(iad, cells, layer, n_pb, min_cells):
    """
    Create pseudobulk isoform count vectors by resampling cells
    """
    cells = np.random.permutation(cells)
    chunks = cells[:n_pb]
    pb_counts = iad[chunks].layers[layer].sum(axis=0).reshape(-1, 1)
    
    return pb_counts


class SplicellaDCI_chitest:
    def __init__(self,
                 isoform_anndata,
                 by='celltype',
                 layer='total_raw',
                 gene_name='gene_name'):

        self.iad = isoform_anndata
        self.state = by
        self.states = self.iad.obs[self.state].cat.categories.tolist()
        self.layer = layer
        self.gene_name = gene_name

        gene_iso_num = pd.DataFrame(
            np.unique(self.iad.var[self.gene_name], return_counts=True)
        ).T
        multiple_gene = gene_iso_num[gene_iso_num[1] >= 2][0]
        self.iad = self.iad[:, self.iad.var[self.gene_name].isin(multiple_gene)]

    def get_isoform_preval(self):
        """
        get calcuated prevalance and raw count per cell/state
        """
        
        self.iso_agg = sc.get.aggregate(self.iad, by=self.state, layer=self.layer, func='sum')
        
        gene_agg = sc.get.aggregate(self.iad, by=self.gene_name, axis=1, layer=self.layer, func='sum')
        gene_agg = sc.get.aggregate(gene_agg, by=self.state, layer='sum', func='sum')
    
        genecount_agg = sc.get.aggregate(self.iad, by=self.gene_name, layer=self.layer,  func='count_nonzero', axis=1)
        genecount_agg = sc.get.aggregate(genecount_agg, by=self.state, layer='count_nonzero', func='count_nonzero')
    
        self.gene_sum_df = pd.DataFrame(gene_agg.layers['sum'], 
                               index=gene_agg.obs_names,
                               columns=gene_agg.var_names)
        self.gene_detect_df = pd.DataFrame(genecount_agg.layers['count_nonzero'],
                                  index=genecount_agg.obs_names,
                                  columns=genecount_agg.var_names)
    
        self.gene_detect_percent_df = self.gene_detect_df.T*100/np.unique(self.iad.obs[self.state],
                                                                  return_counts=True)[1]
        
        total_gc_forprev = []
        for _, line in self.iad.var.iterrows():
            gene_name = line[self.gene_name]
            gene_sum = self.gene_sum_df[gene_name]
            gene_sum[gene_sum==0] = 1
            total_gc_forprev.append(gene_sum.values.ravel())
        self.iso_agg.layers['preval'] = self.iso_agg.layers['sum']/np.array(total_gc_forprev).T
        
        return None
        
    def _dci_gene_pair(self, gene, stateA, stateB):
        """
        Perform permutation-based DCI test for a single gene
        between two cell states.
    
        The test evaluates whether isoform usage distributions differ
        between states using a chi-square statistic, with significance
        assessed via permutation.
        Isoform-level prevalence differences are summarized using the
        median across resampled pseudobulks.
        """
        
        isoforms = self.iad.var[self.iad.var[self.gene_name]==gene].index
        state_isoforms = self.iso_agg[stateA, isoforms].layers['sum']
        state_conv_isoforms = self.iso_agg[stateB, isoforms].layers['sum']
        observed = np.concatenate([state_isoforms, state_conv_isoforms], axis=0)
        observed_sum = observed.sum(axis=0)

        
        isoforms = isoforms[observed_sum>=self.vi_threshold]
        
        if len(isoforms) < 3:
            return None
        
        iad_sub = self.iad[:, isoforms]

        cellsA = iad_sub.obs.index[iad_sub.obs[self.state] == stateA].to_numpy()
        cellsB = iad_sub.obs.index[iad_sub.obs[self.state] == stateB].to_numpy()

        #if len(cellsA) < self.min_cells or len(cellsB) < self.min_cells:
        #    return None

        obs_stats = []
        obs_prevals = []

        # ---------- observed ----------
        for _ in range(self.n_resample):
            pbA = _make_pseudobulks(
                iad_sub, cellsA, self.layer,
                self.n_pseudobulk, self.min_cells
            )
            pbB = _make_pseudobulks(
                iad_sub, cellsB, self.layer,
                self.n_pseudobulk, self.min_cells
            )
            try:
                chi2, _, _, _ = chi2_contingency(np.hstack([pbA, pbB]))
                obs_stats.append(chi2)

                pbA_preval = pbA/pbA.sum()
                pbB_preval = pbB/pbB.sum()
                obs_preval = pbA_preval - pbB_preval
                obs_preval = obs_preval.flatten()
                obs_prevals.append(obs_preval.ravel())
                
            except:
                continue
            #jsd_stats.append(_jsd(pbA, pbB))
        if len(obs_stats) == 0:
            return None
        
        obs_stat = np.median(obs_stats)
        obs_prevals = np.array(obs_prevals).reshape(len(obs_stats), -1)
        obs_preval = np.median(obs_prevals, axis=0)*100

        # ---------- permutation null ----------
        # Note: permutation is used only to generate the null distribution
        # of the gene-level test statistic (chi-square).
        # Isoform-level prevalence differences are summarized from observed resampling
        # and are not assigned separate p-values.
        null_stats = []
        all_cells = np.concatenate([cellsA, cellsB])
        labels = np.array([0] * len(cellsA) + [1] * len(cellsB))

        for _ in range(self.n_permutation):
            perm = np.random.permutation(labels)
            permA = all_cells[perm == 0]
            permB = all_cells[perm == 1]

            pbA = _make_pseudobulks(
                iad_sub, permA, self.layer,
                self.n_pseudobulk, self.min_cells
            )
            pbB = _make_pseudobulks(
                iad_sub, permB, self.layer,
                self.n_pseudobulk, self.min_cells
            )
            try:
                chi2, _, _, _ = chi2_contingency(np.hstack([pbA, pbB]))
                null_stats.append(chi2)
            except:
                continue

        if len(null_stats) == 0:
            return None

        p_emp = (1+np.mean(np.array(null_stats) >= obs_stat))/(1+len(null_stats))

        gene_result = {
            'gene': gene,
            'state': stateA,
            'state_conv': stateB,
            'chi2_median': obs_stat,
            'max_prevaldiff': max(obs_preval),
            'empirical_p': p_emp,
            'n_obs': len(obs_stats),
            'n_null': len(null_stats)
        }
        
        isoform_result = []
        for i, isoform in enumerate(isoforms):
            isoform_result.append({
                'isoform': isoform,
                'gene': gene,
                'state': stateA,
                'state_conv': stateB,
                'prevaldiff_median': obs_preval[i]
            })
                
                


        return gene_result, isoform_result
    
    
    def get_dcidf(self,
                  valid_gene_threshold=5,
                  valid_isoform_threshold=10,
                     n_resample=200,
                     n_permutation=200,
                     n_pseudobulk=75,
                     min_cells=10,
                     groups=None):
        self.vg_threshold = valid_gene_threshold
        self.vi_threshold = valid_isoform_threshold
        self.n_resample = n_resample
        self.n_permutation = n_permutation
        self.n_pseudobulk = n_pseudobulk
        self.min_cells = min_cells

        self.get_isoform_preval()

        if groups is not None:
            self.states = list(set(groups) & set(self.states))

        genes = np.unique(self.iad.var[self.gene_name])

        DCI_df = []
        DCI_iso_df = []
        for stateA, stateB in itertools.permutations(self.states, 2):
            stateA_genes = self.gene_detect_percent_df.loc[genes, stateA] >= self.vg_threshold
            stateB_genes = self.gene_detect_percent_df.loc[genes, stateB] >= self.vg_threshold
            filtered_genes = genes[stateA_genes & stateB_genes]

            gene_ress = []
            isoform_ress = []
            with tqdm(filtered_genes, desc=f"Processing {stateA} vs {stateB}", unit="gene") as pbar:
                for gene in pbar:
                    result = self._dci_gene_pair(gene, stateA, stateB)
                    
                    if result is not None:
                        gene_res, isoform_res,  = result
                        gene_ress.append(gene_res)
                        isoform_ress.extend(isoform_res)
                    else:
                        continue

                    pbar.set_postfix(gene=gene)
                    
            gene_df = pd.DataFrame(gene_ress)
            isoform_df = pd.DataFrame(isoform_ress)

            # Control false discovery rate across genes within each state-pair comparison
            # using Benjamini–Hochberg correction
            rejected, pvals_corrected, _, _ = multipletests(gene_df['empirical_p'],
                                                       method='fdr_bh')
            gene_df['FDR'] = pvals_corrected
            
            isoform_df = pd.merge(isoform_df, gene_df[['gene', 'FDR']], left_on='gene', right_on='gene')
            DCI_df.append(gene_df)
            DCI_iso_df.append(isoform_df)
                
            
        
        self.DCI_df = pd.concat(DCI_df)
        self.DCI_iso_df = pd.concat(DCI_iso_df)





        
        

    




