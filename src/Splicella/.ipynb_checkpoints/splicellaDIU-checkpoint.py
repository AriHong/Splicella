import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency
import itertools
from tqdm import tqdm
from statsmodels.stats.multitest import multipletests

class SplicellaDIU_pairwise:
    def __init__(self,
                 isoform_anndata,
                 celltype_col='celltype',
                 layer='total_raw',
                 gene_col='gene_name'):

        self.adata = isoform_anndata
        self.celltype_col = celltype_col
        self.celltypes = self.adata.obs[self.celltype_col].cat.categories.tolist()
        self.layer = layer
        self.gene_col = gene_col
        

        gene_iso_num = pd.DataFrame(
            np.unique(self.adata.var[self.gene_col], return_counts=True)
        ).T
        multiple_gene = gene_iso_num[gene_iso_num[1] >= 2][0]
        self.adata = self.adata[:, self.adata.var[self.gene_col].isin(multiple_gene)]

    def get_isoform_usage(self):
        """
        aggregate isoform counts per state + prevalence
        """
        import scanpy as sc

        # state x isoform (sum)
        self.iso_agg = sc.get.aggregate(self.adata, self.celltype_col, layer=self.layer, func='sum')

        # state x gene (sum)
        gene_agg = sc.get.aggregate(self.adata, by=self.gene_col, axis=1, layer=self.layer, func='sum')
        gene_agg = sc.get.aggregate(gene_agg, by=self.celltype_col, layer='sum', func='sum')

        self.gene_sum_df = pd.DataFrame(
            gene_agg.layers['sum'],
            index=gene_agg.obs_names,
            columns=gene_agg.var_names
        )

        genecount_agg = sc.get.aggregate(self.adata, by=self.gene_col, layer=self.layer,  func='count_nonzero', axis=1)
        genecount_agg = sc.get.aggregate(genecount_agg, by=self.celltype_col, layer='count_nonzero', func='count_nonzero')
        
        self.gene_detect_df = pd.DataFrame(genecount_agg.layers['count_nonzero'],
                                  index=genecount_agg.obs_names,
                                  columns=genecount_agg.var_names)
    
        self.gene_detect_percent_df = self.gene_detect_df.T*100/np.unique(self.adata.obs[self.celltype_col],
                                                                  return_counts=True)[1]

        # isoform prevalence = isoform_sum / gene_sum (for each state)
        total_gc_forprev = []
        for _, line in self.adata.var.iterrows():
            gname = line[self.gene_col]
            gene_sum = self.gene_sum_df[gname].copy()
            gene_sum[gene_sum == 0] = 1
            total_gc_forprev.append(gene_sum.values.ravel())

        self.iso_agg.layers['usage'] = self.iso_agg.layers['sum'] / np.array(total_gc_forprev).T
        return None

    def _diu_gene_pair(self, gene, stateA, stateB):
        """
        DIU analysis:
        - aggregate isoform counts in A/B
        - chi-square test on isoform x 2 table
        - Cramer's V effect size + isoform delta usage
        """
        isoforms = self.adata.var[self.adata.var[self.gene_col] == gene].index
        
        # aggregated isoform counts per state (shape: (K,))
        a = self.iso_agg[stateA, isoforms].layers['sum'].ravel().astype(float)
        b = self.iso_agg[stateB, isoforms].layers['sum'].ravel().astype(float)

        total = a + b
        isoforms = isoforms[total >= self.vi_threshold]
        if len(isoforms) < self.min_isoforms:
            return None

        a = self.iso_agg[stateA, isoforms].layers['sum'].ravel().astype(float)
        b = self.iso_agg[stateB, isoforms].layers['sum'].ravel().astype(float)

        # gene total count filter
        N = float(a.sum() + b.sum())
        if N < self.min_total:
            return None

        # contingency table: isoform x 2
        table = np.vstack([a, b]).T  # (K,2)

        # chi-square (asymptotic)
        try:
            chi2, p, dof, expected = chi2_contingency(table)
        except:
            return None

        # Cramer's V 
        V = np.sqrt(chi2 / (N + 1e-12))

        # proportions + effect size delta
        pa = a / (a.sum() + 1e-12)
        pb = b / (b.sum() + 1e-12)
        diff = pa - pb

        delta = float(np.max(np.abs(diff)))
        prevaldiff = diff * 100.0  # %

        gene_result = {
            self.gene_col: gene,
            'state': stateA,
            'state_conv': stateB,
            'n_total': N,
            'n_isoforms': int(len(isoforms)),
            'chi2': float(chi2),
            'dof': int(dof),
            'pvalue': float(p),
            'cramers_v': float(V),
            'max_abs_delta_usage': float(np.max(np.abs(prevaldiff))),
        }

        # isoform-level
        isoform_result = []
        for i, isoform in enumerate(isoforms):
            isoform_result.append({
                'isoform': isoform,
                self.gene_col: gene,
                'state': stateA,
                'state_conv': stateB,
                'usageA': float(pa[i]),
                'usageB': float(pb[i]),
                'delta_usage': float(prevaldiff[i]),
            })

        return gene_result, isoform_result

    def get_diudf(self,
                  valid_gene_threshold=5,
                  valid_isoform_threshold=5,
                  min_isoforms=2,
                  min_total=30,
                  groups=None):

        
        self.vg_threshold = valid_gene_threshold
        self.vi_threshold = valid_isoform_threshold
        self.min_isoforms = min_isoforms
        self.min_total = min_total

        self.get_isoform_usage()

        if groups is not None:
            self.celltypes = list(set(groups) & set(self.celltypes))

        genes = np.unique(self.adata.var[self.gene_col])

        DIU_df = []
        DIU_iso_df = []
        for stateA, stateB in itertools.permutations(self.celltypes, 2):
            stateA_genes = self.gene_detect_percent_df.loc[genes, stateA] >= self.vg_threshold
            stateB_genes = self.gene_detect_percent_df.loc[genes, stateB] >= self.vg_threshold
            filtered_genes = genes[stateA_genes & stateB_genes]

            gene_ress = []
            isoform_ress = []
            for gene in tqdm(filtered_genes, desc=f"Processing genes for {stateA} vs {stateB}", unit="gene"):
                result = self._diu_gene_pair(gene, stateA, stateB)
                
                if result is not None:
                    gene_res, isoform_res,  = result
                    gene_ress.append(gene_res)
                    isoform_ress.extend(isoform_res)
                else:
                    continue
            
                    
            gene_df = pd.DataFrame(gene_ress)
            isoform_df = pd.DataFrame(isoform_ress)

            # Control false discovery rate across genes within each state-pair comparison
            # using Benjamini–Hochberg correction
            rejected, pvals_corrected, _, _ = multipletests(gene_df['pvalue'],
                                                       method='fdr_bh')
            gene_df['qvalue'] = pvals_corrected
            
            isoform_df = pd.merge(isoform_df, gene_df[[self.gene_col, 'qvalue', 'cramers_v']], left_on=self.gene_col, right_on=self.gene_col)
            
            DIU_df.append(gene_df)
            DIU_iso_df.append(isoform_df)
            
                
        self.DIU_df = pd.concat(DIU_df)
        self.DIU_iso_df = pd.concat(DIU_iso_df)

    def get_diu(self,
                pval_cutoff=0.05,
                v_cutoff=0.2,
                min_delta_usage=0.05,):
        self.pval_cutoff = pval_cutoff
        self.v_cutoff = v_cutoff
        self.min_delta_usage = min_delta_usage

        self.DIU_df['gene_is_DIU'] = (self.DIU_df['qvalue']<=self.pval_cutoff)&\
        (self.DIU_df['cramers_v']>=self.v_cutoff)&\
        (self.DIU_df['max_abs_delta_usage']>=self.min_delta_usage)

        self.DIU_iso_df['gene_is_DIU'] = (self.DIU_iso_df['qvalue']<=self.pval_cutoff)&\
        (self.DIU_iso_df['cramers_v']>=self.v_cutoff)&\
        (self.DIU_iso_df['delta_usage']>=self.min_delta_usage)
