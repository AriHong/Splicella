import numpy as np
import pandas as pd
import itertools
import scanpy as sc
from tqdm import tqdm

class SplicellaDIV:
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
        aggregate isoform counts per state + prevalence 계산
        """
        import scanpy as sc

        # state x isoform (sum)
        self.iso_agg = sc.get.aggregate(self.iad, by=self.state, layer=self.layer, func='sum')

        # state x gene (sum)
        gene_agg = sc.get.aggregate(self.iad, by=self.gene_name, axis=1, layer=self.layer, func='sum')
        gene_agg = sc.get.aggregate(gene_agg, by=self.state, layer='sum', func='sum')

        self.gene_sum_df = pd.DataFrame(
            gene_agg.layers['sum'],
            index=gene_agg.obs_names,
            columns=gene_agg.var_names
        )

        genecount_agg = sc.get.aggregate(self.iad, by=self.gene_name, layer=self.layer,  func='count_nonzero', axis=1)
        genecount_agg = sc.get.aggregate(genecount_agg, by=self.state, layer='count_nonzero', func='count_nonzero')
        
        self.gene_detect_df = pd.DataFrame(genecount_agg.layers['count_nonzero'],
                                  index=genecount_agg.obs_names,
                                  columns=genecount_agg.var_names)
    
        self.gene_detect_percent_df = self.gene_detect_df.T*100/np.unique(self.iad.obs[self.state],
                                                                  return_counts=True)[1]

        # isoform prevalence = isoform_sum / gene_sum (for each state)
        total_gc_forprev = []
        for _, line in self.iad.var.iterrows():
            gname = line[self.gene_name]
            gene_sum = self.gene_sum_df[gname].copy()
            gene_sum[gene_sum == 0] = 1
            total_gc_forprev.append(gene_sum.values.ravel())

        self.iso_agg.layers['preval'] = self.iso_agg.layers['sum'] / np.array(total_gc_forprev).T
        return None

    def _Tsallis_entropy(self, iso_prob, q=3):
        tsallis = 0
        for ip in iso_prob:
            tsallis += ip**(q)
        tsallis = 1 - tsallis
        tsallis /= (q-1)

        return tsallis

    def _te_forisoform(self, gene, state, q=3):
        """
        DIV analysis: based on Tsallis entropy
        """

        if self.gene_detect_percent_df.loc[gene, state] < self.vg_threshold:
            return None

        isoforms = self.iad.var[self.iad.var[self.gene_name] == gene].index

        # aggregated isoform counts per state (shape: (K,))
        iso = self.iso_agg[state, isoforms].layers['sum'].ravel().astype(float)
        
        # gene total count filter
        N = float(iso.sum())
        iso_prob = iso/N

        tsallis = self._Tsallis_entropy(iso_prob, q=q)

        return tsallis

    def get_tsallisdf(self,
                  valid_gene_threshold=5,
                  valid_isoform_threshold=10,
                  min_isoforms=2,
                  q = 3,
                  groups=None):

        
        self.vg_threshold = valid_gene_threshold
        self.vi_threshold = valid_isoform_threshold
        self.min_isoforms = min_isoforms
        self.q = q

        self.get_isoform_preval()

        if groups is not None:
            self.states = list(set(groups) & set(self.states))

        genes = np.unique(self.iad.var[self.gene_name])
        Tsallis_array = np.zeros((len(self.states), len(genes)))
                                
        for i, state in enumerate(self.states):
            for j, gene in enumerate(tqdm(genes, desc=f"Processing genes for {state}", unit="gene")):
                tsallis = self._te_forisoform(gene, state, self.q)
                if tsallis is not None:
                    Tsallis_array[i,j] = tsallis
                else:
                    Tsallis_array[i,j] = np.nan
        Tsallis_df = pd.DataFrame(Tsallis_array, index=self.states, columns=genes)
        self.Tsallis_df = Tsallis_df.T

        self.Tsallis_df = self.Tsallis_df[np.sum(~self.Tsallis_df.isna(), axis=1)>=2]

    def get_monopoly(self, pMDT=0.8):
        iso_prob = [pMDT, 1-pMDT]
        self.tsallis_threshold = self._Tsallis_entropy(iso_prob)

        self.poly_df = self.Tsallis_df>=self.tsallis_threshold
        self.poly_df = self.poly_df.astype("boolean")
        self.poly_df[self.Tsallis_df.isna()] = pd.NA

        self.DIV_df = pd.DataFrame(
            np.any(self.poly_df, axis=1)&np.any(~self.poly_df, axis=1),
            columns=['DIV'])
        self.DIV_df = self.DIV_df.reset_index(names='gene')
        