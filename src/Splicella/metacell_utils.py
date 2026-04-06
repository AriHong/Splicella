import pandas as pd
import anndata

def get_metacell_celltype(metacell_value, adat_origin, estimator):


    celltype = adat_origin.obs[estimator.celltype_col]
    celltype = pd.DataFrame(celltype)
    celltype['metacell'] = metacell_value

    def summarize_group(s):
        vc = s.value_counts(dropna=False)
        top = vc.index[0]
        purity = vc.iloc[0] / vc.sum()
        return pd.Series({"celltype": top, "purity": purity, "n_cells": vc.sum()})
    mc_annot = celltype.groupby('metacell')['celltype'].apply(summarize_group).unstack()
    
    return mc_annot