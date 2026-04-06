import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import itertools
import squarify
from scipy import stats

def numiso_gene(adat,
               n_bin=4,
               ax=None):
    if ax is None:
        fig, ax = plt.subplots(figsize=(2.4, 2.4))
        

    sns.histplot(np.unique(adat.var['gene_name'], return_counts=True)[1],
                binrange=(.5, n_bin+.5), bins=n_bin,
                 ax=ax,
                color='black')
    xticks = [str(b) for b in range(1, n_bin+1)]
    xticks[-1] = xticks[-1]+'~'
    ax.set_xticks(range(1, n_bin+1), xticks)


def states_event_barplot(df,
                         interest='gene',
                         label='DIU gene',
                         event='DIU',
                         colors=['lightgrey', 'red'],
                         title=None,
                         states_plot=None,
                         ax=None,
                         save_path=None):
    
    if states_plot is None:
        states_plot = df['state'].unique()
    if title is None:
        title=f'Number of {interest} with {event}'
    
    total_counts = []
    for state in states_plot:
        total_counts.append(
            len(np.unique(df[df['state']==state][interest])))
    
    event_counts = []
    for state in states_plot:
        event_counts.append(len(np.unique(df[(df['state']==state)&(df[event])][interest])))
        
    if ax is None:
        fig, ax = plt.subplots(1,1, figsize=(4, 4))
        
    ax.bar(x=states_plot, height=total_counts, 
           color=colors[0],
           width=.6, label=f'non-{label}')
    ax.bar(x=states_plot, height=event_counts, 
           color=colors[1], 
           width=.6, label=label)
    ax.tick_params(axis='x', rotation=90)
    ax.grid(axis='y')
    ax.legend()
    ax.set_title(title)
    if save_path is not None:
        fig.savefig(save_path)

def get_squareplot(dfs,
                   events=['DIU', 'DPSI', 'DIV'],
                   interests='gene',
                  log_scale=True,
                  ax=None,
                  color=None):
    
    if type(interests) == str:
        interests = [interests]*len(events)

    element_cat = {}
    for i, df in enumerate(dfs):
        event = events[i]
        element = df[df[event]][interests[i]]
        element = element.unique()
        element_cat[event] = set(element)
        
    combinations = []
    for i in range(1, len(events)+1):
        for combi in itertools.combinations(events, i):
            combinations.append(list(combi))


    genes_cat = {}
    for combination in combinations:
        intersected = element_cat[combination[0]]
        for cat in combination[1:]:
            intersected &= set(element_cat[cat])
        for gene in intersected:
            genes_cat[gene] = '&'.join(combination)

    cat_genes = dict()
    for k, v in genes_cat.items():
        if v in cat_genes.keys():
            cat_genes[v].append(k)
        else:
            cat_genes[v] = [k]

    cat_counts = {}
    for k, v in cat_genes.items():
        cat_counts[k] = len(v)

    cat_counts =  pd.DataFrame(cat_counts, index=['size']).T
    cat_counts['log'] =  np.log(cat_counts['size'])
    if log_scale:
        plot = 'log'
    else:
        plot = 'size'

    if ax is None:
        fig, ax = plt.subplots(figsize=(4.8, 4.8))
    if color is None:
        color = sns.color_palette('YlGnBu', len(cat_counts.index))
    squarify.plot(
        cat_counts[plot], label=cat_counts.index, value=cat_counts['size'],
            ax=ax,
        color=color
    )
    ax.axis('off')
    return cat_counts
    
def multigene_histplot(spcmodule, df, interest=False,
                          n_bin=3,
                          states_plot=None, 
                          states_colors=None, 
                          tight_layout=True, 
                          save_path=None,
                         ):
    if interest:    
        df = df[df[interest]]
    state_mention = spcmodule.state
    if (states_plot is None) or (states_colors is None):
        states_plot = spcmodule.states
        states_colors = spcmodule.iad.uns[f'{state_mention}_colors']
    n_states = len(states_plot)
    
    fig, axes = plt.subplots(1, n_states, figsize=(n_states*2, 3
                                                  ))    
    
    for _, state in enumerate(states_plot):
        sns.histplot(
            np.unique(
                df[df['state']==state]['gene'],
                       return_counts=True)[1], binrange=(.5, n_bin+.5), bins=n_bin, stat='percent',
            color=states_colors[_], label='state',
            ax=axes[_])
        xticks = [str(b) for b in range(1, n_bin+1)]
        xticks[-1] = xticks[-1]+'~'
        axes[_].set_xticks(range(1, n_bin+1), xticks)
        axes[_].set_title(state)
        axes[_].set_ylim(0,95)
        axes[_].set_yticks(range(20, 100, 20))
        axes[_].grid(axis='y', which='both')
        
        
    if tight_layout:
        fig.tight_layout()
    if save_path is not None:
        fig.savefig(save_path)


def get_qmq(data, ax, ind):
    quartile1, medians, quartile3 = np.percentile(data, [25, 50, 75])
    ax.scatter(ind, medians, marker='o', color='white', s=30, zorder=3)
    ax.vlines(ind, quartile1, quartile3, color='k', linestyle='-', lw=5)
    
def DCI_isoform_feature_violinplot(spcDCI,
                                   states_plot=None, 
                                   states_colors=None, 
                                   tight_layout=True, 
                                   save_path=None,
                                   
                                  ):
    DCI_iso_df = spcDCI.DCI_iso_df
    isoform_preval_df = spcDCI.isoform_preval_df
    isofeature = spcDCI.iad.var

    state_mention = spcDCI.state
    
    if (states_plot is None) or (state_colors is None):
        states_plot = spcDCI.states
        states_colors = spcDCI.iad.uns[f'{state_mention}_colors']
    
    isoformdict = {}
    DCI_isoform_all = []
    for state in states_plot:
        DCI_iso_state = DCI_iso_df[DCI_iso_df['state']==state]['isoform']
        isoformdict[state] = DCI_iso_state
        DCI_isoform_all.extend(DCI_iso_state.to_list())
    nonDCI = list(set(isoform_preval_df['isoform'])-set(DCI_isoform_all))
    isoformdict['non_DCI'] = nonDCI

    states_plot = list(states_plot)+['non_DCI']
    states_colors = list(states_colors) + ['grey']
    n_states = len(states_plot)

    
    fig, axes = plt.subplots(1,2, figsize=(1.6*n_states, 3.2))
    parts = axes[0].violinplot(
        [isofeature.loc[isoformdict[state]]['length'] for state in  states_plot], showextrema=False, )

    for _, state in enumerate(states_plot):
        pc = parts['bodies'][_]
        pc.set_facecolor(states_colors[_])
        pc.set_edgecolor('black')
        pc.set_alpha(1)
        get_qmq(isofeature.loc[isoformdict[state]]['length'], axes[0], _+1)
    print('length')
    for state1, state2 in itertools.combinations(states_plot, 2):
        length1 = np.array(isofeature.loc[isoformdict[state1]]['length'])
        length2 = np.array(isofeature.loc[isoformdict[state2]]['length'])

        _, p_val = stats.ttest_ind(length1, length2)
        print(f'{state1}_vs_{state2}: {p_val}')
        
    axes[0].set_ylim(0, 5000)

    parts = axes[1].violinplot(
        [isofeature.loc[isoformdict[state]]['exon_num'] for state in  states_plot], showextrema=False, )

    for _, state in enumerate(states_plot):
        pc = parts['bodies'][_]
        pc.set_facecolor(states_colors[_])
        pc.set_edgecolor('black')
        pc.set_alpha(1)
        get_qmq(isofeature.loc[isoformdict[state]]['exon_num'], axes[1], _+1)
    print('exon_num')
    for state1, state2 in itertools.combinations(states_plot, 2):
        length1 = np.array(isofeature.loc[isoformdict[state1]]['exon_num'])
        length2 = np.array(isofeature.loc[isoformdict[state2]]['exon_num'])

        _, p_val = stats.ttest_ind(length1, length2)
        print(f'{state1}_vs_{state2}: {p_val}')
        
    axes[0].set_ylim(0, 5000)
    axes[1].set_ylim(0, 20)
    axes[0].set_title('transcript length')
    axes[1].set_title('the number of exon')
    if tight_layout:
        fig.tight_layout()
    if save_path is not None:
        fig.savefig(save_path)
        




