import pandas as pd
import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
import xmltodict
import requests
import io
import os
import yaml
import json

#import qiime2
#from qiime2 import Artifact
import pandas as pd
#from qiime2.plugins import metadata, feature_table, diversity, emperor
#from q2_emperor import plot, procrustes_plot, biplot, generic_plot
from scipy.spatial.distance import squareform, pdist
import os
import sys
import yaml
import requests
import xmltodict
import json
import io
import re
#import skbio

from pyclassrich.gnps import Proteosafe
from pyclassrich.plots import plot_volcano


def _safe_ttest(a, b):
    if np.std(a) == 0 and np.std(b) == 0:
        return np.nan, 1.0
    try:
        return stats.ttest_ind(a, b, equal_var=False)
    except ZeroDivisionError:
        return np.nan, 1.0

def _bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    adjusted = np.full(p.shape, np.nan)
    mask = ~np.isnan(p)
    if mask.any():
        adjusted[mask] = multipletests(p[mask], method='fdr_bh')[1]
    return adjusted

def multi_class(data, cn, fnames, method):
    if len(data.groupby(cn)) <= 2:
        raise Exception('ANOVA requires a secondary index with three or more values')
    if method=='anova':
        func = stats.f_oneway
    elif method=='kruskal':
        func = stats.kruskal
    vstats = []
    for col in fnames:
        cls = []
        for k, v in data[[cn,col]].groupby(cn):
            cls.append(v[col])
        try:
            s = func(*cls)
        except:
            s = (0,1)
        vstats.append(s)
    return pd.DataFrame(vstats)

def univariate(annotation, tabgnps, params,
               feat, meta, nap_taskid='', volcano=False,
               input_dir='', filename=''):
    """ Performs the selected univariate test in all features.
    Parameters
    ----------
    annotation : str or pd.DataFrame
       Class annotation or file path
    tabgnps : str or pd.DataFrame
       Nodes from GNPS' connected components
    params : str or dict
       Params dict or file path
    feat : str or pd.DataFrame
       Feature quantification or file path
    meta : str or pd.DataFrame
       Feature metadata
    nap_taskid : str
       NAP task id
    volcano : bool
       Whether to plot
    input_dir : str
       Input dir
    filename : str
      Output filename
    Returns
    -------
    .tsv : file
       Annotated GNPS/NAP table with statistics
    .pdf : file
       Volcano plot
    """
    if type(annotation)==str:
        doutput = os.path.join(input_dir, annotation)
        ftabgnps = pd.read_csv(doutput, sep='\t')
    else:
        ftabgnps = annotation
    ctab = ftabgnps.groupby('cluster.index').apply(lambda a: a.reset_index(drop=True).loc[0,:])
    ctab.reset_index(drop=True, inplace=True)
    ctab.sort_values(['cluster.index'], inplace=True)
    ctabsel = ctab[['cluster.index', 'Identifier', 'InchiKey',
                    'kingdom_name', 'superclass_name', 'superclass_id',
                    'class_name','class_id', 'subclass_name',
                    'subclass_id', 'Smiles', 'InChI']]

    if type(feat)==str:
        doutput = os.path.join(input_dir, feat)
        feat = pd.read_csv(doutput)
    elif nap_taskid!='':
        ndict = Proteosafe(nap_taskid, 'NAP')
        ndict.get_gnps_taskid()
        gtaskid = ndict.gtaskid
        quant = Proteosafe(gtaskid, 'FBMN')
        quant.get_gnps()
        feat = quant.feat

    if type(meta)==str:
        doutput = os.path.join(input_dir, meta)
        meta = pd.read_csv(doutput, sep='\t')
    elif nap_taskid!='':
        ndict = Proteosafe(nap_taskid, 'NAP')
        ndict.get_gnps_taskid()
        gtaskid = ndict.gtaskid
        quant = Proteosafe(gtaskid, 'MZmine')
        quant.get_gnps()
        meta = quant.meta

    if type(tabgnps)==str:
        doutput = os.path.join(input_dir, tabgnps)
        tabgnps = pd.read_csv(doutput, sep='\t')
    elif nap_taskid!='':
        ndict = Proteosafe(nap_taskid, 'NAP')
        ndict.get_nap()
        tabgnps = ndict.tabgnps

    ctabsel = pd.merge(tabgnps[['cluster.index','parent.mass', 'RTMean', 'LibraryID']],
                       ctabsel, left_on='cluster.index', right_on='cluster.index')

    if type(params)==str:
        doutput = os.path.join(input_dir, params)
        with open(doutput, 'r') as stream:
            params = yaml.safe_load(stream)

    sampleid = pd.DataFrame(feat.columns[3:].tolist(),
                            columns=['sampleid'])

    fnames = feat['row ID'].tolist()
    feat2 = pd.concat([sampleid,
                       feat[feat.columns[3:]].T.reset_index(drop=True)],
                       axis=1)
    feat2.columns = ['sampleid']+fnames
    feat2 = feat2[feat2['sampleid'].str.contains('Peak area')]
    feat2['sampleid'] = feat2['sampleid'].str.replace('(.+)\\.mzX?ML .+', '\\1')
    numcols = feat2[feat2.columns[1:]]
    nonzeros = numcols[numcols != 0]
    if nonzeros.empty or nonzeros.min().min() == 0:
        mnfeat = 1.0
    else:
        mnfeat = nonzeros.min().min()
    # Make it optional?
    feat2.replace(0, mnfeat*(2/3), inplace=True)
    if params['normalization']['perform'] and \
       params['normalization']['type']=='TIC':
        feat2[feat2.columns[1:]] = feat2[feat2.columns[1:]].apply(lambda a: a/(sum(a) if sum(a) else 1), axis=1)

    meta['filename'] = meta['filename'].str.replace("\\.mzXML|\\.mzML", "")
    # should transformations be applied?
    #feat2[feat2.columns[1:]] = feat2[feat2.columns[1:]].transform(np.log10)
    meta['filename'] = meta['filename'].str.replace('\s+$', '')
    feat2['sampleid'] = feat2['sampleid'].str.replace('\s+$', '')
    feat2 = pd.merge(meta, feat2, left_on='filename',
                     right_on='sampleid')

    if 'filter' in params.keys():
        if params['filter']['perform']:
            fvalues = params['filter']['value'].split(',')
            meta = meta[~meta[params['filter']['field']].isin(fvalues)]

    if 'keep' in params.keys():
        if params['keep']['perform']:
            fvalues = params['keep']['value'].split(',')
            meta = meta[meta[params['keep']['field']].isin(fvalues)]

    if 'filter' in params.keys() or 'keep' in params.keys():
        feat2 = feat2[feat2['sampleid'].isin(meta['filename'])]

    if params['comparison']['test']=='ttest':
        cs = params['comparison']['classes'].split(',')
        cn = params['comparison']['field']
        idx0 = feat2.index[np.where(feat2[cn]==cs[0])]
        idx1 = feat2.index[np.where(feat2[cn]==cs[1])]
        ttest = feat2[fnames].apply(lambda a: _safe_ttest(a[idx0], a[idx1])).T
        ttest.columns = ['statistic', 'pvalue']
        pvals = ttest['pvalue']
        pcor = _bh_adjust(pvals)
    elif params['comparison']['test']=='wilcox':
        cs = params['comparison']['classes'].split(',')
        cn = params['comparison']['field']
        idx0 = feat2.index[np.where(feat2[cn]==cs[0])]
        idx1 = feat2.index[np.where(feat2[cn]==cs[1])]
        tkruskal = feat2[fnames].apply(lambda a: stats.kruskal(a[idx0], a[idx1])).T
        tkruskal.columns = ['statistic', 'pvalue']
        pvals = tkruskal['pvalue']
        pcor = _bh_adjust(pvals)
    elif params['comparison']['test']=='anova':
        cn = params['comparison']['field']
        if params['comparison']['classes']=='all':
            cs = feat2[cn].value_counts()
            cs = cs[cs>2].index.tolist()
        else:
            cs = params['comparison']['classes'].split(',')
        feat3 = feat2[feat2[cn].isin(cs)]
        tanova = multi_class(feat3, cn, fnames, 'anova')
        pvals = tanova['pvalue']
        pcor = _bh_adjust(pvals)
    elif params['comparison']['test']=='kruskal':
        cn = params['comparison']['field']
        if params['comparison']['classes']=='all':
            cs = feat2[cn].value_counts()
            cs = cs[cs>2].index.tolist()
        else:
            cs = params['comparison']['classes'].split(',')
        feat3 = feat2[feat2[cn].isin(cs)]
        tkruskal = multi_class(feat3, cn, fnames, 'kruskal')
        pvals = tkruskal['pvalue']
        pcor = _bh_adjust(pvals)

    # Warning merge changes the order of
    # features ids
    ctabsel = pd.merge(ctabsel,
                       feat[['row ID',  'row m/z',
                             'row retention time']],
                       left_on='cluster.index',
                       right_on='row ID', how='outer')

    if len(cs)==2:
        idx0 = feat2.index[np.where(feat2[cn]==cs[0])]
        idx1 = feat2.index[np.where(feat2[cn]==cs[1])]
        fchange = feat2[fnames].apply(lambda a:
                                      np.mean(a[idx0])/np.mean(a[idx1]) if np.mean(a[idx1]) else 1)
        fchange = fchange.replace([np.inf, -np.inf], 1.0).fillna(1.0)
        if volcano:
            vdf = pd.DataFrame([np.log2(fchange.tolist()),
                                -np.log10(pvals.tolist()),
                                -np.log10(pcor.tolist())]).T
            vdf.columns = ['fold_change', 'p-value', 'fdr']
            vthr = params['comparison']['vthr']
            pthr = -np.log10(0.05)
            vdf['Class'] = ''
            vdf['Class'] = vdf.apply(lambda a:
                                    cs[0] if a['fold_change']>vthr and a['p-value']>pthr
                                    else (cs[1]
                                    if a['fold_change'] < -vthr and a['p-value']>pthr
                                    else 'Below Threshold') , axis=1)
            palette = {cs[0]: 'red',
                       cs[1]: 'blue',
                       'Below Threshold': 'grey'}
            plot_volcano(vdf, palette, mode='pdf',
                         filename=os.path.join(input_dir, 'ggplot_volcano.pdf'))
        ctabsel.sort_values(['row ID'], inplace=True)
        stats = pd.DataFrame(index=pd.Index(fnames, dtype=str))
        stats['fchange'] = np.asarray(fchange)
        stats['pval'] = np.asarray(pvals)
        stats['cpval'] = np.asarray(pcor)
        stats = stats[~stats.index.duplicated(keep='first')]
        rowkey = ctabsel['row ID'].astype(str)
        for col in stats.columns:
            ctabsel[col] = rowkey.map(stats[col])
    else:
        fchlist = []
        for fch in range(len(cs)):
            idx0 = feat2.index[np.where(feat2[cn]==cs[fch])]
            fchlist.append(feat2[fnames].apply(lambda a:
                                           np.mean(a[idx0])/np.mean(a) if np.mean(a) else 1)
                           )
        fchange = pd.concat(fchlist, axis=1)
        fchange = fchange.replace([np.inf, -np.inf], 1.0).fillna(1.0)
        fchange.columns = [c+'_foldchange' for c in cs]

        mxfchange = fchange.apply(lambda a: a[np.where(abs(np.log2(a))==np.amax(abs(np.log2(a))))[0][0]], axis=1)

        if volcano:
            vdf = pd.DataFrame([np.log2(mxfchange.tolist()),
                                -np.log10(pvals.tolist()),
                                -np.log10(pcor.tolist())]).T
            vdf.columns = ['fold_change', 'p-value', 'fdr']
            vthr = params['comparison']['vthr']
            pthr = -np.log10(0.05)
            vdf['Class'] = ''
            vdf['Class'] = vdf.apply(lambda a:
                                    'Above Average' if a['fold_change']>vthr and a['p-value']>pthr
                                    else ('Below Average'
                                    if a['fold_change'] < -vthr and a['p-value']>pthr
                                    else 'Below Threshold') , axis=1)
            palette = {'Above Average': 'red',
                       'Below Average': 'blue',
                       'Below Threshold': 'grey'}
            plot_volcano(vdf, palette, mode='pdf',
                         filename=os.path.join(input_dir, 'ggplot_volcano.pdf'))
        ctabsel.sort_values(['row ID'], inplace=True)
        stats = pd.DataFrame(index=pd.Index(fnames, dtype=str))
        stats['fchange'] = np.asarray(mxfchange)
        stats['pval'] = np.asarray(pvals)
        stats['cpval'] = np.asarray(pcor)
        for col in fchange.columns:
            stats[col] = np.asarray(fchange[col])
        stats = stats[~stats.index.duplicated(keep='first')]
        rowkey = ctabsel['row ID'].astype(str)
        for col in stats.columns:
            ctabsel[col] = rowkey.map(stats[col])

    if filename!='':
        doutput = os.path.join(input_dir, filename)
        ctabsel.to_csv(doutput,
                       sep='\t', index=None)
    ctabsel.reset_index(drop=True, inplace=True)
    return ctabsel

nonphyl_metrics = {'braycurtis', 'canberra', 'chebyshev', 'cityblock', 'correlation', 'cosine',
                       'dice', 'euclidean', 'hamming', 'jaccard', 'kulsinski', 'mahalanobis', 'matching',
                       'rogerstanimoto', 'russellrao', 'seuclidean', 'sokalmichener', 'sokalsneath',
                       'sqeuclidean', 'wminkowski', 'yule'}

def plot_emperor(nap_taskid, metric,
                 params, out_dir,
                 features=None, metadata=None):
    """ Creates emperor plot to MZmine quantification table.
    Parameters
    ----------
    nap_taskid : str
       NAP task id
    metric : str
      Dissimilarity measure, options available in nonphyl_metrics dict
    params : dict or str
      Parameters dictionary or yml file location
    out_dir : str
      Output directory
    metadata : pandas.DataFrame
      Feature metadata if nap_taskid is None
    features : pandas.DataFrame
      Feature quantification if nap_taskid is None
    Returns
    -------
    .qzv : file
       uncompressed qsv file
    """

    """emperor_plot.py <taskid> <metric> <nap_taskid>"""

    if nap_taskid==None:
        ndict = Proteosafe(nap_taskid, 'NAP')
        ndict.get_nap()

        gnps = Proteosafe(ndict.gtaskid, 'MZmine')
        gnps.get_gnps()
        sample_metadata = metadata
        df = features
    else:
        sample_metadata = gnps.meta
        df = gnps.feat

    if type(params)==str:
        with open(os.path.join(out_dir, params), 'r') as stream:
            params = yaml.safe_load(stream)

    sample_metadata.rename(index=str, columns={"filename": "#SampleID"}, inplace=True)
    sample_metadata.columns = sample_metadata.columns.str.replace('\s', '_')

    if 'filter' in params.keys():
        if params['filter']['perform']:
            fvalues = params['filter']['value'].split(',')
            sample_metadata = sample_metadata[~sample_metadata[params['filter']['field']].isin(fvalues)]

    if 'keep' in params.keys():
        if params['keep']['perform']:
            fvalues = params['keep']['value'].split(',')
            sample_metadata = sample_metadata[sample_metadata[params['keep']['field']].isin(fvalues)]

    sample_metadata.index = sample_metadata['#SampleID']
    sample_metadata.drop(['#SampleID'], axis=1, inplace=True)
    qsample_metadata = qiime2.metadata.Metadata(sample_metadata.apply(lambda a: a.str.replace(' $', '')))

    df2 = df[df.columns[df.columns.str.contains(' Peak area')]]
    df2.columns = [re.sub('(.+\.mzX?ML) .+', '\\1', a) for a in df2.columns]
    df2.index = df['row ID'].astype(str)
    df2 = df2.T
    if 'filter' in params.keys() or 'keep' in params.keys():
        df2 = df2[df2.index.isin(sample_metadata.index)]
        df2 = df2[df2.columns[df2.apply(lambda a: sum(a)!=0).tolist()]]
    feat = Artifact.import_data("FeatureTable[Frequency]", df2)
    if params['pcoa_norm']:
        df2 = df2.apply(lambda a: a/(sum(a) if sum(a) else 1), axis=1)

    if params['pcoa_scale']:
        df2 = df2.apply(lambda a: (a-a.mean())/(a.std() if a.std() else 1), axis=0)

    dm1 = squareform(pdist(df2, metric=metric))
    dm1 = skbio.DistanceMatrix(dm1, ids=df2.index.tolist())
    dm1 = Artifact.import_data("DistanceMatrix", dm1)
    pcoa = diversity.methods.pcoa(dm1)
    emperor_plot = emperor.visualizers.plot(pcoa.pcoa,
                                            qsample_metadata)
    emperor_plot.visualization.export_data(os.path.join(out_dir,'qzv'))
    return pcoa

def create_emperor_plot(data, meta, data_index, meta_index,
                        out_dir, scale=False):

    if data_index in data.columns:
        data.set_index(data_index, inplace=True)

    if meta_index in meta.columns:
        meta.set_index(meta_index, inplace=True)
    meta.index.name = 'id'
    meta = meta[~meta.index.isnull()]

    data = data[data.index.isin(meta.index)]
    if scale:
        data = data.apply(lambda a: (a-a.mean())/a.std())

    eigvals = pd.Series(np.array([0.50, 0.25, 0.25]),
                        index=['PC1', 'PC2', 'PC3'])
    proportion_explained = pd.Series([0.34, 0.33, 0.33], index=['PC1', 'PC2', 'PC3'])
    data.columns = ['PC1', 'PC2', 'PC3']

    #data['PC1'].quantile([0.05, 0.1, 0.25, 0.5, 0.75])

    pcoa = skbio.OrdinationResults('PCoA',
           'Principal Coordinate Analysis',
            eigvals,
            data,
            proportion_explained=proportion_explained)

    metadata = qiime2.Metadata(meta)
    pcoa = Artifact.import_data('PCoAResults', pcoa)
    emperor_plot = emperor.visualizers.plot(pcoa,
                                            metadata)
    if '.qzv' in out_dir:
        emperor_plot.visualization.save(out_dir)
    else:
        emperor_plot.visualization.export_data(out_dir)
