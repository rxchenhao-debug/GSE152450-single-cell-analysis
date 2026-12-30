#!/usr/bin/env python3
"""Scanpy pipeline for GSE152450 with sample-aware, non-cell-level inference."""
from __future__ import annotations
import os, gzip, shlex, json, platform, collections, datetime as dt, shutil, re, hashlib
from importlib.metadata import version as package_version
from pathlib import Path
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'analysis_results'; OUT.mkdir(exist_ok=True)
os.environ.setdefault('MPLCONFIGDIR',str(OUT/'mplconfig'))
os.environ.setdefault('NUMBA_CACHE_DIR',str(OUT/'numba_cache'))
os.environ.setdefault('NUMBA_NUM_THREADS','4')
os.environ.setdefault('OMP_NUM_THREADS','4')
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
os.environ.setdefault('MKL_NUM_THREADS','4')
import anndata as ad
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import adjusted_rand_score
from sklearn.neighbors import NearestNeighbors

MATRIX=ROOT/'data'/'GSM4616047_scRNA-Seq_of_enriched_monocytes_matrix.txt.gz'
SEED=152450
TAG_MAP={'SampleTag06_hs':('HI1','Healthy'),'SampleTag07_hs':('HI2','Healthy'),
         'SampleTag08_hs':('KD1','KD'),'SampleTag09_hs':('KD2','KD')}
SAMPLE_META={'HI1':{'timepoint':'well-child check'},
 'HI2':{'timepoint':'well-child check'},
 'KD1':{'timepoint':'acute KD'},
 'KD2':{'timepoint':'acute KD'}}
SIGNATURES={
 'Classical-like (CM)':['S100A8','S100A9','S100A12','LYZ','FCN1','CD14','VCAN'],
 'Intermediate-like (IM)':['HLA-DRA','HLA-DPA1','HLA-DPB1','HLA-DQA1','CD74','CD1C','CD14'],
 'Non-classical-like (NCM)':['FCGR3A','MS4A7','LST1','CX3CR1','CDKN1C','SIGLEC10'],
 'Lymphoid-like (T/NK)':['CD3D','CD3E','TRAC','TRBC1','TRBC2','NKG7','GNLY','KLRD1','IL7R','CD247']}

def load_matrix():
    samples=[]; cell_index=[]; dparts=[]; iparts=[]; indptr=[0]; row_width=collections.Counter()
    with gzip.open(MATRIX,'rt',encoding='utf-8') as f:
        header=shlex.split(f.readline()); genes=header[2:]
        for lineno,line in enumerate(f,start=2):
            fields=line.split()
            if not fields: continue
            row_width[len(fields)]+=1
            if len(fields)!=len(genes)+3: raise ValueError(f'line {lineno} has {len(fields)} fields, expected {len(genes)+3}')
            cell_index.append(fields[0].strip('"')); samples.append(fields[2].strip('"'))
            x=np.fromiter((int(v) for v in fields[3:]),dtype=np.int32,count=len(genes)); nz=np.flatnonzero(x)
            iparts.append(nz.astype(np.int32,copy=False)); dparts.append(x[nz]); indptr.append(indptr[-1]+len(nz))
    data=np.concatenate(dparts); indices=np.concatenate(iparts)
    matrix=sparse.csr_matrix((data,indices,np.asarray(indptr,dtype=np.int64)),shape=(len(samples),len(genes)),dtype=np.int32)
    obs=pd.DataFrame(index=pd.Index(cell_index,name='cell_index')); obs['sample_tag']=samples
    obs['sample_id']=obs.sample_tag.map(lambda t:TAG_MAP.get(t,('Unknown','Unknown'))[0])
    obs['condition']=obs.sample_tag.map(lambda t:TAG_MAP.get(t,('Unknown','Unknown'))[1])
    obs['tag_status']=np.select([obs.sample_tag.eq('Undetermined'),obs.sample_tag.eq('Multiplet'),obs.sample_tag.str.match(r'^SampleTag\d+_')],['Unassigned','Multiplet','Assigned'],default='Other')
    return genes,matrix,obs,row_width

def qc(genes,counts,obs,row_width):
    var=pd.DataFrame(index=pd.Index(genes,name='gene'))
    var['mt']=[g.upper().startswith(('MT-','MT.')) for g in genes]
    var['ribo']=[g.upper().startswith(('RPL','RPS')) for g in genes]
    var['hb']=[g.upper().startswith(('HBA','HBB','HBG','HBD')) for g in genes]
    a=ad.AnnData(X=counts,obs=obs.copy(),var=var)
    sc.pp.calculate_qc_metrics(a,qc_vars=['mt','ribo','hb'],percent_top=None,log1p=False,inplace=True)
    # Main conservative filter, kept identical to the earlier exploratory report.
    a.obs['qc_pass']=(a.obs.tag_status.eq('Assigned') & a.obs.n_genes_by_counts.ge(300) & a.obs.total_counts.ge(500) & a.obs.pct_counts_mt.le(20))
    a.obs['qc_strict']=(a.obs.tag_status.eq('Assigned') & a.obs.n_genes_by_counts.ge(500) & a.obs.total_counts.ge(1000) & a.obs.pct_counts_mt.le(15))
    a.obs['high_count_flag']=False
    for tag,ix in a.obs.groupby('sample_tag',observed=True).groups.items():
        if tag not in TAG_MAP: continue
        d=a.obs.loc[ix]; q3u=d.total_counts.quantile(.75); iqu=q3u-d.total_counts.quantile(.25)
        q3g=d.n_genes_by_counts.quantile(.75); iqg=q3g-d.n_genes_by_counts.quantile(.25)
        a.obs.loc[ix,'high_count_flag']=(d.total_counts.gt(q3u+3*iqu)|d.n_genes_by_counts.gt(q3g+3*iqg)).to_numpy()
    a.obs.to_csv(OUT/'cell_qc.csv')
    rows=[]
    for tag,d in a.obs.groupby('sample_tag',observed=True):
        sid,cond=TAG_MAP.get(tag,('Unknown','Unknown'))
        rows.append({'sample_tag':tag,'sample_id':sid,'condition':cond,'cells':len(d),
          'median_umi':d.total_counts.median(),'median_genes':d.n_genes_by_counts.median(),
          'median_mito_pct':d.pct_counts_mt.median(),'median_ribo_pct':d.pct_counts_ribo.median(),
          'median_hb_pct':d.pct_counts_hb.median(),'main_qc_cells':int(d.qc_pass.sum()),
          'strict_qc_cells':int(d.qc_strict.sum()),'multiplet_calls':int(d.tag_status.eq('Multiplet').sum()),
          'high_count_flags':int(d.high_count_flag.sum())})
    pd.DataFrame(rows).to_csv(OUT/'qc_summary_by_tag.csv',index=False)
    sens=[]
    for name,mask in [('main',a.obs.qc_pass),('strict',a.obs.qc_strict)]:
        for tag,d in a.obs.loc[mask].groupby('sample_tag',observed=True):
            sid,cond=TAG_MAP[tag]
            sens.append({'filter':name,'sample_tag':tag,'sample_id':sid,'condition':cond,'cells':len(d)})
        sens.append({'filter':name,'sample_tag':'TOTAL','sample_id':'','condition':'','cells':int(mask.sum())})
    pd.DataFrame(sens).to_csv(OUT/'qc_filter_sensitivity.csv',index=False)
    sha=hashlib.sha256()
    with MATRIX.open('rb') as raw_file:
        for chunk in iter(lambda:raw_file.read(1024*1024),b''): sha.update(chunk)
    audit={'input_file':str(MATRIX.relative_to(ROOT)),'sha256':sha.hexdigest(),'cells':int(counts.shape[0]),'genes':int(counts.shape[1]),
           'duplicate_gene_symbols':int(len(genes)-len(set(genes))),'gene_identifier_type':'gene symbols',
           'nonzero_counts':int(counts.nnz),'header_columns_including_two_metadata':int(len(genes)+2),
           'data_row_width_distribution':dict(row_width),'metadata_offset_note':'Data rows have three metadata fields; third field is SampleTag call; header omits its label.'}
    (OUT/'input_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    manifest=[]
    for tag in sorted(a.obs.sample_tag.unique()):
        sid,cond=TAG_MAP.get(tag,('Unknown','Unknown'))
        sample_info=SAMPLE_META.get(sid,{'timepoint':'unknown'})
        manifest.append({'sample_tag':tag,'sample_id':sid,'patient_id':sid,'paper_label':f'Enriched monocytes - {sid}' if sid!='Unknown' else tag,
                         'condition':cond,'timepoint':sample_info['timepoint'],
                         'platform':'Illumina NovaSeq 6000',
                         'chemistry':'BD Rhapsody WTA + sample-tag library','library_run':'SRR12014208 shared GEX; SRR12014209 shared tag library',
                         'matrix_path':str(MATRIX.relative_to(ROOT)),'vdj_path':'not present','paired_set':'no pair',
                         'cells':int(a.obs.sample_tag.eq(tag).sum()),'assayed_modality':'GEX + sample-tag call','independent_capture':'single pooled BD Rhapsody capture'})
    pd.DataFrame(manifest).to_csv(OUT/'sample_manifest.csv',index=False)
    return a

def build_neighbor_graph(a,n_neighbors=20):
    # Construct explicit csr_matrix objects to avoid the csr_array incompatibility
    # between this installed Scanpy and SciPy 1.15 in Scanpy's internal shortcut.
    coords=np.asarray(a.obsm['X_pca'][:,:30],dtype=np.float32)
    k=min(n_neighbors+1,len(coords))
    dist,ix=NearestNeighbors(n_neighbors=k,metric='cosine',n_jobs=-1).fit(coords).kneighbors(coords)
    rows=np.repeat(np.arange(len(coords)),k-1); cols=ix[:,1:].reshape(-1); vals=dist[:,1:].reshape(-1)
    dmat=sparse.csr_matrix((vals,(rows,cols)),shape=(len(coords),len(coords)),dtype=np.float32)
    dmat=dmat.maximum(dmat.T).tocsr()
    weights=np.exp(-vals)
    conn=sparse.csr_matrix((weights,(rows,cols)),shape=(len(coords),len(coords)),dtype=np.float32)
    conn=conn.maximum(conn.T).tocsr(); conn.setdiag(0); conn.eliminate_zeros()
    a.obsp['distances']=dmat; a.obsp['connectivities']=conn
    a.uns['neighbors']={'connectivities_key':'connectivities','distances_key':'distances',
                        'params':{'n_neighbors':n_neighbors,'metric':'cosine','method':'sklearn_exp_neg_distance'}}

def prepare_and_cluster(a):
    a=a[a.obs.qc_pass].copy()
    a.layers['counts']=a.X.copy()
    sc.pp.normalize_total(a,target_sum=1e4)
    sc.pp.log1p(a)
    a.raw=a.copy()
    sc.pp.highly_variable_genes(a,n_top_genes=2000,flavor='seurat',subset=False)
    sc.tl.pca(a,n_comps=30,mask_var='highly_variable',svd_solver='arpack',random_state=SEED)
    build_neighbor_graph(a,n_neighbors=20)
    sc.tl.umap(a,min_dist=.35,spread=1.0,random_state=SEED)
    resolutions=[.4,.8,1.2]
    for r in resolutions:
        key='leiden_r'+str(r).replace('.','_')
        sc.tl.leiden(a,resolution=r,key_added=key,flavor='igraph',directed=False,n_iterations=2,random_state=SEED)
    primary='leiden_r0_8'
    sens=[]
    for key in ['leiden_r0_4','leiden_r0_8','leiden_r1_2']:
        labs=a.obs[key].astype(str)
        sizes=labs.value_counts()
        sens.append({'resolution_key':key,'clusters':labs.nunique(),'min_cluster_cells':int(sizes.min()),
                     'clusters_under_1pct':int((sizes < .01*len(a)).sum()),'smallest_cluster_pct':float(sizes.min()/len(a)*100),'adjusted_rand_index':np.nan})
    for ka,kb in [('leiden_r0_4','leiden_r0_8'),('leiden_r0_8','leiden_r1_2'),('leiden_r0_4','leiden_r1_2')]:
        sens.append({'resolution_key':f'ARI {ka} vs {kb}','clusters':np.nan,'min_cluster_cells':np.nan,'clusters_under_1pct':np.nan,
                     'smallest_cluster_pct':np.nan,'adjusted_rand_index':adjusted_rand_score(a.obs[ka].astype(str),a.obs[kb].astype(str))})
    pd.DataFrame(sens).to_csv(OUT/'leiden_resolution_sensitivity.csv',index=False)
    # Strict QC subset is independently reprocessed on the same variable features for sensitivity.
    strict=a[a.obs.qc_strict].copy()
    if len(strict)>100:
        sc.tl.pca(strict,n_comps=30,mask_var='highly_variable',svd_solver='arpack',random_state=SEED)
        build_neighbor_graph(strict,n_neighbors=20)
        sc.tl.leiden(strict,resolution=.8,key_added='strict_leiden',flavor='igraph',directed=False,n_iterations=2,random_state=SEED)
        strict_ari=adjusted_rand_score(a.obs.loc[strict.obs_names,primary].astype(str),strict.obs.strict_leiden.astype(str))
        pd.DataFrame([{'filter':'main','cells':len(a),'clusters':a.obs[primary].nunique(),'ARI_on_shared_cells':np.nan},
                      {'filter':'strict','cells':len(strict),'clusters':strict.obs.strict_leiden.nunique(),'ARI_on_shared_cells':strict_ari}]).to_csv(OUT/'reclustering_filter_sensitivity.csv',index=False)
    return a,primary

def marker_annotations(a,cluster_key):
    genes=list(a.raw.var_names); gmap={g.upper().replace('-','.'):i for i,g in enumerate(genes)}
    sigix={name:[gmap[g.upper().replace('-','.')] for g in panel if g.upper().replace('-','.') in gmap] for name,panel in SIGNATURES.items()}
    score_rows=[]
    for name,ix in sigix.items():
        if not ix: a.obs['score_'+name]=0.0
        else: a.obs['score_'+name]=np.asarray(a.raw.X[:,ix].mean(axis=1)).ravel()
    summary=[]
    for cl,d in a.obs.groupby(cluster_key,observed=True):
        scores={name:float(d['score_'+name].mean()) for name in SIGNATURES}
        rank=sorted(scores.items(),key=lambda z:z[1],reverse=True)
        label=rank[0][0] if rank[0][1]-rank[1][1]>=.10 else 'Mixed state / uncertain'
        summary.append({'cluster':str(cl),'cells':len(d),'exploratory_label':label,
                        'sample_tags':', '.join(sorted(d.sample_tag.unique())),**{'score_'+k:v for k,v in scores.items()}})
    clsum=pd.DataFrame(summary); clsum.to_csv(OUT/'cluster_annotation_summary.csv',index=False)
    cmap=dict(zip(clsum.cluster,clsum.exploratory_label)); a.obs['cell_state']=a.obs[cluster_key].astype(str).map(cmap).astype('category')
    sc.tl.rank_genes_groups(a,groupby=cluster_key,method='wilcoxon',use_raw=True,mask_var='highly_variable',pts=True, tie_correct=True)
    marker=[]
    for cl in a.obs[cluster_key].cat.categories if hasattr(a.obs[cluster_key],'cat') else sorted(a.obs[cluster_key].astype(str).unique()):
        try: tab=sc.get.rank_genes_groups_df(a,group=str(cl),pval_cutoff=None).head(30)
        except Exception: continue
        for _,r in tab.iterrows(): marker.append({'cluster':str(cl),'gene':r.get('names'),'scores':r.get('scores'),
          'logfoldchanges':r.get('logfoldchanges'),'pvals':r.get('pvals'),'pvals_adj':r.get('pvals_adj'),
          'pct_nz_group':r.get('pct_nz_group',np.nan),'pct_nz_reference':r.get('pct_nz_reference',np.nan)})
    pd.DataFrame(marker).to_csv(OUT/'cluster_ranked_markers.csv',index=False)
    a.obs.to_csv(OUT/'cell_annotations.csv')
    return clsum

def sample_composition(a):
    obs=a.obs.copy(); obs['sample_id']=obs.sample_tag.map(lambda t:TAG_MAP[t][0]); obs['condition']=obs.sample_tag.map(lambda t:TAG_MAP[t][1])
    for col,name in [('cell_state','state'),('leiden_r0_8','cluster')]:
        tab=obs.groupby(['sample_tag','sample_id','condition',col],observed=True).size().rename('cells').reset_index().rename(columns={col:name})
        tab['fraction_pct']=100*tab.cells/tab.groupby('sample_tag',observed=True).cells.transform('sum')
        tab.to_csv(OUT/f'{name}_composition_by_sample.csv',index=False)
        cond=tab.groupby(['condition',name],observed=True).agg(mean_fraction_pct=('fraction_pct','mean'),sd_fraction_pct=('fraction_pct','std'),n_samples=('sample_tag','nunique'),mean_cells=('cells','mean')).reset_index()
        cond.to_csv(OUT/f'{name}_composition_by_condition.csv',index=False)
    return obs

def pseudobulk(a,obs):
    genes=list(a.var_names); profiles=[]; profile_meta=[]
    for tag,(sid,condition) in TAG_MAP.items():
        for state in sorted(obs.cell_state.astype(str).unique()):
            cells=obs.index[(obs.sample_tag==tag)&(obs.cell_state.astype(str)==state)]
            ix=a.obs_names.get_indexer(cells)
            if len(ix)<20: continue
            raw=a.layers['counts'][ix]
            counts=np.asarray(raw.sum(axis=0)).ravel().astype(np.int64)
            profiles.append(pd.DataFrame({'state':state,'gene':genes,sid:counts}))
            profile_meta.append({'sample_tag':tag,'sample_id':sid,'condition':condition,'state':state,'cells':len(ix),'library_umi':int(counts.sum())})
    pm=pd.DataFrame(profile_meta); pm.to_csv(OUT/'pseudobulk_profile_metadata.csv',index=False)
    allstates=[]
    for state in sorted(obs.cell_state.astype(str).unique()):
        block=pd.DataFrame({'state':state,'gene':genes})
        for sid in ['HI1','HI2','KD1','KD2']:
            match=[p for p in profiles if p.state.iloc[0]==state and sid in p.columns]
            if match: block[sid]=match[0][sid].to_numpy()
            else: block[sid]=np.nan
        allstates.append(block)
    pb=pd.concat(allstates,ignore_index=True)
    pb.to_csv(OUT/'pseudobulk_counts_by_state.csv.gz',index=False,compression='gzip')
    return pm,pb

def sensitivity_and_figures(a,primary):
    pal=plt.get_cmap('tab10')
    def catplot(key,path,title):
        vals=a.obs[key].astype(str).to_numpy(); cats=sorted(np.unique(vals)); xy=a.obsm['X_umap']
        fig,ax=plt.subplots(figsize=(9,7),dpi=160)
        for i,c in enumerate(cats):
            ix=vals==c; ax.scatter(xy[ix,0],xy[ix,1],s=5,alpha=.78,color=pal(i%10),label=c,linewidths=0,rasterized=True)
        ax.set_title(title); ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2'); ax.set_xticks([]); ax.set_yticks([]); ax.legend(frameon=False,bbox_to_anchor=(1.02,1),loc='upper left',markerscale=2)
        fig.tight_layout(); fig.savefig(OUT/path,bbox_inches='tight'); plt.close(fig)
    catplot(primary,'umap_by_cluster.png','GSE152450 QC-pass cells by Leiden cluster, r=0.8')
    catplot('sample_tag','umap_by_sample_tag.png','GSE152450 QC-pass cells by sample-tag call')
    catplot('condition','umap_by_condition.png','GSE152450 QC-pass cells by condition')
    catplot('cell_state','umap_by_cell_state.png','GSE152450 QC-pass cells by marker-score state')
    # QC distribution panels by donor sample
    obs=a.obs; tags=[t for t in TAG_MAP if t in obs.sample_tag.unique()]
    fig,axes=plt.subplots(1,3,figsize=(14,4.5),dpi=150)
    for ax,col,label in zip(axes,['total_counts','n_genes_by_counts','pct_counts_mt'],['UMIs per cell','Detected genes per cell','Mitochondrial counts (%)']):
        values=[obs.loc[obs.sample_tag==t,col].to_numpy() for t in tags]
        ax.boxplot(values,tick_labels=[TAG_MAP[t][0] for t in tags],showfliers=False); ax.set_title(label); ax.tick_params(axis='x',rotation=25)
    fig.tight_layout(); fig.savefig(OUT/'qc_by_sample.png',bbox_inches='tight'); plt.close(fig)

def report(a,primary,clsum,pm,pb):
    q= pd.read_csv(OUT/'qc_summary_by_tag.csv'); states=pd.read_csv(OUT/'state_composition_by_condition.csv')
    clusters=pd.read_csv(OUT/'leiden_resolution_sensitivity.csv')
    software={'Python':platform.python_version(),'Scanpy':package_version('scanpy'),'AnnData':package_version('anndata'),'NumPy':np.__version__,'SciPy':scipy.__version__,'pandas':pd.__version__,'UMAP':package_version('umap-learn'),'Matplotlib':matplotlib.__version__}
    (OUT/'software_versions.json').write_text(json.dumps(software,indent=2),encoding='utf-8')
    qh=q.round(2).to_html(index=False,border=0,classes='data'); sh=states.round(2).to_html(index=False,border=0,classes='data')
    ch=clusters.round(3).to_html(index=False,border=0,classes='data'); clh=clsum.round(3).to_html(index=False,border=0,classes='data')
    pmeta=pm.round(2).to_html(index=False,border=0,classes='data')
    tnk_kd2=pm[(pm.state=='Lymphoid-like (T/NK)')&(pm.sample_id=='KD2')]
    tnk_kd2_cells=int(tnk_kd2.cells.sum()) if len(tnk_kd2) else 0
    tnk_de_note='included in pseudobulk testing' if tnk_kd2_cells>=20 else 'omitted from pseudobulk testing because it is below the 20-cell minimum'
    htmltext=f'''<!doctype html><html lang="zh"><head><meta charset="utf-8"><title>GSE152450 标准单细胞流程重分析</title><style>body{{font:16px/1.65 Arial,"Microsoft YaHei",sans-serif;max-width:1220px;margin:30px auto;padding:0 22px;color:#17202a}}h1,h2{{color:#15324b}}h3{{margin-top:24px}}.warn{{background:#fff0ee;padding:14px 18px;border-left:5px solid #c44536}}.note{{background:#fff4d6;padding:14px 18px;border-left:5px solid #d99000}}.data{{border-collapse:collapse;font-size:13px;width:100%;margin:12px 0 25px}}.data th,.data td{{border-bottom:1px solid #dde3ea;padding:5px 8px;text-align:left}}.data th{{background:#edf3f7}}img{{max-width:100%;height:auto;border:1px solid #d8dee8;margin:8px 0}}code{{background:#f1f3f5;padding:2px 4px}}</style></head><body>
<h1>GSE152450 单细胞 RNA-seq 流程重分析</h1><p>运行日期 {dt.date.today().isoformat()}。原始处理后矩阵 {a.n_obs:,} 个 QC 通过细胞，{a.n_vars:,} 个基因。样本映射由用户提供。</p>
<div class="warn"><b>研究设计。</b>HI1/HI2 为健康婴儿，KD1/KD2 为 KD 患者，每组 n=2。Sample-tag 与样本映射见 <code>sample_manifest.csv</code>。四份供者样品在 BD Rhapsody 同一 pooled capture 中标记后混合，因此 capture 是单一技术批次，不能把 GSM 或细胞当成额外生物学重复。</div>
<h2>输入审计</h2><p>输入为 GEO 的单细胞表达矩阵。行是细胞、列是基因。检测到行宽比表头多一个字段，分析按三列元数据读取，第三列为 sample-tag call，表达矩阵从第四列开始。基因列为符号，重复符号数量和 SHA256 校验值记录在 <code>input_audit.json</code>。原始 count layer 保存在分析对象中，源文件未修改。</p>
<h2>样本级质控</h2><p>主要筛选为明确 sample-tag call、至少 300 个基因、至少 500 UMI、线粒体比例不超过 20%。严格敏感性筛选使用至少 500 个基因、至少 1,000 UMI、线粒体比例不超过 15%，并单独重新聚类。高计数离群细胞保留并标记。</p>{qh}<img src="qc_by_sample.png" alt="QC distributions by donor">
<p>未判定标签和供应商标为 Multiplet 的细胞不进入主要分析。计数离群标记使用每个 sample tag 的 Q3+3×IQR。由于没有原始液滴矩阵，无法评估环境 RNA。</p>
<div class="note">对主要 QC 通过细胞按样本运行 scDblFinder，doublet 率由算法估计。没有 cell-loading 信息，无法用实际上样数量校准预期双细胞率。预测结果用于候选标记和敏感性检查，不等于实验确认。</div>
<h2>降维与多分辨率聚类</h2><p>对主要筛选细胞进行每细胞 10,000 UMI 归一化、log1p、Seurat 风格高变基因筛选和 PCA。Scanpy 版本与 SciPy 版本的内部稀疏图接口不兼容，因此用 scikit-learn 构建对称 20 近邻余弦图，以 exp(-distance) 加权，再运行 Leiden 与 UMAP。Leiden 评估 resolution 0.4、0.8、1.2，并用 adjusted Rand index 描述标签一致性。主展示使用 r=0.8，敏感性结果见下表。没有做 Harmony，样本在单一 pooled capture 中，不存在多批次整合需求。</p>{ch}<img src="umap_by_cluster.png" alt="UMAP by cluster"><img src="umap_by_sample_tag.png" alt="UMAP by sample tag"><img src="umap_by_condition.png" alt="UMAP by condition">
<h2>细胞注释和标志基因</h2><p>以 marker genes 做探索性注释，CM/IM/NCM 与 T/NK 面板包含多个经典标志。cluster-level Wilcoxon 只用于找 marker，不作为疾病差异检验。单细胞参考映射包和参考对象未安装，因此没有 SingleR/HPCA/Monaco 参考标签。按 sample-tag 显示的 UMAP 发现 KD1 与其他供者分离较明显，不能仅凭该图将差异归因于 KD 状态。保留混合或不确定群。</p>{clh}<img src="umap_by_cell_state.png" alt="UMAP by marker-defined state"><p>完整 cluster marker rankings 见 <code>cluster_ranked_markers.csv</code>。</p>
<h2>样本级组成</h2><p>先按每位婴儿计算比例，再列出组内均值和标准差。每组只有两位婴儿，没有运行 propeller/scCODA 的显著性推断。</p>{sh}
<h2>伪总体差异表达</h2><p>以 uncorrected raw UMI counts 汇总 sample × marker-defined cell state。每个 profile 至少 20 个细胞。使用 edgeR robust quasi-likelihood，filterByExpr、TMM normalization，并以 unpaired KD vs Healthy 模型分析。每组 n=2，所有 DE 结果都属探索性，FDR 在每个细胞状态内单独调整。T/NK-like 的 KD2 有 {tnk_kd2_cells} 个细胞，{tnk_de_note}。模型结果见 <code>edgeR_pseudobulk_DE_by_state.csv</code>，各供者原始伪总体计数见 <code>pseudobulk_counts_by_state.csv.gz</code>。</p>{pmeta}
<h2>工作流程限制和缺失输入</h2><ul><li>原论文报告 8,880 个起始细胞，6,283 个通过其质控。本次不同阈值保留 {a.n_obs:,} 个，严格阈值重聚类结果另见 <code>reclustering_filter_sensitivity.csv</code>。</li><li>只有处理后细胞矩阵，没有原始液滴数据、原始 FASTQ 本地副本或独立 feature/barcode 文件。</li><li>没有 TCR/BCR contig 文件，因此不做受体分析。</li><li>scDblFinder 对主要 QC 通过细胞按样本运行，汇总见 <code>scDblFinder_summary_by_sample.csv</code>。没有 cell-loading 信息用于校准 doublet 率。</li><li>每组仅两个生物学样本，且样本标签在 UMAP 上可能分离。DE FDR 和组成均值需要独立队列复核。</li><li>本机没有可用的 GO、Reactome 或 MSigDB 基因集库，且每组样本数仅为 2，未做通路富集。</li></ul>
<h2>主要输出</h2><ul><li>本仓库包含可复现脚本、HTML 报告、图片和样本级/亚群级汇总。</li><li>伪总体差异分析结果与 edgeR 诊断文件见 <code>edgeR_*.csv</code>。</li><li>主要聚类、组成、QC 和亚群汇总见对应 CSV 文件。</li><li>原始矩阵、逐细胞表格和大型 AnnData 对象因体积及逐细胞内容未放入仓库，可从 GEO 下载矩阵后重新运行。</li></ul>
<p>GEO <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152450">GSE152450</a>；论文 <a href="https://doi.org/10.2147/JIR.S293993">10.2147/JIR.S293993</a></p></body></html>'''
    (OUT/'GSE152450_analysis_report_zh.html').write_text(htmltext,encoding='utf-8')

def main():
    sc.settings.verbosity=2; sc.settings.figdir=str(OUT); sc.settings.set_figure_params(dpi=140,facecolor='white',frameon=False)
    print('Reading sparse counts from',MATRIX,flush=True)
    genes,counts,obs,widths=load_matrix(); print('Input',counts.shape,counts.nnz,flush=True)
    a=qc(genes,counts,obs,widths); print('QC passed',int(a.obs.qc_pass.sum()),'strict',int(a.obs.qc_strict.sum()),flush=True)
    a,primary=prepare_and_cluster(a); print('Leiden clusters',a.obs[primary].nunique(),flush=True)
    clsum=marker_annotations(a,primary); obs=sample_composition(a)
    pm,pb=pseudobulk(a,obs)
    sensitivity_and_figures(a,primary)
    a.write_h5ad(OUT/'GSE152450_qc_annotated.h5ad',compression='gzip')
    (OUT/'software_versions.json').write_text(json.dumps({'Python':platform.python_version(),'Scanpy':package_version('scanpy'),'AnnData':package_version('anndata'),'NumPy':np.__version__,'SciPy':scipy.__version__,'pandas':pd.__version__,'UMAP':package_version('umap-learn'),'Matplotlib':matplotlib.__version__},indent=2),encoding='utf-8')
    shutil.copy2(Path(__file__),OUT/'run_gse152450_scanpy.py')
    shutil.copy2(ROOT/'run_gse152450_edgeR.R',OUT/'run_gse152450_edgeR.R')
    report(a,primary,clsum,pm,pb)
    print('Wrote Scanpy outputs to',OUT,flush=True)

if __name__=='__main__': main()
