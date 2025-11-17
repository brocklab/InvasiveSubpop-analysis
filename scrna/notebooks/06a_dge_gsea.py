# %%
import numpy as np
np.float_=np.float64
import scanpy as sc
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
import gseapy
from pathlib import Path
from gseapy import dotplot


# %%
def diff_exp(adata, groupCol, group1, group2, savePath=""):
    #Run wilcoxon rank genes groups test on group1 and group2 in groupCol
    
    if len(savePath)==0:
        print("Save path not specified")
        return
    savePath=Path(savePath)
    assert savePath.exists()
    
    adataTest = adata[adata.obs[groupCol].isin([group1, group2])]
    adataTest.obs[groupCol] = pd.Categorical(adataTest.obs[groupCol], 
                                                        categories=[group1, group2], 
                                                        ordered=True)
    indices = adataTest.obs.sort_values([groupCol]).index
    adataTest = adataTest[indices,:]
    adataTest.X=adataTest.layers['scran_norm']
    
    #Run differential expression 
    sc.tl.rank_genes_groups(adataTest, 
                            groupby=groupCol, 
                            method='wilcoxon',
                            use_raw=False, 
                            key_added='wilcoxon',
                            pts=True)
    
    #extract scores
    rnkDF=sc.get.rank_genes_groups_df(adataTest, 
                                      group=group1, 
                                      key='wilcoxon')
    dedf=rnkDF[rnkDF['pct_nz_group']>0.25]
    
    t_stats=rnkDF[['names','scores']].sort_values("scores", key=np.abs, ascending=False)
    
    #save outputs
    dedf.to_csv(savePath / f'{group1}v{group2}_DEGenes.csv')
    t_stats.to_csv(savePath/f'{group1}v{group2}_RankGenes.csv')
    
    return dedf, t_stats

# %%
def run_gse_pre(t_stats, group1, group2, geneSet="",savePath="", saveFilename=""):
    
    if len(savePath)==0:
        print("Save path not specified")
        return
    savePath=Path(savePath)
    assert savePath.exists()
    
    pre_res=gseapy.prerank(rnk=t_stats, 
                           gene_sets=geneSet,
                           min_size=5,
                           max_size=1000,
                           seed=0)
    
    pre_res.res2d.to_csv(savePath/f'{group1}v{group2}_{saveFilename}_PreRank.csv')
    
    return pre_res.res2d

# %%
#Load in adata 
file_path="../data/anndataObjects/"
adata=sc.read_h5ad(file_path+"05b_hcc1806_pheno.h5ad")

# %%
#Set save path and genesets of interest
savePath="../data/gsea"

geneSet1='MSigDB_Hallmark_2020'
saveFile1="Hall"

geneSet2="GO_Biological_Process_2023"
saveFile2="GO"

# %%
#Look at Invasive control vs Non-Invasive
groupCol="phenoLabel"
group1="High-Abundance_Control"
group2="Non-Invasive_Control"
de_iv_niv, tstat_iv_niv=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_iv_niv=run_gse_pre(tstat_iv_niv,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)

# %%
#Look at Invasive control vs Non-Invasive
groupCol="phenoLabel"
group1="High-Abundance_Control"
group2="Non-Invasive_Control"
de_iv_niv, tstat_iv_niv=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_iv_niv=run_gse_pre(tstat_iv_niv,
                        group1,
                        group2,
                        geneSet=geneSet2,
                        savePath=savePath,
                        saveFilename=saveFile2)
# %%
#PT1 vs Non Invasive
groupCol="superClusters"
group1="0,1,2"
group2="8"
de_pt1_niv, tstat_pt1_niv=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_pt1_niv=run_gse_pre(tstat_pt1_niv,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)


# %%
#PT2 vs Non Invasive
groupCol="superClusters"
group1="4,5,7"
group2="8"
de_pt2_niv, tstat_pt2_niv=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_pt2_niv=run_gse_pre(tstat_pt2_niv,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)



# %%
#IV1 vs Non Invasive
groupCol="superClusters"
group1="3,10"
group2="8"
de_iv1_niv, tstat_iv1_niv=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_iv1_niv=run_gse_pre(tstat_iv1_niv,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)



# %%
#IV2 vs Non Invasive
groupCol="superClusters"
group1="9,12"
group2="8"
de_iv2_niv, tstat_iv2_niv=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_iv2_niv=run_gse_pre(tstat_iv2_niv,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)



# %%
#PT1 vs PT2
groupCol="superClusters"
group1="0,1,2"
group2="4,5,7"
de_pt1_pt2, tstat_pt1_pt2=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_pt1_pt2=run_gse_pre(tstat_pt1_pt2,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)



# %%
#Inv1 vs Inv2
groupCol="superClusters"
group1="3,10"
group2="9,12"
de_iv1_iv2, tstat_iv1_iv2=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_iv1_iv2=run_gse_pre(tstat_iv1_iv2,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)



# %%
#PT1 vs Inv1
groupCol="superClusters"
group1="3,10"
group2="0,1,2"
de_pt1_iv1, tstat_pt1_iv1=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_pt1_iv1=run_gse_pre(tstat_pt1_iv1,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)


# %%
#PT2 vs Inv2
groupCol="superClusters"
group1="9,12"
group2="4,5,7"
de_pt2_iv2, tstat_pt2_iv2=diff_exp(adata,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_pt2_iv2=run_gse_pre(tstat_pt2_iv2,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)



# %%
# Mega Cluster 1 (inv) vs all of parental
mc1_inv=adata[(adata.obs['treatment']=="Invasive") & (adata.obs['superClusters']=="3,10")]
control=adata[adata.obs['treatment']=="Control"]

mc1_inv.obs['group']="MegaCluster-1"
control.obs['group']="Control"
combined=mc1_inv.concatenate(control, 
                             batch_key="group",
                             batch_categories=['MegaCluster-1','Control'],
                             index_unique=None)

groupCol="group"
group1="MegaCluster-1"
group2="Control"
de_MC1_pt, tstat_MC1_pt=diff_exp(combined,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_MC1_pt=run_gse_pre(tstat_MC1_pt,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)


# %%
# Mega Cluster 2 (inv) vs all of parental
mc2_inv=adata[(adata.obs['treatment']=="Invasive") & (adata.obs['superClusters']=="9,12")]
control=adata[adata.obs['treatment']=="Control"]

mc2_inv.obs['group']="MegaCluster-2"
control.obs['group']="Control"
combined=mc2_inv.concatenate(control, 
                             batch_key="group",
                             batch_categories=['MegaCluster-2','Control'],
                             index_unique=None)

groupCol="group"
group1="MegaCluster-2"
group2="Control"
de_MC2_pt, tstat_MC2_pt=diff_exp(combined,
                                 groupCol,
                                 group1,
                                 group2,
                                 savePath=savePath)

gsea_MC2_pt=run_gse_pre(tstat_MC2_pt,
                        group1,
                        group2,
                        geneSet=geneSet1,
                        savePath=savePath,
                        saveFilename=saveFile1)

# %%
