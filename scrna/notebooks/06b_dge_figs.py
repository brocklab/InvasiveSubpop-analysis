# %%
import numpy as np
np.float_=np.float64
import scanpy as sc
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from pathlib import Path
from gseapy import dotplot
from pathlib import Path
from adjustText import adjust_text

# %%
def load_degs_gsea(group1, group2,geneset,filePath):
    filePath=Path(filePath)
    degs= pd.read_csv(filePath / f'{group1}v{group2}_DEGenes.csv')
    gsea= pd.read_csv(filePath/f'{group1}v{group2}_{geneset}_PreRank.csv')
    return degs, gsea

# %%
def volcano_plot(dedf, 
                 pval_cutoff=0.05, 
                 logFC_cutoff=0.2, 
                 annotate_top_n=0, 
                 annotate_logFC_cutoff=1,
                 highlight_genes=None,
                 savePath=None,
                 saveName=None):
    
    sig_genes=dedf['pvals']<pval_cutoff
    up_genes= (dedf['logfoldchanges']>logFC_cutoff) & sig_genes
    down_genes=(dedf['logfoldchanges']< -1* logFC_cutoff) & sig_genes
    else_genes= ~(up_genes|down_genes)
    
    fig, ax= plt.subplots()
    
    for f, color in ((up_genes, "blue"), (down_genes,"red"), (else_genes, "grey")):
        ax.scatter(
            x=dedf[f]['logfoldchanges'],
            y=-np.log10(dedf[f]['pvals']),
            c=color,
            s=5
        )
    
    ax.annotate(
        f'{up_genes.sum()} up-regulated',
        (0.95,1.01),
        xycoords='axes fraction',
        ha="right"
    )
    ax.annotate(
        f'{down_genes.sum()} down-regulated',
        (0.05,1.01),
        xycoords='axes fraction',
        ha="left"
    )
    x_lim=dedf["logfoldchanges"].abs().max()*1.1
    ax.set_xlim(-1*x_lim, x_lim)
    ax.axhline(-1*np.log10(pval_cutoff), color="black", linestyle="--")
    
    ax.axvline(logFC_cutoff, color="black", linestyle="--")
    ax.axvline(-1*logFC_cutoff, color="black", linestyle="--")
    ax.set(xlabel=r"$\log_{2}(FC)$", ylabel=r"$-\log_{10}(pval)$")
    
    texts=[]
    
    if annotate_top_n > 0:
        mask = dedf['logfoldchanges'].abs() > annotate_logFC_cutoff
        filtered = dedf[mask]
        top_filtered = filtered.nsmallest(annotate_top_n, 'pvals')

        for i, (_, row) in enumerate(top_filtered.iterrows()):
            x = row['logfoldchanges']
            y = -np.log10(row['pvals'])
            text=ax.text(x,y, row['names'], 
                         fontsize=12,
                         ha="center", va="bottom", 
                         color="black")
            texts.append(text)
    
    # Manual annotation of user-specified genes
    if highlight_genes:
        selected = dedf[dedf['names'].isin(highlight_genes)]
        for _, row in selected.iterrows():
            x = row['logfoldchanges']
            y = -np.log10(row['pvals'])
            text=ax.text(x,y, row['names'], fontsize=10, 
                         ha="center", va="bottom", color="black", fontweight='bold')
            texts.append(text)
    
    #adjust text 
    adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="black", lw=0.5))
            
    # Save figure if a path is given
    if savePath:
        plt.savefig(savePath+saveName, dpi=700, bbox_inches='tight')
    plt.show()


# %% 
def dotplot_combo(combolist, 
                  sample_names,
                  colors, 
                  xmin=-2.5, 
                  xmax=2.5,
                  num_term=25,
                  savePath=None,
                  saveName=None):
    

    all_results=[]
    for df,name in zip(combolist,sample_names):
        df=df.copy()
        df['Cluster']=name
    
    # Ensure FDR and NES are numeric
        df['NES'] = pd.to_numeric(df['NES'], errors='coerce')
        df['FDR q-val'] = pd.to_numeric(df['FDR q-val'], errors='coerce')

    # Replace zero with a very small number
        df['FDR q-val'] = df['FDR q-val'].replace([0], 1/10000)
    
        df['-log10(FDR)']=-np.log10(df['FDR q-val'])
        all_results.append(df)
    
    #combine
    combined_results=pd.concat(all_results, axis=0)
    
    #Filter
    fdr_threshold=0.2
    filtered=combined_results[combined_results['FDR q-val']< fdr_threshold]

    top_n = num_term
    plot_df = (
        filtered.groupby("Cluster")
        .apply(lambda x: x.nlargest(top_n, "-log10(FDR)"))
        .reset_index(drop=True)
    )

    #term order
    term_avg_nes=plot_df.groupby("Term")['NES'].mean()
    term_order=term_avg_nes.sort_values(ascending=False).index
    plot_df["Term"]=pd.Categorical(plot_df["Term"], categories=term_order, ordered=True)
    
    #colors
    color_map=dict(zip(sample_names,colors))
    plot_df["Cluster"]=plot_df["Cluster"].astype(str).str.strip()

    # Plot
    plt.figure(figsize=(5, 15))
    sns.scatterplot(
        data=plot_df,
        x="NES",
        y="Term",
        hue="Cluster",
        size="-log10(FDR)",
        sizes=(40, 400),
        palette=color_map,
        alpha=0.8,
        edgecolor="black"
    )
    # Add horizontal lines for each term
    ax=plt.gca()
    ax.tick_params(axis="y", labelsize=20)
    for ytick, term in zip(ax.get_yticks(), term_order):
        ax.plot([xmin, xmax], [ytick, ytick], color='lightgray', lw=0.8, zorder=0)  # Draw line at each term position
    
    plt.title("", fontsize=14)
    plt.xlabel("NES", fontsize=20)
    plt.ylabel("")
    plt.xlim(xmin, xmax)
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', title="", frameon=False)
    plt.tight_layout()
    
    # Save figure if a path is given
    if savePath:
        plt.savefig(savePath+saveName, dpi=700, bbox_inches='tight')
        
    plt.show()
#########################

# %% 
#Load in adata 
file_path="../data/anndataObjects/"
adata=sc.read_h5ad(file_path+"05b_hcc1806_pheno.h5ad")

filePath='../data/gsea'
geneset="Hall"

geneset2="GO"

# %%
# Load in de and gsea 
group1="High-Abundance_Control"
group2="Non-Invasive_Control"
pt1="0,1,2" #PT1
pt2="4,5,7" #PT2
iv1="3,10"  #IV1
iv2="9,12"  #IV2
niv="8"     #NIV
mega1="MegaCluster-1"
mega2="MegaCluster-2" 
control="Control"

de_iv_niv, gsea_iv_niv=load_degs_gsea(group1,group2, geneset, filePath)
de_iv_niv2, gsea_iv_niv2=load_degs_gsea(group1,group2, geneset2, filePath)

de_pt1_niv, gsea_pt1_niv=load_degs_gsea(pt1,niv, geneset, filePath)
de_iv1_niv, gsea_iv1_niv=load_degs_gsea(iv1,niv, geneset, filePath)

de_pt2_niv,gsea_pt2_niv=load_degs_gsea(pt2,niv, geneset, filePath)
de_iv2_niv,gsea_iv2_niv=load_degs_gsea(iv2,niv, geneset, filePath)

de_pt1_pt2,gsea_pt1_pt2=load_degs_gsea(pt1,pt2, geneset, filePath)
de_iv1_iv2,gsea_iv1_iv2=load_degs_gsea(iv1,iv2, geneset, filePath)

de_mc1_ctrl,gsea_mc1_ctrl=load_degs_gsea(mega1,control, geneset, filePath)
de_mc2_ctrl,gsea_mc2_ctrl=load_degs_gsea(mega2,control, geneset, filePath)
# %%
#Invasive vs Non Invasive in Parental
volcano_plot(de_iv_niv,
             highlight_genes=["MMP1","IGFBP2","RAC2","LAMC2","CLDN1","SERPINB2","MAD2L2",
                              "MUC1","VIM","TWIST1","CDK14"],
             savePath="../outs/",
             saveName="volcano_iv_niv.png")

pre_res_list=[gsea_iv_niv]
sample_names=["Invasive"]
colors=["#0073C2FF"]
dotplot_combo(pre_res_list,
              sample_names,
              colors, 
              xmin=-2.3, xmax=2.3,
              num_term=15,
              savePath="../outs/",
              saveName="gsea_iv_niv.png"
              )

# %%
#Invasive vs Non Invasive in Parental
volcano_plot(de_iv_niv2,
             highlight_genes=["MMP1","IGFBP2","RAC2","LAMC2","CLDN1","SERPINB2","MAD2L2",
                              "MUC1","VIM","TWIST1","CDK8","CENPF"],
             savePath="../outs/",
             saveName="volcano_iv_niv2.png")

pre_res_list=[gsea_iv_niv2]
sample_names=["Invasive"]
colors=["#0073C2FF"]
dotplot_combo(pre_res_list,
              sample_names,
              colors, 
              xmin=-2.5, xmax=2.5,num_term=20,
              savePath="../outs/",
              saveName="gsea_iv_niv2.png")

# %%
#Parental 1 and Invasive 1 vs Non Invasive
pre_res_list=[gsea_pt1_niv,gsea_iv1_niv]
sample_names=["Parental-1","Invasive-1"]
colors=["#13903B","#3BDE97"]

dotplot_combo(pre_res_list,
              sample_names,
              colors, 
              xmin=-2.75, xmax=2.75,
              num_term=15,
              savePath="../outs/",
              saveName="gsea_MC1_niv.png")

# %%
#Parental 2 and Invasive 2 vs Non Invasive
pre_res_list=[gsea_pt2_niv,gsea_iv2_niv]
sample_names=["Parental-2","Invasive-2"]
colors=["#650F8A","#BC27C4"]

dotplot_combo(pre_res_list,
              sample_names,
              colors, 
              xmin=-3.5, xmax=3.5,
              num_term=15,
              savePath="../outs/",
              saveName="gsea_MC2_niv.png")

# %%
#MC1 vs MC2 (parental vs invasive)
pre_res_list=[gsea_pt1_pt2,gsea_iv1_iv2]
sample_names=["Parental-1","Invasive-1"]
colors=["#13903B","#3BDE97"]

dotplot_combo(pre_res_list,
              sample_names,
              colors, 
              xmin=-2.3, xmax=2.3,
              num_term=15,
              savePath="../outs/",
              saveName="gsea_MC1_MC2.png")
# %%
#MC1 and MC2 vs Control
pre_res_list=[gsea_mc1_ctrl,gsea_mc2_ctrl]
sample_names=["MegaCluster-1","MegaCluster-2"]
colors=["#13903B","#650F8A"]

dotplot_combo(pre_res_list,
              sample_names,
              colors, 
              xmin=-4, xmax=4,
              savePath="../outs/",
              saveName="gsea_invMC_pt.png")

# %%
# Marker Genes for all clusters
marker_genes=['RAC1','VEGFC','RHOA','LAMC2','MMP1','CDC42','SOX2','CDK1','CDC25A',
                   'MYC','CALML5','CLDN7','NFKBIB','KRAS','EGF','MAP2K6','WNT5A',
                   'PIK3C3','MTOR','KRT13','NOTCH3','PLK1','IGFBP2',
                   'PAK2','CLDN1','STMN1','MAD2L2','CENPF','EPCAM','TOP2A']

adataTest = adata[adata.obs['superClusters'].isin(['0,1,2','3,10','4,5,7','9,12','8'])]

df=[]    
for s in adataTest.obs.superClusters[0:]:
    if "3,10" in s:
        df.append("Invasive-1")
    elif "9,12" in s:
        df.append("Invasive-2")
    elif "0,1,2" in s:
        df.append("Parental-1")
    elif "4,5,7" in s:
        df.append("Parental-2")
    elif "8" in s:
        df.append("Non-Invasive")

adataTest.obs['ClusterLabel']=df

#To swap axes add in swap_axes=False and change figure size to 9,2
fig, ax = plt.subplots(1,1, figsize = (2,9)) 
sc.pl.matrixplot(
    adataTest,
    marker_genes,
    "ClusterLabel",
    dendrogram=False,
    standard_scale="var",
    categories_order=['Parental-1','Invasive-1','Parental-2','Invasive-2','Non-Invasive'],
    ax=ax,
    swap_axes=True,
    colorbar_title="Scaled mean\nexpression")

fig.savefig('../outs/matrixplot_markergenes.png', bbox_inches="tight", dpi=700)


# %%
# Looking at phase of clusters
phase_samples=['0,1,2', '4,5,7','3,10','9,12','8']
df=pd.DataFrame(0, index= phase_samples, columns=np.unique(adata.obs['phase']))
for phase in df.columns:
    for sample in phase_samples:
        df.loc[sample, phase]= np.sum(adata[adata.obs['superClusters']== sample].obs['phase']== phase)
df=df.div(df.sum(axis=1),axis=0)

for i in range(df.shape[1]-1, 0-1, -1):
    plt.bar(phase_samples, np.sum(df.iloc[:,:i+1], axis=1), label=df.columns[i])

plt.title("")
plt.legend()
plt.show()
# %%
