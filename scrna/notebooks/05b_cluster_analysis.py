# 05b cluster analysis
# %%
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import plotly.graph_objects as go
import scanpy as sc
import numpy as np

# %%
file_path="../data/anndataObjects/"
adata=sc.read_h5ad(file_path+"04c_hcc1806_barcoded.h5ad")
# %%
#Add label for top invasive lins to adata
nTop = 15
topLins = adata.obs['collapsedLineages'].loc[
    adata.obs['AbunInvLineage'] == 'High-Abundance'].value_counts().iloc[0:nTop].index.tolist()

adata.obs['topLins']=adata.obs['collapsedLineages'].astype(str)
adata.obs.loc[~adata.obs['collapsedLineages'].isin(topLins),'topLins']=pd.NA
# %%
sampleDict= {'HCC1806':"#E9B800",
             'Inv-1':'#0073C2FF',
             'Inv-2':'#4A6990FF',
             'Inv-3':'#003C67FF',
             'Inv-4':"#7AA6DCFF",
             'Inv-5':"#4A6990FF"}

labelDict = {"Control": "#E9B800", 
             "Invasive": "#0073C2FF"} 

colorDict= {'TGAGCTCAGGAGGTGCACGA':    '#0C9702', #A
            'TTCATTATGTCGGTCAGTCG':    '#5C0189', #B
            'GAGATATAAATGGACCTTGG':    '#8E00B3', #C
            'TGTCGTCGGCGTAGCCAACC':    '#0A8301', #D
            'CCTTTTCATTTTATCATAAA':    '#FF05CB', #E
            'AAATGCAGTTAATCCAAAGG':    '#03D85F', #F
            'GGGGGCTCAACTTGTAACAG':    '#A80099', #G
            'GTATGAACAGGCGCGAGTTG':    '#01934A', #H
            'GTAGGCCGGGAAGTCACGTT':    '#00EAFF', #I
            'CAAGTACGGTGGACGAGTCA':    '#25FF1A', #J
            'TTCTGAACTGATATACCTAA':    '#C2008D', #K
            'CAGAGGTGCTAATTAATGGT':    '#EDFF66', #L
            'AGCTTTACTAGGAGGTTCCA':    '#FF6D38', #M
            'TTAGTTGCATGTTGGGTGTT':    '#DB0070', #N
            'TTCAATTCTGTAAACGGACT':    '#D8FF9E'} #O


barcodes=['TGAGCTCAGGAGGTGCACGA','TTCATTATGTCGGTCAGTCG','GAGATATAAATGGACCTTGG',
          'TGTCGTCGGCGTAGCCAACC','CCTTTTCATTTTATCATAAA','AAATGCAGTTAATCCAAAGG',
          'GGGGGCTCAACTTGTAACAG','GTATGAACAGGCGCGAGTTG','GTAGGCCGGGAAGTCACGTT',
          'CAAGTACGGTGGACGAGTCA','TTCTGAACTGATATACCTAA','CAGAGGTGCTAATTAATGGT',
          'AGCTTTACTAGGAGGTTCCA','TTAGTTGCATGTTGGGTGTT','TTCAATTCTGTAAACGGACT']

letters=['A','B','C','D','E','F','G','H','I','J','K','L','M','N','O']

legend_map=dict(zip(barcodes,letters))

sc.set_figure_params(scanpy=True, fontsize=12)
dot_size=30

# %%
# UMAP of all samples
fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.pl.umap(adata,
               color="label",
               ax=ax,
               title="HCC1806 Samples",
               palette= sampleDict,
               s=dot_size)

fig.savefig('../outs/umap_all_title.png', bbox_inches="tight", dpi=700)

# %%
# UMAP of Leiden Clusters
fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.pl.umap(adata,
           color="leiden",
           ax=ax,
           legend_loc="on data",
           title="Leiden Clusters",
           s=dot_size,
           legend_fontoutline=4)
fig.savefig('../outs/umap_leiden.png', bbox_inches="tight", dpi=700)

# %%
#Invasive and Parental Population with leiden
fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.pl.umap(adata, color="leiden",
           legend_loc="on data", 
           show=False, s=dot_size, 
           ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, color = 'treatment', 
           ax=ax,show=False, s=dot_size, na_in_legend=False,
           title="Clustered HCC1806 Samples",
           palette= labelDict)
legend_texts=ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text()=="Control":
        legend_text.set_text("Parental")
    if legend_text.get_text()=="Invasive":
        legend_text.set_text("Invasive")

#fig.savefig('../outs/umap_leiden_treatment_title.png', bbox_inches="tight", dpi=300)
        
# %%
#Control Only
fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, color = 'treatment',
           groups=['Control'],
           ax=ax,show=False, s=dot_size, na_in_legend=False,
           title="Parental",
           legend_loc="none",
           palette= labelDict)

#fig.savefig('../outs/umap_parental.png', bbox_inches="tight", dpi=300)
# %%
#Invasive Only
fig, ax = plt.subplots(1,1, figsize = (5,5)) 
dot_size=30

sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, color = 'treatment',
           groups=['Invasive'],
           ax=ax,show=False, s=dot_size, na_in_legend=False,
           title="Invasive",
           legend_loc="none",
           palette= labelDict)
#fig.savefig('../outs/umap_invasive.png', bbox_inches="tight", dpi=300)
# %%
#15 invasive lineages colored individually in control
fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata[adata.obs.treatment=="Control",:],
           color="topLins",ax=ax,
           legend_loc='none',
           title="Top 15 Invasive Clones-Parental Sample",
           na_in_legend=False,
           palette= colorDict,
           s=dot_size)
fig.savefig('../outs/umap_invLin_pt.png', bbox_inches="tight", dpi=700)

# %%
lab_col = "topLins_label"
adata.obs[lab_col] = adata.obs["topLins"].map(legend_map)
adata.obs[lab_col] = adata.obs[lab_col].astype("object")
order = [legend_map[b] for b in barcodes if b in legend_map]
adata.obs[lab_col] = adata.obs[lab_col].astype("category")
adata.obs[lab_col] = adata.obs[lab_col].cat.set_categories(order, ordered=True)

letter_palette = {legend_map[seq]: col for seq, col in colorDict.items() if seq in legend_map}

fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata[adata.obs.treatment=="Control",:],
           color=lab_col,ax=ax,
           legend_loc='right margin',
           title="Top 15 Invasive Clones-Parental Sample",
           na_in_legend=False,
           palette= letter_palette,
           s=dot_size)
fig.savefig('../outs/umap_invLin_pt_legend.png', bbox_inches="tight", dpi=300)
# %%
#15 invasive lineages colored individually in invasive 
fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.pl.umap(adata, color="leiden",legend_loc="on data", 
           show=False,s=dot_size, 
           ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata[adata.obs.treatment=="Invasive",:],
           color="topLins",ax=ax,
           legend_loc='none',
           title="Top 15 Invasive Clones-Invasive Sample",
           palette= colorDict,
           s=dot_size)
fig.savefig('../outs/umap_invLin_inv.png', bbox_inches="tight", dpi=700)
# %%
#Add new Mega Clusters
leidenDict=  {'0':    '0,1,2',
              '1':    '0,1,2',
              '2':    '0,1,2',
              '3':    '3,10',
              '4':    '4,5,7',
              '5':    '4,5,7',
              '7':    '4,5,7',
              '9':    '9,12',
              '10':   '3,10',
              '12':   '9,12'
              }
adata.obs['superClusters'] = adata.obs['leiden'].astype(str).replace(leidenDict).astype('category')

# %%
#UMAP of mega clusters
megaDict = {"0,1,2": "#13903B", 
             "4,5,7": "#650F8A",
             "3,10": "#3BDE97",
             "9,12": "#BC27C4",
             "8":"#FF941A",
             "6":"#bab8b3",
             "11":"#bab8b3",
             "13":"#bab8b3",
             "14":"#bab8b3",
             "15":"#bab8b3",
             "16":"#bab8b3",
             "17":"#bab8b3"} 

fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata,
           color="superClusters",
           groups=['0,1,2','3,10','4,5,7','9,12'],
           ax=ax,
           title="Mega 1 vs Mega 2",
           na_in_legend=False,
           s=dot_size,
           palette=megaDict,
           show=False)

legend_texts = ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text() == "0,1,2":
        legend_text.set_text("Parental-1")
    elif legend_text.get_text() =="3,10":
        legend_text.set_text("Invasive-1")
    elif legend_text.get_text() =="4,5,7":
        legend_text.set_text("Parental-2")
    elif legend_text.get_text() =="9,12":
        legend_text.set_text("Invasive-2")

fig.savefig('../outs/umap_megaclusters_title.png', bbox_inches="tight", dpi=700)

# %%
#Mega Clusters- Parental only
fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.set_figure_params(scanpy=True, fontsize=12)
dot_size=30


sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata,
           color="superClusters",
           groups=['0,1,2','4,5,7'],
           ax=ax,
           legend_loc="none",
           title="Mega Clusters-Parental",
           s=dot_size,
           palette=megaDict)

fig.savefig('../outs/umap_megaclusters_pt.png', bbox_inches="tight", dpi=300)
# %%
#Mega Clusters- Invasive only
fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.set_figure_params(scanpy=True, fontsize=12)
dot_size=30

sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata,
           color="superClusters",
           groups=['3,10','9,12'],
           ax=ax,
           title="",
           s=dot_size,
           na_in_legend=False,
           palette=megaDict,
           show=False)
legend_texts = ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text() == "3,10":
        legend_text.set_text("Invasive-1")
    elif legend_text.get_text() =="9,12":
        legend_text.set_text("Invasive-2")
fig.savefig('../outs/umap_megaclusters_inv.png', bbox_inches="tight", dpi=300)

# %%
#Lets look at the NonInvasive cells in parental population
AbunInvLinDict = {"High-Abundance": "#18bc18",
             "Low-Abundance": "#18bc18",
             "Non-Invasive": "#FF941A"} 

fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.set_figure_params(scanpy=True, fontsize=12)
dot_size=30
sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, color=["AbunInvLineage"],
                groups=["Non-Invasive"], 
                palette= AbunInvLinDict,
                ax=ax, show=False, s=dot_size, legend_loc='none',
                title='Non-Invasive')

fig.savefig('../outs/umap_nonInv.png', bbox_inches="tight", dpi=700)
adata.obs['leiden'].loc[(adata.obs['AbunInvLineage']=="Non-Invasive")].value_counts(normalize=True)
# We see that leiden 8 contains 30% of all Non-Invasive counts
#This is now our Non-Invasive cluster

# %%
#UMAP of NonInvasive and Invasive cells in Parental Population 
phenoDict = {"High-Abundance_Control": "#0073C2FF", 
             "High-Abundance_Invasive": "#F18805",
             "Low-Abundance_Control": "#256EFF", 
             "Low-Abundance_Invasive": "#44AF69",
             "Non-Invasive_Control": "#FF941A"} 

fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.set_figure_params(scanpy=True, fontsize=12)
dot_size=30
sc.pl.umap(adata, color=["phenoLabel"],
                groups=["Non-Invasive_Control","High-Abundance_Control"], 
                palette= phenoDict,
                ax=ax, show=False, s=dot_size, na_in_legend=False,
                title='Parental Population')


legend_texts = ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text() == "Non-Invasive_Control":
        legend_text.set_text("Non-Invasive")
    elif legend_text.get_text() =="High-Abundance_Control":
        legend_text.set_text("Invasive")

fig.savefig('../outs/umap_inv_nonInv.png', bbox_inches="tight", dpi=700)

# %%
#Looking at final clusters of interest
#Need to order clusters so that legend shows up correctly
ordered=['0,1,2','3,10','4,5,7','9,12',"8","6","11","13","14","15","16","17"]
adata.obs['superClusters_ordered']=pd.Categorical(values=adata.obs.superClusters, categories=ordered, ordered=True)

fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata,
           color="superClusters_ordered",
           groups=['0,1,2','3,10','4,5,7','9,12',"8"],
           ax=ax,
           title="Mega Clusters",
           na_in_legend=False,
           s=dot_size,
           palette=megaDict,
           show=False)

legend_texts = ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text() == "0,1,2":
        legend_text.set_text("Parental-1")
    elif legend_text.get_text() =="3,10":
        legend_text.set_text("Invasive-1")
    elif legend_text.get_text() =="4,5,7":
        legend_text.set_text("Parental-2")
    elif legend_text.get_text() =="9,12":
        legend_text.set_text("Invasive-2")
    elif legend_text.get_text() =="8":
        legend_text.set_text("Non-Invasive")
fig.savefig('../outs/umap_finalClusters.png', bbox_inches="tight", dpi=700)

# %%
#Mega Cluster 1 vs Non Invasive
fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata,
           color="superClusters_ordered",
           groups=['0,1,2','3,10',"8"],
           ax=ax,
           title="Mega 1 vs Non-Invasive",
           na_in_legend=False,
           s=dot_size,
           palette=megaDict,
           show=False)

legend_texts = ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text() == "0,1,2":
        legend_text.set_text("Parental-1")
    elif legend_text.get_text() =="3,10":
        legend_text.set_text("Invasive-1")
    elif legend_text.get_text() =="8":
        legend_text.set_text("Non-Invasive")
        
fig.savefig('../outs/umap_mc1_niv_title.png', bbox_inches="tight", dpi=700)

# %%
#Mega Clusters 2 and Non Invasive
fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata,
           color="superClusters_ordered",
           groups=['4,5,7','9,12',"8"],
           ax=ax,
           title="Mega 2 vs Non-Invasive",
           na_in_legend=False,
           s=dot_size,
           palette=megaDict,
           show=False)

legend_texts = ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text() == "4,5,7":
        legend_text.set_text("Parental-2")
    elif legend_text.get_text() =="9,12":
        legend_text.set_text("Invasive-2")
    elif legend_text.get_text() =="8":
        legend_text.set_text("Non-Invasive")
fig.savefig('../outs/umap_mc2_niv_title.png', bbox_inches="tight", dpi=700)

# %%
#Parental 1 vs Non Invasive
fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata,
           color="superClusters_ordered",
           groups=['0,1,2','8'],
           ax=ax,
           title="",
           na_in_legend=False,
           s=dot_size,
           palette=megaDict,
           show=False)
legend_texts = ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text() == "0,1,2":
        legend_text.set_text("Parental-1")
    elif legend_text.get_text() =="8":
        legend_text.set_text("Non-Invasive")
fig.savefig('../outs/umap_pt1_niv.png', bbox_inches="tight", dpi=300)

# %%
#Parental 2 vs Non Invasive
fig, ax = plt.subplots(1,1, figsize = (5,5)) 

sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata,
           color="superClusters_ordered",
           groups=['4,5,7','8'],
           ax=ax,
           title="",
           na_in_legend=False,
           s=dot_size,
           palette=megaDict,
           show=False)
legend_texts = ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text() == "4,5,7":
        legend_text.set_text("Parental-2")
    elif legend_text.get_text() =="8":
        legend_text.set_text("Non-Invasive")
fig.savefig('../outs/umap_pt2_niv.png', bbox_inches="tight", dpi=300)

# %%
#Clean up adata
adata.obs.drop('superClusters_ordered',axis=1, inplace=True)

print("Writing barcode assigned data to anndata file")
file_path="../data/anndataObjects/"
adata.write(file_path+"05b_hcc1806_pheno.h5ad")
# %%
