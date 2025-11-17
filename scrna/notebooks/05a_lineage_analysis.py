# 05a Lineage Analysis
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
# Find abundance of parental and invasive populations in each leiden cluster
leiden_control = adata.obs['leiden'].loc[(adata.obs['treatment']=="Control")].value_counts(normalize=True).to_frame().reset_index()
leiden_control['sample']='Control'
leiden_invasive = adata.obs['leiden'].loc[(adata.obs['treatment']=="Invasive")].value_counts(normalize=True).to_frame().reset_index()
leiden_invasive['sample']='Invasive'
dfLeiden= pd.concat([leiden_control, leiden_invasive]).reset_index()

labelDict = {"Control": "#E9B800", 
             "Invasive": "#0073C2FF"} 

#Plot abundance of parental and invasive pops in each cluster
plt.figure(figsize=(10,6))
ax=sns.barplot(x='leiden', 
               y='proportion', 
               hue='sample',
               data=dfLeiden, 
               palette=labelDict)
ax.set_xlabel("Leiden Cluster", fontsize=14)
ax.set_ylabel("Abundance", fontsize=14)
ax.get_legend().set_title("")
ax.legend(frameon=False)
legend_texts=ax.get_legend().get_texts()
for legend_text in legend_texts:
    if legend_text.get_text()=="Control":
        legend_text.set_text("Parental")
    if legend_text.get_text()=="Invasive":
        legend_text.set_text("Invasive")

ax.spines[['right','top']].set_visible(False)
plt.savefig("../outs/leidenabundance_all.png", bbox_inches="tight", dpi=700)

# %%
#Find leiden abundance of each individual sample
sampleDict= {'HCC1806':"#E9B800",
             'Inv-1':'#0073C2FF',
             'Inv-2':'#4A6990FF',
             'Inv-3':'#003C67FF',
             'Inv-4':"#7AA6DCFF",
             'Inv-5':"#4A6990FF"}

leiden_inv1 = adata.obs['leiden'].loc[(adata.obs['label']=="Inv-1")].value_counts(normalize=True).to_frame().reset_index()
leiden_inv2 = adata.obs['leiden'].loc[(adata.obs['label']=="Inv-2")].value_counts(normalize=True).to_frame().reset_index()
leiden_inv3 = adata.obs['leiden'].loc[(adata.obs['label']=="Inv-3")].value_counts(normalize=True).to_frame().reset_index()
leiden_inv4 = adata.obs['leiden'].loc[(adata.obs['label']=="Inv-4")].value_counts(normalize=True).to_frame().reset_index()
leiden_inv5 = adata.obs['leiden'].loc[(adata.obs['label']=="Inv-5")].value_counts(normalize=True).to_frame().reset_index()

leiden_inv1['sample']='Inv-1'
leiden_inv2['sample']='Inv-2'
leiden_inv3['sample']='Inv-3'
leiden_inv4['sample']='Inv-4'
leiden_inv5['sample']='Inv-5'

dfLeiden_inv= pd.concat([leiden_inv1,leiden_inv2,leiden_inv3,leiden_inv4,leiden_inv5])

plt.figure(figsize=(10,6))
ax=sns.barplot(x='leiden', 
               y='proportion', 
               hue='sample',
               data=dfLeiden_inv,
               palette=sampleDict)
ax.set_xlabel("Leiden Cluster", fontsize=14)
ax.set_ylabel("Abundance", fontsize=14)
ax.get_legend().set_title("")
ax.legend(frameon=False)
ax.spines[['right','top']].set_visible(False)


#plt.savefig("../outs/leidenabundance_invasive.png",bbox_inches="tight", dpi=300 )


# %%
#Non Invasive population
leiden_nonInv=adata.obs['leiden'].loc[(adata.obs['AbunInvLineage']=="Non-Invasive")].value_counts(normalize=True).to_frame().reset_index()

plt.figure(figsize=(10,6))
ax=sns.barplot(x='leiden', 
               y='proportion', 
               color="#FF9D0A",
               data=leiden_nonInv)
ax.set_xlabel("Leiden Cluster", fontsize=14)
ax.set_ylabel("Abundance", fontsize=14)
ax.legend(frameon=False)
ax.spines[['right','top']].set_visible(False)
plt.savefig("../outs/leidenabundance_nonInv.png",bbox_inches="tight", dpi=300 )


# %%
#Where did the top 15 invasive lineages come from?
# Find counts for lineages
nTop = 15
topLins = adata.obs['collapsedLineages'].loc[
    adata.obs['AbunInvLineage'] == 'High-Abundance'].value_counts().iloc[0:nTop].index.tolist()

lineage = topLins[0]
lineageDict = {}
dfControl_cts=[]
dfMetastasis_cts=[]
dfControl_prop=[]
dfMetastasis_prop=[]

for i, lineage in enumerate(topLins):
    #Find counts
    leidenControl_cts = adata.obs['leiden'].loc[
        (adata.obs['collapsedLineages'] == lineage) & (adata.obs['treatment'] == 'Control')
        ].value_counts(normalize=False).to_frame().reset_index()
    leidenMetastatic_cts = adata.obs['leiden'].loc[
        (adata.obs['collapsedLineages'] == lineage) & (adata.obs['treatment'] == 'Invasive')
        ].value_counts(normalize=False).to_frame().reset_index()
    
    leidenControl_cts.columns = ['leiden', 'counts']
    leidenMetastatic_cts.columns = ['leiden', 'counts']
    leidenControl_cts['label'] = 'Control'
    leidenMetastatic_cts['label'] = 'Invasive'
    leidenControl_cts['lineage']=i
    leidenMetastatic_cts['lineage']=i
    
    #Find proportion
    leidenControl_prop = adata.obs['leiden'].loc[
        (adata.obs['collapsedLineages'] == lineage) & (adata.obs['treatment'] == 'Control')
        ].value_counts(normalize=True).to_frame().reset_index()
    leidenMetastatic_prop = adata.obs['leiden'].loc[
        (adata.obs['collapsedLineages'] == lineage) & (adata.obs['treatment'] == 'Invasive')
        ].value_counts(normalize=True).to_frame().reset_index()
    
    leidenControl_prop.columns = ['leiden', 'proportion']
    leidenMetastatic_prop.columns = ['leiden', 'proportion']
    leidenControl_prop['label'] = 'Control'
    leidenMetastatic_prop['label'] = 'Invasive'
    leidenControl_prop['lineage']=i
    leidenMetastatic_prop['lineage']=i

    
    dfControl_cts.append(leidenControl_cts)
    dfMetastasis_cts.append(leidenMetastatic_cts)
    
    dfControl_prop.append(leidenControl_prop)
    dfMetastasis_prop.append(leidenMetastatic_prop)

    lineageDict[i] = lineage

dfControl_cts=pd.concat(dfControl_cts)
dfMetastasis_cts=pd.concat(dfMetastasis_cts)
dfControl_prop=pd.concat(dfControl_prop)
dfMetastasis_prop=pd.concat(dfMetastasis_prop)

#Combine counts and proportions
dfControl=pd.merge(dfControl_cts,dfControl_prop)
dfMetastasis=pd.merge(dfMetastasis_cts,dfMetastasis_prop)

#Change NA's to 0
dfControl['proportion']=dfControl['proportion'].fillna(0)
dfMetastasis['proportion']=dfMetastasis['proportion'].fillna(0)

# %%
# Filtering cells
# If cell counts are above 20 cells in a leiden cluster than keep all of it
# If cells are less than 20 cells in a leiden cluster but make up more than 10% of the population then keep 
def filter_cells(row):
  if row['counts']>20:
    return 'keep'
  elif row['counts']<20 and row['proportion']>=0.1:
    return 'keep'
  else:
    return 'false'
  
#Apply filter to dfs
dfControl['filter']=dfControl.apply(filter_cells, axis=1)
dfMetastasis['filter']=dfMetastasis.apply(filter_cells, axis=1)

# Remove rows where status is 'false'
dfControl_filtered = dfControl[dfControl['filter'] != 'false']
dfMetastasis_filtered = dfMetastasis[dfMetastasis['filter'] != 'false']

# %%
### Sankey Plot
#Set up Sankey targets and values
dfControl_filtered['leiden_start']=dfControl_filtered['leiden'].cat.codes
dfControl_filtered['lineage_target']=dfControl_filtered['lineage']+18

dfMetastasis_filtered['lineage_source']=dfMetastasis_filtered['lineage']+18
dfMetastasis_filtered['leiden_target']=dfMetastasis_filtered['leiden'].cat.codes
dfMetastasis_filtered['leiden_target']=dfMetastasis_filtered['leiden_target']+33

pre_start=dfControl_filtered['leiden_start']
pre_target=dfControl_filtered['lineage_target']
pre_values=dfControl_filtered['counts']

post_start=dfMetastasis_filtered['lineage_source']
post_target=dfMetastasis_filtered['leiden_target']
post_values=dfMetastasis_filtered['counts']

start=pd.concat([pre_start,post_start])
target=pd.concat([pre_target,post_target])
values=pd.concat([pre_values,post_values])

# %%
#Set up index and colors
index=[
    "0","1","2","3","4","5","6","7","8",
    "9","10","11","12","13","14","15","16","17",
    "A","B","C","D",'E','F','G','H','I','J',
    'K','L','M','N','O',
    "0","1","2","3","4","5","6","7","8","9",
    "10","11","12","13","14","15","16","17"
]

colors=[
    "#2cd178",'#2cd178','#2cd178','#bab8b3','#451F9E','#451F9E',"#2cd178",'#451F9E','#ee83f7',
    '#451F9E','#bab8b3',"#2cd178",'#bab8b3',"#2cd178",'#bab8b3','#bab8b3','#bab8b3','#bab8b3',
    '#0C9702','#5C0189','#8E00B3','#1FC148','#FF05CB','#03D85F','#A80099','#01934A',
    '#00EAFF','#25FF1A','#C2008D','#EDFF66','#FF6D38','#DB0070','#D8FF9E',
    '#2cd178',"#2cd178","#2cd178",'#2cd178','#451F9E','#451F9E','#bab8b3','#451F9E','#ee83f7',
    '#451F9E','#2cd178','#2cd178','#451F9E','#bab8b3','#bab8b3',"#2cd178",'#56bf64','#ee83f7'
]

# %%
#Plot Sankey
fig = go.Figure(data=[go.Sankey(arrangement='snap',
    node = dict(
      pad = 15,
      thickness = 20,
      line = dict(color = "black", width = 0.75),
      label = index,
      color=colors,
      align="right",
    ),
    link = dict(
      source = start, # indices correspond to labels, eg A1, A2, A1, B1, ...
      target = target,
      value = values
      
      
  ))])

fig.update_layout(title_text="", font_size=10)

fig.add_annotation(
    x=0,  # x-position in [0,1] of the plotting area
    y=1.1,  # y-position; can adjust based on need
    text="Parental",  # Your section title
    showarrow=False,
    font=dict(size=12),
    xanchor='left')

fig.add_annotation(
    x=0.5,
    y=1.1,
    text="Clone",
    showarrow=False,
    font=dict(size=12),
    xanchor='center')

fig.add_annotation(
    x=1,
    y=1.1,
    text="Invasive",
    showarrow=False,
    font=dict(size=12),
    xanchor='right')

#doesn't save the file, just changes the dimensions
config = {
  'toImageButtonOptions': {
    'format': 'png', # one of png, svg, jpeg, webp
    'filename': 'sankey',
    'height': 900,
    'width': 700,
    'scale':7 # Multiply title/legend/axis/canvas sizes by this factor
  }
}

fig.show(config=config)
#plt.savefig("../outs/sankey.png")

# %%
# Find abundance of topLins in the superClusters
file_path="../data/anndataObjects/"
adata=sc.read_h5ad(file_path+"05b_hcc1806_pheno.h5ad")
# %%
nTop = 15
topLins = adata.obs['collapsedLineages'].loc[
    adata.obs['AbunInvLineage'] == 'High-Abundance'].value_counts().iloc[0:nTop].index.tolist()
label= ["A","B","C","D",'E','F','G','H','I','J','K','L','M','N','O']
lineage = topLins[0]


dfControl_prop=[]
dfMetastasis_prop=[]
for i, lineage in enumerate(topLins):
    #Find proportion
    leidenControl_prop = adata.obs['superClusters'].loc[
        (adata.obs['collapsedLineages'] == lineage) & (adata.obs['treatment'] == 'Control')
        ].value_counts(normalize=True).to_frame().reset_index()
    leidenMetastatic_prop = adata.obs['superClusters'].loc[
        (adata.obs['collapsedLineages'] == lineage) & (adata.obs['treatment'] == 'Invasive')
        ].value_counts(normalize=True).to_frame().reset_index()
    
    leidenControl_prop.columns = ['cluster', 'proportion']
    leidenMetastatic_prop.columns = ['cluster', 'proportion']
    leidenControl_prop['label'] = 'Control'
    leidenMetastatic_prop['label'] = 'Invasive'
    leidenControl_prop['lineage']=label[i]
    leidenMetastatic_prop['lineage']=label[i]

    
    dfControl_prop.append(leidenControl_prop)
    dfMetastasis_prop.append(leidenMetastatic_prop)
    
    dfControl_prop.append(leidenControl_prop)
    dfMetastasis_prop.append(leidenMetastatic_prop)


dfControl_prop=pd.concat(dfControl_prop)
dfMetastasis_prop=pd.concat(dfMetastasis_prop)

#Combine and change NAs to 0
dfLeiden= pd.concat([dfControl_prop, dfMetastasis_prop]).reset_index()
dfLeiden['proportion']=dfLeiden['proportion'].fillna(0)


# %%
df_plot=dfLeiden[dfLeiden['cluster'].isin(['0,1,2','3,10','4,5,7','9,12'])]
df_plot['cluster'] = df_plot['cluster'].cat.remove_unused_categories()
colorDict= {'A':    '#0C9702', #A
            'B':    '#5C0189', #B
            'C':    '#8E00B3', #C
            'D':    '#0A8301', #D
            'E':    '#FF05CB', #E
            'F':    '#03D85F', #F
            'G':    '#A80099', #G
            'H':    '#01934A', #H
            'I':    '#00EAFF', #I
            'J':    '#25FF1A', #J
            'K':    '#C2008D', #K
            'L':    '#EDFF66', #L
            'M':    '#FF6D38', #M
            'N':    '#DB0070', #N
            'O':    '#D8FF9E'} #O

plt.figure(figsize=(10,6))
ax=sns.barplot(x='cluster', 
               y='proportion', 
               hue='lineage',
               data=df_plot[df_plot['label']=="Control"],
               palette=colorDict)
ax.set_xlabel("Super Cluster", fontsize=14)
ax.set_ylabel("Abundance", fontsize=14)
ax.get_legend().remove()

ax.spines[['right','top']].set_visible(False)
# %%
plt.figure(figsize=(10,6))
ax=sns.barplot(x='cluster', 
               y='proportion', 
               hue='lineage',
               data=df_plot[(df_plot['label']=="Invasive")],
               palette=colorDict)
ax.set_xlabel("Super Cluster", fontsize=14)
ax.set_ylabel("Abundance", fontsize=14)
ax.get_legend().remove()

ax.spines[['right','top']].set_visible(False)
# %%
#Testing unsupervised clustering on invasive lineages
from scipy.cluster import hierarchy
alphabet= [x for x in 'abcdefghijklmno']
abbr2=alphabet.copy()
for letter in alphabet:
    abbr2.append(letter*2)
topLinAbbr= {k:v for k,v in zip(topLins, abbr2[0:len(topLins)])}

adataTop = adata[adata.obs['collapsedLineages'].isin(topLins),:]
adataTop.obs['topLins'] = adataTop.obs['collapsedLineages'].astype('category')
ZLabels = list(adataTop.obs['topLins'].cat.categories)
Zabb = [topLinAbbr[lab] for lab in ZLabels]

adataTop.obs['topLins'] = adataTop.obs['topLins'].cat.reorder_categories(ZLabels)
sc.tl.dendrogram(adataTop, groupby='topLins', linkage_method='complete', cor_method = 'pearson',key_added='lineageDendro')

thresh = 1.1
Z = adataTop.uns['lineageDendro']['linkage']

hierarchy.dendrogram(Z, color_threshold=thresh, labels=Zabb, above_threshold_color='grey', leaf_rotation=0)
plt.axhline(y=thresh, linestyle='--',c='red')
plt.title('Unsupervised Lineage Clustering')
plt.xlabel('Lineage')
plt.ylabel('Expression Distance')

# %%
