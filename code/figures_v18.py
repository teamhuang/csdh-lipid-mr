"""Build figures and tables from the archived lipid estimates and v18 target analyses."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
ARCH = ROOT / 'inputs' / 'archive'
FIG = ROOT / 'figures'
RES = ROOT / 'results'
FIG.mkdir(exist_ok=True)
COL = {'FinnGen': '#0072B2', 'MVP': '#D55E00', 'Pooled': '#007D63'}
TRAITS = {'TC':'Total cholesterol', 'LDL':'LDL-C', 'HDL':'HDL-C',
          'logTG':'Log triglycerides', 'nonHDL':'Non–HDL-C', 'ApoB':'ApoB', 'ApoA1':'ApoA1'}
GENES = ['HMGCR','PCSK9','LDLR','NPC1L1']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})

def lipid_table():
    sources = {
        'FinnGen':pd.read_csv(ARCH/'mr_r13_all_v2.csv').query('endpoint=="I62_R13"'),
        'MVP':pd.read_csv(ARCH/'mvp_frozen_v17d.csv'),
        'Pooled':pd.read_csv(ARCH/'mr_outcome_meta_v1.csv'),
    }
    records = []
    for trait in TRAITS:
        for outcome, tab in sources.items():
            a = tab.loc[tab.exposure == trait].iloc[0]
            assert a.lo <= a.OR <= a.hi
            records.append(dict(trait=trait, outcome=outcome, n=int(a.n_snps), OR=1/a.OR,
                                lo=1/a.hi, hi=1/a.lo, p=a.p, beta=-a.b, se=a.se))
    d = pd.DataFrame(records)
    d.to_csv(RES/'lipid_estimates_v18.csv',index=False)
    return d

def save(fig, name):
    for ext in ('png','pdf'):
        fig.savefig(FIG/f'{name}.{ext}', dpi=300, facecolor='white', bbox_inches='tight', pad_inches=.12)
    plt.close(fig)

def forest(ax, rows, label, level, offsets, colors, xlim, ticks, legend=True):
    ax.axvline(1,color='#66737C',lw=.9,ls='--')
    ax.set_xscale('log')
    ax.set_xlim(*xlim)
    ax.set_xticks(ticks,labels=[f'{i:g}' for i in ticks])
    ax.minorticks_off()
    for name,j,OR,lo,hi in rows:
        assert 0 < lo <= OR <= hi
        color, marker = colors[name]
        y = j + offsets[name]
        ax.errorbar(OR,y,xerr=[[OR-lo],[hi-OR]],fmt=marker,ms=4.2,color=color,lw=1.15,capsize=2,label=name)
    ax.set_yticks(range(len(level)), level)
    ax.tick_params(axis='y',length=0)
    ax.set_ylim(len(level)-.5,-.5)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel(label)
    handles, labels = ax.get_legend_handles_labels()
    unique = dict(zip(labels,handles))
    if legend:
        ax.legend(unique.values(),unique.keys(),loc='upper center',bbox_to_anchor=(.5,-.15),ncols=min(3,len(unique)),frameon=False)
    return unique

def flow():
    fig,ax=plt.subplots(figsize=(7.0,2.45))
    ax.set(xlim=(0,10),ylim=(0,3.7))
    ax.axis('off')
    for x,w,title,body in [
        (.1,2.9,'Genetic exposures','Seven lipid traits\\nFour LDL-C target regions'),
        (3.55,3.1,'Registry outcomes','FinnGen ICD-10 I62\\n1,209 cases after genotype QC\\n\\nMVP PheCode 430.3\\n1,796 European-ancestry cases'),
        (7.2,2.65,'Analyses','Cohort-specific lipid MR\\nSNP-level pooled analysis\\n\\nExploratory regional MR'),
    ]:
        ax.add_patch(FancyBboxPatch((x,.45),w,2.80,boxstyle='round,pad=0.04,rounding_size=.10',
                                    facecolor='#F0F5F8',edgecolor='#B8CBD7',linewidth=1))
        ax.text(x+w/2,2.86,title,ha='center',va='center',weight='bold',fontsize=9.3)
        ax.text(x+w/2,1.73,body.replace('\\n','\n'),ha='center',va='center',fontsize=8.1,linespacing=1.35)
    for x in (3.09,6.74):
        ax.annotate('',(x+.37,1.8),(x,1.8),arrowprops=dict(arrowstyle='->',lw=1.4,color='#596D7B'))
    ax.text(5,.10,'The registry outcomes do not identify the chronic CSDH subtype.',ha='center',fontsize=8,color='#44525D')
    save(fig,'Figure_1_study_design_v18')

def lipids(d):
    fig,ax=plt.subplots(figsize=(6.55,3.6))
    levels=list(TRAITS)
    rows=[(r.outcome,levels.index(r.trait),r.OR,r.lo,r.hi) for r in d.itertuples()]
    colors={name:(COL[name],marker) for name,marker in zip(COL,['o','s','D'])}
    forest(ax,rows,'Odds ratio per genetically predicted 1-SD decrease',list(TRAITS.values()),
           dict(zip(COL,[-.23,0,.23])),colors,(.4,2.1),[.4,.6,.8,1,1.25,1.6,2])
    save(fig,'Figure_2_lipid_MR_v18')

def target(d):
    methods=['IVW on GIVW SNPs','GIVW condition floor 100','Weighted PCA-MR 99%']
    names={methods[0]:'IVW, same SNPs',methods[1]:'GIVW',methods[2]:'Weighted PCA-MR'}
    colors={'IVW, same SNPs':('#737B80','o'),'GIVW':('#0072B2','D'),'Weighted PCA-MR':('#D55E00','s')}
    cohorts=list(dict.fromkeys(d.cohort))
    fig,axes=plt.subplots(1,len(cohorts),figsize=(7.05 if len(cohorts)>1 else 5.9,3.0),squeeze=False)
    lo,hi=min(.09,d.lo.min()*.9),max(50,d.hi.max()*1.05)
    for ax,cohort in zip(axes[0],cohorts):
        rows=[(names[r.method],GENES.index(r.gene),r.OR,r.lo,r.hi)
              for r in d.loc[(d.cohort==cohort) & d.method.isin(methods)].itertuples()]
        handles=forest(ax,rows,'',GENES,dict(zip(colors,[-.23,0,.23])),colors,(lo,hi),[.1,.25,.5,1,2,4,10,25,50],legend=False)
        ax.set_title(f'{chr(65 + cohorts.index(cohort))}  {cohort}',loc='left',weight='bold')
    fig.subplots_adjust(wspace=.40,bottom=.26)
    fig.supxlabel('Odds ratio per genetically predicted 1-SD decrease in LDL-C',y=.15,fontsize=9)
    fig.legend(handles.values(),handles.keys(),loc='lower center',bbox_to_anchor=(.5,.009),ncols=3,frameon=False)
    save(fig,'Figure_3_regional_MR_v18')

def sensitivity():
    f=pd.read_csv(ARCH/'mr_r13_all_v2.csv').query('endpoint=="I62_R13"').set_index('exposure')
    level=list(TRAITS)
    colors={'IVW':('#0072B2','o'),'MR-Egger':('#D55E00','s')}
    rows=[]
    for j,g in enumerate(level):
        for label,b,se in [('IVW',f.loc[g,'b'],f.loc[g,'se']),('MR-Egger',f.loc[g,'b_egger'],f.loc[g,'se_egger'])]:
            rows.append((label,j,*np.exp([-b,-b-1.96*se,-b+1.96*se])))
    fig,ax=plt.subplots(figsize=(6.4,3.35))
    forest(ax,rows,'OR per genetically predicted 1-SD decrease',list(TRAITS.values()),
           {'IVW':-.15,'MR-Egger':.15},colors,(.35,2.25),[.4,.6,.8,1,1.25,1.6,2])
    save(fig,'Figure_S1_FinnGen_estimators_v18')
    alt=pd.read_csv(ARCH/'mr_willer2013_sensitivity.csv')
    ids=['TC','LDL','HDL','logTG']
    groups={'I62_R13':'FinnGen','SDH_MVP':'MVP'}
    colors={'FinnGen':(COL['FinnGen'],'o'),'MVP':(COL['MVP'],'s')}
    rows=[(groups[r.endpoint],ids.index(r.exposure),1/r.OR,1/r.hi,1/r.lo)
          for r in alt.itertuples() if r.endpoint in groups and r.exposure in ids]
    fig,ax=plt.subplots(figsize=(6.4,2.7))
    forest(ax,rows,'OR per genetically predicted 1-SD decrease',[TRAITS[t] for t in ids],
           {'FinnGen':-.16,'MVP':.16},colors,(.36,2.25),[.4,.6,.8,1,1.25,1.6,2])
    save(fig,'Figure_S2_Willer_sensitivity_v18')

def regional_profiles():
    mvp_file = ROOT/'inputs'/'mvp_panel.tsv.gz'
    if not mvp_file.exists():
        return
    mvp=pd.read_csv(mvp_file,sep='\t')
    archived=pd.read_csv(ROOT/'target_panel_rsids.csv')
    fig,axs=plt.subplots(4,3,figsize=(8.0,8.1),layout='constrained')
    for i,gene in enumerate(GENES):
        glgc=pd.read_csv(ROOT/'inputs'/f'glgc_{gene}.tsv.gz',sep='\t').drop_duplicates('rsID',keep=False)
        finn=pd.read_csv(ROOT/'inputs'/f'finn_{gene}.tsv.gz',sep='\t')
        finn['rsids']=finn.rsids.str.split(',')
        finn=finn.explode('rsids').drop_duplicates('rsids',keep=False)
        m=mvp.drop_duplicates('SNP_ID',keep=False)
        lead_ids=set(archived.loc[archived.gene==gene,'rsid'])
        lead_positions=glgc.loc[glgc.rsID.isin(lead_ids),'POS_b37']
        start,end=lead_positions.min()-30000,lead_positions.max()+30000
        glgc=glgc.loc[glgc.POS_b37.between(start,end)]
        for j,(name,source,key,pcol) in enumerate([
            ('GLGC LDL-C',glgc,'rsID','pvalue_neg_log10'),
            ('FinnGen ICD-10 I62',finn,'rsids','pval'),
            ('MVP SDH',m,'SNP_ID','pval')
        ]):
            ax=axs[i,j]
            if j==0:
                z=glgc[['rsID','POS_b37',pcol]].copy()
                vals=z[pcol]
            else:
                z=glgc[['rsID','POS_b37','REF','ALT']].merge(source[[key,pcol,'ref','alt']],left_on='rsID',right_on=key)
                z=z.loc[((z.REF==z.ref)&(z.ALT==z.alt))|((z.REF==z.alt)&(z.ALT==z.ref))]
                vals=-np.log10(z[pcol].clip(lower=1e-300))
            ax.scatter(z.POS_b37/1e6,vals,s=4,c=['#637885','#0072B2','#D55E00'][j],alpha=.70,lw=0,rasterized=True)
            ax.set_xlim(start/1e6,end/1e6)
            ax.tick_params(labelsize=7)
            if i==0:
                ax.set_title(name,fontsize=9,weight='bold')
            if j==0:
                ax.set_ylabel(f'{chr(65+i)}  {gene}\n−log₁₀ P',fontsize=8)
            if i==3:
                ax.set_xlabel('Position in GRCh37, Mb',fontsize=8)
    save(fig,'Figure_S3_regional_profiles_v18')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--regional-only',action='store_true')
    args=parser.parse_args()
    flow()
    if not args.regional_only:
        d=lipid_table()
        lipids(d)
    target(pd.read_csv(RES/'target_regional_v18.csv'))
    if not args.regional_only:
        sensitivity()
    regional_profiles()
