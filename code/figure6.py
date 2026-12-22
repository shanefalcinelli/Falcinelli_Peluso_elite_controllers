"""Plot participant averages over repeats where each assay was selected."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap

def plot(root):
    root=Path(root)
    mpl.rcParams.update({'pdf.fonttype':42,'font.size':10,'axes.spines.right':False,
        'axes.spines.top':False,'axes.linewidth':.65,'font.family':'Liberation Sans'})
    fig=plt.figure(figsize=(9.1,7.1))
    pal=LinearSegmentedColormap.from_list('feature',['#28B9BB','#C5BA83','#B3263E'])
    rng=np.random.default_rng(42)
    for i,(comp,desc,col) in enumerate([
            ('EC_ART','ECs vs ART-suppressed non-controllers','#053C5E'),
            ('EC_subgroups','PWoH-like vs typical ECs','#147D77')]):
        def read(suffix):
            return pd.read_csv(root/(comp+'_'+suffix+'.csv'),dtype={'SampleID':str})
        z=read('predictions').sort_values('rf_prob_oof',ascending=False,kind='stable')
        m=read('importance').sort_values('mean_abs_SHAP',ascending=False).head(12)
        t=read('contributions').groupby(['feature','SampleID'],as_index=False)[['shap','raw']].mean()
        rows=z.groupby('rf_prob_oof',sort=False).truth.agg(['size','sum'])
        fpr=np.r_[0,(rows['size']-rows['sum']).cumsum()/(1-z.truth).sum()]
        tpr=np.r_[0,rows['sum'].cumsum()/z.truth.sum()]
        auc=np.trapezoid(tpr,fpr)
        ap=np.sum(z.truth.to_numpy()*z.truth.cumsum().to_numpy()/np.arange(1,len(z)+1))/z.truth.sum()
        y0=.575-i*.49
        a=fig.add_axes([.082,y0,.28,.352])
        b=fig.add_axes([.578,y0,.303,.352])
        for x,letter in zip([.025,.469],['AC'[i],'BD'[i]]):
            fig.text(x,y0+.375,letter,fontsize=14,weight='bold')
        fig.text(.085,y0+.375,desc,fontsize=10.8,weight='bold',color=col)
        a.plot([0,1],[0,1],linestyle=':',color='#89969D',lw=1.1)
        a.plot(fpr,tpr,color=col,lw=1.55)
        a.set(xlim=(-.025,1.025),ylim=(-.025,1.025),xlabel='False positive rate',
              ylabel='True positive rate',xticks=[0,.25,.5,.75,1],yticks=[0,.25,.5,.75,1])
        a.text(.96,.073,f'AUROC = {auc:.3f}\nAP = {ap:.3f}',transform=a.transAxes,
               ha='right',va='bottom',linespacing=1.45)
        b.axvline(0,color='#92A2A7',lw=.8,ls='--',zorder=0)
        feats=list(m.feature)
        for j,k in enumerate(feats):
            h=t[t.feature==k]
            v=(h.raw-h.raw.min())/(h.raw.max()-h.raw.min())
            b.scatter(h.shap,j+rng.uniform(-.29,.29,len(h)),s=8,c=v,cmap=pal,vmin=0,vmax=1,
                      edgecolors='none',alpha=.78)
        labs={'Intact_10E6_FLIP':'Intact HIV DNA','CD4abs':'CD4 count'}
        b.set_yticks(range(len(feats)),[labs.get(k,k) for k in feats],fontsize=9.6)
        b.set_ylim(11.6,-.6)
        b.set_xlabel('SHAP value')
        b.tick_params(axis='y',length=0,pad=5)
        cb=fig.add_axes([.908,y0+.093,.014,.152])
        bar=fig.colorbar(mpl.cm.ScalarMappable(cmap=pal,norm=mpl.colors.Normalize(0,1)),cax=cb,ticks=[0,.5,1])
        bar.outline.set_visible(False)
        cb.set_title('Feature\nvalue',fontsize=9)
        cb.tick_params(labelsize=8.5,length=2)
    fig.savefig(root/'Figure_6.pdf')
    plt.close(fig)
if __name__=='__main__':
    plot('results')
