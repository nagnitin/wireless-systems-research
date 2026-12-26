import matplotlib.pyplot as plt, pandas as pd
d=pd.read_csv('summary.csv').query("Job=='array' and Method=='CV' and Wave=='SC-FDE' and dB==8")
h=pd.read_csv('holdout.csv').query("Wave=='SC-FDE'")
fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for ax,title,labels in zip(axes,['Receive array • step profile','Feedback • four antennas'],[['Fixed total power','Fixed power per antenna'],['TDL-A','TDL-C']]):
 for j,(label,color) in enumerate(zip(labels,['#173c68','#007f76'])):
    if ax==axes[0]:
        y=d[(d.Power==['total','branch'][j])|(d.R==4)].sort_values('R').BLER
        ax.set(xticks=range(5),xticklabels=[4,8,16,32,64],xlabel='Receive antennas',ylim=(-4,105))
    else:
        y=h[h.Channel==['A','C'][j]].BLER
        ax.set(xticks=range(4),xticklabels=[1,2,3,4],xlabel='Equalizer pass',ylim=(0,27))
    ax.plot(range(len(y)),100*y,'o-',lw=2,label=label,color=color)
 ax.set_title(title,loc='left',weight='bold'); ax.set_ylabel('Failed codewords (%)')
 ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False);ax.legend(frameon=False,loc='upper left' if ax==axes[0] else 'lower right')
fig.suptitle('SC-FDE at 8 dB  |  240 words per array condition and 2,400 per feedback condition',fontsize=12)
fig.savefig('results.png',dpi=180)
