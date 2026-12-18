"""Plot all 5-second test forecasts and reserved channels from the archived CSV."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output-dir',type=Path,required=True)
    a=p.parse_args()
    with (a.output_dir/'MoT_InTaSet_M2_Forecasts.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if float(r['horizon_s'])==5]
    groups=[[r for r in rows if r['model']==n] for n in
            ('Target and pumps','Target, Tank 2 and pumps')]
    def arr(g,key):
        return np.array([float(r[key]) for r in groups[g]])
    t=arr(0,'valid_s')
    navy,red,ink,gray='#245478','#aa5235','#243240','#526779'
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'text.color':ink,
                         'axes.labelcolor':ink,'axes.edgecolor':gray,
                         'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(2,2,figsize=(8.2,5.0),sharex=True)
    fig.subplots_adjust(left=.11,right=.96,bottom=.19,top=.79,wspace=.33,hspace=.48)
    fig.text(.109,.949,'Forecast and reserved channels in the M2 test run',weight='bold',fontsize=15)
    fig.text(.109,.894,'Five-second forecasts at one-second intervals. Tank 3 and Tank 4 were withheld from all test-time inputs.',
             color=gray,fontsize=8.4)
    for ax,letter,name,o,m,l,u in [
        (axs[0,0],'a','Target level (Tank 1)','tank1_level_observed','tank1_level_predicted','tank1_lower','tank1_upper'),
        (axs[1,0],'c','Reserved level (Tank 3)','tank3_observed','tank3_predicted','tank3_lower','tank3_upper'),
        (axs[1,1],'d','Reserved level (Tank 4)','tank4_observed','tank4_predicted','tank4_lower','tank4_upper')]:
        ax.fill_between(t,arr(0,l),arr(0,u),color=navy,alpha=.15,lw=0)
        ax.plot(t,arr(1,m),color=red,ls='--',linewidth=1.12)
        ax.plot(t,arr(0,m),color=navy,linewidth=1.30)
        ax.plot(t,arr(0,o),color=ink,linewidth=1.06,alpha=.90)
        ax.set_title(f'{letter}  {name}',loc='left',weight='bold',fontsize=9.2)
        ax.set_ylabel('Recorded level')
    ax=axs[0,1]; prob='probability_tank1_rises'
    event=arr(0,'realized_tank1_rises')
    ax.scatter(t,event,s=3.9,color=ink,alpha=.62,zorder=2)
    ax.plot(t,arr(1,prob),color=red,ls='--',linewidth=1.0)
    ax.plot(t,arr(0,prob),color=navy,linewidth=1.22)
    ax.set_ylim(-.08,1.08)
    ax.set_yticks([0,.5,1])
    ax.set_title('b  Probability that Tank 1 rises',loc='left',weight='bold',fontsize=9.2)
    ax.set_ylabel('Probability / outcome')
    for ax in axs.flat:
        ax.set_xlim(10,300);ax.set_axisbelow(True)
        ax.grid(axis='y',color='#dce4eb',lw=.65)
        ax.tick_params(labelsize=8,length=3,color=gray)
    for ax in axs[1]: ax.set_xlabel('Test time at forecast verification (s)')
    handles=[Line2D([],[],color=ink,lw=1.2,label='Observed'),
             Line2D([],[],color=navy,lw=1.5,label='Tank 1 and pumps'),
             Line2D([],[],color=red,ls='--',lw=1.35,label='Plus Tank 2'),
             Patch(facecolor='#dce5ef',label='90% residual band (Tank 1 and pumps)')]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.535,.029),
               ncol=4,frameon=False,fontsize=7.5,
               columnspacing=1.3,handlelength=1.7)
    for ext in ('png','pdf'):
        fig.savefig(a.output_dir/f'MoT_InTaSet_M2_Heldout_Validation.{ext}',dpi=600)

if __name__=='__main__':main()
