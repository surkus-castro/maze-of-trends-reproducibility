"""Render the publication figures and selected table from the simulation CSV."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

INK, GRAY, GRID = '#1b2a38', '#526476', '#d8e1ea'
NAVY, TEAL, RUST = '#214b72', '#24796e', '#b75635'
BUDGETS = [0,4,16,64,256,1024]
TERMINAL = [16,64,256,1024]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':INK,
                     'axes.labelcolor':INK,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':GRAY,'pdf.fonttype':42})

def row(data, scenario, nt, nl, evidence='Clean'):
    return data[scenario,nt,nl,evidence]

def series(data, scenario, nt, locals_, field, evidence='Clean'):
    return [float(row(data,scenario,nt,nl,evidence)[field]) for nl in locals_]

def page(fig,title,subtitle):
    fig.text(.092,.947,title,fontsize=15,weight='bold',va='top')
    fig.text(.092,.885,subtitle,fontsize=8.8,color=GRAY,va='top')

def style(ax,ymax=100,ticks=None):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color=GRID,lw=.7)
    ax.set_ylim(0,ymax)
    if ticks is not None:
        ax.set_yticks(ticks)
    ax.tick_params(labelsize=8,length=3,color=GRAY)

def lines(data):
    fig, (a,b) = plt.subplots(1,2,figsize=(8.1,4.2),
                               gridspec_kw={'width_ratios':[1.5,1]})
    fig.subplots_adjust(left=.10,right=.963,top=.745,bottom=.22,wspace=.34)
    page(fig,'Forecast precision and route ranking',
         'Close gains, clean local records, and 10,000 replicates per design cell')
    x=np.arange(len(BUDGETS))
    for nt,color,marker,ls in zip(TERMINAL,[GRAY,'#5e79a0',TEAL,NAVY],
                                  ['o','s','^','D'],[':','--','-.','-']):
        a.plot(x,series(data,'Close',nt,BUDGETS,'correct_rank_pct'),
               c=color,marker=marker,ls=ls,lw=1.7,ms=4.7,label=f'{nt:,}')
    a.set_title('a   Correct strict ranking',loc='left',weight='bold',pad=9)
    a.set_ylabel('Replicates (%)')
    a.set_xticks(x,[f'{n:,}' for n in BUDGETS])
    a.set_xlabel('Local pulses')
    style(a,75,[0,15,30,45,60,75])
    a.legend(title='Terminal pulses',loc='upper left',frameon=False,ncol=2,
             fontsize=7.6,title_fontsize=7.9,columnspacing=1.3)
    # Use the same terminal-only data in both series.
    y=[float(row(data,'Close',nt,0)['median_terminal_forecast_width_pp']) for nt in TERMINAL]
    b.plot(np.arange(4),y,color=NAVY,marker='o',ms=5,lw=1.8)
    for j,v in enumerate(y):
        b.annotate(f'{v:.2f}',(j,v),xytext=(0,8),textcoords='offset points',
                   ha='center',size=8,color=NAVY)
    b.set_title('b   Forecast precision',loc='left',weight='bold',pad=9)
    b.set_xlabel('Terminal pulses')
    b.set_ylabel('Median forecast interval width (pp)')
    b.set_xticks(np.arange(4),[f'{n:,}' for n in TERMINAL])
    style(b,8,[0,2,4,6,8])
    fig.text(.10,.075,'Terminal-only fits leave the route ranking unresolved in every replicate.',
             fontsize=8.3,color=GRAY)
    return fig

def bars(data):
    fig, (a,b) = plt.subplots(1,2,figsize=(8.1,4.2))
    fig.subplots_adjust(left=.105,right=.975,top=.715,bottom=.255,wspace=.30)
    page(fig,'More measurements can reinforce a biased ranking',
         '256 terminal pulses and a fixed additive bias of −0.10 in the local gain readout')
    x = np.array([0,1,2,3.55,4.55,5.55])
    configs=[(g,n) for g in ('Close','Tie') for n in (64,256,1024)]
    for ax,metric,title in [(a,'wrong_rank_pct','a   Wrong strict ranking'),
                            (b,'joint_coverage_pct','b   Joint contribution coverage')]:
        ax.set_title(title,loc='left',weight='bold',pad=8)
        for evidence,color,delta in [('Clean',TEAL,-.17),('Biased',RUST,.17)]:
            vals=[float(row(data,g,256,n,evidence)[metric]) for g,n in configs]
            ax.bar(x+delta,vals,.31,label=evidence,color=color)
            for xx,v in zip(x+delta,vals):
                if v<.10:
                    ax.scatter(xx,.6,marker='_',s=24,color=color,linewidth=.95)
        ax.axvline(2.775,c=GRID,lw=.9)
        ax.set_xticks(x,['64','256','1,024']*2)
        ax.set_ylabel('Replicates (%)')
        style(ax,105,[0,25,50,75,100])
        for j,label in [(1,'Close gains'),(4.55,'True tie')]:
            ax.text(j,-.21,label,transform=ax.get_xaxis_transform(),ha='center',
                    fontsize=8,weight='bold')
    b.axhline(95,ls='--',lw=.8,color=GRAY)
    a.legend(loc='lower left',bbox_to_anchor=(0,1.10),frameon=False,
             ncol=2,fontsize=8,borderaxespad=0,handlelength=1.4)
    fig.text(.50,.079,'Local pulses within each gain scenario',ha='center',fontsize=8.4)
    fig.text(.105,.028,'Short marks at the baseline indicate rates below 0.10%. A strict rank at a true tie is an error.',
             color=GRAY,fontsize=7.9)
    return fig

def table(data):
    fig=plt.figure(figsize=(8.1,4.75))
    page(fig,'Selected design cells',
         'Ranking outcomes and simultaneous coverage for the two competing route contributions')
    ax=fig.add_axes([.08,.21,.85,.61]); ax.axis('off')
    cases=[('Separated',256,64,'Clean'),('Close',16,0,'Clean'),('Close',1024,0,'Clean'),
           ('Close',16,64,'Clean'),('Close',1024,64,'Clean'),
           ('Close',256,1024,'Clean'),('Close',256,1024,'Biased'),
           ('Tie',256,1024,'Clean'),('Tie',256,1024,'Biased')]
    headers=['Gain\ncase','Terminal\npulses','Local\npulses','Record',
             'Correct\n(%)','Wrong\n(%)','Unresolved\n(%)','Covered\n(%)']
    metrics=['correct_rank_pct','wrong_rank_pct','unresolved_pct','joint_coverage_pct']
    values=[[g,f'{nt:,}',f'{nl:,}',e]+[f'{float(row(data,g,nt,nl,e)[m]):.2f}' for m in metrics]
            for g,nt,nl,e in cases]
    tbl=ax.table(cellText=values,colLabels=headers,cellLoc='right',bbox=[0,0,1,1],
                 colWidths=[.138,.119,.100,.111,.125,.105,.165,.137])
    tbl.auto_set_font_size(False);tbl.set_fontsize(8.0)
    for (i,j),cell in tbl.get_celld().items():
        cell.set_linewidth(.45);cell.set_edgecolor('white')
        if i==0:
            cell.set_facecolor(NAVY)
            cell.get_text().set_color('white');cell.get_text().set_weight('bold')
            cell.set_height(cell.get_height()*1.25)
        else:
            cell.set_facecolor('#f8eae4' if values[i-1][3]=='Biased' else
                               ('#eef3f7' if i%2 else '#f9fbfc'))
            if j in (0,3):
                cell.get_text().set_ha('left')
    fig.text(.083,.135,'Design. 72 clean cells and 60 paired bias cells, with 10,000 replicates per cell.',
             color=GRAY,fontsize=8)
    fig.text(.083,.091,'Inference. Exact route projections of a nominal 95% simultaneous Gaussian confidence box.',
             color=GRAY,fontsize=8)
    fig.text(.083,.047,'The terminal response leaves both signed route gains unrestricted when local measurements are absent.',
             color=GRAY,fontsize=8)
    return fig

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output-dir',type=Path,required=True)
    a=p.parse_args()
    matplotlib.rcParams['axes.unicode_minus']=False
    with (a.output_dir/'MoT_Parallel_Routes_Results.csv').open() as stream:
        data={(r['scenario'],int(r['terminal_pulses']),int(r['local_pulses']),r['evidence']):r
              for r in csv.DictReader(stream)}
    with PdfPages(a.output_dir/'MoT_Parallel_Routes_Study.pdf') as pdf:
        for f,filename in [(lines(data),'MoT_Parallel_Routes_Measurement_Budgets'),
                           (bars(data),'MoT_Parallel_Routes_Bias_Stress'),
                           (table(data),None)]:
            pdf.savefig(f)
            if filename:
                f.savefig(a.output_dir/(filename+'.png'),dpi=600,facecolor='white')
            plt.close(f)

if __name__=='__main__':
    main()
