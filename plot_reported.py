#!/usr/bin/env python3
"""Redraw selected result figures from transcribed thesis summary tables, not original data."""
import argparse,csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def read(name):
    with (Path(__file__).resolve().parents[1]/'data'/'reported'/f'{name}.tsv').open(encoding='utf-8') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def num(s):return float(s.replace(' ','').replace(',','.'))
def save(fig,path):
    fig.tight_layout()
    for ext in ('png','svg'):fig.savefig(path.with_suffix('.'+ext),dpi=300,bbox_inches='tight')
    plt.close(fig)
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'font.family':'DejaVu Sans'})
    blue='#346b8c';green='#258278';x=range(6)
    assembly=read('assembly_fragmented');busco=read('busco')
    labels=['HapOB','Old Blush','BT','R. rugosa','R. multiflora','F. vesca']
    fig,ax=plt.subplots(1,2,figsize=(10,4.5))
    for key,c,shift,l in [('N50 original (Mb)',blue,-.17,'Original'),('N50 tras corte (Mb)',green,.17,'Tras corte')]:
        ax[0].barh([i+shift for i in x],[num(r[key]) for r in assembly],height=.3,color=c,label=l)
    ax[0].set_yticks(list(x),labels);ax[0].invert_yaxis();ax[0].set_xscale('log');ax[0].set_xlabel('N50 (Mb; escala logarítmica)');ax[0].legend()
    ax[1].barh(list(x),[num(r['C (%)']) for r in busco],color=blue);ax[1].set_yticks(list(x),labels);ax[1].invert_yaxis();ax[1].set_xlim(0,100);ax[1].set_xlabel('BUSCO completos (%)')
    for i,r in enumerate(busco):ax[1].text(num(r['C (%)'])-1,i,r['C (%)'],ha='right',va='center',color='white',fontsize=9)
    save(fig,a.out/'fig06_contiguidad_busco')
    ksn=read('ksn_summary');fig,ax=plt.subplots(figsize=(7,4))
    for dif,den,c,shift,l in [('cds_base_differences','cds_evaluable',blue,-.18,'CDS'),('flank_base_differences','flank_evaluable',green,.18,'Flancos')]:
        vals=[1000*float(r[dif])/float(r[den]) for r in ksn]
        bars=ax.bar([i+shift for i in range(3)],vals,width=.34,color=c,label=l);ax.bar_label(bars,fmt='%.2f',padding=3)
    ax.set_xticks(range(3),['BT','R. multiflora','R. rugosa']);ax.set_ylabel('Sustituciones por 1.000 bases evaluables');ax.set_ylim(0,21);ax.legend()
    save(fig,a.out/'fig08_ksn_densidad')
    ap2=[r for r in read('ap2l_summary') if r['base_differences']]
    fig,ax=plt.subplots(figsize=(7,4));keys=['base_differences','affected_codons','aa_change_codons'];names=['Bases diferentes','Codones afectados','Codones con cambio de aa']
    for j,(k,n,c) in enumerate(zip(keys,names,[blue,'#74a7be',green])):
        bars=ax.bar([i+(j-1)*.23 for i in range(2)],[int(r[k]) for r in ap2],width=.21,color=c,label=n);ax.bar_label(bars,padding=2)
    ax.set_xticks(range(2),['BT','R. rugosa']);ax.set_ylim(0,26);ax.set_ylabel('Recuento');ax.legend(fontsize=9);save(fig,a.out/'fig09_ap2l')
if __name__=='__main__':main()
