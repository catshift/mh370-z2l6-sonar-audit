"""Shared research figures. Set MH370_FONT and MH370_FONT_BOLD for non-Windows hosts."""
import os
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import MaxNLocator
ink='#122f43'
blue='#2366a0'
teal='#006b67'
aqua='#38a598'
rust='#b44c28'
amber='#da913e'
fog='#d7e3e4'
muted='#496679'
bg='#f6f8f7'
def font(size,b=False):
    path=os.environ.get('MH370_FONT_BOLD' if b else 'MH370_FONT',
                        'C:/Windows/Fonts/msyh'+('bd' if b else '')+'.ttc')
    return FontProperties(fname=path,size=size)
def note(fig,x,y,value,size=12,color=ink,bold=False,**kw):
    fig.text(x,y,value,fontproperties=font(size,bold),color=color,va='center',**kw)
def start(phase,domain,head,summary,h=9):
    f=plt.figure(figsize=(14,h),facecolor=bg)
    note(f,.055,.944,'MH370     /     南印度洋调查     '+phase,12,teal,True)
    note(f,.945,.944,domain,11,muted,False,ha='right')
    note(f,.052,.868,head,23,ink,True)
    note(f,.055,.805,summary,12,muted)
    return f
def axes(f,rect,grid='y'):
    ax=f.add_axes(rect,facecolor='none')
    for k,s in ax.spines.items():
        if k in ('top','right'):s.set_visible(False)
        else:s.set_color(fog)
    ax.tick_params(axis='both',length=0,pad=7,labelsize=11,labelcolor=muted)
    if grid:ax.grid(axis=grid,lw=.8,color=fog,zorder=0)
    ax.set_axisbelow(True)
    return ax
def label(ax,x,y,value,sz=11,col=ink,b=False,**kw):
    ax.text(x,y,value,color=col,fontproperties=font(sz,b),**kw)
def save(f,path):
    path=Path(path)
    f.savefig(path.with_suffix('.png'),dpi=165)
    f.savefig(path.with_name('preview_'+path.stem+'.png'),dpi=78)
    plt.close(f)
