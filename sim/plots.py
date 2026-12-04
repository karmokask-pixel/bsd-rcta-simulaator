import json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import glob
for f in glob.glob('/usr/share/texlive/texmf-dist/fonts/opentype/public/tex-gyre/texgyreheros-*.otf'): fm.fontManager.addfont(f)
plt.rcParams.update({'font.family':'TeX Gyre Heros','font.size':8,'axes.linewidth':0.6,'axes.spines.top':False,'axes.spines.right':False,
 'xtick.major.width':0.6,'ytick.major.width':0.6,'legend.frameon':False,'axes.formatter.use_locale':False,'pdf.fonttype':42})
TEAL='#0b5d63'; ORA='#e8590c'; GRY='#8a8f98'; GRN='#2b8a3e'
E=json.load(open('../tulemused/experiments.json'))
OUT='../fig/'
def comma(ax):
    import matplotlib.ticker as t
    f=t.FuncFormatter(lambda v,p: ('%g'%v).replace('.',','))
    ax.xaxis.set_major_formatter(f); ax.yaxis.set_major_formatter(f)
W=3.35
# 1 Pd
fig,ax=plt.subplots(figsize=(W,2.1))
pd=E['pd']
ax.plot(pd['r'],pd['car'],color=TEAL,label='sõiduauto (10 m²)')
ax.plot(pd['r'],pd['moto'],color=ORA,label='mootorratas (1 m²)')
ax.plot(pd['r'],pd['ped'],color=GRN,label='jalakäija (0,5 m²)')
ax.plot(pd['r'],pd['carBlock'],color=GRY,ls='--',label='sõiduauto, blokeering 20 dB')
ax.set_xlabel('kaugus R, m'); ax.set_ylabel('tuvastustõenäosus $P_d$'); ax.set_ylim(0,1.02); ax.set_xlim(0,80); comma(ax)
ax.legend(loc='lower left',fontsize=7)
fig.tight_layout(); fig.savefig(OUT+'pd.pdf')
# 2 CVW
fig,ax=plt.subplots(figsize=(W,2.0)); c=E['cvw']
dv=[x['dv'] for x in c]
ax.plot(dv,[x['dist'] for x in c],'o-',color=TEAL,ms=3,label='kaugus hoiatusel, m')
ax2=ax.twinx(); ax2.spines['right'].set_visible(True); ax2.spines['top'].set_visible(False)
ax2.plot(dv,[x['ttcTrue'] for x in c],'s--',color=ORA,ms=3,label='tegelik aeg tsoonini, s')
ax2.plot(dv,[x['ttcTrueMin'] for x in c],':',color=ORA,lw=1,label='sama, miinimum')
ax2.set_ylim(0,4); ax.set_xlabel('kiiruste vahe Δv, km/h'); ax.set_ylabel('kaugus, m',color=TEAL); ax2.set_ylabel('aeg, s',color=ORA)
comma(ax); comma(ax2)
h1,l1=ax.get_legend_handles_labels(); h2,l2=ax2.get_legend_handles_labels(); ax.legend(h1+h2,l1+l2,loc='lower right',fontsize=6.5)
fig.tight_layout(); fig.savefig(OUT+'cvw.pdf')
# 3 lane change timeline
fig,(a1,a2)=plt.subplots(2,1,figsize=(W,2.7),sharex=True)
for key,col,lbl in [('on',TEAL,'sekkumine sees (TC08)'),('off',ORA,'sekkumine väljas (TC09)')]:
    L=E['tl_lc'][key]; t=[r['t'] for r in L]
    a1.plot(t,[r['egoY'] for r in L],color=col,label=lbl)
    a2.plot(t,[r['dist'] for r in L],color=col)
on=E['tl_lc']['on']; iv=[r['t'] for r in on if r['interv']]
if iv: a1.axvspan(min(iv),max(iv),color=TEAL,alpha=.12,lw=0); a1.text(min(iv)+0.1,2.9,'sekkumine',fontsize=7,color=TEAL)
a1.axhline(3.5-0.9-0.925,color=GRY,lw=0.6,ls=':'); a1.text(2.1,1.82,'kokkupuute piir',fontsize=6.5,color=GRY)
a1.set_ylabel('ego külgnihe, m'); h,l=a1.get_legend_handles_labels(); a2.legend(h,l,fontsize=6.5,loc='upper right'); a2.set_ylabel('min vahe, m'); a2.set_xlabel('aeg, s'); a2.set_ylim(0,4)
a1.set_xlim(2,10); comma(a1); comma(a2)
fig.tight_layout(); fig.savefig(OUT+'lc.pdf')
# 4 RCTA v1 vs v2
fig,(a1,a2)=plt.subplots(2,1,figsize=(W,2.7),sharex=True)
for key,col,lbl in [('v1',ORA,'tarkvara v1'),('v2',TEAL,'tarkvara v2')]:
    L=E['tl_rcta'][key]; t=[r['t'] for r in L]
    a1.plot(t,[-r['egoV']*3.6 for r in L],color=col,label=lbl)
    a2.plot(t,[r['dist'] for r in L],color=col)
    cl=[r['t'] for r in L if r['coll']]
    if cl: a2.annotate('kokkupõrge',(cl[0],0),xytext=(cl[0]+0.4,1.2),fontsize=7,color=col,arrowprops=dict(arrowstyle='->',color=col,lw=0.6))
a1.set_ylabel('tagurduskiirus, km/h'); a1.legend(fontsize=6.5); a2.set_ylabel('min vahe, m'); a2.set_xlabel('aeg, s'); a2.set_ylim(0,6); comma(a1); comma(a2)
fig.tight_layout(); fig.savefig(OUT+'rcta.pdf')
# 5 occlusion
fig,ax=plt.subplots(figsize=(W,1.9)); o=E['occl']; v=[x['v'] for x in o]
ax.plot(v,[100*x['coll_v1'] for x in o],'o--',color=ORA,ms=3,label='v1'); ax.plot(v,[100*x['coll_v2'] for x in o],'s-',color=TEAL,ms=3,label='v2')
ax.set_xlabel('tagurduskiirus, km/h'); ax.set_ylabel('kokkupõrkeid, %'); ax.set_ylim(-3,103); ax.legend(fontsize=7,loc='lower right'); comma(ax)
fig.tight_layout(); fig.savefig(OUT+'occl.pdf')
print('ok')
