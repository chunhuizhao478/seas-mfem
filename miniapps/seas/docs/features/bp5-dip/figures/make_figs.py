#!/usr/bin/env python3
# Figures of docs/features/bp5-dip (theory and implementation of the static
# Okada check).  Inputs: the job's CSV files and the corner probe values.
#   python3 make_figs.py CSV_DIR OUT_DIR
# CSV_DIR holds R2a.csv, R2b.csv, R3.csv: the *_points.csv files of Vista job
# 1183594 (copies in /mnt/project-files/scec-database/bp5-dip-okada/job-1183594/).
# The Okada near-trace values (fig 2a) come from the corner probe (corner.cpp in
# /mnt/project-files/scec-database/bp5-dip-okada/dip-corner-problem/), run in the
# cloud on 2026-12-01 with tests/cycle/okada92.hpp and the test's tiling.
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../tests/cycle"))
import bp5_okada_profiles as b, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
CSV, OUT = sys.argv[1], sys.argv[2]
R={k:b.load(os.path.join(CSV, '%s.csv' % k)) for k in ['R2a','R2b','R3']}
lab={'R2a':'p3, 2.5 km','R2b':'p4, 2.5 km','R3':'p2, 1 km'}
col={'R2a':'#1f77b4','R2b':'#d62728','R3':'#2ca02c'}
mu=32038120320.0
def Sx(x):
  a=np.abs(x); return np.where(a<=24,1,np.where(a>=36,0,np.cos(np.pi*(a-24)/24)**2))
def dS(x):
  a=np.abs(x); th=np.pi*(a-24)/24; return np.where((a>24)&(a<36),-np.sin(2*th)*np.pi/24,0)*np.sign(x)*1e-3
plt.rcParams.update({'font.size':9})
# ---- Fig 1 sketch
fig,ax=plt.subplots(1,2,figsize=(7.2,2.9),gridspec_kw={'width_ratios':[1.5,1]})
x=np.linspace(-45,45,361); z=np.linspace(0,22,111); X,Z=np.meshgrid(x,z)
def Tz(d): return np.where(d<=12,1,np.where(d>=18,0,np.cos(np.pi*(d-12)/12)**2))
cs=ax[0].contourf(X,Z,Sx(X)*Tz(Z),levels=np.linspace(0.001,1,11),cmap='Oranges')
ax[0].invert_yaxis(); ax[0].set_xlabel('x along strike (km)'); ax[0].set_ylabel('depth d = -z (km)')
ax[0].axhline(0,color='k',lw=2); ax[0].text(-44,-0.8,'free surface z = 0 (fault trace)',fontsize=8,va='bottom')
ax[0].set_ylim(22,-3); fig.colorbar(cs,ax=ax[0],label='strike slip S (m)',shrink=0.85)
for xx in (24,36,-24,-36): ax[0].axvline(xx,color='grey',lw=0.6,ls=':')
ax[0].annotate('largest |dS/dx|\nat |x| = 30 km',xy=(30,0.3),xytext=(5,8),arrowprops=dict(arrowstyle='->'),fontsize=8)
ax[0].set_title('(a) fault plane y = 0: imposed slip patch',fontsize=9)
a=ax[1]; a.plot([-3,3],[0,0],'k',lw=2); a.plot([0,0],[0,-3],color='#b04a00',lw=2)
a.fill([-3,3,3,-3],[0,0,-3,-3],color='#eef',zorder=0)
a.text(-2.9,0.15,'free surface: $\\sigma\\,e_z = 0$',fontsize=8); a.text(0.1,-2.8,'fault y = 0',color='#b04a00',fontsize=8)
a.plot([0,1.3,0,0],[0,0,-1.3,0],'-',color='#1f4e9c',lw=1); a.plot([0,-1.3,0],[0,0,-1.3],'-',color='#1f4e9c',lw=1)
a.plot([0,0,0],[0,-0.65,-1.3],'o',color='#1f4e9c',ms=4)
a.plot(0,0,'o',ms=9,mfc='none',mec='r',mew=1.5)
a.annotate('corner: top-edge fault node\n(the d = 0 station row)',xy=(0.05,-0.05),xytext=(0.5,1.1),arrowprops=dict(arrowstyle='->',color='r'),fontsize=8,color='r')
a.text(0.35,-0.55,'$\\Omega^+$ (y>0)',fontsize=8); a.text(-1.2,-0.55,'$\\Omega^-$ (y<0)',fontsize=8)
a.annotate('',xy=(2.6,-1.9),xytext=(1.6,-1.9),arrowprops=dict(arrowstyle='->'))
a.text(2.65,-1.95,'+y',fontsize=8); a.annotate('',xy=(1.6,-0.9),xytext=(1.6,-1.9),arrowprops=dict(arrowstyle='->')); a.text(1.45,-0.8,'+z',fontsize=8)
a.set_xlim(-3,3); a.set_ylim(-3,2); a.axis('off'); a.set_title('(b) section x = const near the trace',fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig1_patch_and_corner.png'), dpi=200)
# ---- Fig 2 Okada near trace
dd=np.array([0.005,0.01,0.025,0.05,0.1,0.25,0.5,0.75,1.25,2.75])
o56=np.array([-0.3328,-0.5567,-0.8225,-0.8691,-0.8551,-0.8074,-0.7364,-0.6737,-0.5677,-0.3499])
o19=np.array([-0.6890,-0.8479,-0.8794,-0.8719,-0.8551,-0.8074,-0.7364,-0.6737,-0.5677,-0.3499])
fig,ax=plt.subplots(1,2,figsize=(7.2,3.0))
a=ax[0]; a.semilogx(dd*1000,o56,'k--o',ms=3,label='Okada, tiles 56 m'); a.semilogx(dd*1000,o19,'k-o',ms=3,label='Okada, tiles 19 m')
a.set_xlabel('depth below the surface (m), log scale'); a.set_ylabel('dip traction (MPa)'); a.grid(alpha=.3)
a.axhline(0,color='grey',lw=.5); a.set_title('(a) exact field, x = 30 km: no decay to 0',fontsize=9); a.legend(fontsize=7)
a.text(6,-0.22,'rise toward 0 shrinks with the tile size;\nexactly AT d = 0 the value is 0 (free surface)',fontsize=7)
a=ax[1]
for k in R:
  e=R[k]; m=(e['set']=='profile')&(e['x_km']==30)&(e['depth_km']<=3.3)
  a.plot(e['K_tot_dip'][m]/1e6,e['depth_km'][m],'-o',ms=3,color=col[k],label='ours total, '+lab[k])
e=R['R2b']; m=(e['set']=='profile')&(e['x_km']==30)&(e['depth_km']<=3.3)
mm=m&(e['depth_km']>0); a.plot(e['okada_dip'][mm]/1e6,e['depth_km'][mm],'k-',lw=2,label='Okada, d > 0'); a.plot([0],[0],'ks',ms=5,mfc='none',label='Okada exactly at d = 0 (= 0)')
a.plot([-0.88],[0.0],'k*',ms=9,label='Okada limit d -> 0 (tiles 19 m)')
a.invert_yaxis(); a.set_xlabel('dip traction (MPa)'); a.set_ylabel('depth (km)'); a.grid(alpha=.3)
a.set_title('(b) ours vs Okada, x = 30 km',fontsize=9); a.legend(fontsize=6.5,loc='lower left')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig2_okada_near_trace.png'), dpi=200)
# ---- Fig 3 surface row vs slip gradient
fig,ax=plt.subplots(1,2,figsize=(7.2,3.0))
a=ax[0]; e=R['R2b']; m=np.where(e['depth_km']==0)[0]; m=m[np.argsort(e['x_km'][m])]; xx=e['x_km'][m]
a.plot(xx,e['K_tot_dip'][m]/1e6,'r-',lw=1.5,label='ours total')
a.plot(xx,e['K_str_dip'][m]/1e6,'b--',lw=1,label='stress part')
a.plot(xx,e['K_pen_dip'][m]/1e6,'-',color='orange',lw=1,label='penalty part')
xf=np.linspace(-40,40,801); a.plot(xf,0.21*mu*dS(xf)/1e6,'k-',lw=1.2,label='Okada limit along fault (0.21 $\\mu\\,\\partial_x S$)')
a.set_xlabel('x (km)'); a.set_ylabel('dip traction at d = 0 (MPa)'); a.grid(alpha=.3); a.legend(fontsize=6.5)
a.set_title('(a) top-edge row, p4 2.5 km',fontsize=9)
a=ax[1]
for k in R:
  e=R[k]; m=(e['depth_km']==0)&(np.abs(e['x_km'])>24)&(np.abs(e['x_km'])<36)
  a.plot(mu*dS(e['x_km'][m])/1e6,e['K_tot_dip'][m]/1e6,'o',ms=3,color=col[k],label=lab[k])
g=np.linspace(-4.3,4.3,3); a.plot(g,0.55*g,'k-',lw=.8,label='slope 0.55 (fit)'); a.plot(g,0.21*g,'k:',lw=1,label='slope 0.21 (Okada limit)')
a.set_xlabel('$\\mu\\,\\partial S/\\partial x$ at the point (MPa)'); a.set_ylabel('ours, total dip traction (MPa)'); a.grid(alpha=.3); a.legend(fontsize=6.5)
a.set_title('(b) top-edge error scales with $\\partial S/\\partial x$',fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig3_top_edge_row.png'), dpi=200)
# fit slope
for k in R:
  e=R[k]; m=(e['depth_km']==0)&(np.abs(e['x_km'])>24)&(np.abs(e['x_km'])<36)
  g=mu*dS(e['x_km'][m]); y=e['K_tot_dip'][m]; print(k,'slope tot',np.sum(g*y)/np.sum(g*g),'str',np.sum(g*e['K_str_dip'][m])/np.sum(g*g),'pen',np.sum(g*e['K_pen_dip'][m])/np.sum(g*g))
