import pickle, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
exec(open('make_figs.py').read().split("# ---------------- CASE 1")[0])
dx, npml, Lr, tw, H = g['dx'], g['npml'], g['Lr'], g['tw'], g['H']; solid=g['solid']
core=(slice(npml,g['Nx']-npml),slice(npml,g['Ny']-npml)); ext=[0,2*Lr+tw,0,H]
for f in [1000,2000,5000]:
    r=R[f'case2_Plywood 12 mm_{f}']; sn=sorted(r['snaps'].items())[1:]
    fig,axs=plt.subplots(2,2,figsize=(12,4.2)); fig.subplots_adjust(hspace=0.35)
    for a,(ts,P) in zip(axs.flat,sn):
        Pc=P[core].copy(); Pc[solid[core]]=np.nan
        im=a.imshow(20*np.log10(np.abs(Pc.T)/20e-6+1e-12),origin='lower',extent=ext,cmap='magma',vmin=20,vmax=125); a.grid(False)
        a.plot([Lr+tw/2]*2,[g['ya'],g['yb']],color='w',lw=1.2); a.set_title(f't = {ts*1e3:.0f} ms',fontsize=10,loc='left'); a.set_yticks([0,0.8,1.6])
    for a in axs[0]: a.set_xticklabels([])
    for a in axs[1]: a.set_xlabel('x (m)')
    fig.colorbar(im,ax=axs,label='|p| (dB)',shrink=0.9)
    fig.savefig(OUT+f'slide_snaps_{f}.png'); plt.close(fig)
