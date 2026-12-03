import os, pickle, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fdtd2d import spectrum, spl_of

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'docs', 'assets', 'figures') + '/'
os.makedirs(OUT, exist_ok=True)
S = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17']
INK, INK2 = '#222222', '#666666'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#999999', 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': True, 'grid.color': '#e6e6e6',
                     'grid.linewidth': 0.8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'lines.linewidth': 1.4, 'figure.dpi': 150, 'savefig.bbox': 'tight'})
d = pickle.load(open(os.path.join(HERE, 'results', 'all.pkl'), 'rb')); R, g = d['res'], d['geo']
FIELD = 'RdBu_r'

# ---------------- CASE 1 ----------------
for bc in ['absorbing', 'reflecting']:
    r = R['case1_' + bc]; npml, dx = r['npml'], r['dx']; t = np.arange(len(r['rec'])) * r['dt']
    p = r['rec'][:, 0]; L = spl_of(p, r['dt'], 0.025)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
    ax[0].plot(t * 1e3, p, color=S[0], lw=0.8); ax[0].set_xlabel('Time (ms)'); ax[0].set_ylabel('Pressure (Pa)')
    ax[0].set_title(f'Microphone signal at (1.4, 1.3) m — SPL = {L:.1f} dB', fontsize=10)
    ax[0].axvspan(25, 50, color='#f2f2f2', zorder=0); ax[0].text(37.5, ax[0].get_ylim()[1]*0.85, 'SPL / FFT window', ha='center', color=INK2, fontsize=8)
    f, A = spectrum(p, r['dt'], 0.025)
    ax[1].plot(f, A, color=S[0]); ax[1].set_xlim(0, 3000); ax[1].set_xlabel('Frequency (Hz)'); ax[1].set_ylabel('|P(f)| (Pa)')
    ax[1].set_title(f'FFT — peak at {f[np.argmax(A)]:.0f} Hz', fontsize=10)
    fig.suptitle(f'Case 1 — {bc} walls (1 kHz point source)', fontweight='bold', y=1.05); fig.savefig(OUT + f'c1_signal_{bc}.png'); plt.close(fig)

    fig, axs = plt.subplots(2, 3, figsize=(10, 6.4))
    for a, (ts, P) in zip(axs.flat, sorted(r['snaps'].items())):
        core = P[npml:P.shape[0] - npml, npml:P.shape[1] - npml] if npml else P
        lim = np.abs(core).max() * 0.6 + 1e-12
        a.imshow(core.T, origin='lower', extent=[0, 2, 0, 2], cmap=FIELD, vmin=-lim, vmax=lim)
        a.set_title(f't = {ts*1e3:.0f} ms', fontsize=10); a.grid(False); a.set_xticks([0, 1, 2]); a.set_yticks([0, 1, 2])
        a.plot(0.8, 0.9, marker='*', color='k', ms=7); a.plot(1.4, 1.3, marker='o', mfc='none', mec='k', ms=6)
    fig.suptitle(f'Case 1 — pressure field p(x,y,t), {bc} walls  (★ source, ○ microphone; axes in m)', fontweight='bold')
    fig.savefig(OUT + f'c1_snaps_{bc}.png'); plt.close(fig)

fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
for a, bc in zip(axs, ['absorbing', 'reflecting']):
    r = R['case1_' + bc]; npml = r['npml']; P = r['pmap']; core = P[npml:P.shape[0]-npml, npml:P.shape[1]-npml] if npml else P
    im = a.imshow(core.T, origin='lower', extent=[0, 2, 0, 2], cmap='viridis', vmin=70, vmax=125); a.grid(False)
    a.set_title(f'{bc.capitalize()} walls: mean SPL {10*np.log10(np.mean(10**(core/10))):.1f} dB, spread {np.percentile(core,95)-np.percentile(core,5):.1f} dB', fontsize=9.5)
    a.set_xlabel('x (m)'); a.set_ylabel('y (m)')
fig.colorbar(im, ax=axs, label='SPL (dB re 20 µPa)', shrink=0.85)
fig.suptitle('Case 1 — steady-state SPL map (free field vs standing-wave field)', fontweight='bold')
fig.savefig(OUT + 'c1_splmap.png'); plt.close(fig)

# ---------------- CASE 2 ----------------
dx, npml, Lr, tw, H = g['dx'], g['npml'], g['Lr'], g['tw'], g['H']
solid = g['solid']; core = (slice(npml, g['Nx'] - npml), slice(npml, g['Ny'] - npml)); ext = [0, 2 * Lr + tw, 0, H]

# geometry figure
fig, a = plt.subplots(figsize=(10, 4))
sm = solid[core].T.astype(float); sm[sm == 0] = np.nan
a.imshow(sm, origin='lower', extent=ext, cmap='Greys', vmin=0, vmax=1.5); a.grid(False)
a.plot([Lr + tw / 2] * 2, [g['ya'], g['yb']], color=S[1], lw=4, label='Board (test specimen), 0.5 m')
a.plot([3.7, 3.7], [1.3, 0.3], '*', color='k', ms=12, label='Point sources S1, S2')
for k, (name, col) in enumerate([('src', S[0]), ('rec', S[2])]):
    I, J = g['ARR'][name]; a.plot((I - npml + 0.5) * dx, (J - npml + 0.5) * dx, '.', color=col, ms=5,
                                    label='Mic array — ' + ('source room (42)' if name == 'src' else 'receiving room (42)'))
a.text(1.0, 1.5, 'RECEIVING ROOM  2.0 × 1.6 m', ha='center', fontweight='bold', color=INK)
a.text(3.1, 1.5, 'SOURCE ROOM  2.0 × 1.6 m', ha='center', fontweight='bold', color=INK)
a.set_xlim(0, 4.1); a.set_ylim(0, 1.6); a.set_xlabel('x (m)'); a.set_ylabel('y (m)'); a.set_aspect('equal')
a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.18), ncol=2, frameon=False, fontsize=8.5)
a.set_title('Case 2 — simulation domain (ASTM E90 analogue, 2-D). Outer boundaries: 25-cell PML', fontsize=10)
fig.savefig(OUT + 'c2_domain.png'); plt.close(fig)

FM = g['FREQS_MAIN']
for f in FM:
    r = R[f'case2_Plywood 12 mm_{f}']; t = np.arange(len(r['rec'])) * r['dt']
    p1, p2 = r['rec'][:, 0], r['rec'][:, 1]
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.2))
    ax[0].plot(t * 1e3, p1, color=S[0], lw=0.6); ax[0].set_title('Source room mic (2.9, 0.8) m', fontsize=10)
    ax[1].plot(t * 1e3, p2, color=S[2], lw=0.6); ax[1].set_title('Receiving room mic (1.0, 0.8) m', fontsize=10)
    for a in ax[:2]: a.set_xlabel('Time (ms)'); a.set_ylabel('p (Pa)'); a.axvspan(15, 30, color='#f2f2f2', zorder=0)
    fa, A1 = spectrum(p1, r['dt'], 0.015); _, A2 = spectrum(p2, r['dt'], 0.015)
    ax[2].semilogy(fa, A1, color=S[0], label=f'Source room, L1 = {r["spl"]["src"]:.1f} dB')
    ax[2].semilogy(fa, A2, color=S[2], label=f'Receiving room, L2 = {r["spl"]["rec"]:.1f} dB')
    ax[2].set_xlim(0, 8000); ax[2].set_ylim(1e-5, None); ax[2].set_xlabel('Frequency (Hz)'); ax[2].set_ylabel('|P(f)| (Pa)')
    ax[2].set_title('FFT (steady window 15–30 ms)', fontsize=10); ax[2].legend(fontsize=7.5, frameon=False, loc='upper right')
    fig.suptitle(f'Case 2 — plywood 12 mm, f = {f/1000:g} kHz (L1, L2 = spatial averages over 42 mics)', fontweight='bold', y=1.05)
    fig.savefig(OUT + f'c2_signal_{f}.png'); plt.close(fig)

    snaps = sorted(r['snaps'].items())
    fig, axs = plt.subplots(len(snaps), 1, figsize=(9, 2.1 * len(snaps)))
    for a, (ts, P) in zip(axs, snaps):
        Pc = P[core].copy(); Pc[solid[core]] = np.nan
        Ld = 20 * np.log10(np.abs(Pc) / 20e-6 + 1e-12)
        im = a.imshow(Ld.T, origin='lower', extent=ext, cmap='magma', vmin=20, vmax=125); a.grid(False)
        a.plot([Lr + tw / 2] * 2, [g['ya'], g['yb']], color='w', lw=1.2)
        a.set_title(f't = {ts*1e3:.0f} ms', fontsize=9, loc='left'); a.set_yticks([0, 0.8, 1.6])
        if a is not axs[-1]: a.set_xticklabels([])
    axs[-1].set_xlabel('x (m)')
    fig.colorbar(im, ax=axs, label='|p| (dB re 20 µPa)', shrink=0.6)
    fig.suptitle(f'Case 2 — instantaneous field |p(x,y,t)| in dB, {f/1000:g} kHz (white line = board)', fontweight='bold')
    fig.savefig(OUT + f'c2_snaps_{f}.png'); plt.close(fig)

    fig, a = plt.subplots(figsize=(10, 3.6))
    Pm = r['pmap'][core].copy(); Pm[solid[core]] = np.nan
    im = a.imshow(Pm.T, origin='lower', extent=ext, cmap='viridis', vmin=30, vmax=125); a.grid(False)
    a.set_xlabel('x (m)'); a.set_ylabel('y (m)'); fig.colorbar(im, label='SPL (dB)')
    a.set_title(f'Case 2 — steady-state SPL map, {f/1000:g} kHz: L1 = {r["spl"]["src"]:.1f} dB, L2 = {r["spl"]["rec"]:.1f} dB', fontsize=10)
    fig.savefig(OUT + f'c2_splmap_{f}.png'); plt.close(fig)

# ---------------- TL ----------------
def masslaw(f, m): return 10 * np.log10(1 + (2 * np.pi * f * m / (2 * 1.21 * 343)) ** 2)
FS = g['FREQS_SWEEP']; rows = []
for f in FS:
    o = R[f'case2_open_{f}']['spl']; b = R[f'case2_Plywood 12 mm_{f}']['spl']
    NR = b['src'] - b['rec']; NRo = o['src'] - o['rec']
    rows.append((f, b['src'], b['rec'], NR, NRo, NR - NRo, masslaw(f, 7.2), masslaw(f, 7.2) - 5))
rows = np.array(rows)
def fc(h, rho, E, nu): m = rho * h; D = E * h**3 / (12 * (1 - nu**2)); return 343**2 / (2 * np.pi) * np.sqrt(m / D)
fc_ply = fc(*g['MATS']['Plywood 12 mm'])
ff = np.logspace(np.log10(300), np.log10(8000), 200)
fig, a = plt.subplots(figsize=(8, 4.4))
a.semilogx(ff, masslaw(ff, 7.2), '--', color=INK2, lw=1.2, label='Mass law, normal incidence')
a.semilogx(ff, masslaw(ff, 7.2) - 5, ':', color=INK2, lw=1.4, label='Mass law, field incidence (−5 dB)')
a.semilogx(rows[:, 0], rows[:, 5], '-o', color=S[0], lw=2, ms=8, mec='white', mew=2, label='FDTD simulation (this work)')
for f, tl in zip(rows[:, 0], rows[:, 5]):
    if f in FM: a.annotate(f'{tl:.1f} dB', (f, tl), textcoords='offset points', xytext=(8, -14), ha='left', fontsize=9, color=INK)
a.axvline(fc_ply, color=S[1], lw=1); a.text(fc_ply * 1.04, 22, f'f_c ≈ {fc_ply:.0f} Hz\n(coincidence, not\nin limp-mass model)', color=INK2, fontsize=8)
a.set_xlabel('Frequency (Hz)'); a.set_ylabel('Transmission loss (dB)'); a.set_ylim(20, 55)
a.set_xticks([500, 1000, 2000, 5000]); a.set_xticklabels(['500', '1k', '2k', '5k']); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.legend(frameon=False, loc='upper left', fontsize=8.5)
a.set_title('Case 2 — frequency vs TL, plywood 12 mm (m″ = 7.2 kg/m²)', fontweight='bold', fontsize=10.5)
fig.savefig(OUT + 'c2_TL_freq.png'); plt.close(fig)

mats = list(g['MATS']); TLm = {}
for k, mat in enumerate(mats):
    TLm[mat] = []
    for f in FM:
        o = R[f'case2_open_{f}']['spl']; b = R[f'case2_{mat}_{f}']['spl']
        TLm[mat].append((b['src'] - b['rec']) - (o['src'] - o['rec']))
fig, a = plt.subplots(figsize=(9, 4))
w = 0.16; x = np.arange(len(FM))
for k, mat in enumerate(mats):
    a.bar(x + (k - 2) * w, TLm[mat], w * 0.88, color=S[k], label=mat)
a.set_xticks(x); a.set_xticklabels([f'{f/1000:g} kHz' for f in FM]); a.set_ylabel('TL (dB)'); a.set_ylim(0, 60)
a.legend(frameon=False, ncol=3, fontsize=8, loc='upper left'); a.grid(axis='x', visible=False)
a.set_title('Case 2 — simulated TL of candidate board materials', fontweight='bold', fontsize=10.5)
fig.savefig(OUT + 'c2_TL_materials.png'); plt.close(fig)

summary = dict(rows=rows, TLm=TLm, mats={m: dict(zip(['h', 'rho', 'E', 'nu'], v)) | dict(m=v[0]*v[1], fc=fc(*v)) for m, v in g['MATS'].items()},
               c1={bc: spl_of(R['case1_' + bc]['rec'][:, 0], R['case1_' + bc]['dt'], 0.025) for bc in ['absorbing', 'reflecting']})
pickle.dump(summary, open(os.path.join(HERE, 'results', 'summary.pkl'), 'wb'))
np.set_printoptions(suppress=True, precision=1); print(rows); print(TLm); print(summary['mats'])
