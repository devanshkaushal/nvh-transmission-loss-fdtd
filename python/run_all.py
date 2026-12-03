import numpy as np, pickle, sys, os
from multiprocessing import Pool
from fdtd2d import run

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
AMP = 250.0

# ---------------- CASE 1 ----------------
def case1(bc):
    dx = 0.01; L = 2.0; npml = 30 if bc == 'absorbing' else 0
    N = int(round(L / dx)) + 2 * npml
    ij = lambda x, y: (npml + int(x / dx), npml + int(y / dx))
    cfg = dict(dx=dx, Nx=N, Ny=N, courant=0.7, T=0.05, npml=npml, f=1000.0, amp=AMP,
               src=[ij(0.8, 0.9)], mics=[ij(1.4, 1.3)], snap_t=[0.001, 0.002, 0.003, 0.005, 0.010, 0.030],
               t_avg0=0.025, spl_map=True)
    r = run(cfg); r['npml'] = npml; r['dx'] = dx; r['bc'] = bc
    return ('case1_' + bc, r)

# ---------------- CASE 2 ----------------
dx = 0.005; npml = 25; Lr = 2.0; tw = 0.10; H = 1.6; ya, yb = 0.55, 1.05
Nx = int(round((2 * Lr + tw) / dx)) + 2 * npml; Ny = int(round(H / dx)) + 2 * npml
x = (np.arange(Nx) + 0.5 - npml) * dx; y = (np.arange(Ny) + 0.5 - npml) * dx
X, Y = np.meshgrid(x, y, indexing='ij')
solid = (X > Lr) & (X < Lr + tw) & ~((Y > ya) & (Y < yb))
i_b = npml + int(round((Lr + tw / 2) / dx)); j0 = npml + int(round(ya / dx)); j1 = npml + int(round(yb / dx))
ij = lambda xx, yy: (npml + int(xx / dx), npml + int(yy / dx))
SRC = [ij(3.7, 1.3), ij(3.7, 0.3)]
def arr(x0, x1):
    I, J = [], []
    for a in np.linspace(x0, x1, 7):
        for b in np.linspace(0.2, 1.4, 6):
            i, j = ij(a, b); I.append(i); J.append(j)
    return np.array(I), np.array(J)
ARR = {'src': arr(2.4, 3.3), 'rec': arr(0.3, 1.6)}

MATS = {  # name: (thickness m, density kg/m3, E Pa, nu)
    'Plywood 12 mm': (0.012, 600, 8e9, 0.30),
    'MDF 18 mm': (0.018, 750, 3.5e9, 0.25),
    'Acrylic 10 mm': (0.010, 1190, 3.2e9, 0.35),
    'Aluminium 2 mm': (0.002, 2700, 70e9, 0.33),
    'GFRP composite 5 mm': (0.005, 1900, 20e9, 0.28),
}
FREQS_SWEEP = [500, 1000, 1500, 2000, 3000, 4000, 5000]
FREQS_MAIN = [1000, 2000, 5000]

def case2(job):
    f, mat = job
    board = None if mat == 'open' else (i_b, j0, j1, MATS[mat][0] * MATS[mat][1])
    keep = mat in ('Plywood 12 mm', 'open') and f in FREQS_MAIN
    cfg = dict(dx=dx, Nx=Nx, Ny=Ny, courant=0.7, T=0.03, npml=npml, solid=solid, f=float(f), amp=AMP,
               src=SRC, arrays=ARR, t_avg0=0.015, board=board,
               mics=[ij(2.9, 0.8), ij(1.0, 0.8)] if keep else [],
               snap_t=[0.002, 0.005, 0.008, 0.012, 0.020] if keep and mat != 'open' else [],
               spl_map=keep)
    r = run(cfg)
    if not keep: r = dict(spl=r['spl'], dt=r['dt'])
    else: r['t'] = None
    return (f'case2_{mat}_{f}', r)

if __name__ == '__main__':
    import os; os.makedirs(OUT, exist_ok=True)
    jobs2 = [(f, 'open') for f in FREQS_SWEEP] + [(f, 'Plywood 12 mm') for f in FREQS_SWEEP]
    jobs2 += [(f, m) for m in MATS if m != 'Plywood 12 mm' for f in FREQS_MAIN]
    with Pool(2) as pool:
        res = pool.map(case1, ['absorbing', 'reflecting'])
        res += pool.map(case2, jobs2)
    geo = dict(dx=dx, npml=npml, Lr=Lr, tw=tw, H=H, ya=ya, yb=yb, solid=solid, SRC=SRC, ARR=ARR, MATS=MATS,
               FREQS_SWEEP=FREQS_SWEEP, FREQS_MAIN=FREQS_MAIN, Nx=Nx, Ny=Ny)
    pickle.dump(dict(res=dict(res), geo=geo), open(OUT + '/all.pkl', 'wb'))
    print('done')
