"""2-D staggered-grid (Yee) FDTD acoustic solver - Python twin of the MATLAB code.
Used to generate the report figures; algorithm is line-for-line the same as nvh_fdtd2d.m
"""
import numpy as np

RHO, C = 1.21, 343.0


def pml_profile(n, npml, dx, R=1e-6, order=3):
    """Graded PML conductivity on n cells (cell centres) and n+1 faces."""
    L = npml * dx
    smax = -(order + 1) * C * np.log(R) / (2 * L)
    def s(pos):  # pos in cell units, 0..n
        d = np.maximum(np.maximum(npml - pos, pos - (n - npml)), 0) / npml
        return smax * d ** order
    return s(np.arange(n) + 0.5), s(np.arange(n + 1).astype(float))


def run(cfg):
    dx = cfg['dx']; Nx, Ny = cfg['Nx'], cfg['Ny']
    dt = cfg['courant'] * dx / (C * np.sqrt(2))
    nt = int(round(cfg['T'] / dt))
    npml = cfg.get('npml', 0)
    if npml:
        sxc, sxf = pml_profile(Nx, npml, dx); syc, syf = pml_profile(Ny, npml, dx)
    else:
        sxc, sxf = np.zeros(Nx), np.zeros(Nx + 1); syc, syf = np.zeros(Ny), np.zeros(Ny + 1)
    SXc, SYc = np.meshgrid(sxc, syc, indexing='ij')
    SXf = np.repeat(sxf[:, None], Ny, 1); SYf = np.repeat(syf[None, :], Nx, 0)

    px = np.zeros((Nx, Ny)); py = np.zeros((Nx, Ny))
    ux = np.zeros((Nx + 1, Ny)); uy = np.zeros((Nx, Ny + 1))

    # solid mask (rigid partition) -> zero normal velocity on faces touching solid
    solid = cfg.get('solid', np.zeros((Nx, Ny), bool))
    mx = np.ones((Nx + 1, Ny)); my = np.ones((Nx, Ny + 1))
    mx[0, :] = mx[-1, :] = 0; my[:, 0] = my[:, -1] = 0        # outer rigid box
    mx[1:-1][solid[1:] | solid[:-1]] = 0
    my[:, 1:-1][solid[:, 1:] | solid[:, :-1]] = 0

    # effective density on x-faces (limp-mass board:  rho_eff = rho + m''/dx)
    rhox = np.full((Nx + 1, Ny), RHO)
    if cfg.get('board') is not None:
        i_b, j0, j1, m = cfg['board']
        rhox[i_b, j0:j1] = RHO + m / dx

    ax = (1 - SXf * dt / 2) / (1 + SXf * dt / 2); bx = dt / rhox / dx / (1 + SXf * dt / 2)
    ay = (1 - SYf * dt / 2) / (1 + SYf * dt / 2); by = dt / RHO / dx / (1 + SYf * dt / 2)
    apx = (1 - SXc * dt / 2) / (1 + SXc * dt / 2); bpx = RHO * C**2 * dt / dx / (1 + SXc * dt / 2)
    apy = (1 - SYc * dt / 2) / (1 + SYc * dt / 2); bpy = RHO * C**2 * dt / dx / (1 + SYc * dt / 2)

    f0 = cfg['f']; A = cfg.get('amp', 1.0); tr = cfg.get('ramp_cycles', 3) / f0
    srcs = cfg['src']; mics = cfg.get('mics', [])
    rec = np.zeros((nt, len(mics)))
    mic_i = np.array([m[0] for m in mics], int); mic_j = np.array([m[1] for m in mics], int)
    snaps, snap_steps = {}, {int(round(t / dt)): t for t in cfg.get('snap_t', [])}
    arrays = cfg.get('arrays', {})  # name -> (I,J) index arrays for spatial SPL
    acc = {k: np.zeros(len(v[0])) for k, v in arrays.items()}; nacc = 0
    t_avg0 = cfg.get('t_avg0', cfg['T'] / 2)
    pmap = np.zeros((Nx, Ny)) if cfg.get('spl_map') else None

    for n in range(nt):
        t = n * dt
        p = px + py
        ux[1:-1] = ax[1:-1] * ux[1:-1] - bx[1:-1] * (p[1:] - p[:-1])
        uy[:, 1:-1] = ay[:, 1:-1] * uy[:, 1:-1] - by[:, 1:-1] * (p[:, 1:] - p[:, :-1])
        ux *= mx; uy *= my
        px = apx * px - bpx * (ux[1:] - ux[:-1])
        py = apy * py - bpy * (uy[:, 1:] - uy[:, :-1])
        w = min(1.0, t / tr); w = 0.5 * (1 - np.cos(np.pi * w))   # smooth Hann ramp-up
        s = A * w * np.sin(2 * np.pi * f0 * t)
        for (i, j) in srcs:   # soft (additive) monopole source split between px,py
            px[i, j] += s / 2; py[i, j] += s / 2
        p = px + py
        if len(mics): rec[n] = p[mic_i, mic_j]
        if n in snap_steps: snaps[snap_steps[n]] = p.copy()
        if t >= t_avg0:
            for k, (I, J) in arrays.items(): acc[k] += p[I, J] ** 2
            if pmap is not None: pmap += p ** 2
            nacc += 1
    spl = {k: 10 * np.log10(np.mean(v / nacc) / (20e-6) ** 2) for k, v in acc.items()}  # energy-averaged
    if pmap is not None: pmap = 10 * np.log10(pmap / nacc / (20e-6) ** 2 + 1e-30)
    return dict(pmap=pmap, dt=dt, t=np.arange(nt) * dt, rec=rec, snaps=snaps, spl=spl)


def spectrum(x, dt, t0=None):
    t = np.arange(len(x)) * dt
    if t0 is not None: x = x[t >= t0]
    x = x - x.mean(); w = np.hanning(len(x))
    X = np.fft.rfft(x * w); f = np.fft.rfftfreq(len(x), dt)
    amp = 2 * np.abs(X) / w.sum()
    return f, amp


def spl_of(x, dt, t0):
    t = np.arange(len(x)) * dt; x = x[t >= t0]; x = x - x.mean()
    return 20 * np.log10(np.sqrt(np.mean(x ** 2)) / 20e-6)
