function out = nvh_fdtd2d(cfg)
%NVH_FDTD2D  2-D linear acoustic solver - staggered-grid (Yee) FDTD with split-field PML.
%
%   UME 672 Noise, Vibration and Harshness - Course Project
%   "Measurement of transmission loss by demonstrating acoustic propagation
%    between two chambers"
%   Team : Devansh Kaushal (Project Lead), Noor Matharu (Project Coordinator),
%          Abhijeet Singh
%   Faculty: Dr. Ashish Purohit
%
%   Governing equations (linearised Euler, lossless air):
%       dp/dt  = -rho*c^2 * (dux/dx + duy/dy)          (continuity)
%       dux/dt = -(1/rho) * dp/dx                       (momentum, x)
%       duy/dt = -(1/rho) * dp/dy                       (momentum, y)
%   Combining the two gives the 2-D wave equation  d2p/dt2 = c^2 * lap(p).
%
%   Grid : p at cell centres (Nx x Ny), ux on x-faces (Nx+1 x Ny),
%          uy on y-faces (Nx x Ny+1). Leap-frog in time -> 2nd order in x and t.
%   Stability (CFL) : c*dt/dx <= 1/sqrt(2)   ->  dt = courant*dx/(c*sqrt(2))
%
%   Boundary conditions
%     * Reflecting (rigid) : normal particle velocity = 0  (u.n = 0)
%     * Absorbing          : split-field Perfectly Matched Layer (PML), npml cells
%     * Board (panel)      : limp-mass interface on one column of x-faces,
%                            m''*du/dt = p1 - p2  ->  rho_eff = rho + m''/dx
%
%   cfg fields (SI units):
%     dx, Nx, Ny, courant, T, npml, f, amp, src (k x 2 indices), mics (k x 2),
%     solid (Nx x Ny logical), board = [i_face j0 j1 m''] or [],
%     snap_t (vector of times), t_avg0 (start of steady-state averaging),
%     arrays.src / arrays.rec (k x 2 index lists for spatial-average SPL),
%     live (true -> animate), splmap (true -> time-averaged SPL map)

rho = 1.21; c = 343;
dx = cfg.dx; Nx = cfg.Nx; Ny = cfg.Ny;
dt = cfg.courant*dx/(c*sqrt(2));
nt = round(cfg.T/dt);
f0 = cfg.f;
if ~isfield(cfg,'amp'),    cfg.amp = 1;          end
if ~isfield(cfg,'npml'),   cfg.npml = 0;         end
if ~isfield(cfg,'solid'),  cfg.solid = false(Nx,Ny); end
if ~isfield(cfg,'board'),  cfg.board = [];       end
if ~isfield(cfg,'mics'),   cfg.mics = zeros(0,2);end
if ~isfield(cfg,'snap_t'), cfg.snap_t = [];      end
if ~isfield(cfg,'t_avg0'), cfg.t_avg0 = cfg.T/2; end
if ~isfield(cfg,'live'),   cfg.live = false;     end
if ~isfield(cfg,'splmap'), cfg.splmap = false;   end
if ~isfield(cfg,'arrays'), cfg.arrays = struct();end

% ---------------- PML conductivity profiles ----------------
[sxc, sxf] = pml_profile(Nx, cfg.npml, dx, c);
[syc, syf] = pml_profile(Ny, cfg.npml, dx, c);
SXc = repmat(sxc(:), 1, Ny);   SYc = repmat(syc(:)', Nx, 1);
SXf = repmat(sxf(:), 1, Ny);   SYf = repmat(syf(:)', Nx, 1);

% ---------------- field arrays ----------------
px = zeros(Nx,Ny); py = zeros(Nx,Ny);
ux = zeros(Nx+1,Ny); uy = zeros(Nx,Ny+1);

% ---------------- rigid walls: masks on velocity faces ----------------
solid = cfg.solid;
mx = ones(Nx+1,Ny); my = ones(Nx,Ny+1);
mx([1 end],:) = 0;  my(:,[1 end]) = 0;                % outer rigid box
mx(2:end-1,:) = mx(2:end-1,:) .* ~(solid(2:end,:) | solid(1:end-1,:));
my(:,2:end-1) = my(:,2:end-1) .* ~(solid(:,2:end) | solid(:,1:end-1));

% ---------------- board = limp mass on x-faces ----------------
rhox = rho*ones(Nx+1,Ny);
if ~isempty(cfg.board)
    ib = cfg.board(1); j0 = cfg.board(2); j1 = cfg.board(3); m = cfg.board(4);
    rhox(ib, j0:j1) = rho + m/dx;           % m'' (kg/m^2) lumped on one face
end

% ---------------- update coefficients ----------------
ax  = (1 - SXf*dt/2)./(1 + SXf*dt/2);   bx  = dt./(rhox*dx)./(1 + SXf*dt/2);
ay  = (1 - SYf*dt/2)./(1 + SYf*dt/2);   by  = dt/(rho*dx)./(1 + SYf*dt/2);
apx = (1 - SXc*dt/2)./(1 + SXc*dt/2);   bpx = rho*c^2*dt/dx./(1 + SXc*dt/2);
apy = (1 - SYc*dt/2)./(1 + SYc*dt/2);   bpy = rho*c^2*dt/dx./(1 + SYc*dt/2);

% ---------------- sources, probes ----------------
src = cfg.src; mics = cfg.mics;
srcIdx = sub2ind([Nx Ny], src(:,1), src(:,2));
micIdx = sub2ind([Nx Ny], mics(:,1), mics(:,2));
rec = zeros(nt, size(mics,1));
tramp = 3/f0;                                       % 3-cycle Hann ramp-up
snapStep = round(cfg.snap_t/dt); snaps = zeros(Nx,Ny,numel(snapStep));

arrNames = fieldnames(cfg.arrays); acc = struct(); arrIdx = struct();
for k = 1:numel(arrNames)
    A = cfg.arrays.(arrNames{k});
    arrIdx.(arrNames{k}) = sub2ind([Nx Ny], A(:,1), A(:,2));
    acc.(arrNames{k}) = zeros(size(A,1),1);
end
pmap = zeros(Nx,Ny); nacc = 0;

if cfg.live
    hf = figure('Name','Live acoustic field','Color','w');
    hi = imagesc((1:Nx)*dx, (1:Ny)*dx, zeros(Ny,Nx)); axis image xy; colormap(hot);
    cb = colorbar; ylabel(cb, '|p| (dB re 20 \muPa)'); xlabel('x (m)'); ylabel('y (m)'); caxis([20 120]);
end

% ======================= time marching =======================
for n = 0:nt-1
    t = n*dt;
    p = px + py;
    % momentum equations (velocity update)
    ux(2:end-1,:) = ax(2:end-1,:).*ux(2:end-1,:) - bx(2:end-1,:).*(p(2:end,:) - p(1:end-1,:));
    uy(:,2:end-1) = ay(:,2:end-1).*uy(:,2:end-1) - by(:,2:end-1).*(p(:,2:end) - p(:,1:end-1));
    ux = ux.*mx;  uy = uy.*my;                    % rigid boundaries: u.n = 0
    % continuity equation (pressure update, split for PML)
    px = apx.*px - bpx.*(ux(2:end,:) - ux(1:end-1,:));
    py = apy.*py - bpy.*(uy(:,2:end) - uy(:,1:end-1));
    % soft monopole source(s)
    w = min(1, t/tramp); w = 0.5*(1 - cos(pi*w));
    s = cfg.amp*w*sin(2*pi*f0*t);
    px(srcIdx) = px(srcIdx) + s/2;  py(srcIdx) = py(srcIdx) + s/2;
    p = px + py;
    % outputs
    if ~isempty(micIdx), rec(n+1,:) = p(micIdx).'; end
    k = find(snapStep == n, 1); if ~isempty(k), snaps(:,:,k) = p; end
    if t >= cfg.t_avg0
        for q = 1:numel(arrNames)
            acc.(arrNames{q}) = acc.(arrNames{q}) + p(arrIdx.(arrNames{q})).^2;
        end
        if cfg.splmap, pmap = pmap + p.^2; end
        nacc = nacc + 1;
    end
    if cfg.live && mod(n, 20) == 0 && ishandle(hf)
        pv = 20*log10(abs(p)/20e-6 + 1e-12); pv(solid) = NaN;
        set(hi, 'CData', pv.'); title(sprintf('p(x,y,t)   t = %.2f ms', t*1e3)); drawnow;
    end
end

% ---------------- post-processing ----------------
out.dt = dt; out.t = (0:nt-1)'*dt; out.rec = rec; out.snaps = snaps; out.snap_t = cfg.snap_t;
out.spl = struct();
for q = 1:numel(arrNames)   % energy (p^2) average over microphone array
    out.spl.(arrNames{q}) = 10*log10(mean(acc.(arrNames{q})/nacc)/(20e-6)^2);
end
if cfg.splmap, out.pmap = 10*log10(pmap/max(nacc,1)/(20e-6)^2 + 1e-30); end
end

% ============================================================
function [sc, sf] = pml_profile(n, npml, dx, c)
% polynomial-graded PML conductivity, order 3, target reflection R = 1e-6
sc = zeros(1,n); sf = zeros(1,n+1);
if npml == 0, return; end
R = 1e-6; ord = 3; L = npml*dx;
smax = -(ord+1)*c*log(R)/(2*L);
posc = (0:n-1) + 0.5;  posf = 0:n;
dc = max(max(npml - posc, posc - (n - npml)), 0)/npml;
df = max(max(npml - posf, posf - (n - npml)), 0)/npml;
sc = smax*dc.^ord;  sf = smax*df.^ord;
end

function cm = redblue_cmap()
n = 128; r = [linspace(0,1,n) ones(1,n)]'; g = [linspace(0,1,n) linspace(1,0,n)]';
b = [ones(1,n) linspace(1,0,n)]'; cm = [r g b];
end
