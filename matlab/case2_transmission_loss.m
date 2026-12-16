%% CASE 2 - Transmission loss of a board between two chambers (ASTM E90-type set-up, 2-D)
%   UME 672 NVH Project | Team: Devansh Kaushal (102309050), Noor Matharu (102489003),
%   Abhijeet Singh (102309066) | Faculty: Dr. Ashish Purohit
%
%   Geometry (m):  Receiving room [0,2] | partition 0.10 thick [2,2.1] | Source room [2.1,4.1]
%                  Height 1.6 ; board (test specimen) in a 0.5 m opening, y = 0.55...1.05
%   Two point sources in the source room at (3.7,1.3) and (3.7,0.3), as in the ASTM E90 sketch.
%   Outer walls: PML (anechoic chambers) so that the SPL difference is due to the board only.
%   Board: limp mass m'' = rho_s*h on the x-faces in the middle of the opening.
%
%   TL estimate (substitution method):
%       NR    = <L1> - <L2>   (spatially energy-averaged SPL, 42 mics per room)
%       TL    = NR_board - NR_open        (open aperture = reference, tau = 1)

if ~exist('QUICK','var'), QUICK = true; end      % QUICK: plywood at 1, 2, 5 kHz only
if ~exist('MAT','var'),   MAT = 1;      end      % 1 = Plywood 12 mm (our design)
if ~exist('LIVE','var'),  LIVE = false; end

M = board_materials();
dx = 0.005; npml = 25; Lr = 2.0; tw = 0.10; H = 1.6; ya = 0.55; yb = 1.05;
Nx = round((2*Lr + tw)/dx) + 2*npml;  Ny = round(H/dx) + 2*npml;
xc = ((1:Nx) - 0.5 - npml)*dx;  yc = ((1:Ny) - 0.5 - npml)*dx;
[X, Y] = ndgrid(xc, yc);
solid = (X > Lr) & (X < Lr + tw) & ~((Y > ya) & (Y < yb));
ib = npml + round((Lr + tw/2)/dx) + 1;               % face index of board
j0 = npml + round(ya/dx) + 1;  j1 = npml + round(yb/dx);
ij = @(x,y) [npml + floor(x/dx) + 1, npml + floor(y/dx) + 1];
SRC = [ij(3.7,1.3); ij(3.7,0.3)];
arrays.src = mic_array(ij, 2.4, 3.3);  arrays.rec = mic_array(ij, 0.3, 1.6);

if QUICK, freqs = [1000 2000 5000]; else, freqs = [500 1000 1500 2000 3000 4000 5000]; end
if exist('FREQS','var'), freqs = FREQS; end   % optional user override
base = struct('dx',dx,'Nx',Nx,'Ny',Ny,'courant',0.7,'T',0.03,'npml',npml,'solid',solid, ...
              'amp',250,'src',SRC,'arrays',arrays,'t_avg0',0.015, ...
              'mics',[ij(2.9,0.8); ij(1.0,0.8)],'splmap',true,'live',LIVE);

fprintf('\nCASE 2 - board: %s  (m'''' = %.2f kg/m^2, f_c = %.0f Hz)\n', M(MAT).name, M(MAT).m, M(MAT).fc);
fprintf('Grid %d x %d cells, dx = %.1f mm (%.0f cells per wavelength at 5 kHz)\n', Nx, Ny, dx*1e3, 343/5000/dx);
L1 = zeros(size(freqs)); L2 = L1; L1o = L1; L2o = L1; R2 = cell(size(freqs));
for k = 1:numel(freqs)
    cfg = base; cfg.f = freqs(k);
    cfg.board = [];                                      % reference: open aperture
    cfg.snap_t = []; cfg.live = false;
    ro = nvh_fdtd2d(cfg);  L1o(k) = ro.spl.src;  L2o(k) = ro.spl.rec;
    cfg.board = [ib j0 j1 M(MAT).m];                     % with board
    cfg.snap_t = [2 5 8 12 20]*1e-3; cfg.live = LIVE;
    rb = nvh_fdtd2d(cfg);  L1(k) = rb.spl.src;  L2(k) = rb.spl.rec;  R2{k} = rb;
    fprintf('f = %5d Hz : L1 = %6.1f dB, L2 = %6.1f dB, NR = %5.1f dB, TL = %5.1f dB\n', ...
        freqs(k), L1(k), L2(k), L1(k)-L2(k), (L1(k)-L2(k)) - (L1o(k)-L2o(k)));
end
NR = L1 - L2;  TL = NR - (L1o - L2o);
[TL0, TLf] = mass_law_tl(freqs, M(MAT).m);
fprintf('\n   f (Hz)   L1 (dB)  L2 (dB)  NR (dB)  TL_FDTD  TL_mass(normal)  TL_mass(field)\n');
fprintf('  %6d   %7.1f  %7.1f  %7.1f  %7.1f  %12.1f  %13.1f\n', [freqs; L1; L2; NR; TL; TL0; TLf]);

%% ---- Frequency vs TL ----
ff = logspace(log10(300), log10(8000), 200);
[a0, af] = mass_law_tl(ff, M(MAT).m);
figure('Name','Case 2: frequency vs TL','Color','w');
semilogx(freqs, TL, 'o-', 'LineWidth', 2, 'MarkerFaceColor', 'auto'); hold on;
semilogx(ff, a0, '--', ff, af, ':', 'LineWidth', 1.5);
xline_safe(M(MAT).fc, 'f_c (coincidence)');
grid on; xlabel('Frequency (Hz)'); ylabel('Transmission loss (dB)');
legend('FDTD simulation','Mass law - normal incidence','Mass law - field incidence','Location','northwest');
title(['Frequency vs TL - ' M(MAT).name]);

%% ---- Time signals, FFT and SPL in both chambers (main frequencies) ----
main = find(ismember(freqs, [1000 2000 5000]));
figure('Name','Case 2: time signals & FFT','Color','w','Position',[40 40 1200 700]);
for q = 1:numel(main)
    r = R2{main(q)}; ss = r.t >= 0.015;
    subplot(2, numel(main), q);
    plot(r.t*1e3, r.rec(:,1), r.t*1e3, r.rec(:,2)*100, 'LineWidth', 0.7); grid on;
    xlabel('Time (ms)'); ylabel('p (Pa)'); legend('Source room','Receiving room \times100');
    title(sprintf('%d Hz', freqs(main(q))));
    [fa, A1] = one_sided_fft(r.rec(ss,1), r.dt); [~, A2] = one_sided_fft(r.rec(ss,2), r.dt);
    subplot(2, numel(main), q + numel(main));
    semilogy(fa, A1, fa, A2, 'LineWidth', 1); xlim([0 8000]); grid on;
    xlabel('Frequency (Hz)'); ylabel('|P| (Pa)');
    title(sprintf('FFT: L_1 = %.1f dB, L_2 = %.1f dB', L1(main(q)), L2(main(q))));
end

%% ---- Acoustic field at different time instants (1 kHz) ----
r = R2{main(1)}; core_x = npml+1:Nx-npml; core_y = npml+1:Ny-npml;
figure('Name','Case 2 snapshots','Color','w','Position',[60 60 1200 800]);
for s = 1:numel(r.snap_t)
    subplot(numel(r.snap_t), 1, s);
    P = r.snaps(core_x, core_y, s); P(solid(core_x, core_y)) = NaN;
    imagesc(xc(core_x), yc(core_y), 20*log10(abs(P.')/20e-6 + 1e-12)); axis image xy;
    caxis([20 110]); colorbar; ylabel('y (m)');
    title(sprintf('|p| in dB, t = %.0f ms', r.snap_t(s)*1e3));
end
xlabel('x (m)'); if exist('parula','file') || exist('parula','builtin'), colormap(parula); else, colormap(jet); end

% ---- save results for the report ----
save('case2_results.mat', 'freqs', 'L1', 'L2', 'NR', 'TL', 'TL0', 'TLf', 'M', 'MAT');
