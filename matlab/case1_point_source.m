%% CASE 1 - Point source in a closed 2-D chamber: absorbing vs reflecting walls
%   UME 672 NVH Project | Team: Devansh Kaushal (102309050), Noor Matharu (102489003),
%   Abhijeet Singh (102309066) | Faculty: Dr. Ashish Purohit
%
%   Chamber 2 m x 2 m, source 1 kHz at (0.8, 0.9) m, microphone at (1.4, 1.3) m.
%   (1) Absorbing BCs  -> 30-cell PML all round (anechoic chamber)
%   (2) Reflecting BCs -> rigid walls, u.n = 0 (reverberant chamber)

if ~exist('LIVE','var'), LIVE = false; end
c = 343; f = 1000; dx = 0.01; L = 2.0;           % lambda = 0.343 m -> 34 cells/lambda
bcs = {'absorbing','reflecting'};
R1 = cell(1,2);
for k = 1:2
    npml = 30*strcmp(bcs{k},'absorbing');
    N = round(L/dx) + 2*npml;
    ij = @(x,y) [npml + floor(x/dx) + 1, npml + floor(y/dx) + 1];
    cfg = struct('dx',dx,'Nx',N,'Ny',N,'courant',0.7,'T',0.05,'npml',npml,'f',f, ...
                 'amp',250,'src',ij(0.8,0.9),'mics',ij(1.4,1.3), ...
                 'snap_t',[1 2 3 5 10 30]*1e-3,'t_avg0',0.025,'splmap',true,'live',LIVE);
    fprintf('Case 1 (%s walls): %d x %d cells ...\n', bcs{k}, N, N);
    tic; R1{k} = nvh_fdtd2d(cfg); fprintf('   done in %.1f s\n', toc);
    R1{k}.npml = npml; R1{k}.dx = dx;
end

%% ---- Plots: time signal, FFT, SPL ----
figure('Name','Case 1: microphone signal, FFT, SPL','Color','w','Position',[50 50 1100 650]);
for k = 1:2
    r = R1{k}; p = r.rec(:,1); t = r.t;
    subplot(2,2,k); plot(t*1e3, p, 'LineWidth', 0.8); grid on;
    xlabel('Time (ms)'); ylabel('p (Pa)');
    ss = t >= 0.025; Lp = 20*log10(sqrt(mean((p(ss) - mean(p(ss))).^2))/20e-6);
    title(sprintf('%s walls  |  SPL_{mic} = %.1f dB', bcs{k}, Lp));
    [fa, A] = one_sided_fft(p(ss), r.dt);
    subplot(2,2,k+2); plot(fa, A, 'LineWidth', 1); xlim([0 3000]); grid on;
    xlabel('Frequency (Hz)'); ylabel('|P(f)| (Pa)'); title(['FFT - ' bcs{k} ' walls']);
end

%% ---- Plots: acoustic field at different time instants ----
for k = 1:2
    r = R1{k}; np_ = r.npml; core = np_+1 : size(r.snaps,1)-np_;
    figure('Name',['Case 1 snapshots - ' bcs{k}],'Color','w','Position',[80 80 1200 650]);
    for s = 1:numel(r.snap_t)
        subplot(2,3,s);
        P = r.snaps(core,core,s);
        imagesc((core-np_)*dx, (core-np_)*dx, P.'); axis image xy;
        lim = max(abs(P(:)))*0.6 + eps; caxis([-lim lim]); colorbar;
        title(sprintf('t = %.0f ms', r.snap_t(s)*1e3)); xlabel('x (m)'); ylabel('y (m)');
    end
    colormap(redblue());
    sgtitle_safe(['Case 1 - acoustic pressure field, ' bcs{k} ' walls, f = 1 kHz']);
end

%% ---- SPL map ----
figure('Name','Case 1 SPL maps','Color','w','Position',[100 100 1000 420]);
for k = 1:2
    r = R1{k}; np_ = r.npml; core = np_+1 : size(r.pmap,1)-np_;
    subplot(1,2,k); imagesc((core-np_)*dx,(core-np_)*dx, r.pmap(core,core).'); axis image xy;
    colorbar; caxis([70 125]); title(['Steady-state SPL (dB) - ' bcs{k}]); xlabel('x (m)'); ylabel('y (m)');
end
if exist('parula','file') || exist('parula','builtin'), colormap(parula); else, colormap(jet); end

