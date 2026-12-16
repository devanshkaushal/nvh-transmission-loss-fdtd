%% ======================================================================
%  UME 672  NOISE, VIBRATION AND HARSHNESS  -  COURSE PROJECT (CO4 / L5)
%  Measurement of Transmission Loss by demonstrating acoustic
%  propagation between two chambers  (2-D FDTD, MATLAB)
%  ----------------------------------------------------------------------
%  Team   : Devansh Kaushal  (Roll No. 102309050)
%           Noor Matharu     (Roll No. 102489003)
%           Abhijeet Singh   (Roll No. 102309066)
%  Faculty: Dr. Ashish Purohit
%  ----------------------------------------------------------------------
%  Files
%    main_NVH_project.m          <- run this (demo menu)
%    nvh_fdtd2d.m                2-D staggered-grid FDTD solver + PML + limp-mass board
%    case1_point_source.m        Case 1: point source, absorbing vs reflecting walls
%    case2_transmission_loss.m   Case 2: board TL between two chambers
%    board_materials.m           plywood / MDF / acrylic / aluminium / GFRP data
%    mass_law_tl.m               analytical mass-law TL for validation
%    one_sided_fft.m, mic_array.m, redblue.m, sgtitle_safe.m, xline_safe.m  helpers
%  ======================================================================
clc; close all; clear;
fprintf('UME 672 NVH Project - Transmission loss between two chambers\n');
fprintf('Team: Devansh Kaushal (102309050) | Noor Matharu (102489003) | Abhijeet Singh (102309066)\n');
fprintf('Faculty: Dr. Ashish Purohit\n\n');

M = board_materials();
fprintf('Board materials (m'''' = surface density, f_c = coincidence frequency):\n');
for k = 1:numel(M)
    fprintf('  %d) %-22s m'''' = %5.2f kg/m^2   f_c = %6.0f Hz\n', k, M(k).name, M(k).m, M(k).fc);
end

fprintf(['\nDemo options:\n  1  Case 1 - point source (absorbing vs reflecting walls)\n' ...
         '  2  Case 2 - TL of plywood at 1, 2, 5 kHz (quick, ~3-6 min)\n' ...
         '  3  Case 2 - full frequency sweep 0.5-5 kHz\n' ...
         '  4  Live animation of the wave crossing the board (1 kHz)\n' ...
         '  5  Analytical mass-law comparison of all materials\n']);
choice = input('Select option: ');

switch choice
    case 1
        LIVE = false; case1_point_source;
    case 2
        QUICK = true; MAT = 1; LIVE = false; case2_transmission_loss;
    case 3
        QUICK = false; MAT = input('Material number (1-5): '); LIVE = false; case2_transmission_loss;
    case 4
        % short live run at 1 kHz only
        QUICK = true; MAT = 1; LIVE = true;
        M = board_materials(); dx = 0.005; npml = 25; Lr = 2; tw = 0.1; H = 1.6;
        Nx = round((2*Lr+tw)/dx)+2*npml; Ny = round(H/dx)+2*npml;
        [X,Y] = ndgrid(((1:Nx)-0.5-npml)*dx, ((1:Ny)-0.5-npml)*dx);
        solid = (X>Lr)&(X<Lr+tw)&~((Y>0.55)&(Y<1.05));
        ij = @(x,y) [npml+floor(x/dx)+1, npml+floor(y/dx)+1];
        cfg = struct('dx',dx,'Nx',Nx,'Ny',Ny,'courant',0.7,'T',0.015,'npml',npml,'solid',solid, ...
            'f',1000,'amp',250,'src',[ij(3.7,1.3); ij(3.7,0.3)], ...
            'board',[npml+round((Lr+tw/2)/dx)+1, npml+round(0.55/dx)+1, npml+round(1.05/dx), M(1).m], ...
            'live',true);
        nvh_fdtd2d(cfg);
    case 5
        f = logspace(log10(250), log10(8000), 200);
        figure('Color','w'); hold on;
        for k = 1:numel(M)
            [~, TLf] = mass_law_tl(f, M(k).m); semilogx(f, TLf, 'LineWidth', 1.5);
        end
        set(gca,'XScale','log'); grid on; xlabel('Frequency (Hz)'); ylabel('TL (dB)');
        legend({M.name}, 'Location', 'northwest'); title('Field-incidence mass law - candidate boards');
    otherwise
        disp('No option selected.');
end
