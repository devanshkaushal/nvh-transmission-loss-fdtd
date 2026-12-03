function [f, A] = one_sided_fft(x, dt)
%ONE_SIDED_FFT  Hann-windowed single-sided amplitude spectrum (Pa) of signal x sampled at dt.
x = x(:) - mean(x); N = numel(x);
w = 0.5 - 0.5*cos(2*pi*(0:N-1)'/(N-1));            % Hann window
X = fft(x.*w); f = (0:floor(N/2))'/(N*dt);
A = 2*abs(X(1:floor(N/2)+1))/sum(w);               % amplitude-corrected
end
