function A = mic_array(ij, x0, x1)
%MIC_ARRAY  7 x 6 grid of microphone positions (index pairs) between x0 and x1, y = 0.2...1.4 m.
%   Used for the spatially averaged SPL in each chamber (as in ASTM E90 multi-position averaging).
xs = linspace(x0, x1, 7); ys = linspace(0.2, 1.4, 6); A = zeros(numel(xs)*numel(ys), 2); k = 0;
for a = xs
    for b = ys
        k = k + 1; A(k,:) = ij(a, b);
    end
end
end
