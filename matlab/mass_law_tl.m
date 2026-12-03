function [TL0, TLfield] = mass_law_tl(f, m)
%MASS_LAW_TL  Analytical transmission loss of a limp panel of surface density m (kg/m^2).
%   TL0     : normal-incidence mass law   TL0 = 10 log10[1 + (omega m / (2 rho c))^2]
%   TLfield : field-incidence approximation (0-78 deg)  TLfield = TL0 - 5 dB
rho = 1.21; c = 343;
TL0 = 10*log10(1 + (2*pi*f*m/(2*rho*c)).^2);
TLfield = TL0 - 5;
end
