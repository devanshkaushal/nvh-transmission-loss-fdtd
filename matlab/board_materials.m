function M = board_materials()
%BOARD_MATERIALS  Candidate board (test specimen) materials and their properties.
%   UME 672 NVH Project | Team: Devansh Kaushal (102309050), Noor Matharu (102489003), Abhijeet Singh (102309066)
%   Columns: name, thickness h (m), density rho_s (kg/m^3), Young's modulus E (Pa),
%            Poisson ratio nu, loss factor eta
%   Surface density m'' = rho_s*h ; bending stiffness D = E h^3 / (12(1-nu^2))
%   Coincidence (critical) frequency  f_c = c^2/(2*pi) * sqrt(m''/D)
M = struct( ...
 'name', {'Plywood 12 mm','MDF 18 mm','Acrylic 10 mm','Aluminium 2 mm','GFRP composite 5 mm'}, ...
 'h',    {0.012, 0.018, 0.010, 0.002, 0.005}, ...
 'rho',  {600,   750,   1190,  2700,  1900}, ...
 'E',    {8e9,   3.5e9, 3.2e9, 70e9,  20e9}, ...
 'nu',   {0.30,  0.25,  0.35,  0.33,  0.28}, ...
 'eta',  {0.02,  0.03,  0.03,  0.001, 0.01});
c = 343;
for k = 1:numel(M)
    M(k).m  = M(k).rho*M(k).h;
    M(k).D  = M(k).E*M(k).h^3/(12*(1 - M(k).nu^2));
    M(k).fc = c^2/(2*pi)*sqrt(M(k).m/M(k).D);
end
end
