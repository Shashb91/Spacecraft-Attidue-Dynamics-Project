clc 
clear variables


% Data
e = 0.002;
R_Earth = 6378e3;        % m
h = 550e3;               % m
a = R_Earth + h;     % m
mu = 398600e9;    % m^3/s^2
i = deg2rad(97.6);          % rad
cD = 2.2;
rho = 2.26e-13;   % @ 540 km of altitude (slides Bernelli), my pericentre, 
% so worst case when air drag has a higher effect
RAAN = deg2rad(270.245);   % rad Spring equinox (20 March 2027)

G = 6.67e-11;                 % m^3/(kg * s^2)
earthMass = 5.97e24;          % kg
omegaE = 0.000072921;   % angular velocity of Earth [rad/s]
n_motion = sqrt(mu/a^3);


r_ES = 1.496e11;   % in meters, distance Earth-Sun (~constant, 1 AU)
epsilon = deg2rad(23.45);

% Solar radiation intensity
Fe = 1358; % W/m^2

% Speed of light
c = 299792.458e3;  % m/s

% Initial conditions for angular velocity
n_mm = sqrt(mu/a^3);
theta0 = 0;
wx0 = 1e-4;    
wy0 = -n_mm;   
wz0 =  1e-4;


rp = a*(1-e);
if rp < R_Earth
    error('Perigee radius must be greater than or equal to Earth radius.');
end

% Time interval
t0 = 0;             % s
numberorbits = 10;
tend = numberorbits * (2*pi*sqrt(a^3/mu));     % 1 orbital period = 2 * pi * sqrt(a^3/mu) 
t = t0:0.1:tend;

% Inertia moments for out 6U CUBESAT with panels mounted on 1 face
m = 6672e-3;        % kg
x = 0.2263;         % m
y = 0.10;           % m
z = 0.3405;         % m

Ix = m * (y^2 + z^2)/12;          % kg * m^2
Iy = m * (x^2 + z^2)/12;          % kg * m^2
Iz = m * (x^2 + y^2)/12;          % kg * m^2

% Model of 13th order of magnetic field

% g(t) = g(2025) + SV_g * (t-2025)
% h(t) = h(2025) + SV_h * (t-2025)

% I consider 20/3/2027 as reference date
year = 2027.216438356164;

% Compute the time offset from the reference epoch
year_diff = year - 2025;

file = 'igrf14coeffs.xlsx';
gh = readmatrix(file, 'Range', 'AC5:AC199');   % to read numbers in cells
SV = readmatrix(file, 'Range', 'AD5:AD199');
n = readmatrix(file, 'Range', 'B5:B199');
m = readmatrix(file, 'Range', 'C5:C199');
type = readcell(file,   'Range', 'A5:A199');   % lettere 'g' / 'h'

gh = gh + SV*year_diff;            % coefficients at 2027
isg = strcmp(type, 'g');
g = gh(isg);   ng = n(isg);   mg = m(isg);       % values related to g
h = gh(~isg);  nh = n(~isg);  mh = m(~isg);      % values related to h

order = 13;
Snm = zeros(order+1, order+1);
Snm(1,1) = 1;

for n=1:order
    Snm(n+1, 1) = Snm(n,1) * (2*n-1) / n;
    for m = 1:n
        delta = (m==1);
        Snm(n+1, m+1) = Snm(n+1, m) * (((delta+1) * (n-m+1)) / (n+m)) ^ 0.5;
    end
end

Gnm = zeros(order+1,order+1);
Hnm = zeros(order+1,order+1);


for k=1:numel(g)
    Gnm(ng(k)+1, mg(k)+1) = Snm(ng(k)+1, mg(k)+1) .* g(k);
end

for l = 1:numel(h)
    Hnm(nh(l)+1, mh(l)+1) = Snm(nh(l)+1, mh(l)+1) .* h(l);
end

% Normal to the surfaces
NB = [+1, 0, 0;   % bodies
    0, +1, 0;
    -1, 0, 0;
    0, -1, 0;
    0, 0, +1;
    0, 0, -1;
    ]';

% Distance geometrical center and center of mass
r_centergeom = [
    x/2   0        0;
    0         y/2  0;
    -x/2   0        0;
    0        -y/2  0;
    0         0        z/2;
    0         0       -z/2
    ];

r_CM = [5e-3; 5e-3; 5e-3];   % position of center of mass wrt geometric 
% center (assumption: 5 mm along 3 axes)
r_distance = r_centergeom - r_CM';   % shift of center of mass wrt geomtric 
% center

% Area of faces
A = [y*z; x*z; y*z; x*z; x*y; x*y];
% I put A, N and r distance in the same order, so the 1st terms are related
% to the 1st face, the 2nd with the 2nd, etc.


rhos = [0.5*ones(6,1)];         % 6x1 (panels mounted on s/c face towards Sun)
rhod = 0.1*ones(6,1);


simout = sim('magneticsimul13.slx');

disturbances= simout.disturbances;
% For magnetic torque, it's assumed m = 0.1 * ones(3,1) to be conservative
% wrt levels typically targeted by magnetic cleanliness programs (≈0.05 A·m²)
% and considering the worst case (notes Bernelli)

figure
semilogy(t, disturbances, 'LineWidth', 1.2)
grid on
xlabel('t [s]')
ylabel('Disturbances GG, magnetic, SRP, air drag (13th order) [N m]')
title(sprintf('Disturbances over %d orbits over 6U cubesat', numberorbits))
legend('GG', 'Magnetic', 'SRP', 'Air drag','Location','southeast')


names = ["GG"; "Magnetic"; "SRP"; "Air drag"];

% Table of disturbances
maxVals  = max(disturbances, [], 1)';
meanVals = mean(disturbances, 1)';

T = table(names, maxVals, meanVals, ...
    'VariableNames', {'Disturbance', 'Max_Nm', 'Mean_Nm'});

% Decreasing order for mean value (1st the most relevant)
T = sortrows(T, 'Mean_Nm', 'descend');

% With scientific notation
fprintf('Over %d orbits:\n', numberorbits)
fprintf('\n%-12s %12s %12s\n', 'Disturbance', 'Max [N m]', 'Mean [N m]');
fprintf('%s\n', repmat('-', 1, 38));
for k = 1:height(T)
    fprintf('%-12s %12.3e %12.3e\n', T.Disturbance{k}, T.Max_Nm(k), T.Mean_Nm(k));
end

% Over 1 orbits:
% 
% Disturbance     Max [N m]   Mean [N m]
% --------------------------------------
% Magnetic        8.038e-06    4.878e-06
% GG              9.443e-08    5.527e-08
% Air drag        1.101e-08    6.486e-09
% SRP             5.394e-09    1.787e-09

s = simout.sB;                 % N x 1
B = squeeze(simout.B_B)';      % N x 3  (da 3x1xN)

c = dot(s,B,2) ./ (vecnorm(s,2,2).*vecnorm(B,2,2));
gamma = acosd( max(-1,min(1,c)) );

Torb = 2*pi*sqrt(a^3/mu);         % periodo orbitale
orb = floor(t/Torb) + 1;          % indice orbita per ogni campione

fuori = (gamma < 10) | (gamma > 170);

perc = zeros(1,10);
for j = 1:10
    perc(j) = 100*mean(fuori(orb==j));
end

perc_tot = 100*mean(fuori);
perc_max = max(perc);


figure
plot(t, gamma)
grid on
xlabel('t [s]')
ylabel('Angle between Sun direction and magnetic field')

% 
% threshold1 = 10;        % deg
% threshold2 = 170;       % deg
% flag = 0;
% 
% for i=1:size(t,2)
%     if gamma(i,:) < threshold1 || gamma(i,:) > threshold2
%         flag = flag + 1;
%     end
% end
% 
% perc_outrange = flag/(size(t,2)) * 100;
% fprintf('Percentage out of range: %.4f %%\n', perc_outrange)

% over 1 orbit (RAAN = 11 deg)
% 5.7014 % out of range [10, 170] deg
% min(gamma) = 6.7668 deg
% max(gamma) = 176.4762 deg