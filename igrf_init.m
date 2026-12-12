function igrf = igrf_init(epoch, file)
% IGRF_INIT  Tables used by the Magnetic block (IGRF-14 up to degree 13).
%
%   igrf = igrf_init(epoch, file)
%     epoch : datetime of t = 0 in the simulation, UTC (default 20/03/2027 00:00)
%     file  : IGRF-14 coefficient file (default 'igrf14coeffs.xlsx'), the same
%             file and columns as magneticsimulation.m
%
% The coefficients are read and converted (Schmidt -> Gauss with Snm) exactly
% as in magneticsimulation.m. The associated Legendre functions are written as
%     P^{n,m}(theta)     = sin(theta)^m     * Q_nm(cos(theta))
%     dP^{n,m}/dtheta    = sin(theta)^(m-1) * R_nm(cos(theta))
% where Q_nm and R_nm are polynomials in cos(theta). Their coefficients are
% computed here once, so the Simulink block only needs standard blocks
% (powers, a matrix gain, products and sums), with no loops.
%
% Output (all vectors are columns, one row per (n,m), n = 1..13, m = 0..n):
%   igrf.Cq, igrf.Cr : 104 x 15 polynomial coefficients (powers 0..14 of cos)
%   igrf.p           : 15 x 1 powers 0..14
%   igrf.n, igrf.m   : degree and order of each row
%   igrf.G, igrf.H   : Gauss-normalised coefficients at the epoch [nT]
%   igrf.a           : IGRF reference radius [km]
%   igrf.wE          : Earth sidereal rotation rate [rad/s]
%   igrf.thetaG0     : Greenwich sidereal angle at the epoch [rad]

if nargin < 1 || isempty(epoch), epoch = datetime(2027,3,20,0,0,0); end
if nargin < 2 || isempty(file),  file  = 'igrf14coeffs.xlsx';        end
if ~isfile(file)
    error('igrf_init:noFile', ['%s not found. Put the IGRF-14 coefficient ' ...
        'file used by magneticsimulation.m in the project folder.'], file);
end

N = 13;

%% Coefficients (same as magneticsimulation.m)
gh   = readmatrix(file, 'Range', 'AC5:AC199');   % 2025 values
SV   = readmatrix(file, 'Range', 'AD5:AD199');   % secular variation [nT/year]
nn_f = readmatrix(file, 'Range', 'B5:B199');
mm_f = readmatrix(file, 'Range', 'C5:C199');
type = readcell(file,   'Range', 'A5:A199');     % 'g' / 'h'

dec_year = year(epoch) + day(epoch, 'dayofyear')/365;   % 20/03/2027 -> 2027.2164
gh = gh + SV*(dec_year - 2025);

Snm = zeros(N+1, N+1);
Snm(1,1) = 1;
for n = 1:N
    Snm(n+1,1) = Snm(n,1)*(2*n-1)/n;
    for m = 1:n
        delta = (m == 1);
        Snm(n+1,m+1) = Snm(n+1,m)*(((delta+1)*(n-m+1))/(n+m))^0.5;
    end
end

Gnm = zeros(N+1, N+1);
Hnm = zeros(N+1, N+1);
isg = strcmp(type, 'g');
for k = 1:numel(gh)
    n = nn_f(k); m = mm_f(k);
    if n > N, continue; end
    if isg(k)
        Gnm(n+1,m+1) = Snm(n+1,m+1)*gh(k);
    else
        Hnm(n+1,m+1) = Snm(n+1,m+1)*gh(k);
    end
end

%% Polynomials Q_nm(c), powers c^0 .. c^(N+1)
% Gauss recursion (Wertz): P^{n,n} = s P^{n-1,n-1},
% P^{n,m} = c P^{n-1,m} - K^{n,m} P^{n-2,m}, K^{n,m} = ((n-1)^2-m^2)/((2n-1)(2n-3))
L  = N + 2;
Qc = cell(N+1, N+1);                 % Qc{n+1,m+1} = coefficients of Q_nm
for n = 0:N
    for m = 0:n
        if n == m
            q = zeros(1, L); q(1) = 1;
        else
            q = [0, Qc{n,m+1}(1:end-1)];                 % c * Q_{n-1,m}
            if n >= 2 && m <= n-2
                K = ((n-1)^2 - m^2)/((2*n-1)*(2*n-3));
                q = q - K*Qc{n-1,m+1};                   % - K * Q_{n-2,m}
            end
        end
        Qc{n+1,m+1} = q;
    end
end

%% Tables, one row per (n,m)
nk = sum(2:N+1);                                         % 104 rows
igrf.Cq = zeros(nk, L);
igrf.Cr = zeros(nk, L);
igrf.n  = zeros(nk, 1);
igrf.m  = zeros(nk, 1);
igrf.G  = zeros(nk, 1);
igrf.H  = zeros(nk, 1);
k = 0;
for n = 1:N
    for m = 0:n
        k  = k + 1;
        q  = Qc{n+1,m+1};
        dq = [q(2:end).*(1:L-1), 0];                     % dQ/dc
        % dP/dtheta = s^(m-1) * ( m c Q - (1 - c^2) Q' )
        r  = m*[0, q(1:end-1)] - dq + [0, 0, dq(1:end-2)];
        igrf.Cq(k,:) = q;
        igrf.Cr(k,:) = r;
        igrf.n(k) = n;
        igrf.m(k) = m;
        igrf.G(k) = Gnm(n+1,m+1);
        igrf.H(k) = Hnm(n+1,m+1);
    end
end
igrf.p  = (0:L-1).';
igrf.a  = 6371.2;                % km (IGRF reference radius, not Re)
igrf.wE = 7.2921159e-5;          % rad/s (sidereal)

%% Greenwich sidereal angle at the epoch (IAU-82 GMST)
JD = juliandate(epoch);
T  = (JD - 2451545.0)/36525;
gmst_s = 67310.54841 + (876600*3600 + 8640184.812866)*T ...
         + 0.093104*T^2 - 6.2e-6*T^3;                     % s
igrf.thetaG0 = mod(gmst_s, 86400)/86400*2*pi;            % 177.30 deg on 20/03/2027
end
