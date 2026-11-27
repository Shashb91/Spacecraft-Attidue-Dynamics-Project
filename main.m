%% Initialization
close all hidden

theta0 = 0; e = 0.002; a = 6378+550; mu = astroConstants(13);
i = 96.7; tend = 10*2*pi*sqrt(a^3/mu); Omega = 270.245;
eps = 23.45; au = 149597870.7; omega = 30;
phi = 0; % Earth's position : 20/03/2026 Vernal Equinox

n = sqrt(mu/a^3); %Space craft's rotation
nS = 2*pi/(365.25*24*60*60); %Earth's revolution
nE = 2*pi/(24*60*60); %Earth's rotation

Lx = 0.2263;  Ly = 0.10;  Lz = 0.3405;  
Ix = 6672e-3*(Ly^2 + Lz^2)/12;  
Iy = 6672e-3*(Lx^2 + Lz^2)/12;  
Iz = 6672e-3*(Lx^2 + Ly^2)/12;

w0x = 1e-4; w0y = -n; w0z = 1e-4;
I = diag([Ix,Iy,Iz]); A0 = eye(3);
w0 = [w0x; w0y; w0z];   

% Orbit plot
t_inter = [0 tend];
[r0, v0] = Kep2Car(a,e,i,Omega,omega,0);
ORBIT = orbit_res(r0,v0,t_inter);
[~,~, lon, lat] = groundTrack(ORBIT, 0);
plotOrbit(ORBIT.r);
figure;
plotGroundTrack(lat,lon);

% SRP
P = 1358/299792458;
sat = struct();
       
r_CM = [5e-3; 5e-3; 5e-3];

sat.N  = [ 1 0 0; 0 1 0; -1 0 0; 0 -1 0; 0 0 1; 0 0 -1;  
           1 0 0; -1 0 0; 1 0 0; -1 0 0];
sat.pS = [0.5*ones(6,1); 0.1*ones(4,1)];
sat.pD = [0.1*ones(6,1); 0.1*ones(4,1)];
sat.A  = [Ly*Lz; Lx*Lz; Ly*Lz; Lx*Lz; Lx*Ly; Lx*Ly;
          0.12; 0.12; 0.12; 0.12];

r_geom = [ Lx/2 0 0; 0 Ly/2 0; -Lx/2 0 0; 0 -Ly/2 0; 0 0 Lz/2; 0 0 -Lz/2; 
           0 0.45 0; 0 0.45 0; 0 -0.45 0; 0 -0.45 0];
sat.r = r_geom - r_CM';

% Magnetic Field
H0 = -sqrt(29404.8^2+1450.9^2+4652.5^2)*1e-9; Re = 6378;
j = [0.1;0.1;0.1]; 

% Air Drag
Cd = 2.2;

% Sensors
sensor_seed = 1;            
rng(sensor_seed);
A_mis = @(d) [0 -d(3) d(2); d(3) 0 -d(1); -d(2) d(1) 0];

% Magnetometer:  b_m(k) = A_mis_mag*b_B(k-1) + bias_mag + sig_mag*n(k)

D_mag   = 1.2e-11; 
Ts_mag  = 0.1;
b0_mag  = 2.5e-7;
mis_mag = deg2rad(1);
sig_mag   = D_mag/sqrt(2*Ts_mag);
bias_mag  = b0_mag*(2*rand(3,1) - 1);
A_mis_mag = eye(3) - A_mis(mis_mag*(2*rand(3,1) - 1));
seed_mag  = randi(2^31-2, 3, 1);

% Sun sensor:  s_m(k) = unit( A_mis_sun*unit(S_B(k-1)) + sig_sun*n(k) )
Ts_sun  = 0.2;              
D_sun   = 1.745e-3;         
mis_sun = deg2rad(0.1);     
sig_sun   = D_sun;                                      
A_mis_sun = expm(-A_mis(mis_sun*(2*rand(3,1) - 1)));     
seed_sun  = randi(2^31-2, 3, 1);
n_SunSensor = [0 1 0].';

%% Simulink
out = sim('Simulation_SAD_Project.slx', StopTime = num2str(tend));
r_b = out.r_B.Data; theta = out.theta.Data;
time = out.tout;

%% Disturbance torques
t = out.M_gg.Time;

Mgg  = vecnorm(asNxN(out.M_gg),  2, 2);
Msrp = vecnorm(asNxN(out.M_srp), 2, 2);
Mdrag = vecnorm(asNxN(out.M_drag), 2, 2);
Mmag = vecnorm(asNxN(out.M_mag), 2, 2);

figure('Name', 'Disturbance torques');
semilogy(t, Mgg, 'LineWidth', 1.2); hold on
semilogy(t, Msrp, 'LineWidth', 1.2);
semilogy(t, Mdrag, 'LineWidth', 1.2);
semilogy(t, Mmag, 'LineWidth', 1.2);
grid on
xlabel('t [s]');
ylabel('||M|| [N m]');
legend('M_{gg}', 'M_{srp}', 'M_{drag}', 'M_{mag}', 'Location', 'best');


%% Sensor check
b_m = asNx3(out.b_measured);  b_t = asNx3(out.b_true);   
s_m = asNx3(out.S_measured);  s_t = asNx3(out.s_true);
ang_m = out.ang_measured;
t_b = out.b_measured.Time;    t_s = out.S_measured.Time;

res = b_m(2:end,:) - (A_mis_mag*b_t(1:end-1,:).').' - bias_mag.';
fprintf('Magnetometer noise std x/y/z = %.3g / %.3g / %.3g T (expected %.3g T)\n', std(res), sig_mag);

% S_measured(k) is built from s_true(k-1) (1-sample latency) -> compare shifted
ang_sun = acosd(min(1, sum(s_m(2:end,:).*s_t(1:end-1,:), 2)));
fprintf('Sun sensor error: mean %.3f deg, max %.3f deg\n', mean(ang_sun), max(ang_sun));

figure('Name', 'Magnetometer');
ax = 'xyz';
for k = 1:3
    subplot(3,1,k);
    plot(t_b, b_t(:,k)*1e9, t_b, b_m(:,k)*1e9, '--'); grid on
    ylabel(['b_' ax(k) ' [nT]']);
end
xlabel('t [s]'); legend('true', 'measured');

ang_t = acosd(max(-1, min(1, s_t*n_SunSensor)));   % true angle n_SS / S
ang_m = acosd(max(-1, min(1, s_m*n_SunSensor)));   % measured angle (degrees, not the vector)
% ang_m_FOV = squeeze(out.ang_measured.Data);      % FOV-gated output of the block (held outside 70 deg)

figure('Name', 'Sun sensor angle');
subplot(2,1,1);
plot(t_s, ang_t, t_s, ang_m, '--'); grid on
ylabel('\angle(n_{SS}, S) [deg]'); legend('true', 'measured');
subplot(2,1,2);
plot(t_s(2:end), ang_m(2:end) - ang_t(1:end-1)); grid on   % latency-aligned error
xlabel('t [s]'); ylabel('measured - true [deg]');


function X = asNx3(ts)
X = squeeze(ts.Data);
if size(X,1) == 3 && size(X,2) ~= 3, X = X.'; end
end

function X = asNxN(ts)
X = squeeze(ts.Data);
if isrow(X)
    X = X.';
elseif size(X,1) < size(X,2)
    X = X.';
end
end