% SPACECRAFT GUIDANCE AND NAVIGATION (2024-2025)
% ASSIGNMENT #2
% EXERCISE 2
% AUTHOR: LORENZO CESARINI

clc; clearvars; close all; 
set(groot, 'defaultTextInterpreter', 'latex')
set(groot, 'defaultAxesTickLabelInterpreter', 'latex')
set(groot, 'defaultLegendInterpreter','latex')
cspice_furnsh('assignment02.tm')
addpath(genpath("sgp4/"))  % the backslash / are for Macbook on which the code has been developed
addpath(genpath("kernels/"))


% DATA and struct definition
mu = cspice_bodvrd('Earth', 'GM', 1);
Kourou.Name = 'KOUROU';
Kourou.LAT = 5.25144;
Kourou.LON = -52.80466;
Kourou.ALT = -14.67;
Kourou.MIN_EL = 6;
Kourou.Frequency = 60;
Kourou.R = diag([0.125^2;0.125^2;0.01^2 ]);
Kourou.Cost = 30000;

Troll.Name = 'Troll';
Troll.LAT = -72.011977;
Troll.LON = 2.536103;
Troll.ALT = 1298;
Troll.MIN_EL = 0;
Troll.Frequency = 30;
Troll.R = diag([0.125^2;0.125^2;0.01^2 ]);
Troll.Cost = 35000;

Svalbard.Name = 'Svalbard';
Svalbard.LAT = 78.229772;
Svalbard.LON = 15.407786;
Svalbard.ALT = 458;
Svalbard.MIN_EL = 8;
Svalbard.Frequency= 60;
Svalbard.R = diag([0.125^2;0.125^2;0.01^2 ]);
Svalbard.Cost = 35000;
J2 = 0.0010826269;

% POINT 2.1 
% SGP4 Setting
typerun    = 'u'; 
opsmode    = 'a';  
whichconst =  72;  

% Define the two line element
longstr1 = '1 36036U 09059A   24323.76060260  .00000600  00000-0  20543-3 0  9995';
longstr2 = '2 36036  98.4396 148.4689 0001262  95.1025 265.0307 14.39727995790658';

% Initialize the satrec struct
satrec = twoline2rv(longstr1, longstr2, typerun,'e', opsmode, whichconst);

% Retrive the reference epoch 
[year,mon,day,hr,min,sec] = invjday(satrec.jdsatepoch, satrec.jdsatepochf);
sat_epoch_str = sprintf('%d-%02d-%02dT%02d:%02d:%02.6f', [year,mon,day,hr,min,sec]);
tref = cspice_str2et(sat_epoch_str);
fprintf('Satellite num ID: %d\n', satrec.satnum);
fprintf('TLE reference epoch: UTC %s\n', sat_epoch_str);

% Define intial anf final time 
epoch_0 = '2024-11-18T20:30:00.000';
epoch_f = '2024-11-18T22:15:00.000';
et0 = cspice_str2et(epoch_0);
etf = cspice_str2et(epoch_f);

% Compute the initial state using sgp4
[~,rteme,vteme] = sgp4(satrec, 0.0);

% Get the osculating orbital elements
elts = cspice_oscelt( [rteme;vteme], tref, satrec.mu );
fprintf('\nOsculating orbital elements \n')
fprintf('SMA   [km]:  %.5f\n', elts(1)/(1-elts(2)));
fprintf('ECC   [km]:  %.8f\n', elts(2));
fprintf('INC  [deg]: %.5f\n', elts(3)*cspice_dpr());
fprintf('RAAN [deg]: %.5f\n', elts(4)*cspice_dpr());
fprintf('ARGP [deg]: %.5f\n', elts(5)*cspice_dpr());
fprintf('M.AN [deg]: %.5f\n', elts(6)*cspice_dpr());

% TEME to ECI conversion
arcsec2rad = pi / (180*3600);
ateme = [0;0;0];
ddpsi =  -0.114752*arcsec2rad; %  [rad] %18/11/2024
ddeps = -0.007529 *arcsec2rad; %  [rad] %18/11/2024

% Centuries from TDT 
ttt = cspice_unitim(tref, 'ET', 'TDT')/cspice_jyear()/100; 
[r0, v0] = teme2eci(rteme, vteme, ateme, ttt, ddpsi, ddeps);


% Definition of time grid for Each Station
npoints_Kourou = round((etf-et0)/Kourou.Frequency)+1;
tref_Kourou = linspace(tref,et0,npoints_Kourou);
tspan_Kourou = linspace(et0,etf,npoints_Kourou);

npoints_Troll = round((etf-et0)/Troll.Frequency)+1;
tref_Troll = linspace(tref,et0,npoints_Troll);
tspan_Troll = linspace(et0,etf,npoints_Troll);

npoints_Svalbard = round((etf-et0)/Svalbard.Frequency)+1;
tref_Svalbard = linspace(tref,et0,npoints_Svalbard);
tspan_Svalbard = linspace(et0,etf,npoints_Svalbard);

% Propagete with Keplerian Dynamics from tref to et0
options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
[~, xx_ref_K] = ode78(@TBP, tref_Kourou, [r0; v0], options, mu);
[~, xx_ref_T] = ode78(@TBP, tref_Troll, [r0; v0], options, mu);
[~, xx_ref_S] = ode78(@TBP, tref_Svalbard, [r0; v0], options, mu);
 
% Propagete with Keplerian Dynamics over the time span of each GS
[~, xx_Kourou] = ode78(@TBP, tspan_Kourou, xx_ref_K(end,:), options, mu);
[~, xx_Troll] = ode78(@TBP, tspan_Troll,  xx_ref_T(end,:), options, mu);
[~, xx_Svalbard] = ode78(@TBP, tspan_Svalbard, xx_ref_S(end,:), options, mu);

% Compute GS-Sat vector 
[sat_position_Kourou] = antenna_pointing(Kourou.Name,xx_Kourou,tspan_Kourou);
[sat_position_Troll] = antenna_pointing(Troll.Name,xx_Troll,tspan_Troll);
[sat_position_Svalbard] = antenna_pointing(Svalbard.Name,xx_Svalbard,tspan_Svalbard);

% Compute visbility window
[visible_positions_Kourou, visibility_window_Kourou] = checkvisibility(Kourou.MIN_EL, sat_position_Kourou, tspan_Kourou);
[visible_positions_Troll, visibility_window_Troll] = checkvisibility(Troll.MIN_EL, sat_position_Troll, tspan_Troll);
[visible_positions_Svalbard, visibility_window_Svalbard] = checkvisibility(Svalbard.MIN_EL, sat_position_Svalbard, tspan_Svalbard);

% Plot the Azimuth, Elevation and Range for the different GS 
figure;
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot((visibility_window_Kourou - tref) / 60, visible_positions_Kourou(1, :), 'r*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Azimuth [deg]');
title('Kourou - Azimuth');
legend('Azimuth');
grid on

nexttile;
plot((visibility_window_Kourou - tref) / 60, visible_positions_Kourou(3, :), 'g*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Range [km]');
title('Kourou - Range');
legend('Range');
grid on

nexttile;
plot((visibility_window_Kourou - tref) / 60, visible_positions_Kourou(2, :), 'b*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Elevation [deg]');
title('Kourou - Elevation');
legend('Elevation');
grid on

figure;
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot((visibility_window_Troll - tref) / 60, visible_positions_Troll(1, :), 'r*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Azimuth [deg]');
title('Troll - Azimuth');
legend('Azimuth');
grid on

nexttile;
plot((visibility_window_Troll - tref) / 60, visible_positions_Troll(3, :), 'g*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Range [km]');
title('Troll - Range');
legend('Range');
grid on

nexttile;
plot((visibility_window_Troll - tref) / 60, visible_positions_Troll(2, :), 'b*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Elevation [deg]');
title('Troll - Elevation');
legend('Elevation');
grid on


figure;
t = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot((visibility_window_Svalbard - tref) / 60, visible_positions_Svalbard(1, :), 'r*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Azimuth [deg]');
title('Svalbard - Azimuth');
legend('Azimuth');
grid on

nexttile;
plot((visibility_window_Svalbard - tref) / 60, visible_positions_Svalbard(3, :), 'g*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Range [km]');
title('Svalbard - Range');
legend('Range');
grid on

nexttile;
plot((visibility_window_Svalbard - tref) / 60, visible_positions_Svalbard(2, :), 'b*', 'LineWidth', 4);
xlabel('Time [minutes]');
ylabel('Elevation [deg]');
title('Svalbard - Elevation');
legend('Elevation');
grid on

% Compact plot for azimuth and elvation for the 3 GS
% Tick to plot clearler the x-axis
x_time_ticks1 = visibility_window_Kourou(1):2*60:visibility_window_Kourou(end);
x_time_label1 = cspice_et2utc(x_time_ticks1, 'C', 4);

x_time_ticks2 = visibility_window_Troll(1):2*60:visibility_window_Troll(end);
x_time_label2 = cspice_et2utc(x_time_ticks2, 'C', 4);

x_time_ticks3 = visibility_window_Svalbard(1):2*60:visibility_window_Svalbard(end);
x_time_label3 = cspice_et2utc(x_time_ticks3, 'C', 4);

figure;
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(visibility_window_Kourou, visible_positions_Kourou(1, :), 'r*', 'LineWidth', 4);
hold on;
plot(visibility_window_Kourou, visible_positions_Kourou(2, :), 'b*', 'LineWidth', 4);
xlabel('Time [HH:MM]');
ylabel(' [$\deg$]', 'Interpreter', 'latex');
title('Azimuth and Elevation from Kourou');
set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 13:17));
legend('Azimuth', 'Elevation');
grid on;

nexttile;
plot(visibility_window_Troll, visible_positions_Troll(1, :), 'r*', 'LineWidth', 4);
hold on;
plot(visibility_window_Troll, visible_positions_Troll(2, :), 'b*', 'LineWidth', 4);
xlabel('Time [HH:MM]');
ylabel(' [$\deg$]', 'Interpreter', 'latex');
title('Azimuth and Elevation from Troll');
set(gca, 'XTick', x_time_ticks2, 'XTickLabel', x_time_label2(:, 13:17));
legend('Azimuth', 'Elevation');
grid on;

nexttile;
plot(visibility_window_Svalbard, visible_positions_Svalbard(1, :), 'r*', 'LineWidth', 4);
hold on;
plot(visibility_window_Svalbard, visible_positions_Svalbard(2, :), 'b*', 'LineWidth', 4);
xlabel('Time [HH:MM]');
ylabel(' [$\deg$]', 'Interpreter', 'latex');
title('Azimuth and Elevation from Svalbard');
set(gca, 'XTick', x_time_ticks3, 'XTickLabel', x_time_label3(:, 13:17));
legend('Azimuth', 'Elevation');
grid on;

% Plot the contact times of the visibility window
stations = {'Kourou', 'Troll', 'Svalbard'};
visibility_windows = {visibility_window_Kourou, visibility_window_Troll, visibility_window_Svalbard};
plot_visibility_windows(stations, visibility_windows, et0, etf,true)



%% POINT 2.2

% Propgate the SMOS state in the visbiility window utilizng SGP4. Then
% convert the state in Az,El and range
[r_ECI_K, v_ECI_K, tspan_Kourou] = sp4_propagate(visibility_window_Kourou(1), visibility_window_Kourou(end), Kourou, tref, satrec);
[sat_position_Kourou] = antenna_pointing(Kourou.Name,[r_ECI_K; v_ECI_K]',tspan_Kourou );
[r_ECI_T, v_ECI_T, tspan_Troll] = sp4_propagate(visibility_window_Troll(1), visibility_window_Troll(end), Troll, tref, satrec);
[sat_position_Troll] = antenna_pointing(Troll.Name,[r_ECI_T; v_ECI_T]',tspan_Troll );
[r_ECI_S, v_ECI_S, tspan_Svalbard] = sp4_propagate(visibility_window_Svalbard(1), visibility_window_Svalbard(end), Svalbard, tref, satrec);
[sat_position_Svalbard] = antenna_pointing(Svalbard.Name,[r_ECI_S; v_ECI_S]',tspan_Svalbard );

% Simulate the measurament adding Gaussian random noise
[sim_mesure_Kourou]=simulatemesure(sat_position_Kourou, Kourou, visibility_window_Kourou);
[sim_mesure_Troll]=simulatemesure(sat_position_Troll, Troll, visibility_window_Troll);
[sim_mesure_Svalbard]=simulatemesure(sat_position_Svalbard, Svalbard, visibility_window_Svalbard);


%% POINT 2.3
% Compute the initial guess 
options = odeset('RelTol', 1e-13, 'AbsTol', 1e-20);
tspan   = [tref, et0];
[~,xx] = ode78(@(t, x) TBP(t, x, mu) ,tspan,[r0 v0],options);
x0_guess = xx(end, :)';
[~,xx_J2] = ode78(@(t, x) PTBP(t, x, mu) ,tspan,[r0 v0],options);
x0_guess_J2 = xx_J2(end, :)';

% Retrive the reference state at et0 to compute the error in position and
% velocity obtained
[r_p, v_p,~] = sp4_propagate(tref, et0, Kourou, tref, satrec);

% Define additional elemets for the struct
Kourou.W_m = inv(sqrtm(Kourou.R));
Kourou.x0_sim= sim_mesure_Kourou(:,1:3);
Kourou.x0_guess= xx_ref_K(end,:);   
Kourou.time = [et0; sim_mesure_Kourou(:,4)];

Troll.W_m = inv(sqrtm(Troll.R));
Troll.x0_sim= sim_mesure_Troll(:,1:3);
Troll.x0_guess= xx_ref_T(end,:);  
Troll.time = [et0; sim_mesure_Troll(:,4)];

Svalbard.W_m = inv(sqrtm(Svalbard.R));
Svalbard.x0_sim= sim_mesure_Svalbard(:,1:3);
Svalbard.x0_guess= xx_ref_S(end,:);  
Svalbard.time = [et0; sim_mesure_Svalbard(:,4)];

% Set the options for lsqnonlin
options = optimoptions('lsqnonlin','Algorithm','levenberg-marquardt','Display', 'iter');

% Case 1: Only Kourou
flag = false; % Pure keplerian motion
stations= Kourou;
fun_Kourou = @(x) costfunction(x, stations, mu, flag);
[x0_Kourou, resnorm_Kourou, residual_Kourou, ~, ~, ~, jacobian_Kourou] = lsqnonlin(fun_Kourou, x0_guess, [], [], options);

% Compute Covariance  
P_Kourou = resnorm_Kourou / (length(residual_Kourou) - length(x0_Kourou)) * inv(jacobian_Kourou.' * jacobian_Kourou);

% Errors and uncertainties
error_r_Kourou = norm(r_p(:,end) - x0_Kourou(1:3));
error_v_Kourou = norm(v_p(:,end) - x0_Kourou(4:6));
sigma_r_Kourou = sqrt(trace(P_Kourou(1:3, 1:3)));
sigma_v_Kourou = sqrt(trace(P_Kourou(4:6, 4:6)));
std_kep = linear_mapping(x0_Kourou, P_Kourou,mu );
std_a = std_kep(1);
std_i = rad2deg(std_kep(3));

disp('Case 1: Only Kourou');
disp(['Position uncertainty (km): ', num2str(sigma_r_Kourou)]);
disp(['Velocity uncertainty (km/s): ', num2str(sigma_v_Kourou)]);
disp(['Semi-major axis standard deviation (km): ', num2str(std_a)]);
disp(['Inclination standard deviation (deg): ', num2str(std_i)]);



% Case 2: All Ground Stations
stations = [Kourou, Troll, Svalbard];
flag = false; % pure keplerian motion
fun_multiple = @(x) costfunction(x, stations, mu, flag);
[x0_multiple, resnorm_multiple, residual_multiple, ~, ~, ~, jacobian_multiple] =lsqnonlin(fun_multiple, x0_guess, [], [], options);

% Compute Covariance  
P_multiple = resnorm_multiple / (length(residual_multiple) - length(x0_multiple)) * inv(jacobian_multiple.' * jacobian_multiple);

% Errors and uncertainties
error_r_multiple = norm(r_p(:,end) - x0_multiple(1:3));
error_v_multiple = norm(v_p(:,end) - x0_multiple(4:6));
sigma_r_multiple =  sqrt(trace(P_multiple(1:3, 1:3)));
sigma_v_multiple =  sqrt(trace(P_multiple(4:6, 4:6)));
std_kep = linear_mapping(x0_multiple, P_multiple,mu );
std_a = std_kep(1);
std_i = rad2deg(std_kep(3));

disp('Case 2: All Ground Stations');
disp(['Position uncertainty (km): ', num2str(sigma_r_multiple)]);
disp(['Velocity uncertainty (km/s): ', num2str(sigma_v_multiple)]);
disp(['Semi-major axis standard deviation (km): ', num2str(std_a)]);
disp(['Inclination standard deviation (deg): ', num2str(std_i)]);



% Case 3: With J2 Perturbations
flag = true; % Include J2 perturbations
fun_J2 = @(x) costfunction(x, stations, mu, flag);
[x0_J2, resnorm_J2, residual_J2, ~, ~, ~, jacobian_J2] =lsqnonlin(fun_J2, x0_guess_J2, [], [], options);

% Compute covariance matrix
P_J2 = resnorm_J2 / (length(residual_J2) - length(x0_J2)) *inv(jacobian_J2.' * jacobian_J2);

% Errors and uncertainties
error_r_J2 = norm(r_p(:,end) - x0_J2(1:3));
error_v_J2 = norm(v_p(:,end) - x0_J2(4:6));
sigma_r_J2 = sqrt(trace(P_J2(1:3, 1:3)));
sigma_v_J2 = sqrt(trace(P_J2(4:6, 4:6)));
std_kep = linear_mapping(x0_J2, P_J2,mu );
std_a = std_kep(1);
std_i = rad2deg(std_kep(3));

disp('Case 3: With J2 Perturbations');
disp(['Position uncertainty (km): ', num2str(sigma_r_J2)]);
disp(['Velocity uncertainty (km/s): ', num2str(sigma_v_J2)]);
disp(['Semi-major axis standard deviation (km): ', num2str(std_a)]);
disp(['Inclination standard deviation (deg): ', num2str(std_i)]);



%% Trade-off

% Define budget 
budget = 70000;

% Case 1: Single station - Kourou
station = Kourou;
[cost_Kourou, std_a_Kourou, std_i_Kourou] = trade_off(station, x0_guess_J2, budget, mu); 

% Case 2: Single station - Troll
station = Troll;
[cost_Troll, std_a_Troll, std_i_Troll] = trade_off(station, x0_guess_J2, budget, mu); 

% Case 3: Single station - Svalbard
station = Svalbard;
[cost_Svalbard, std_a_Svalbard, std_i_Svalbard] = trade_off(station, x0_guess_J2, budget, mu); 

% Case 4: Two stations - Kourou and Troll
station = [Kourou, Troll];
[cost_Kourou_Troll, std_a_Kourou_Troll, std_i_Kourou_Troll] = trade_off(station, x0_guess_J2, budget, mu); 

% Case 5: Two stations - Kourou and Svalbard
station = [Kourou; Svalbard];
[cost_Kourou_Svalbard, std_a_Kourou_Svalbard, std_i_Kourou_Svalbard] = trade_off(station, x0_guess_J2, budget, mu); 

% Case 6: Two stations - Troll and Svalbard
station = [Troll; Svalbard];
[cost_Troll_Svalbard, std_a_Troll_Svalbard, std_i_Troll_Svalbard] = trade_off(station, x0_guess_J2, budget, mu); 

% Case 7: Three stations - Kourou, Troll, and Svalbard
station = [Kourou; Troll; Svalbard];
[cost_Kourou_Troll_Svalbard, std_a_Kourou_Troll_Svalbard, std_i_Kourou_Troll_Svalbard] = trade_off(station, x0_guess_J2, budget, mu); 

cost_values = [cost_Kourou, cost_Troll, cost_Svalbard, cost_Kourou_Troll, cost_Kourou_Svalbard, cost_Troll_Svalbard, cost_Kourou_Troll_Svalbard];
std_a_values = [std_a_Kourou, std_a_Troll, std_a_Svalbard, std_a_Kourou_Troll, std_a_Kourou_Svalbard, std_a_Troll_Svalbard, std_a_Kourou_Troll_Svalbard];
std_i_values = [std_i_Kourou, std_i_Troll, std_i_Svalbard, std_i_Kourou_Troll, std_i_Kourou_Svalbard, std_i_Troll_Svalbard, std_i_Kourou_Troll_Svalbard];
labels = {'Kourou', 'Troll', 'Svalbard', 'K + T', 'K + S', 'T + S', 'K + T + S'};

% Plot the Cost and standard deviations for Comparison
figure;
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
bar(cost_values/1000);
set(gca, 'xticklabel', labels);
ylabel('Cost [Keuro]');
hold on
yline(70, 'r--', 'LineWidth', 2, 'Label', 'Budget', 'LabelHorizontalAlignment', 'left');
title('Comparison of Cost for Different Station Combinations');


nexttile;
hold on
colors = lines(length(labels)); 

%Plot the standard deviations
for i = 1:length(labels)
    scatter(std_i_values(i), std_a_values(i), 250, 'filled', 'MarkerFaceColor', colors(i, :));
end
set(gca, 'XScale', 'log', 'YScale', 'log');  
xlabel('$\sigma_i$ [deg]');
ylabel('$\sigma_a $[km]');
title('Standard Deviation for semi-major axis and inclination for Different Station Combinations');
grid on; 
legend(labels, 'Location', 'bestoutside'); 


%% Long term analysis over a time span of one week
gg = 7*24*60*60; %7 days in seconds
etf = etf+ gg;

% Definition of the new time vectors
npoints_Kourou = round((etf-et0)/Kourou.Frequency)+1;
tspan_Kourou = linspace(et0,etf,npoints_Kourou);
npoints_Troll = round((etf-et0)/Troll.Frequency)+1;
tspan_Troll = linspace(et0,etf,npoints_Troll);
npoints_Svalbard = round((etf-et0)/Svalbard.Frequency)+1;
tspan_Svalbard = linspace(et0,etf,npoints_Svalbard);

% Propgation of the initial state with e perturbed keplerian motion
[~, xx_Kourou] = ode78(@PTBP, tspan_Kourou, xx_ref_K(end,:), options, mu);
[~, xx_Troll] = ode78(@PTBP, tspan_Troll,  xx_ref_T(end,:), options, mu);
[~, xx_Svalbard] = ode78(@PTBP, tspan_Svalbard, xx_ref_S(end,:), options, mu);


% Compute GS-Sat vector 
[sat_position_Kourou] = antenna_pointing(Kourou.Name,xx_Kourou,tspan_Kourou);
[sat_position_Troll] = antenna_pointing(Troll.Name,xx_Troll,tspan_Troll);
[sat_position_Svalbard] = antenna_pointing(Svalbard.Name,xx_Svalbard,tspan_Svalbard);


% Compute visbility window
[visible_positions_Kourou, visibility_window_Kourou] = checkvisibility(Kourou.MIN_EL, sat_position_Kourou, tspan_Kourou);
[visible_positions_Troll, visibility_window_Troll] = checkvisibility(Troll.MIN_EL, sat_position_Troll, tspan_Troll);
[visible_positions_Svalbard, visibility_window_Svalbard] = checkvisibility(Svalbard.MIN_EL, sat_position_Svalbard, tspan_Svalbard);


% Plot the visibility window
stations = {'Kourou', 'Troll', 'Svalbard'};
visibility_windows = {visibility_window_Kourou, visibility_window_Troll, visibility_window_Svalbard};
plot_visibility_windows(stations, visibility_windows, et0, etf,false)




%% FUNCTIONS

function [dx] = TBP(~, x, mu)
% -------------------------------------------------------------------------
% This function computes the right-hand side of the pure equations of motion 
% for the two-body problem (TBP).
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dx] = TBP(~, x, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t           [1x1]   Time [s] (not used)
%  x           [6x1]   State vector [x, y, z, vx, vy, vz] in ECI frame 
%                         - Position [x, y, z] in km
%                         - Velocity [vx, vy, vz] in km/s
%  mu      [1]    Gravitational paramter of the Earth [km^3/s^2]
% -------------------------------------------------------------------------
% OUTPUT:
%  dx          [6x1]   Time derivatives of the state vector 
%                         - Velocity [vx, vy, vz] in km/s
%                         - Acceleration [ax, ay, az] in km/s^2
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Calculate the norm of the position vector
    r_norm = norm([x(1); x(2); x(3)]);

    % Compute the derivative of the state vector
    dx(1:3) = x(4:6);   
    dx(4) = -mu / r_norm^3 * x(1); 
    dx(5) = -mu / r_norm^3 * x(2); 
    dx(6) = -mu / r_norm^3 * x(3);  

    % Output derivative of the state vector
    dx = dx';  

end

function [dx] = PTBP(t, x, mu)
% -------------------------------------------------------------------------
% This function computes the right-hand side of the equations of 
% motion for a spacecraft under the influence of the Earth’s gravity, 
% including the J2 perturbation term.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dx] = PTBP(t, x, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t           [1x1]   Time [s] 
%  x           [6x1]   State vector [x, y, z, vx, vy, vz] in ECI frame 
%                         - Position [x, y, z] in km
%                         - Velocity [vx, vy, vz] in km/s
%  mu          [1x1]   Gravitational parameter of the Earth [km^3/s^2]
% -------------------------------------------------------------------------
% OUTPUT:
%  dx          [6x1]   Time derivatives of the state vector 
%                         - Velocity [vx, vy, vz] in km/s
%                         - Acceleration [ax, ay, az] in km/s^2
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % J2 constant
    J2 = 0.0010826269;   % [-]
    
    % Coordinate system transformations
    rot_ECEF = cspice_pxform('J2000','ITRF93',t);   % Rotation matrix from J2000 to ECEF
    radii = cspice_bodvrd('Earth','RADII',3);       % Earth's radii [km]
    rot_ECI = cspice_pxform('ITRF93','J2000',t);    % Rotation matrix from ITRF93 to J2000

    % Compute position and velocity norms
    r_norm = norm([x(1); x(2); x(3)]);  

    % Compute the velocity derivatives 
    dx(1:3) = x(4:6);                          
    dx(4:6) = -mu / r_norm^3 * x(1:3);        

    % Calculate J2 perturbation in ECEF coordinates
    rr = x(1:3);                              
    pos_ECEF = rot_ECEF * rr;                  
    acc_J2_ECEF = 3/2 * mu * J2 * pos_ECEF / norm(pos_ECEF)^3 * (radii(1)/norm(pos_ECEF))^2 .* (5 * (pos_ECEF(3)/norm(pos_ECEF))^2 - [1; 1; 3]);  % J2 acceleration [km/s^2]
    
    % Convert J2 acceleration from ECEF to ECI coordinates
    acc_J2_ECI = rot_ECI * acc_J2_ECEF;      

    % Add J2 perturbation to total acceleration
    dx(4:6) = dx(4:6) + acc_J2_ECI';         

    dx = dx';                                  
end

function [sat_position] = antenna_pointing(station, r_ECI, tspan)
% -------------------------------------------------------------------------
% This function computes the satellite position in terms of azimuth,
% elevation, and range with respect to a ground station. The position
% is calculated in the topocentric coordinate system.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [sat_position] = antenna_pointing(station, r_ECI, tspan)
% -------------------------------------------------------------------------
% INPUT:
%  station     [string]  Name of the ground station 
%  r_ECI       [Nx3]     Satellite state in the ECI frame 
%                         (position [x, y, z] in km and velocity [vx, vy, vz] in km/s).
%  tspan       [Nx1]     Time vector [s]
% -------------------------------------------------------------------------
% OUTPUT:
%  sat_position [3xN]   Satellite position in terms of Azimuth, 
%                        Elevation and Range with respect to the 
%                        ground station, for each time in tspan.
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Compute station position in ECI frame
    station_eci = cspice_spkezr(station, tspan, 'J2000', 'NONE', 'EARTH'); 

    r = (r_ECI)'; 
    
    % Compute station-satellite vector in ECI frame
    satGS_eci = r - station_eci; 

    % Rotation matrix from ECI to Topocentric frame
    GS_topo = [station, '_TOPO'];  
    ECItoTOPO = cspice_sxform('J2000', GS_topo, tspan);  % Rotation matrix

    satGS_topo = zeros(6, length(tspan));  % Initialize satellite GS vector in topo frame
    range = vecnorm(satGS_eci);  % Compute range  between satellite and ground station 
    
    % Convert the state of satellite from ECI to topocentric frame
    for i = 1:length(tspan)
        satGS_topo(:, i) = ECItoTOPO(:,:,i) * satGS_eci(:, i);  
    end
    
    % Compute satellite's Azimuth and Elevation angles
    sat_lat = cspice_xfmsta(satGS_topo, 'RECTANGULAR', 'LATITUDINAL', 'EARTH');  
    sat_Az = rad2deg(wrapToPi(atan2(satGS_topo(2, :) ./ range, satGS_topo(1, :) ./ range)));  
    sat_El = rad2deg(sat_lat(3, :)); 
    sat_range = sat_lat(1, :);  

    % Output [Azimuth (deg); Elevation (deg); Range (km)]
    sat_position = [sat_Az; sat_El; sat_range]; 
    
end

function [visible_positions, visibility_window] = checkvisibility(GS_elevation, sat_position, tspan)
% -------------------------------------------------------------------------
% This function checks the visibility of the satellite from a ground station
% based on the satellite's elevation. If the satellite's elevation angle
% exceeds a threshold (given by the ground station's elevation), the satellite
% is considered visible.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [visible_positions, visibility_window] = checkvisibility(GS_elevation, sat_position, tspan)
% -------------------------------------------------------------------------
% INPUT:
%  GS_elevation   [1x1]   Ground station elevation threshold [deg].
%  sat_position   [3xN]   Satellite  Azimuth (deg), Elevation (deg), and Range (km).                       
%  tspan          [Nx1]   Time vector [s] 
% -------------------------------------------------------------------------
% OUTPUT:
%  visible_positions [3xM]   Positions of the satellite that are visible
%                           (in terms of Azimuth, Elevation, and Range [deg, deg, km]).
%  visibility_window  [1xM]   Time intervals [s] when the satellite is visible.
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Initialize empty arrays for visible positions and visibility window
    visible_positions = [];     
    visibility_window = [];     

    
    for i = 1:length(tspan)
        % Check if the satellite's elevation is greater than the ground station's threshold
        if sat_position(2, i) > GS_elevation
            
            visible_positions = [visible_positions, sat_position(:, i)];
            
            visibility_window = [visibility_window, tspan(i)];

        end
    end

end

function [sim_mesure] = simulatemesure(sat_state, station, tspan)
% -------------------------------------------------------------------------
% This function simulates measurements of the satellite state from a ground
% station using Gaussian noise and applies a visibility criterion based on
% satellite elevation. The simulation considers only the measurements where
% the satellite is above the minimum elevation threshold.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [sim_mesure] = simulatemesure(sat_state, station, tspan)
% -------------------------------------------------------------------------
% INPUT:
%  sat_state   [6xN]   Positions of the satellite
%                      (in terms of Azimuth, Elevation, and Range [deg, deg, km]).
%  station     struct   Ground station structure 
%  tspan       [Nx1]    Time vector [s] corresponding to the satellite states.
% -------------------------------------------------------------------------
% OUTPUT:
%  sim_mesure  [6xM]   Simulated satellite state measurements with noise 
%                       for visible positions, including at the 6th column the visbility time.
%                       The output includes [Az,El,range] for visible states
%                       and corresponding visibility times.
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Simulate noisy measurements by adding Gaussian noise 
    measures = mvnrnd(sat_state(1:3, :)', station.R);
    
    % Extract elevation angles 
    elevations = measures(:, 2);
    
    % Apply visibility criterion (only keep measurements where elevation >= MIN_EL)
    flag = elevations >= station.MIN_EL;
    
    % Apply the visibility flag 
    visble_state = measures .* flag;
    visibility_time = tspan' .* flag;
    
    % Output only the visible states and the corresponding times
    sim_mesure = [visble_state(any(visble_state, 2), :), visibility_time(any(visble_state, 2), :)];

end

function residual = costfunction(x, stations, mu, flag)
% -------------------------------------------------------------------------
% This function calculates the residuals between the real and predicted 
% satellite measurements. The residuals are weighted by a measurement 
% covariance matrix. The propagation model used is either PTBP or TBP 
% depending on the `flag` input.
% -------------------------------------------------------------------------
% PROTOTYPE:
% residual = costfunction(x, stations, mu, flag)
% -------------------------------------------------------------------------
% INPUT:
%  x           [6x1]   Initial state vector [x0; y0; z0; vx0; vy0; vz0] 
%                       (position in km, velocity in km/s).
%  stations    struct  Array of ground station structures. 
%  mu          [1x1]    Gravitational parameter of the Earth (km^3/s^2).
%  flag        [1x1]    Flag to choose between PTBP (true) or TBP (false) for 
%                       orbit propagation.
% -------------------------------------------------------------------------
% OUTPUT:
%  residual    [Mx3]    Residuals for all stations concatenated. Residuals
%                       are weighted differences between predicted and 
%                       measured Azimuth (deg), Elevation (deg), and 
%                       Range (km).
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

% Preallocate space for residuals
n_total = 0; 
for i = 1:length(stations)
    n_total = n_total + size(stations(i).x0_sim, 1);
end
residual = zeros(n_total, 3);

% Select propagation model
if flag
    ode_fun = @PTBP; 
else
    ode_fun = @TBP;  
end

% Set ODE solver options
options = odeset('Reltol', 1.e-13, 'Abstol', 1.e-20);

% Initialize index for residual storage
index_prec = 1;

% Loop through each station
for i = 1:length(stations)
    station = stations(i);

    % Extract station-specific data
    t_span = station.time;        
    W_m = station.W_m;           
    meas_real = station.x0_sim;  
    station_name = station.Name; 

    % Propagate orbit
    [~, x_prop] = ode78(ode_fun, t_span, x, options, mu);

    % Compute predicted measurements
    y_pred = antenna_pointing(station_name, x_prop, t_span');
    sat_position = y_pred(:, 2:end);

    % Compute residuals for this station
    res = zeros(size(meas_real, 1), 3);
    for k = 1:size(meas_real, 1)

        % Calculate differences between predicted and real measurements
        diff_RANGE = sat_position(3, k) - meas_real(k, 3); 
        diff_AZ = angdiff(deg2rad(sat_position(1, k)), deg2rad(meas_real(k, 1))); 
        diff_EL = angdiff(deg2rad(sat_position(2, k)), deg2rad(meas_real(k, 2))); 

        % Apply the weight matrix to the differences
        diff_meas_weighted = W_m * [diff_AZ; diff_EL; diff_RANGE];
        res(k, :) = diff_meas_weighted';

    end

    % Store residuals 
    index_successive = index_prec + size(meas_real, 1) - 1;
    residual(index_prec:index_successive, :) = res;

    % Update the index 
    index_prec = index_successive + 1;
end
end

function [r_ECI, v_eci, time] = sp4_propagate(et0, etf, station, sat_epoch_et, satrec)
% -------------------------------------------------------------------------
% This function propagates a satellite's orbit using the SGP4 model and
% converts the resulting state from the TEME frame to the ECI frame.
% The propagation is performed over a specified time span with a given
% sampling frequency provided by the ground station.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [r_ECI, v_eci, time] = sp4_propagate(et0, etf, station, sat_epoch_et, satrec)
% -------------------------------------------------------------------------
% INPUT:
%  et0            [1x1]   Start time of propagation in ephemeris time [s].
%  etf            [1x1]   End time of propagation in ephemeris time [s].
%  station        struct  Ground station structure 
%  sat_epoch_et   [1x1]   Satellite epoch time in ephemeris time [s].
%  satrec         struct   SGP4 structure containing satellite orbital 
%                          parameters derived from TLE data.
% -------------------------------------------------------------------------
% OUTPUT:
%  r_ECI          [3xN]   Satellite position in the ECI frame [km].
%  v_eci          [3xN]   Satellite velocity in the ECI frame [km/s].
%  time           [1xN]   Time vector [s] corresponding to the propagated
%                          satellite states.
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Constants for nutation corrections
    arcsec2rad = pi / (180 * 3600);
    ddpsi = -0.114761 * arcsec2rad;
    ddeps = -0.007531 * arcsec2rad; 

    % Time vector based on the sampling frequency
    freq = station.Frequency; 
    npoints = round((etf - et0) / freq) + 1; 
    time = linspace(et0, etf, npoints); 

    % Preallocate space for position and velocity in ECI frame
    r_ECI = nan(3, npoints);
    v_eci = nan(3, npoints);

    
    for i = 1:npoints

        % Compute time since TLE epoch in minutes
        tsince = (time(i) - sat_epoch_et) / 60; % [minutes]

        % Propagate the orbit using SGP4
        [~, rteme, vteme] = sgp4(satrec, tsince);

        % Compute centuries from J2000 in TDT
        ttt = cspice_unitim(time(i), 'ET', 'TDT') / cspice_jyear() / 100;

        % Convert TEME coordinates to ECI frame
        [r_ECI(:, i), v_eci(:, i)] = teme2eci(rteme, vteme, [0.0; 0.0; 0.0], ttt, ddpsi, ddeps);

    end
end

function [J_car2kep] = J_conversion  (x_cartesian,mu)
% -------------------------------------------------------------------------
% This function computes the Jacobian matrix for the conversion from 
% Cartesian coordinates to Keplerian elements for a given state vector.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [J_car2kep] = J_conversion(x_cartesian, mu)
% -------------------------------------------------------------------------
% INPUT:
%  x_cartesian   [6x1]   State vector in Cartesian coordinates 
%                        [x; y; z; vx; vy; vz], where:
%                        x, y, z   - Position components [km]
%                        vx, vy, vz - Velocity components [km/s]
%  mu            [1x1]   Gravitational parameter of Earth [km^3/s^2].
% -------------------------------------------------------------------------
% OUTPUT:
%  J_car2kep     [6x6]   Jacobian matrix of partial derivatives of 
%                        Keplerian elements with respect to Cartesian 
%                        coordinates.
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Extract Cartesian components from input vector
    x = x_cartesian(1);
    y = x_cartesian(2);
    z = x_cartesian(3);
    vx = x_cartesian(4);
    vy = x_cartesian(5);
    vz = x_cartesian(6);
   
    % Compute the Jacobian matrix
    J_car2kep= [(2*mu^2*abs(x)*sign(x))/((abs(x)^2 + abs(y)^2 + abs(z)^2)^(3/2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2))^2), (2*mu^2*abs(y)*sign(y))/((abs(x)^2 + abs(y)^2 + abs(z)^2)^(3/2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2))^2),                                                                                                                                                                                                                                                                                                                                      (2*mu^2*abs(z)*sign(z))/((abs(x)^2 + abs(y)^2 + abs(z)^2)^(3/2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2))^2),                                                                                                                                                                                                                                                                                                                                        (2*mu*abs(vx)*sign(vx))/(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2))^2,                                                                                                                                                                                                                                                                                                                                       (2*mu*abs(vy)*sign(vy))/(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2))^2,                                                                                                                                                                                                                                                                                                                                       (2*mu*abs(vz)*sign(vz))/(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2))^2;
    (((2*vy*abs(vy*x - vx*y)*sign(vy*x - vx*y) + 2*vz*abs(vz*x - vx*z)*sign(vz*x - vx*z))*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + (2*abs(x)*sign(x)*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))/(mu*(abs(x)^2 + abs(y)^2 + abs(z)^2)^(3/2)))/(2*(((abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + 1)^(1/2)), -(((2*vx*abs(vy*x - vx*y)*sign(vy*x - vx*y) - 2*vz*abs(vz*y - vy*z)*sign(vz*y - vy*z))*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 - (2*abs(y)*sign(y)*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))/(mu*(abs(x)^2 + abs(y)^2 + abs(z)^2)^(3/2)))/(2*(((abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + 1)^(1/2)), -(((2*vx*abs(vz*x - vx*z)*sign(vz*x - vx*z) + 2*vy*abs(vz*y - vy*z)*sign(vz*y - vy*z))*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 - (2*abs(z)*sign(z)*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))/(mu*(abs(x)^2 + abs(y)^2 + abs(z)^2)^(3/2)))/(2*(((abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + 1)^(1/2)), -(((2*y*abs(vy*x - vx*y)*sign(vy*x - vx*y) + 2*z*abs(vz*x - vx*z)*sign(vz*x - vx*z))*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 - (2*abs(vx)*sign(vx)*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))/mu^2)/(2*(((abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + 1)^(1/2)), (((2*x*abs(vy*x - vx*y)*sign(vy*x - vx*y) - 2*z*abs(vz*y - vy*z)*sign(vz*y - vy*z))*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + (2*abs(vy)*sign(vy)*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))/mu^2)/(2*(((abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + 1)^(1/2)), (((2*x*abs(vz*x - vx*z)*sign(vz*x - vx*z) + 2*y*abs(vz*y - vy*z)*sign(vz*y - vy*z))*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + (2*abs(vz)*sign(vz)*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))/mu^2)/(2*(((abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)*(abs(vx)^2 + abs(vy)^2 + abs(vz)^2 - (2*mu)/(abs(x)^2 + abs(y)^2 + abs(z)^2)^(1/2)))/mu^2 + 1)^(1/2));
                                                                                                                                          -(vy/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(1/2) - ((2*vy*abs(vy*x - vx*y)*sign(vy*x - vx*y) + 2*vz*abs(vz*x - vx*z)*sign(vz*x - vx*z))*(vy*x - vx*y))/(2*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(3/2)))/(1 - (vy*x - vx*y)^2/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))^(1/2),                                                                                                                                         (vx/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(1/2) - ((2*vx*abs(vy*x - vx*y)*sign(vy*x - vx*y) - 2*vz*abs(vz*y - vy*z)*sign(vz*y - vy*z))*(vy*x - vx*y))/(2*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(3/2)))/(1 - (vy*x - vx*y)^2/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))^(1/2),                                                                                                                                                                                                                    -((2*vx*abs(vz*x - vx*z)*sign(vz*x - vx*z) + 2*vy*abs(vz*y - vy*z)*sign(vz*y - vy*z))*(vy*x - vx*y))/(2*(1 - (vy*x - vx*y)^2/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))^(1/2)*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(3/2)),                                                                                                     (y/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(1/2) - ((2*y*abs(vy*x - vx*y)*sign(vy*x - vx*y) + 2*z*abs(vz*x - vx*z)*sign(vz*x - vx*z))*(vy*x - vx*y))/(2*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(3/2)))/(1 - (vy*x - vx*y)^2/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))^(1/2),                                                                                                   -(x/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(1/2) - ((2*x*abs(vy*x - vx*y)*sign(vy*x - vx*y) - 2*z*abs(vz*y - vy*z)*sign(vz*y - vy*z))*(vy*x - vx*y))/(2*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(3/2)))/(1 - (vy*x - vx*y)^2/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))^(1/2),                                                                                                                                                                               ((2*x*abs(vz*x - vx*z)*sign(vz*x - vx*z) + 2*y*abs(vz*y - vy*z)*sign(vz*y - vy*z))*(vy*x - vx*y))/(2*(1 - (vy*x - vx*y)^2/(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2))^(1/2)*(abs(vy*x - vx*y)^2 + abs(vz*x - vx*z)^2 + abs(vz*y - vy*z)^2)^(3/2))];

end

function [std_kep] = linear_mapping(x_cartesian, covariance, mu)
% -------------------------------------------------------------------------
% This function computes the standard deviations of the Keplerian elements
% from the Cartesian state vector and its associated covariance matrix 
% using linear mapping with the Jacobian transformation.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [std_kep] = linear_mapping(x_cartesian, covariance, mu)
% -------------------------------------------------------------------------
% INPUT:
%  x_cartesian   [6x1]   State vector in Cartesian coordinates 
%                        [x; y; z; vx; vy; vz], where:
%                        x, y, z   - Position components [km]
%                        vx, vy, vz - Velocity components [km/s]
%  covariance    [6x6]   Covariance matrix.
%  mu            [1x1]   Gravitational parameter of Earth[km^3/s^2].
% -------------------------------------------------------------------------
% OUTPUT:
%  std_kep       [6x1]   Standard deviations of the Keplerian elements:
%                        [a; e i], where:
%                        a  - Semi-major axis [km]
%                        e  - Eccentricity [-]
%                        i  - Inclination [rad]                       
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Compute the Jacobian matrix for Cartesian-to-Keplerian transformation
    J_car2kep = J_conversion(x_cartesian, mu);

    % Cartesian covariance matrix to Keplerian covariance
    P_kep = J_car2kep * covariance * J_car2kep';

    % Extract the standard deviations of the Keplerian elements
    std_kep = sqrt(diag(P_kep));

end

function [cost, std_a, std_i] = trade_off(station, x0_guess, budget, mu)
% -------------------------------------------------------------------------
% This function performs a trade-off analysis ensuring the cost does not 
% exceed the specified budget. It also computes the standard deviations 
% of the semi-major axis and inclination.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [cost, std_a, std_i] = trade_off(station, x0_guess, budget, mu)
% -------------------------------------------------------------------------
% INPUT:
%  station       [1xN struct] Array of station structs
%  x0_guess      [Mx1] Initial guess for the optimization variables.
%  budget        [1x1] Maximum allowable budget for station costs.
%  mu            [1x1] Gravitational parameter of Earth [km^3/s^2].
% -------------------------------------------------------------------------
% OUTPUT:
%  cost          [1x1] Total cost of the selected stations.
%  std_a         [1x1] Standard deviation of the semi-major axis [km].
%  std_i         [1x1] Standard deviation of the inclination [degrees].
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Initialize variables
    cost = 0;
    flag = true;

    % Define the cost function 
    fun = @(x) costfunction(x, station, mu, flag);
    options = optimoptions('lsqnonlin', 'Algorithm', 'levenberg-marquardt', 'Display', 'none');
    [x, resnorm, residual, ~, ~, ~, jacobian] = lsqnonlin(fun, x0_guess, [], [], options);

    % Compute the covariance matrix
    P = resnorm / (length(residual) - length(x)) * inv(jacobian.' * jacobian);

    % Map the Cartesian covariance to Keplerian elements
    std_kep = linear_mapping(x, P, mu);
    std_a = std_kep(1);               % Standard deviation of semi-major axis [km]
    std_i = rad2deg(std_kep(3));      % Standard deviation of inclination [degrees]

    % Compute total cost
    for k = 1:length(station)
        cost = cost + station(k).Cost;
    end

    % Check if the total cost exceeds the budget
    if cost > budget
        station_names = '';
        for k = 1:length(station)
            station_names = [station_names, station(k).Name, ', '];  
        end

        station_names = station_names(1:end-2);

        % Display a warning
        disp(['Cost exceeds the budget for the following station combination: ', station_names]);
    end
end

function plot_visibility_windows(stations, visibility_windows, et0, etf,flag)
% -------------------------------------------------------------------------
% Plot the visibility windows for ground stations based on given times.
% This function plots points for the start and end times of visibility
% windows for each station on a 2D time versus station graph.
% -------------------------------------------------------------------------
% PROTOTYPE:
% plot_visibility_windows(stations, visibility_windows, et0, etf)
% -------------------------------------------------------------------------
% INPUT:
%  stations            [cell array]        List of station names (e.g., {'Kourou', 'Troll', 'Svalbard'})
%  visibility_windows  {cell array}        A cell array of vectors representing visibility windows for each station                                           
%  et0                  [scalar]            Start time in ET 
%  etf                  [scalar]            End time in ET 
% -------------------------------------------------------------------------
% OUTPUT:
%  None, the function directly plots the points for visibility windows
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------    
    % Y positions for stations (used to space them along the Y-axis)
    y_positions = 1:length(stations);
   
    figure;
    hold on;
    
    for i = 1:length(stations)
        window = visibility_windows{i};  % Extract the visibility window for the station
        
        for j = 1:length(window)
                         
            % Plot a point at visibile time
            plot(window(j), y_positions(i), 'o', 'MarkerFaceColor', [0.5, 0.7, 1], 'MarkerEdgeColor', [0.5, 0.7, 1]);
            
           
        end
    end
    
   if flag
      x_time_ticks1 = et0:6*60:etf;  % Time ticks from et0 to etf with a step of 6 minutes
   else
      x_time_ticks1 = et0:2*24*60*60:etf;  % Time ticks from et0 to etf with a step of 2 days
   end

    x_time_label1 = cspice_et2utc(x_time_ticks1, 'C', 4);  
   
   set(gca, 'YTick', y_positions, 'YTickLabel', stations); 
   xlabel('Time [UTC]');  
   ylabel('Stations');   
   epoch = '2024-11-18T20:30:00'; 
   title(['Visibility Windows for Ground Stations for SMOS ($t_0$: ' epoch ')']);
   set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 5:11)); 
    grid on;  
    hold off;
end







