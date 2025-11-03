% SPACECRAFT GUIDANCE AND NAVIGATION (2024-2025)
% ASSIGNMENT #2
% EXERCISE 3
% AUTHOR: LORENZO CESARINI

clc; clearvars; close all  
set(groot, 'defaultTextInterpreter', 'latex')  
set(groot, 'defaultAxesTickLabelInterpreter', 'latex') 
set(groot, 'defaultLegendInterpreter','latex')  
cspice_furnsh('assignment02.tm')
addpath(genpath("sgp4/"))  % the backslash / are for Macbook on which the code has been developed
addpath(genpath("kernels/"))


% Gravitational parameter for the Moon 
mu = cspice_bodvrd('Moon', 'GM', 1);

% Radii of the Moon 
R_moon = cspice_bodvrd('Moon','RADII',3);

r0 = [4307.844185282820, -1317.980749248651, 2109.210101634011];  % Initial position vector [km]
v0 = [-0.110997301537882, -0.509392750828585, 0.815198807994189];  % Initial velocity vector [km/s]

% State vector x0 combining position and velocity 
x0 = [r0 v0]';

% Define the standard deviation for position uncertainty 
sigma_p = 100;  % [m]

% Start and Final time in UTC
t0 = '2024-11-18T16:30:00.000';  
tf = '2024-11-18T20:30:00.000';  

% Convert start and end times to Ephemeris Time format
et0 = cspice_str2et(t0);
etf = cspice_str2et(tf);

% Defination of time array
tstep = 30;
tspan = et0:tstep:etf;

% Initial covariance matrix P0
P0 = diag([10, 1, 1, 0.001, 0.001, 0.001, 0.00001, 0.00001]);

% Lander data structure 
Lander.Name = 'Moonlander';  
Lander.LAT = 78;  
Lander.LON = 15;  
Lander.ALT = 0;   
Lander.MIN_EL = 0;  

%% Point 3.1

% Propagate Trajectory of the Satellite
options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
[~, sat_state] = ode78(@TBP,tspan, [r0, v0]', options, mu);

% Plot the satellite orbit
figure;
[X, Y, Z] = sphere; 
hSurface = surf(X*R_moon(1), Y*R_moon(1), Z*R_moon(1));
set(hSurface,'FaceColor',[0.5 0.5 0.5])
hold on; 
grid on; 
axis equal;
title('Orbit in MJ200 coordinates with Moon Texture');
xlabel('x [km]'); ylabel('y [km]'); zlabel('z [km]');
plot3(sat_state(:, 1), sat_state(:, 2), sat_state(:, 3), 'r', 'DisplayName', 'Orbiter', 'LineWidth', 4);

% Plot the Lander's position on the Moon
r_lander = cspice_spkpos(Lander.Name, tspan, 'J2000', 'NONE', 'Moon');
plot3(r_lander(1,:), r_lander(2,:), r_lander(3,:), 'bo','MarkerSize', 10, 'MarkerFaceColor', 'b', 'DisplayName', 'Lander');
legend show;

% Compute the relative position of orbiter wrt lander
[sat_position, satlander_MCMF] = relative_position(Lander,sat_state',R_moon,tspan);

% Check if the orbiter is always in sight of the lander
[visible_positions, visibility_window] = checkvisibility(Lander.MIN_EL, sat_position, tspan);

% Plot visibility window
plot_visibility(visibility_window, et0, etf)
xlim([tspan(1),tspan(end)])


%% Point 3.2

% Get lander position
[real_lander_pos,~] = kernel_lander(Lander, sat_state(:,1:3)', tspan);

% Define x-axis for plot
x_time_ticks1 = et0:15*60:etf;  % 15-minute intervals
x_time_label1 = cspice_et2utc(x_time_ticks1, 'C', 4);  

% Plot relative range
figure
plot(tspan, real_lander_pos(3,:), 'LineWidth', 4)
grid on
title(['Relative Range ($t_0$: ' t0 ')'])
xlabel('Time [HH:MM]'); 
ylabel('Relative Range [km]')
set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 13:17)); 
xlim([tspan(1),tspan(end)])

% Simulate measurements with noise
sim_vect = [sat_state(:,1:3), real_lander_pos(3,:)'];
[sim_mesure] = simulatemesure(sim_vect, sigma_p);

% Calculate noisy relative position
[sat_position_noise] = relative_position(Lander, sim_mesure', R_moon, tspan);

% Check visibility
[visible_positions_noise, ~] = checkvisibility(Lander.MIN_EL, sat_position_noise, tspan);

% Calculate range error
range_error = real_lander_pos(3,:) - sim_mesure(:,4)';

% Define Gaussian distribution
mu_G = 0; 
sigma = sigma_p / 1000;  
x = linspace(mu_G - 4*sigma, mu_G + 4*sigma, 1000);

% Compute the PDF of the Gaussian distribution
pdf = (1 / (sigma * sqrt(2*pi))) * exp(-0.5 * ((x - mu_G) / sigma).^2);

% Plot the Gaussian PDF
figure;
plot(x, pdf, 'LineWidth', 4, 'DisplayName', 'Gaussian Distribution');
hold on;
grid on;

% Plot the histogram of the range error
histogram(range_error, 50, 'Normalization', 'pdf', 'DisplayName', 'Real Distribution of Range Error');

% Calculate and Plot the 3-sigma limits
lower_3sigma = mu_G - 3*sigma;
upper_3sigma = mu_G + 3*sigma;
plot([lower_3sigma, lower_3sigma], ylim, 'r--', 'LineWidth', 4, 'DisplayName', '$\pm 3\sigma$');
plot([upper_3sigma, upper_3sigma], ylim, 'r--', 'LineWidth', 4,'HandleVisibility','off');
legend;
xlabel('Error [km]');
ylabel('Probability Density');
title('Gaussian Distribution vs Real Distribution of Range Error');

% Calculate the percentage of range error values outside ±3σ
outside_3sigma = sum(range_error < lower_3sigma | range_error > upper_3sigma) / length(range_error) * 100;

% Check if the 3-sigma bounds are respected (99.7% of data should be inside)
if outside_3sigma > 0.3
    fprintf('Warning: %.2f%% of range error values are outside the ±3σ bounds.\n', outside_3sigma);
else
    fprintf('\nAll range error values are within the ±3σ bounds.\n');
end




%% Point 3.3

% Estimate the Orbiter state using UKF
vect = sim_mesure(:,1:3);
R = diag([(sigma_p/1000)^2, (sigma_p/1000)^2 , (sigma_p/1000)^2]); % Measurement noise covariance matrix R 
x1 = mvnrnd(x0,P0(1:6,1:6)); % Pertubed intial condition to initialize the filter

[x0_plus, ~, sigma_pos, sigma_vel] = UKF(x1, P0, tspan, vect, R, R_moon, mu, true);

% Compute the total position and velocity errors 
error = x0_plus - sat_state';
error_pos = vecnorm(error(1:3,:));
error_vel = vecnorm(error(4:6,:));

% Plot
figure;
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Position error plot
nexttile;
semilogy(tspan, error_pos, 'DisplayName', 'Position Error', 'Color', [0.85, 0.33, 0.1],'LineWidth',3);
hold on;
semilogy(tspan, sigma_pos, '--', 'DisplayName', '$3\sigma$ Position', 'Color', [0.47, 0.67, 0.19],'LineWidth',3);
legend;
xlabel('Time [HH:MM]');
set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 13:17)); 
ylabel('Position Error [km]');
grid on;
title('Total Position Error and $3\sigma$ bounds');
xlim([tspan(1), tspan(end)]); 

% Velocity error plot
nexttile;
semilogy(tspan , error_vel, 'DisplayName', 'Velocity Error', 'Color', [0.30, 0.40, 0.88],'LineWidth',3);
hold on;
semilogy(tspan, sigma_vel, '--', 'DisplayName', '$3\sigma$ Velocity','LineWidth',3);
legend;
xlabel('Time [HH:MM]');
ylabel('Velocity Error [km/s]');
grid on;
set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 13:17))
title('Total Velocity Error and $3\sigma$ bounds');
xlim([tspan(1), tspan(end)]); 

% Compute how many samples are below the boundary 
pos_in_3sigma = sum(error_pos <= 3 * sigma_pos);
vel_in_3sigma = sum(error_vel <= 3 * sigma_vel);

% Compute the percentage
perc_pos_in_3sigma = (pos_in_3sigma / length(tspan)) * 100;
perc_vel_in_3sigma = (vel_in_3sigma / length(tspan)) * 100;


%% POINT 3.4

% Estimate the Orbiter state using UKF
vect = sim_mesure;
R = diag([(sigma_p/1000)^2,(sigma_p/1000)^2 , (sigma_p/1000)^2, (sigma_p/1000)^2]); % Measurement noise covariance matrix R 
x1 = mvnrnd([x0;deg2rad(Lander.LAT);deg2rad(Lander.LON)],P0);         % Pertubed intial condition to initialize the filter

[x0_plus_land,Pk_plus_land ,sigma_pos_land, sigma_vel_land] = UKF (x1,P0,tspan,vect,R,R_moon,mu,false);

% Compute errors
error_pos_land = x0_plus_land(1:6, :) - sat_state';
error_r_land = vecnorm(error_pos_land(1:3, :)); 
error_v_land = vecnorm(error_pos_land(4:6, :)); 

% Lander latitude and longitude errors
error_lander = x0_plus_land(7:8, :) - [deg2rad(78.229772); deg2rad(15.407786)];
error_lat = abs(error_lander(1, :));
error_lon = abs(error_lander(2, :));

sigma_lat = zeros(length(tspan), 1);
sigma_lon = zeros(length(tspan), 1);

% Loop over the time span to calculate the sigma values
for i = 1:length(tspan)
    P_lat = Pk_plus_land(7, 7, i);    % Latitude covariance
    P_lon = Pk_plus_land(8, 8, i);    % Longitude covariance
    
    % Compute the standard deviations 
    sigma_lat(i) = sqrt(max(eig(P_lat)));  % Standard deviation for latitude
    sigma_lon(i) = sqrt(max(eig(P_lon)));  % Standard deviation for longitude

end

figure;
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Position Errors
nexttile;
semilogy(tspan,error_r_land, 'DisplayName', 'Position Error', 'Color', [0.85, 0.33, 0.1],'LineWidth',3);
hold on
semilogy(tspan, sigma_pos_land, '--', 'DisplayName', '$3\sigma_{pos}$', 'Color', [0.50, 0.50, 0.50],'LineWidth',3);
legend;
xlabel('Time [HH:MM]');
ylabel('Position Error [km]');
grid on;
set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 13:17))
title('Position Errors and $3\sigma$ bounds');
xlim([tspan(1), tspan(end)]); 

% Velocity Errors
nexttile;
semilogy(tspan, error_v_land, 'DisplayName', 'Velocity Error', 'Color',  [0.30, 0.40, 0.88],'LineWidth',3);
hold on
semilogy(tspan, sigma_vel_land, '--', 'DisplayName', '$3\sigma_{vel}$','LineWidth',3);
legend;
xlabel('Time [HH:MM]');
ylabel('Velocity Error [km/s]');
grid on;
set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 13:17))
title('Velocity Errors and $3\sigma$ bounds');
xlim([tspan(1), tspan(end)]); 

% Latitude and Longitude Errors
nexttile;
semilogy(tspan, error_lat, 'DisplayName', 'Latitude Error', 'Color', [0.85, 0.33, 0.1],'LineWidth',3);
hold on
semilogy(tspan, error_lon, 'DisplayName', 'Longitude Error', 'Color', [0.47, 0.67, 0.19],'LineWidth',3);
semilogy(tspan, 3 * sigma_lat, '--', 'DisplayName', '$3\sigma_{lat}$', 'Color', [0.85, 0.33, 0.1],'LineWidth',3);
semilogy(tspan, 3 * sigma_lon, '--', 'DisplayName', '$3\sigma_{lon}$', 'Color', [0.47, 0.67, 0.19],'LineWidth',3);
legend;
xlabel('Time [HH:MM]');
ylabel('Latitude/Longitude Error [rad]');
grid on;
set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 13:17))
title('Latitude and Longitude Errors and $3\sigma$ bounds');
xlim([tspan(1), tspan(end)]); 

% Compute how many samples are below the boundary 
pos_in_3sigma = sum(error_r_land <= 3 * sigma_pos_land);
vel_in_3sigma = sum(error_v_land <= 3 * sigma_vel_land);
lat_in_3sigma = sum(error_lat <= 3 * sigma_lat');
lon_in_3sigma = sum(error_lon <= 3 * sigma_lon');

% Compute the percentage
perc_pos_in_3sigma = (pos_in_3sigma / length(tspan)) * 100;
perc_vel_in_3sigma = (vel_in_3sigma / length(tspan)) * 100;
perc_lat_in_3sigma = (lat_in_3sigma / length(tspan)) * 100;
perc_lon_in_3sigma = (lon_in_3sigma / length(tspan)) * 100;



%% Functions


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

function [sat_position, satlander_MCMF] = relative_position(lander, r_orbiter_inertial, R_Moon, tspan)
% -------------------------------------------------------------------------
% Computes the relative position of the satellite with respect to the lander 
% in the topocentric frame. The position is calculated in the Moon-centered 
% Moon-fixed (MCMF) and topocentric frames for a given time span.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [sat_position, satlander_MCMF] = relative_position(lander, r_orbiter_inertial, R_Moon, tspan)
% -------------------------------------------------------------------------
% INPUT:
%  lander                [struct]        Landers parameters: LON (longitude), LAT (latitude), ALT (altitude)
%  r_orbiter_inertial    [3xN]           Orbiter position in the inertial frame (J2000) [km]
%  R_Moon                [3x1]           Moon radius [km] 
%  tspan                 [1xN]           Time span for computation
% -------------------------------------------------------------------------
% OUTPUT:
%  sat_position          [3xN]           Satellite position in Azimuth, Elevation, Range [deg, deg, km]
%  satlander_MCMF        [3xN]           Satellite position in MCMF frame [km]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

% Compute flatness of the Moon 
flatness = (R_Moon(1) - R_Moon(3)) / R_Moon(1);

% Compute the position of the lander relative to the Moon center in the Moon-fixed frame
r_lander = cspice_pgrrec('MOON', deg2rad(lander.LON), deg2rad(lander.LAT), lander.ALT/1000, R_Moon(1), flatness); 

% Compute the rotation matrix from J2000 to Moon-centered Moon-fixed (MCMF) frame
MJ20002MCMF = cspice_pxform('J2000', 'IAU_MOON', tspan);

% Compute the rotation matrix for transforming from MCMF to topocentric frame
MCMF2TOPO = cspice_eul2m(deg2rad(lander.LAT) - pi, pi - deg2rad(lander.LON), pi/2, 2, 1, 2);

% Initialize variables for satellite position in topocentric frame and MCMF frame
satLand_TOPO = zeros(3, length(r_orbiter_inertial));
satlander_MCMF = zeros(3, length(r_orbiter_inertial));

for i = 1:length(r_orbiter_inertial)
    % Convert the orbiter position from the inertial frame to the MCMF frame
    r_sc_MCMF = MJ20002MCMF(:,:,i) * r_orbiter_inertial(1:3, i);

    % Compute the relative position between the orbiter and the lander in MCMF frame
    r_rel = r_sc_MCMF - r_lander;
    
    % Convert the relative position from MCMF to the topocentric frame
    satLand_TOPO(:, i) = MCMF2TOPO * r_rel;
    
    % Save the satellite position in the MCMF frame
    satlander_MCMF(:, i) = MJ20002MCMF(:,:,i)' * r_lander;
end

% Compute the range from the lander to the satellite
range = vecnorm(satLand_TOPO);

% Compute azimuth and elevation in the Moon-centered frame (topocentric)
Az = wrapToPi(atan2(satLand_TOPO(2, :) ./ range, satLand_TOPO(1, :) ./ range)); 
El = asin(satLand_TOPO(3, :) ./ range);  
Az = rad2deg(Az);
El = rad2deg(El);

% Define output vector
sat_position = [Az; El; range];
end

function [sat_position, r_orbiter_topo] = kernel_lander(lander, r_orbiter_in, tspan)
% -------------------------------------------------------------------------
% Compute the satellite position in azimuth, elevation, and range based on
% the relative position of the orbiter and lander, transforming to a local
% topocentric frame for each time step in the given time span. In this case
% the lander poisiton is retrived from the kernel
% -------------------------------------------------------------------------
% PROTOTYPE:
% [sat_position, r_orbiter_topo] = kernel_lander(lander, r_orbiter_in, tspan)
% -------------------------------------------------------------------------
% INPUT:
%  lander            [struct]        Structure containing the lander data
%  r_orbiter_in      [3xN]           Position vector of the orbiter in inertial frame [km]
%  tspan             [1xN]           Time span [s]
% -------------------------------------------------------------------------
% OUTPUT:
%  sat_position      [3xN]           Satellite position in azimuth, elevation, and range [degrees, degrees, km]
%  r_orbiter_topo    [3xN]           Orbiter position in the local topocentric frame [km]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

% Extract the name of the lander and define the topocentric frame
lander_name = lander.Name;
frame2 = strcat(lander_name, '_TOPO');  % Create the frame name

% Get the lander's position in inertial frame (J2000) at the given time span
r_lander = cspice_spkpos(lander_name, tspan, 'J2000', 'NONE', 'Moon');

% Get the transformation matrix from J2000 to the lander's topocentric frame
R = cspice_pxform('J2000', frame2, tspan);

% Compute the relative position between the orbiter and lander
r_rel = r_orbiter_in - r_lander;        

% Initialize the output for the orbiter's topocentric position
r_orbiter_topo = NaN(size(r_orbiter_in));

% Loop over the time span to calculate the orbiter's position in the local frame
for i = 1:length(tspan)
    r_orbiter_topo(:, i) = R(:, :, i) * r_rel(:, i);
end

% Calculate the range, elevation, and azimuth of the orbiter relative to the lander
range = vecnorm(r_orbiter_topo); 
El = asin(r_orbiter_topo(3, :) ./ range);  
Az = wrapTo2Pi(atan2(r_orbiter_topo(1, :) ./ range, r_orbiter_topo(2, :) ./ range));  
Az = rad2deg(Az);
El = rad2deg(El);

% Combine the azimuth, elevation, and range into the output position vector
sat_position = [Az; El; range];

end

function [visible_positions, visibility_window] = checkvisibility(Lander_elevation, sat_position, tspan)
% -------------------------------------------------------------------------
% Check visibility of the lander based on its elevation and satellite position
% over a given time span. The function identifies when the satellite is above
% the specified lander elevation and returns the visible positions and the
% corresponding times.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [visible_positions, visibility_window] = checkvisibility(Lander_elevation, sat_position, tspan)
% -------------------------------------------------------------------------
% INPUT:
%  Lander_elevation   [1x1]           Minimum elevation for visibility [km]
%  sat_position       [2xN]           Satellite position [x, y] over time [km]
%  tspan              [1xN]           Time span [s]
% -------------------------------------------------------------------------
% OUTPUT:
%  visible_positions  [2xM]           Positions of the satellite when visible [km]
%  visibility_window  [1xM]           Times when the satellite is visible [s]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

% Initialize output variables
visible_positions = [];     
visibility_window = [];     

% Loop through the time span and check visibility
for i = 1:length(tspan)
   
    % Check if the satellite's elevation is above the lander's minimum visibility elevation
    if sat_position(2, i) > Lander_elevation

        % Store the visible satellite position and time
        visible_positions = [visible_positions, sat_position(:, i)];
        visibility_window = [visibility_window, tspan(i)];

    end
end

% Check if the lander is always in visibility
if length(tspan) == length(visibility_window)
    fprintf('\nThe Lander is always in visibility\n');
else
    fprintf('\nThe lander is NOT always in visibility\n');
end

end
        
function [measures] = simulatemesure(mu, sigma_p)
% -------------------------------------------------------------------------
% Simulate measurement data using a Gaussian distribution with a given mean
% (mu) and standard deviation (sigma_p). The covariance matrix is calculated
% based on the given sigma_p.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [measures] = simulatemesure(mu, sigma_p)
% -------------------------------------------------------------------------
% INPUT:
%  mu         [4x1]               Mean of the measurement vector [km, km/s]
%  sigma_p    [1x1]               Standard deviation of the measurement [km, km/s]
% -------------------------------------------------------------------------
% OUTPUT:
%  measures   [4x1]               Simulated measurement vector, generated
%                                  from a Gaussian distribution [km, km/s]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

% Covariance matrix P
P = (sigma_p/1000)^2 * diag(ones(4, 1)); 

% Simulate measurement vector using multivariate normal distribution
measures = mvnrnd(mu, P);

end

function [x0_plus, Pk_plus, sigma_pos, sigma_vel] = UKF(x0, P0, tspan, sat_state, R, R_moon, mu, flag)
% -------------------------------------------------------------------------
% Unscented Kalman Filter (UKF) for state estimation of a satellite and lander system.
% The UKF uses a set of sigma points to approximate the state and covariance 
% evolution over time, incorporating measurements from a satellite and a lander.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [x0_plus, Pk_plus, sigma_pos, sigma_vel] = UKF(x0, P0, tspan, sat_state, R, Lander, R_moon, mu, flag)
% ------------------------------------------------------------------------- 
% Inputs:
%   - x0          [6x1] or [8x1]  Initial state vector. 
%                             - If [6x1]: [x, y, z, vx, vy, vz] (position and velocity) [km, km/s]
%                             - If [8x1]: [x, y, z, vx, vy, vz, LAT, LON] (position, velocity, and quaternion) [km, km/s, deg]
%                             - The choice of [6x1] or [8x1] affects the state estimation and processing in the filter.
%   - P0          [6x6] or [8x8]  Initial covariance matrix. The size of the matrix depends on the state vector dimension.
%                             - If x0 is [6x1], P0 will be [6x6] (uncertainty in position and velocity).
%                             - If x0 is [8x1], P0 will be [8x8] (uncertainty in position, velocity,LAT,LON).
%   - tspan       [1xN]           Time span for the filter to run (in seconds)
%   - sat_state   [6xN] or [8xN]  Satellite state measurements.
%                             - If x0 is [6x1], sat_state should be [6xN] (position and velocity).
%                             - If x0 is [8x1], sat_state should be [8xN] (position, velocity,LAT,LON).
%   - R           [6x6] or [8x8]  Measurement noise covariance matrix.
%                             - If x0 is [6x1], R will be [6x6].
%                             - If x0 is [8x1], R will be [8x8].
%   - R_moon      [3x1]           Moon radius [km]
%   - mu          [1x1]           Gravitational parameter [km^3/s^2]
%   - flag        [1x1]           Flag to dermine if Point 3.3 or 3.4 needs to be solved (if true, solve 3.3)
% -------------------------------------------------------------------------
% OUTPUT:
%   - x0_plus     [6xN] or [8xN]  Estimated state vector over time.
%                                - If x0 is [6x1], x0_plus will be [6xN] (position and velocity).
%                                - If x0 is [8x1], x0_plus will be [8xN] (position, velocity, LAT, LON).
%   
%   - Pk_plus     [6x6xN] or [8x8xN]  Updated covariance matrices over time.
%                                - If x0 is [6x1], Pk_plus will be [6x6xN].
%                                - If x0 is [8x1], Pk_plus will be [8x8xN].
%   
%  sigma_pos    [3xN]   3-sigma estimation for position accuracy
%  sigma_vel    [3xN]   3-sigma estimation for velocity accuracy
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------


% Define parameters for vector/matrix dimension
n = length(x0);              % State vector dimension
n_meas = size(sat_state, 2); % Number of measurements

% Define parameters for the UT
alpha = 0.01;                
beta = 2;                   
lambda = alpha^2 * n - n;    
gamma = sqrt(n + lambda);    

% Compute weights for the mean and covariance
W_m = [lambda / (n + lambda), repmat(1 / (2 * (n + lambda)), 1, 2 * n)]';  
W_c = [lambda / (n + lambda) + (1 - alpha^2 + beta), repmat(1 / (2 * (n + lambda)), 1, 2 * n)]';

% Initialize result arrays
MeanValue = zeros(n, length(tspan) - 1);
Covariance = zeros(n, n, length(tspan) - 1);
predicted_measure = zeros(n / 2, length(tspan));
Pyy = zeros(n_meas, n_meas, length(tspan) - 1);
Pxy = zeros(2 * n_meas, n_meas, length(tspan) - 1);
x0_plus = zeros(n, length(tspan));
Pk_plus = zeros(n, n, length(tspan));
sigma_pos = zeros(1, length(tspan));
sigma_vel = zeros(1, length(tspan));
propagated_sigma = zeros(n, 2 * n + 1); 

% Initial state and covariance conditions
x0_plus(:, 1) = x0;
Pk_plus(:, :, 1) = P0(1:n, 1:n);
sigma_pos(1) = 3 * sqrt(max(eig(Pk_plus(1:3, 1:3, 1))));
sigma_vel(1) = 3 * sqrt(max(eig(Pk_plus(4:6, 4:6, 1))));

% ODE solver settings for high precision
options = odeset('RelTol', 1e-12, 'AbsTol', 1e-20);
sat_state = sat_state';

% Loop through each time step
for i = 2:length(tspan)
    % Time step for propagation
    t0 = tspan(i - 1);
    tf = tspan(i);

    L = chol(Pk_plus(:, :, i - 1), 'lower');  % Cholesky decomposition of covariance
    
    % Generate sigma points from the current state estimate
    sigma0 = [x0_plus(:, i - 1), x0_plus(:, i - 1) + (gamma * L), x0_plus(:, i - 1) - (gamma * L)];

    % Propagate each sigma point through the dynamics model
    if flag
        for j = 1:length(sigma0)
            % Propagate sigma points using the ODE solver
            x0 = sigma0(:, j);
            [~, xf] = ode78(@TBP, [t0, tf], x0, options, mu);
            propagated_sigma(:, j) = xf(end, :)';
        end
    else
        sigma_measurament = zeros(n_meas, 2 * n + 1);
        flatness = (R_moon(1) - R_moon(3)) / R_moon(1);
        for j = 1:length(sigma0)
            % Propagate sigma points and compute measurements
            x0 = sigma0(1:6, j);
            [~, xf] = ode78(@TBP, [t0, tf], x0, options, mu);
            xk = xf(end, 1:3)';
            LAT = sigma0(end - 1, j);
            LON = sigma0(end, j);
            ALT = 0;

            % Compute position relative to Moon center
            r_lander = cspice_pgrrec('MOON', LON, LAT, ALT, R_moon(1), flatness); 
            
            % Rotation matrix for converting coordinates
            MJ20002MCMF = cspice_pxform('J2000', 'IAU_MOON', tf);
            r_orbiter_mf = MJ20002MCMF * xk;
            r_rel = r_orbiter_mf - r_lander;  % Relative position
            range(j) = norm(r_rel);  % Compute range
            
            % Store propagated sigma points
            propagated_sigma(1:6, j) = xf(end, :)';
            propagated_sigma(end - 1:end, j) = sigma0(end - 1:end, j);
        end
    end

    % Compute weighted mean and covariance
    MeanValue(:, i - 1) = propagated_sigma * W_m;
    Deviations = propagated_sigma - MeanValue(:, i - 1);
    Covariance(:, :, i - 1) = Deviations * diag(W_c) * Deviations';

    % Compute predicted measurements
    if flag
        sigma_measurament = propagated_sigma(1:3, :);  % Only position measurements
    else
        sigma_measurament(1:3, :) = propagated_sigma(1:3, :);
        sigma_measurament(end, :) = range(:);  % Add range measurement
    end

    % Compute predicted measurement mean
    predicted_measure(:, i - 1) = sigma_measurament * W_m;

    % Calculate the covariance and cross-covariance
    for j = 1:(2 * n + 1)
        diff = sigma_measurament(:, j) - predicted_measure(:, i - 1);
        Pyy(:, :, i - 1) = Pyy(:, :, i - 1) + W_c(j) * (diff * diff');
        Pxy(:, :, i - 1) = Pxy(:, :, i - 1) + W_c(j) * ((propagated_sigma(:, j) - MeanValue(:, i - 1)) * diff');
    end

    % Add measurement noise covariance
    Pyy(:, :, i - 1) = Pyy(:, :, i - 1) + R;

    % Compute Kalman Gain
    Kgain = Pxy(:, :, i - 1) / Pyy(:, :, i - 1);

    % Update the state estimate with the new measurements
    x0_plus(:, i) = MeanValue(:, i - 1) + Kgain * (sat_state(1:(n / 2), i) - predicted_measure(:, i - 1));

    % Update covariance matrix
    Pk_plus(:, :, i) = Covariance(:, :, i - 1) - Kgain * Pyy(:, :, i - 1) * Kgain';
    
    % Force symmetry in the covariance matrix
    Pk_plus(:, :, i) = (Pk_plus(:, :, i) + Pk_plus(:, :, i)') / 2;

    % Compute the 3-sigma uncertainty for position and velocity
    sigma_pos(i) = 3 * sqrt(max(eig(Pk_plus(1:3, 1:3, i))));
    sigma_vel(i) = 3 * sqrt(max(eig(Pk_plus(4:6, 4:6, i))));
end

end

function plot_visibility(visibility_windows, et0, etf)
% -------------------------------------------------------------------------
% Plot the visibility windows for the orbiter during a given time span.
% This function displays the visibility times as points on the x-axis and
% labels the time on the x-axis in UTC format.
% -------------------------------------------------------------------------
% PROTOTYPE:
% plot_visibility(visibility_windows, et0, etf)
% -------------------------------------------------------------------------
% INPUT:
%  visibility_windows   [1xM]        Vector containing visibility times [s]
%  et0                  [1x1]        Epoch start time [s]
%  etf                  [1x1]        Epoch end time [s]
% -------------------------------------------------------------------------
% OUTPUT:
%  None                 (Displays a plot showing the visibility windows)
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

figure;
hold on;

% Loop through each visibility window and plot the corresponding visibility time
for i = 1:length(visibility_windows)    
    plot(visibility_windows(i), 1, 'o', 'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b', 'LineWidth', 2);   % Start and End time
end

% Create time ticks for the x-axis with 15-minute intervals
x_time_ticks1 = et0:15*60:etf;  
x_time_label1 = cspice_et2utc(x_time_ticks1, 'C', 4);  

xlabel('Time [HH:MM]');
epoch = '2024-11-18T16:30:00';  
title(['Visibility Windows for Orbiter ($t_0$: ' epoch ')']);
set(gca, 'XTick', x_time_ticks1, 'XTickLabel', x_time_label1(:, 13:17));  % Display only the HH:MM part of the time
set(gca, 'YTick', 1, 'YTickLabel', {'Orbiter'});
grid on;


end



