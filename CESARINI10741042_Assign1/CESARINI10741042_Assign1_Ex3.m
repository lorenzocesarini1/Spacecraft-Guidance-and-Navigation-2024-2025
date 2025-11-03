% SPACECRAFT GUIDANCE AND NAVIGATION (2024-2025)
% ASSIGNMENT #1
% EXERCISE 3
% AUTHOR: LORENZO CESARINI

clc;clearvars;close all
set(groot, 'defaultTextInterpreter', 'latex')
set(groot, 'defaultAxesTickLabelInterpreter', 'latex')
set(groot, 'defaultLegendInterpreter','latex')


% DATA

hi=800;         % [km]
hf=1000;        % [km]
delta_i=0.75;   % [deg]
R_E=6378.1366;  % [km]
mu_E = 398600.435; % [km^3/s^2]
rho0=750+R_E;    %[km]
k1=1e-5;         % [DU^-1]
k2=1e-4;         % [DU^-1]
m0=1000;         % [kg]
Tmax=3.000;       % [N]
Isp=3120;        % [s]
DU=7178.1366;    % [km]
MU=m0;           % [kg]


%% Point 3.1

% Definition of upper distance and lower distance 
rho_lower=(hi-100)+R_E;
rho_upper=(hf+100)+R_E;

% Time vector definition
interval=linspace(rho_lower,rho_upper,100);
q=ones(length(interval),1);

for iter=1:length(interval)

    q(iter)= k1/(k2+((interval(iter)-rho0)/DU)^2);

end

% Plot the evolution of the spatial density
plot(interval-R_E,q,'LineWidth',4)
xlabel('Altitude [km]')
ylabel('$q(\rho) \, [\mathrm{DU}^{-3}]$');
title ('Debris spatial density for $\rho\in[h_i-100;h_f+100]$')
ylim([0,0.107])
grid on


% Calculation of final velocity and state 
[r_eci, v_eci] = kep2car (R_E+hf, 0, deg2rad(delta_i), 0, 0, 0, mu_E);

x0 = [hi+R_E; 0; 0; 0; sqrt(mu_E/(hi+R_E)); 0]; % Initial state
xf = [hf+R_E; 0; 0; 0; v_eci(2); v_eci(3)];    % Final state

% Display initial state
fprintf('------------------------------------------------------\n');
fprintf('Initial State (x0) [km, km/s]:\n');
fprintf('------------------------------------------------------\n');
fprintf(' Position:      x = %.8f km, y = %.8f km, z = %.8f km\n', x0(1), x0(2), x0(3));
fprintf(' Velocity:      vx = %.8f km/s, vy = %.8f km/s, vz = %.8f km/s\n', x0(4), x0(5), x0(6));

% Display final state
fprintf('\n');
fprintf('------------------------------------------------------\n');
fprintf('Final State (xf) [km, km/s]:\n');
fprintf('------------------------------------------------------\n');
fprintf(' Position:      x = %.8f km, y = %.8f km, z = %.8f km\n', xf(1), xf(2), xf(3));
fprintf(' Velocity:      vx = %.8f km/s, vy = %.8f km/s, vz = %.8f km/s\n', xf(4), xf(5), xf(6));
fprintf('------------------------------------------------------\n');



%% Point 3.2

% Adimensionalization units
TU=sqrt(DU^3/mu_E);
VU=DU/TU;

% Adimensionalize the problem
data.adim.x0=[x0(1:3)'/DU,x0(4:6)'/VU, 1]';  % Alredy has included a 7th element which is the adimensionalized mass
data.adim.xf=[xf(1:3)'/DU,xf(4:6)'/VU]';
data.adim.Tmax=Tmax*TU^2/(m0*DU*1e3);
data.adim.Isp=Isp/TU;
data.adim.g0=9.81*(TU^2)/(DU*1e3);
data.adim.m0=1;
data.adim.mu=mu_E*(TU^2)/(DU^3);
data.adim.rho0=rho0/DU;



%% Point 3.4

flag = true; % set flag=false if you want to search for lamnda starting from a radnom intial guess
             % if flag=true, the optimal initial guess already found is selceted

     
if flag %use costate already found from random intial guess
    
    guess = 1.0e+02 * [-2.149777230849372; -0.103658271235245; 0.008855413495352; -0.103928729692166; -2.146069559659683; -1.129384991532273; 0.025963389567187; 0.644801181904049];
    options = optimoptions('fsolve','Display', 'iter','FunctionTolerance', 1e-8,'MaxFunctionEvaluations',2000,'MaxIterations',800,'OptimalityTolerance',1e-10,'StepTolerance',1e-10,'FiniteDifferenceType','central');

else % run again to find the costate starting from intial guess
    
    guess = [500*rand(6,1)-250; 250*rand(); 2*pi*(10+rand()-0.5)];
    options = optimoptions("fsolve", "Algorithm","levenberg-marquardt", "Display","iter","FunctionTolerance",1e-8, "StepTolerance",1e-8,"MaxFunctionEvaluations",3e4, "MaxIterations",3e4,'OptimalityTolerance',1e-10);

end

% Solve to find the costate  
[sol,fval,exitflag] = fsolve(@costate,guess,options,data.adim.x0,data);

% Propagate the found solution
options= odeset('RelTol',1e-13,'AbsTol',1e-13);
[t_prop,x_prop] = ode113(@RHS,[0 sol(8)],[data.adim.x0;sol(1:7)],options,data);

% Check if Hamiltonian is zero
H=zeros(length(t_prop),14);
for i=1:length(t_prop)
 H(i,:)=Hamiltonian(x_prop(i,:),data);
end
figure
plot(t_prop*TU/3600,H,'LineWidth',4)
xlabel('Time [h]')
ylabel('H(t)')
title ('Hamiltonian at each time step')
grid on


% Compute the position error and the velocity error wrt the final state
error_p=norm(x_prop(end,1:3)*DU-xf(1:3)');
error_v=norm(x_prop(end,4:6)*VU-xf(4:6)')*1e3;
m_f= x_prop(end,7)*1000;
tf=t_prop(end)*TU/60;
fprintf('\nFinal state error with respect to target position and velocity for T=3.000:\nPosition error=%.4e [km] \nVelocity error= %.4e [m/s] ',error_p,error_v);
fprintf ('\nFinal mass and final time:\nFinal Mass=%4f [kg] \nFinal time = %4f [min]\n',m_f,tf);

% Plot comparison between spatial density and orbital radius
r = sqrt(x_prop(:,1).^2 + x_prop(:,2).^2);  % Compute orbital radius along the trajectory
figure;
yyaxis right;
plot(r * DU - R_E, (t_prop * TU) / 3600, 'LineWidth', 4);
ylabel('Time of Transfer [h]'); 
xlabel('Altitude [km]');
yyaxis left;
plot(interval - R_E, q, 'LineWidth', 4);
ylabel('$q(\rho) \, [\mathrm{DU}^{-3}]$');
xline(800,'LineWidth',2,'LineStyle','--')
xline(1000,'LineWidth',2,'LineStyle','--')
grid on;
title('Debris spatial density and Transfer orbit radius evolution ');
legend({'$q(\rho)$', '','Initial/Final orbit radius' ,'Orbit radius evolution'}, 'Location', 'best', 'Orientation', 'vertical', 'Interpreter', 'latex');


%% Plot Orbit 
figure;
% Plot the initial orbit
plot3(x_prop(1:216,1)*DU, x_prop(1:216,2)*DU, x_prop(1:216,3)*DU, 'Color', [0.4, 0.6, 1], 'LineWidth', 4);
hold on;

% Plot the trasnfer orbit
plot3(x_prop(216:2050,1)*DU, x_prop(216:2050,2)*DU, x_prop(216:2050,3)*DU, 'Color', [0.2, 0.6, 0.2], 'LineWidth', 4);

% Plot the final orbit
plot3(x_prop(2050:end,1)*DU, x_prop(2050:end,2)*DU, x_prop(2050:end,3)*DU, 'Color', [1, 0.4, 0.4], 'LineWidth', 4);

% Plot the initial point and final point
plot3(x_prop(1,1)*DU, x_prop(1,2)*DU, x_prop(1,3)*DU, 'ko', 'MarkerFaceColor', 'b', 'MarkerSize', 10);
plot3(x_prop(end,1)*DU, x_prop(end,2)*DU, x_prop(end,3)*DU, 'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
grid on

% Axis definition
axis_length = 200; 
quiver3(0, 0, 0, axis_length*50, 0, 0, 'k', 'LineWidth', 2); 
quiver3(0, 0, 0, 0, axis_length*50, 0, 'k', 'LineWidth', 2); 
quiver3(0, 0, 0, 0, 0, axis_length, 'k', 'LineWidth', 2); 
text(axis_length*50, 0, 0, 'X', 'Color', 'k', 'FontSize', 12);
text(0, axis_length*50, 0, 'Y', 'Color', 'k', 'FontSize', 12);
text(0, 0, axis_length, 'Z', 'Color', 'k', 'FontSize', 12);
xlabel('X [-]');
ylabel('Y [-]');
zlabel('Z [-]');
title('Orbit Raising, T=3.000 N');
legend('Initial Orbit', 'Orbit Raising', 'Final Orbit', 'Departure Point', 'Arrival Point');



% Map Primer vector in NTW reference frame 
alphaNTW = computeAlphaNTW(x_prop, t_prop);


% Check when the satellite passes thorugh a node
theta_rise=zeros(2,length(t_prop));
new_orbit =zeros(2,length(t_prop));

% Check when at the ascending node
for i =1:length(t_prop)
    rr = x_prop(i, 1:3);
    r = norm(rr);
    if rr(2)>0
        theta_rise(i) = acosd(rr(1)/r);
    else
        theta_rise(i) = 360 - acosd(rr(1)/r);
    end
    if i~=1 && abs(theta_rise(i-1)-theta_rise(i)) > 180
        new_orbit(:, i) = [1; t_prop(i)];
    else
        new_orbit(:, i) = [NaN; t_prop(i)];
    end
end
new_orbit = new_orbit(:, ~isnan(new_orbit(1,:)));
new_orbit0=zeros(2,length(new_orbit));

% Check when at descending node
for i=2:length(new_orbit)
 new_orbit0(i-1)=new_orbit(2,i-1)+0.5*(new_orbit(2,i)-new_orbit(2,i-1));
end

% Plot Primer vecotor components evolution
figure
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot((t_prop*TU)/3600, alphaNTW(1,:), 'LineWidth', 4, 'Color', 'r');
legend('$\hat{N}$')
grid on
xlabel('Time [h]')
ylabel('$\hat{\alpha_N}$')
hold on 
xline(new_orbit(2,:)*TU/3600,'LineStyle','--','LineWidth',2,'HandleVisibility','off')
xline(new_orbit0(:)*TU/3600,'LineStyle','--','LineWidth',2,'HandleVisibility','off')

nexttile;
plot((t_prop*TU)/3600, alphaNTW(2,:), 'LineWidth', 4, 'Color', 'b');
legend('$\hat{T}$')
grid on
xlabel('Time [h]')
ylabel('$\hat{\alpha_T}$')
xline(new_orbit(2,:)*TU/3600,'LineStyle','--','LineWidth',2,'HandleVisibility','off')
xline(new_orbit0(:)*TU/3600,'LineStyle','--','LineWidth',2,'HandleVisibility','off')

nexttile;
plot((t_prop*TU)/3600, alphaNTW(3,:), 'LineWidth', 4, 'Color', [0.2, 0.6, 0.2]);
legend('$\hat{W}$')
grid on
xlabel('Time [h]')
ylabel('$\hat{\alpha_W}$')
xline(new_orbit(2,2:end)*TU/3600,'LineStyle','--','LineWidth',2,'HandleVisibility','off')
xline(new_orbit0(:)*TU/3600,'LineStyle','--','LineWidth',2,'HandleVisibility','off')
sgtitle('Evolution of the Primer Vector Components', 'Interpreter', 'latex', 'FontSize', 30);




%% Point 3.5

% Definition of the grid of Thrust to exploit numerical continuation
Tmin = 2.860;
Thrust_linspace = linspace(Tmax,Tmin,5);

% Definition of the vector for the found costates 
guess_vect = zeros(8,length(Thrust_linspace));
guess_vect(:,1) = guess;

% Options definitions
options = optimoptions('fsolve','Display', 'iter','FunctionTolerance', 1e-8,'MaxFunctionEvaluations',2000,'MaxIterations',800,'OptimalityTolerance',1e-10,'StepTolerance',1e-10,'FiniteDifferenceType','central');

% Loop for each Thrust
for i = 1: length(Thrust_linspace)

  Tmax = Thrust_linspace(i);
  data.adim.Tmax = Tmax*TU^2/(m0*DU*1e3); 

  % Solve to find costate
  [sol,fval,exitflag] = fsolve(@costate,guess,options,data.adim.x0,data);

  guess_vect(:,i) = sol;
  guess = sol;

end

% Propagate the found solution
options= odeset('RelTol',1e-13,'AbsTol',1e-13);
[t_prop,x_prop] = ode113(@RHS,[0 sol(8)],[data.adim.x0;guess(1:7,end)],options,data);

% Compute the position error and the velocity error wrt the final state
error_p=norm(x_prop(end,1:3)*DU-xf(1:3)');
error_v=norm(x_prop(end,4:6)*VU-xf(4:6)')*1e3;
m_f= x_prop(end,7)*1000;
tf=t_prop(end)*TU/60;
fprintf('\nFinal state error with respect to target position and velocity for T=2.860:\nPosition error=%.4e [km] \nVelocity error= %.4e [m/s] ',error_p,error_v);
fprintf ('\nFinal mass and final time:\nFinal Mass=%4f [kg] \nFinal time = %4f [min]\n',m_f,tf);


% Plot Orbit 
figure;
% Plot the trasnfer orbit
plot3(x_prop(:,1)*DU, x_prop(:,2)*DU, x_prop(:,3)*DU, 'Color', [0.2, 0.6, 0.2], 'LineWidth', 4);
hold on

% Plot the initial point and final point
plot3(x_prop(1,1)*DU, x_prop(1,2)*DU, x_prop(1,3)*DU, 'ko', 'MarkerFaceColor', 'b', 'MarkerSize', 10);
plot3(x_prop(end,1)*DU, x_prop(end,2)*DU, x_prop(end,3)*DU, 'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
grid on

% Axis definition
axis_length = 200; 
quiver3(0, 0, 0, axis_length*50, 0, 0, 'k', 'LineWidth', 2); 
quiver3(0, 0, 0, 0, axis_length*50, 0, 'k', 'LineWidth', 2); 
quiver3(0, 0, 0, 0, 0, axis_length, 'k', 'LineWidth', 2); 
text(axis_length*50, 0, 0, 'X', 'Color', 'k', 'FontSize', 12);
text(0, axis_length*50, 0, 'Y', 'Color', 'k', 'FontSize', 12);
text(0, 0, axis_length, 'Z', 'Color', 'k', 'FontSize', 12);
xlabel('X [-]');
ylabel('Y [-]');
zlabel('Z [-]');
title('Orbit Raising, T=2.860 N');
legend( 'Orbit Raising', 'Departure Point', 'Arrival Point');





%% FUNCTIONS

function dx = RHS(~, x, data)
% -------------------------------------------------------------------------
% This function computes the spacraft equation of motion and the costate dynaics fot 
% the PMP.
% -------------------------------------------------------------------------
% PROTOTYPE:
% dx = RHS(~, x, data)
% -------------------------------------------------------------------------
% INPUT:
%  x         [14x1]   State vector consisting of:
%                       - x(1:3)  position (x, y, z)
%                       - x(4:6)  velocity (vx, vy, vz)
%                       - x(7)    mass
%                       - x(8:10) Costate for position (lambdar)
%                       - x(11:13) Costate for velocity (lambdav)
%  data      struct    Contains parameters used in the calculations 
%                    
% -------------------------------------------------------------------------
% OUTPUT:
%  dx        [14x1]   Derivatives of the state vector
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Retrieve parameters from the data structure
    mu = data.adim.mu;
    Tmax = data.adim.Tmax;
    Isp = data.adim.Isp;
    g0 = data.adim.g0;
    k1 = 1e-5;  % [DU^-1]
    k2 = 1e-4;  % [DU^-1]

    % Extract state vector components
    r_vect = x(1:3);  
    r_norm = norm(r_vect);  
    v_vect = x(4:6);  
    m = x(7);  
    lambdar_vect = x(8:10);  
    lambdav_vect = x(11:13); 
    lambdav_norm = norm(lambdav_vect);  

    % Initialize the output derivative vector
    dx = zeros(14, 1);

    % Derivatives of the position (velocity)
    dx(1:3) = v_vect;
    dx(4:6) = -mu / r_norm^3 * r_vect - Tmax / m * (lambdav_vect / lambdav_norm);
    dx(7) = -Tmax / (Isp * g0);
    
    % Derivatives of the Lagrange multipliers 
    dx(8:10) = -3 * mu / r_norm^5 * dot(r_vect, lambdav_vect) * r_vect + mu / r_norm^3 * lambdav_vect + (2 * k1 * (norm(r_vect) - data.adim.rho0)) / ((k2 + (norm(r_vect) - data.adim.rho0)^2)^2) * (r_vect / norm(r_vect));
    dx(11:13) = -lambdar_vect;
    dx(14) = -lambdav_norm * Tmax / (m^2);
    
end

function H = Hamiltonian(dx, data)
% -------------------------------------------------------------------------
% This function calculates the Hamiltonian for the PMP problem, 
% which includes the costate evolution and the system dynamics.
% -------------------------------------------------------------------------
% PROTOTYPE:
% H = Hamiltonian(dx, data)
% -------------------------------------------------------------------------
% INPUT:
%  dx        [Nx1]   State vector containing:
%                       - dx(1:3)  position (x, y, z) at the final time
%                       - dx(4:6)  velocity (vx, vy, vz) at the final time
%                       - dx(7)    final mass
%                       - dx(8:14) Costates for position and velocity at the final time
%  data      struct   Contains parameters used in the calculations                     
% -------------------------------------------------------------------------
% OUTPUT:
%  H         [1x1]   The Hamiltonian value at the final time
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Retrieve parameters from the data structure
    mu = data.adim.mu;
    Tmax = data.adim.Tmax;
    Isp = data.adim.Isp;
    g0 = data.adim.g0;
    k1 = 1e-5;  % [DU^-1]
    k2 = 1e-4;  % [DU^-1]

   % Extract state vector components
    xf_vect = dx(end, 1:3)';  
    xf = norm(xf_vect); 
    vf_vect = dx(end, 4:6)';  
    lambdaf_vect = dx(end, 8:14)'; 
    lambdav_norm = norm(lambdaf_vect(4:6)); 
    mf = dx(end, 7);  

    % Objective function
    q = k1 / (k2 + (xf - data.adim.rho0)^2);

    % Compute the RHS 
    f = [vf_vect; 
         -mu / xf^3 * xf_vect - Tmax / mf * lambdaf_vect(4:6) / lambdav_norm; 
         -Tmax / (Isp * g0)];

    % Calculate the Hamiltonian value at final time
    H = q + dot(lambdaf_vect, f);
    
end

function fun = costate(guess, x0, data)
% -------------------------------------------------------------------------
% This function computes the costate dynamics. 
% -------------------------------------------------------------------------
% PROTOTYPE:
% fun = costate(guess, x0, data)
% -------------------------------------------------------------------------
% INPUT:
%  guess     [8x1]   A vector containing the costate guess.
%  x0        [7x1]   Initial state vector containing position, velocity, and mass.
%  data      struct   Contains parameters used in the calculations     
% -------------------------------------------------------------------------
% OUTPUT:
%  fun       [10x1]  Vector that contains the boundary conditions and 
%                    trasversality condition 
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Compose a vector of the guess costates and the state vector
    x0 = [x0; guess(1:7)];
    tf = guess(8);  

    % Solve the ODE
    options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    [~, dx] = ode113(@RHS, [0 tf], x0, options, data);

    % Extract the final state and Lagrange multipliers from the solution
    xf_vect = dx(end, 1:3)';  
    vf_vect = dx(end, 4:6)';  
    lambdaf_vect = dx(end, 8:14)';  

    % Compute the Hamiltonian at the final state
    Hf = Hamiltonian(dx, data);

    % Define the output function 
    fun = [ xf_vect - data.adim.xf(1:3);   
            vf_vect - data.adim.xf(4:6);  
            lambdaf_vect(7);              
            Hf ];                         

end

function alphaNTW = computeAlphaNTW(x_prop, t_prop)
% -------------------------------------------------------------------------
% This function computes the primer vector in the NTW coordinate system,
% rotating it from the ECI coordinate system.
% -------------------------------------------------------------------------
% PROTOTYPE:
% alphaNTW = computeAlphaNTW(x_prop, t_prop)
% -------------------------------------------------------------------------
% INPUT:
%  x_prop    [Nx14]  State matrix 
%  t_prop    [Nx1]   Time vector [s]
% -------------------------------------------------------------------------
% OUTPUT:
%  alphaNTW  [3xN]  Primer vector coefficents in the NTW frame
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Initialize the alphaNTW matrix to store rotation coefficients
    alphaNTW = zeros(3, length(t_prop));
    
    
    for i = 1:length(t_prop)
        r_direction = x_prop(i, 1:3) / norm(x_prop(i, 1:3)); 
        v_direction = x_prop(i, 4:6) / norm(x_prop(i, 4:6));  

        % Compute the NTW versors
        T_direction = v_direction; 
        N_direction = cross(r_direction, v_direction);  
        W_direction = cross(N_direction, T_direction); 
        
        % Build the NTW rotation matrix
        NTW_rotation = [N_direction; T_direction; W_direction];
        
        % Primer vector coefficents in the NTW frame
        alphaJ200 = -x_prop(i, 11:13) / norm(x_prop(i, 11:13));  
        alphaNTW(:, i) = NTW_rotation * alphaJ200';  

    end
end

function [r_eci, v_eci] = kep2car (a, e, i, OM, om, theta, mu)
% -----------------------------------------------------------
% Transformation from orbital elements to Cartesian coordinates in the
% Earth centered intertial reference frame (ECI)
% -----------------------------------------------------------
% PROTOTYPE:
% [r_eci, v_eci] = kep2car (a, e, i, OM, om, theta, mu)
% -----------------------------------------------------------
% INPUT:
% a         [1x1]   semi-major axis             [km]
% e         [1x1]   eccentricity                [-] 
% i         [1x1]   inclination                 [rad] 
% OM        [1x1]   RAAN                        [rad] 
% om        [1x1]   pericenter anomaly          [rad] 
% theta     [1x1]   true anomaly                [rad] 
% mu        [1x1]   gravitational parameter     [km^3 / s^2]
% -----------------------------------------------------------
% OUTPUT:
% r_eci     [3x1]   position vector             [km]
% v_eci     [3x1]   velocity vector             [km/s] 
%--------------------------------------------------------------------------
% CONTRIBUTORS 
% Lorenzo   Cesarini  
% -------------------------------------------------------------------------

% Useful parameters
p = a*(1-e^2);
h = sqrt(p*mu);

% Find r and v in the perifocal system 
r_pf = p/(1+e*cos(theta)) * [cos(theta), sin(theta), 0]';
v_pf = mu/h * [-sin(theta), e+cos(theta), 0]';

% Rotation from perifocal system (PF) to the Earth-centered inertial (ECI)
% ->
% rotating by OMEGA about the Z axis
R_OM = [cos(OM), sin(OM), 0;
        -sin(OM), cos(OM), 0;
        0, 0, 1];
% rotating by i about the N axis
R_i = [1, 0, 0;
       0, cos(i), sin(i);
       0, -sin(i), cos(i)];
% rotating by omega around the H axis
R_om = [cos(om), sin(om), 0;
        -sin(om), cos(om), 0;
        0, 0, 1];
% matrix rotation
FROM_PF_TO_ECI = R_OM' * R_i' * R_om';

% Find r_ECI and v_ECI
r_eci = FROM_PF_TO_ECI * r_pf;
v_eci = FROM_PF_TO_ECI * v_pf;
end
