% SPACECRAFT GUIDANCE AND NAVIGATION (2024-2025)
% ASSIGNMENT #1
% EXERCISE 2
% AUTHOR: LORENZO CESARINI

clc; clearvars; close all; 
set(groot, 'defaultTextInterpreter', 'latex')
set(groot, 'defaultAxesTickLabelInterpreter', 'latex')
set(groot, 'defaultLegendInterpreter','latex')
cspice_furnsh('ex02.tm');


%% POINT 2.1

% DATA

Ms=3.28900541*1e5;         %Scaled mass of the Sun [-]
rho=3.88811143*1e2;        %Scaled Sun-(Earth+Moon) distance [-]
omega_S=-9.25195985*1e-1;  %Scaled angular velocity [-]
omega_EM=2.66186135*1e-6;  %Earth Monn angular velocity [1/s1
l_EM=3.85505*1e5;          %Earth-Moon distance [km]
h_i=167;                   %Altitude of departure orbit [km]
h_f=100;                   %Altitude of arrival orbit [km]
DU=3.84405000*1e5;         %Distance Unit [km]
TU=4.34256461*86400;       %Time Unit [days]
VU=1.02454018;             %Velocity Unit [km/s]

alpha=0.2*pi;              %Angle between EM distance and initial position [rad]
beta=1.41;                 %Initial-to-circular velocity ratio  [-]
gamma=4;                   %Transfer Duration [-]
t_i=2;                     %Initial time [-]

%Exactract the Radii and Gravitatational Constant of Earth and MOON
E_Radii=cspice_bodvrd('EARTH','RADII',3);   %Earth Radii [km]
mu_E=cspice_bodvrd('EARTH','GM',1);         %Earth gravitational constant [km^3/s^2]
M_Radii=cspice_bodvrd('MOON','RADII',3);    %Moon Radii [km]
mu_M=cspice_bodvrd('MOON','GM',1);          %Moon gravitational constant [km^3/s^2]

%Compute Earth and Moon Mass
G=6.67430*1e-11;                            %Gravitational Constant [m^3/kg*s^2]
M_E=mu_E/G;                                 %Earth Mass [kg] 
M_M=mu_M/G;                                 %Moon Mass  [kg]
mu=M_M/(M_E+M_M);                           %Mass Ratio Earth Moon [-]
rf=0.004779854580456;


% Firts Guess Solution
[X_i,r0,v0]=FirstGuess(E_Radii,h_i,alpha,beta,mu,DU);
fprintf('Initial guess in Earth-Moon rotating frame:\n x: %.6f\n y: %.6f \n vx: %.6f \n vy: %.6f\n', X_i(1), X_i(2), X_i(3), X_i(4));


% PLOT First guess solution
[~,~,xx, tt]=propagate(t_i,X_i,t_i+gamma,mu); % Propagate PBRFBP 

% Define Earth and Moon position
Ex=-mu; Ey=0;                                     
Mx=1-mu; My=0;     

% Define the initial and final parking orbit
theta = linspace(0,2*pi,1000);              
x_circleE = r0*cos(theta)-mu;                
y_circleE = r0*sin(theta);
x_circleM = rf(1)*cos(theta)+(1-mu);         
y_circleM = rf(1)*sin(theta); 

% Plot the trajectory in the rotating frame
figure
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(xx(:,1),xx(:,2),'LineWidth',4)    
hold on
plot(x_circleE, y_circleE, 'r--', 'LineWidth', 3);
plot(xx(1,1),xx(1,2),'x','MarkerSize',8,'LineWidth',4)
plot(Ex,Ey,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(Ex,Ey+0.1,'Earth')
plot(Mx,My,'o', 'MarkerSize', 10, 'MarkerFaceColor', [0.502, 0.502, 0.502],'MarkerEdgeColor',[0.502, 0.502, 0.502])
text(Mx,My-0.1,'Moon')
legend('S/C Trajectory','Initial Parking Orbit','First Guess State')
title('First Guess Solution Trajectory, Rotating Frame')
xlabel('x [-]')
ylabel('y [-]')
axis equal
grid on


% Coversion from Rotation Frame to Inertial
X_inertial = rotateToInertial(xx, tt, mu); 

% Plot the trajectory in the inertial frame
nexttile
plot(X_inertial(:,1),X_inertial(:,2),'LineWidth',4)    
hold on
plot(x_circleE+mu, y_circleE, 'r--', 'LineWidth', 2);
plot(X_inertial(1,1),X_inertial(1,2),'x','MarkerSize',8,'LineWidth',4)
plot(0,0,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(0,0+0.1,'Earth')
title('First Guess Solution Trajectory, Inertial Frame')
grid on
axis equal
plot_moon_inertial(tt, mu)
legend('S/C Trajectory','','','','Moon trajectory');
xlabel('x [-]')
ylabel('y [-]')



%% Point 2.2a

%Imposition of the initial condition obtained in previous point
X0=[X_i(1);X_i(2);X_i(3);X_i(4);t_i;t_i+gamma];

% Imposition of the linear inequality constraint (ti<=tf)
Aeq=[0 0 0 0 1 -1];

% Simple Shooting resolution
options = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations', 1e5,'algorithm', 'active-set','ConstraintTolerance',1e-10, 'StepTolerance',1e-10, 'FunctionTolerance', 1e-6);
[x_opt,~] = fmincon(@(x)delta_v(x), X0,Aeq,0,[],[],[],[],@(x) nonlcon(x), options);
fprintf('Simple shooting solution in Earth-Moon rotating frame without gradient:\n x: %.6f\n y: %.6f \n vx: %.6f \n vy: %.6f\n  ti: %.6f\n tf: %.6f\n', x_opt(1), x_opt(2), x_opt(3), x_opt(4), x_opt(5), x_opt(6));

% Propagation of the found optimal solution
[~,~,~,xx, tt]=propagate_STM(x_opt(5),[x_opt(1);x_opt(2);x_opt(3);x_opt(4)],x_opt(6),mu);

% Plot the trajectory in the rotating frame
figure
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(xx(:,1),xx(:,2),'LineWidth',4)    
hold on
plot(x_circleE, y_circleE, 'r--', 'LineWidth', 3);
plot(x_circleM, y_circleM, 'r--', 'LineWidth', 1);
plot(xx(1,1),xx(1,2),'x','MarkerSize',8,'LineWidth',4)
plot(Ex,Ey,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(Ex,Ey+0.1,'Earth')
plot(Mx,My,'o', 'MarkerSize', 10, 'MarkerFaceColor', [0.502, 0.502, 0.502],'MarkerEdgeColor',[0.502, 0.502, 0.502])
text(Mx,My-0.1,'Moon')
legend('S/C Trajectory','Initial Parking Orbit','Optimal Initial Guess State')
title('Simple Shooting Solution Trajectory, Rotating Frame')
xlabel('x [-]')
ylabel('y [-]')
axis equal
grid on

% Coversion from Rotation Frame to Inertial
X_inertial = rotateToInertial(xx, tt, mu); 

% Plot the trajectory in the inertial frame
nexttile;
plot(X_inertial(:,1),X_inertial(:,2),'LineWidth',4)    
hold on
plot(x_circleE+mu, y_circleE, 'r--', 'LineWidth', 2);
plot(X_inertial(1,1),X_inertial(1,2),'x','MarkerSize',8,'LineWidth',4)
plot(0,0,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(0,0+0.1,'Earth')
plot_moon_inertial(tt, mu)
title('Simple Shooting Solution Trajectory, Inertial Frame')
grid on
axis equal
legend('S/C Trajectory','','','','Moon trajectory');
xlabel('x [-]')
ylabel('y [-]')
hold on


%% Point 2.2b

% Imposition of the initial condition obtained in previous point
X0=[X_i(1);X_i(2);X_i(3);X_i(4);t_i;t_i+gamma];

% Multiple Shooting resolution
options = optimoptions('fmincon','SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true,'CheckGradients',false,'Algorithm', 'active-set','MaxFunctionEvaluations',10000,'Display', 'iter', 'ConstraintTolerance',1e-10, 'StepTolerance',1e-10, 'FunctionTolerance', 1e-6);       % Set the tolerance for the change in x
[x_opt_grad, ~] = fmincon(@(x)optdelta_v(x), X0,[],[],[],[],[],[],@(x) nonlcongrad(x), options);
fprintf('Simple shooting solution in Earth-Moon rotating frame with gradient:\n x: %.6f\n y: %.6f \n vx: %.6f \n vy: %.6f\n  ti: %.6f\n tf: %.6f\n', x_opt_grad(1), x_opt_grad(2), x_opt_grad(3), x_opt_grad(4),  x_opt_grad(5),  x_opt_grad(6));

% Propagation of the found optimal solution
[xf,~,xx_grad, tt_grad]=propagate(x_opt_grad(5),[x_opt_grad(1);x_opt_grad(2);x_opt_grad(3);x_opt_grad(4)],x_opt_grad(6),mu);


% Plot the trajectory in the rotating frame
figure
% tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% nexttile;
plot(xx_grad(:,1),xx_grad(:,2),'LineWidth',4)    
hold on
plot(x_circleE, y_circleE, 'r--', 'LineWidth', 3);
plot(x_circleM, y_circleM, 'r--', 'LineWidth', 1);
plot(xx_grad(1,1),xx_grad(1,2),'x','MarkerSize',2,'LineWidth',4)
plot(Ex,Ey,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(Ex,Ey+0.1,'Earth')
plot(Mx,My,'o', 'MarkerSize', 10, 'MarkerFaceColor', [0.502, 0.502, 0.502],'MarkerEdgeColor',[0.502, 0.502, 0.502])
text(Mx,My-0.1,'Moon')
legend('S/C Trajectory','','')
xlabel('x [-]')
ylabel('y [-]')
axis equal
grid on
title('Simple Shooting with Gradient, Rotating Frame');


% Coversion from Rotation Frame to Inertial
X_inertial = rotateToInertial(xx_grad, tt_grad, mu); 

% Plot the trajectory in the inertial frame
% nexttile;
figure
plot(X_inertial(:,1),X_inertial(:,2),'LineWidth',4)    
hold on
plot(x_circleE+mu, y_circleE, 'r--', 'LineWidth', 2);
plot(X_inertial(1,1),X_inertial(1,2),'x','MarkerSize',2,'LineWidth',4)
plot(0,0,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(0,0+0.1,'Earth')
plot_moon_inertial(tt, mu)
title('Simple Shooting with Gradient, Inertial Frame')
grid on
axis equal
legend('S/C Trajectory','','','','Moon Trajectory','')
xlabel('x [-]')
ylabel('y [-]')
hold on





%% Point 2.3

% Time grid definition
t_f=t_i+gamma;          % Final time [s]
N=4;                    % Number of interval
y0=ones(1,4*N);         % Initial guess vector initialization
y0(1,1:4)=X_i;
X0=ones(4,N-1);
t_grid=[t_i t_i+(2-1)/(N-1)*(t_f-t_i) t_i+(3-1)/(N-1)*(t_f-t_i) t_i+(4-1)/(N-1)*(t_f-t_i) t_f];

% Propagate on each interval to retrive the overall initial guess
for j=2:N
   
    x0=[X_i(1);X_i(2);X_i(3);X_i(4)];
    [xf,tf, ~,~]  = propagate(t_i,x0,t_grid(j),mu);
    X0(:,j)=xf;
    X_i=xf;
    t_i=tf;

end

% Store the initial guess
y0(1,5:8)=X0(:,2)';
y0(1,9:12)=X0(:,3)';
y0(1,13:16)=X0(:,4)';
y0(1,17)=2;
y0(1,18)=6;

% Imposition of the linear inequality constraint (ti<=tf) 
Aeq=[0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 -1];

flag=true; %This flag is used to impose a limit on the maximum iterartions when running.
           %If you want converge to the optimal solution, put flag=flase,
           %but the run will take some time. When the flag is true, the
           %solution found is not the optimal one, the algorhitm will stop
           %reaching the maximum iterations

if flag % In this case i won't converge to the optimal delta_v, but the run time is short

    options = optimoptions('fmincon','SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true,'CheckGradients',false,'Algorithm', 'active-set','MaxFunctionEvaluations',800,'Display', 'iter', 'ConstraintTolerance',1e-10, 'StepTolerance',1e-10, 'FunctionTolerance', 1e-10,'FiniteDifferenceType','central','FiniteDifferenceStepSize',1e-10,'MaxIterations',300);

else % to converge to the optimal delta_v and see the plot of the report

    options = optimoptions('fmincon','SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true,'CheckGradients',false,'Algorithm', 'active-set','MaxFunctionEvaluations',40000,'Display', 'iter', 'ConstraintTolerance',1e-10, 'StepTolerance',1e-10, 'FunctionTolerance', 1e-10,'FiniteDifferenceType','central','FiniteDifferenceStepSize',1e-10,'MaxIterations',10000);

end

% Multiple Shooting resolution
[x_opt_multiple] = fmincon(@(x)multiple_shot(x), y0,Aeq,0,[],[],[],[],@(x) nonlcon_multiple(x), options);
fprintf('Multipl shooting solution in Earth-Moon rotating frame with gradient:\n x: %.6f\n y: %.6f \n vx: %.6f \n vy: %.6f\n  ti: %.6f\n tf: %.6f\n', x_opt_multiple(1), x_opt_multiple(2), x_opt_multiple(3), x_opt_multiple(4),  x_opt_multiple(17),  x_opt_multiple(18));

% Propagation of the found optimal solution
[~,~,xx_multiple, tt_multiple]=propagate(x_opt_multiple(end-1),[x_opt_multiple(1);x_opt_multiple(2);x_opt_multiple(3);x_opt_multiple(4)],x_opt_multiple(end),mu);


% Plot the trajectory in the rotating frame
figure
plot(xx_multiple(:,1),xx_multiple(:,2),'LineWidth',4) 
hold on
plot(x_circleE, y_circleE, 'r--', 'LineWidth', 3);
plot(xx_multiple(1,1),xx_multiple(1,2),'x','MarkerSize',8,'LineWidth',4)
plot(Ex,Ey,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(Ex,Ey+0.1,'Earth')
plot(Mx,My,'o', 'MarkerSize', 10, 'MarkerFaceColor', [0.502, 0.502, 0.502],'MarkerEdgeColor',[0.502, 0.502, 0.502])
text(Mx-0.05,My-0.01,'Moon')
legend('S/C Trajectory','','')
xlabel('x [-]')
ylabel('y [-]')
axis equal
grid on
title('Multiple Shooting Solution, Rotating Frame')
legend('S/C Trajectory','Initial Parking orbit','Departure Point')


% Coversion from Rotation Frame to Inertial
X_inertial_multiple = rotateToInertial(xx_multiple, tt_multiple, mu); 

% Plot the trajectory in the inertial frame
figure
plot(X_inertial_multiple(:,1),X_inertial_multiple(:,2),'LineWidth',4)    
hold on
plot(x_circleE+mu, y_circleE, 'r--', 'LineWidth', 2);
plot(X_inertial_multiple(1,1),X_inertial_multiple(1,2),'x','MarkerSize',8,'LineWidth',4)
plot(0,0,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(0,0+0.1,'Earth')
plot_moon_inertial(tt_multiple, mu)
title('Multiple Shooting Solution, Inertial Frame')
grid on
axis equal
legend('S/C Trajectory','Initial Parking orbit','Departure Point','','Moon Trajectory','')
xlabel('x [-]')
ylabel('y [-]')
hold on



%% Point 2.4

% Transform the solution in ECI and physical unit 
x_optreal=[x_opt_grad(1); x_opt_grad(2); x_opt_grad(3); x_opt_grad(4); x_opt_grad(5); x_opt_grad(6)];

X_inertial_opt=(x_optreal(1)+mu)*cos(x_optreal(5))-x_optreal(2)*sin(x_optreal(5));
Y_inertial_opt=(x_optreal(1)+mu)*sin(x_optreal(5))+x_optreal(2)*cos(x_optreal(5));
VX_inertial_opt=(x_optreal(3)-x_optreal(2))*cos(x_optreal(5))-(x_optreal(4)+x_optreal(1)+mu)*sin(x_optreal(5));
VY_inertial_opt=(x_optreal(3)-x_optreal(2))*sin(x_optreal(5))+(x_optreal(4)+x_optreal(1)+mu)*cos(x_optreal(5));

X0=[X_inertial_opt*DU; Y_inertial_opt*DU; 0; VX_inertial_opt*VU; VY_inertial_opt*VU; 0];
fprintf('\nInitial state in Earth-centered inertial frame:\n x: %.8f\n y: %.8f \n z: %.8f \n vx: %.8f\n  vy: %.8f\n vz: %.8f\n', X0(1), X0(2), X0(3), X0(4),  X0(5),  X0(6));

% Define list of celestial bodies:
labels = {'Sun';
          'Earth';
          'Moon';
          };

% Initialize propagation data 
bodies = nbody_init(labels);

% Set the Frame and Center 
frame = 'J2000';
center = 'Earth';

% Define initial epoch string to start the search 
initial_epoch_str = '2024-Sep-28 00:00:00.0000 TDB';
t_i = cspice_str2et(initial_epoch_str);

% Find the initial epoch at which the angle theta is zero
theta0 = (omega_S*x_opt_grad(5));
opt_fsolve = optimoptions('fsolve', 'TolFun', 1e-12, 'TolX', 1e-12);
t_i = fsolve((@(t) computation_theta_difference(t,theta0)),t_i,opt_fsolve);
t_utc_cal = cspice_et2utc(t_i,'C',4);
fprintf('\nThe initial epoch is: %s\n', t_utc_cal);

% Define the final time and propagate
t_f= t_i+((x_opt_grad(6)-x_opt_grad(5))*TU);
t_f_cal = cspice_et2utc(t_f,'C',4);
fprintf('\nThe initial epoch is: %s\n', t_f_cal);
options = odeset('reltol', 1e-12, 'abstol', 1e-12);
[tt, xx] = ode78(@(t,x)  nbody_shift_rhs(t, x, bodies, frame, center), [t_i t_f], X0, options);

% Plot both the N-body propagtion and the propagation obtained with the PBRFBP
figure
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
plot(xx(:,1)/DU, xx(:,2)/DU,'color','#1953D9','LineWidth',4);
xlabel('x [-]')
ylabel('y [-]')
zlabel('z [-]')
grid on
hold on
title ('N-Body propagator and PCRTBP model in the Inertial frame @EMB reference frame')
plot(X_inertial(:,1), X_inertial(:,2),'LineWidth',4);
plot(0,0,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(0.05,0+0.01,'Earth')
plot_moon_inertial(tt_grad, mu)
legend('N-body','PBRFBP','','Moon Trajectory','')
axis equal


nexttile;
plot3(xx(:,1)/DU, xx(:,2)/DU,xx(:,3)/DU,'color','#1953D9','LineWidth',4);
xlabel('x [-]')
ylabel('y [-]')
zlabel('z [-]')
grid on
hold on
plot(X_inertial(:,1), X_inertial(:,2),'LineWidth',4);
plot(0,0,'o', 'MarkerSize', 14, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(0+0.05,0+0.01,'Earth')
legend('N-body','PBRFBP','')
title ('N-Body propagator and PCRTBP model in the Inertial frame @EMB reference frame')
view(45,30)


cspice_kclear();



%% FUNCTIONS


function [xf, PHIf, tf, xx, tt] = propagate_STM(t0, x0, tf, mu)
% -------------------------------------------------------------------------
% Propagate the state vector and STM for a system using the PBRDBP dynamics 
% over the specified time span.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [xf, PHIf, tf, xx, tt] = propagate_STM(t0, x0, tf, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t0           [1x1]   Initial time [s]
%  x0           [4x1]   Initial state vector [x, y, vx, vy] [km, km/s]
%  tf           [1x1]   Final time [s]
%  mu           [1x1]   Mass paramter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%  xf           [4x1]   Final state vector at time tf [x, y, vx, vy] [km, km/s]
%  PHIf         [4x4]   State Transition Matrix at time tf
%  tf           [1x1]   Final time [s]
%  xx           [Nx4]   State vectors at each integration step [x, y, vx, vy] [km, km/s]
%  tt           [Nx1]   Time vector [s]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Initialize the STM
    Phi0 = eye(4); 

    % Concatenate the initial state vector and STM
    x0Phi0 = [x0; Phi0(:)];  

     % Perform the integration 
    options_STM = odeset('reltol', 1e-12, 'abstol', 1e-12);
    [tt, xx] = ode113(@(t, x) xyPBRFBP_STM(t, x, mu), [t0 tf], x0Phi0, options_STM);
  

    % Extract the final state vector, the final STM and the final time
    xf = xx(end, 1:4)';  
    PHIf = reshape(xx(end, 5:end), 4, 4); 
    tf = tt(end);  

end

function [xf, tf, xx, tt] = propagate(t0, x0, tf, mu)
% -------------------------------------------------------------------------
% Propagate the state vector for a system using the differential equations 
% governing the dynamics of the PBRFBP over the specified time span.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [xf, tf, xx, tt] = propagate(t0, x0, tf, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t0           [1x1]   Initial time [s]
%  x0           [4x1]   Initial state vector [x, y, vx, vy] [km, km/s]
%  tf           [1x1]   Final time [s]
%  mu           [1x1]   Mass parameter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%  xf           [4x1]   Final state vector at time tf [x, y, vx, vy] [km, km/s]
%  tf           [1x1]   Final time [s]
%  xx           [Nx4]   State vectors at each integration step [x, y, vx, vy] [km, km/s]
%  tt           [Nx1]   Time vector [s]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    
    % Perform the integration
    options = odeset('reltol', 1e-12, 'abstol', 1e-12); 
    [tt, xx] = ode113(@(t, x) PBRFBP_RHS(t, x, mu), [t0 tf], x0, options);
  
    % Extract the final state vector and final time
    xf = xx(end, 1:4)'; 
    tf = tt(end);  

end

function [RHS_vect] = PBRFBP_RHS(t, xx, mu)
% -------------------------------------------------------------------------
% Compute the right-hand side vector for the differential equations 
% governing motion in the PBRFBP.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [RHS_vect] = PBRFBP_RHS(t, xx, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t        [1x1]               Time [s]
%  xx       [4x1]               State vector [x, y, vx, vy] [km, km/s]
%  mu       [1x1]               Mass parameter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%  RHS_vect [4x1]               Right-hand side vector of the differential equations
%                               [vx, vy, ax, ay] [km/s, km/s, km/s^2, km/s^2]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Define constants related to the Sun-Earth-Moon system
    Ms = 3.28900541 * 1e5;        % Scaled mass of the Sun [-]
    rho = 3.88811143 * 1e2;       % Scaled Sun-Earth-Moon distance [-]
    omega_S = -9.25195985 * 1e-1; % Scaled angular velocity [-]

    % Extract position components from the state vector
    x = xx(1); 
    y = xx(2);  

    % Compute distances 
    r1 = sqrt((x + mu)^2 + y^2);              
    r2 = sqrt((x + mu - 1)^2 + y^2);           

    % Compute the derivatives of the potential 
    dUdx = x - (1 - mu) / r1^3 * (mu + x) + mu / r2^3 * (1 - mu - x) - (Ms * cos(omega_S * t)) / rho^2 - (Ms * (2 * x - 2 * rho * cos(omega_S * t))) / (2 * ((x - rho * cos(omega_S * t))^2 + (y - rho * sin(omega_S * t))^2)^(3/2));
    dUdy = y - (1 - mu) / r1^3 * y - mu / r2^3 * y - (Ms * sin(omega_S * t)) / rho^2 - (Ms * (2 * y - 2 * rho * sin(omega_S * t))) / (2 * ((x - rho * cos(omega_S * t))^2 + (y - rho * sin(omega_S * t))^2)^(3/2));

    % Return the right-hand side vector: [vx, vy, ax, ay]
    RHS_vect = [xx(3); xx(4); dUdx + 2 * xx(4); dUdy - 2 * xx(3)];
end

function [dxdt] = xyPBRFBP_STM(t,xx, mu)
% -------------------------------------------------------------------------
% Computes the right-hand side of the state and STM for the PBRFBP.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dxdt] = xyPBRFBP_STM(t, xx, mu)
% -------------------------------------------------------------------------
% INPUT:
%   t    [1x1]   Time variable [s]
%   xx   [20x1]  State vector containing:
%                - Position (x, y, z)
%                - Velocity (vx, vy, vz)
%                - STM (6x6)
%   mu   [1x1]   Mass paramter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%   dxdt [20x1]  Derivative of the state vector and the STM
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    
    % Extract variables
    x  = xx(1);
    y  = xx(2);
    vx = xx(3);
    vy = xx(4);

    Ms=3.28900541*1e5;         %Scaled mass of the Sun [-]
    rho=3.88811143*1e2;        %Scaled Sun-(Earth+Moon) distance [-]
    omega_S=-9.25195985*1e-1;  %Scaled angular velocity [-]
    
    % Put PHI in matrix form
    Phi = reshape(xx(5:end),4,4);

    % Compute distances from bodies 1 and 2
    r1 = sqrt((x + mu)^2 + y^2);
    r2 = sqrt((x + mu - 1)^2 + y^2);

    % Compute derivative of the potential

    dUdx = x - (1-mu)/r1^3*(mu+x) + mu/r2^3*(1-mu-x) - (Ms*cos(omega_S*t))/rho^2 - (Ms*(2*x - 2*rho*cos(omega_S*t)))/(2*((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(3/2));
    dUdy = y - (1-mu)/r1^3*y - mu/r2^3*y  - (Ms*sin(omega_S*t))/rho^2 - (Ms*(2*y - 2*rho*sin(omega_S*t)))/(2*((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(3/2));

    % Assemble the matrix A(t)=dfdx 4x4 matrix
    dfdx =  [  0, 0, 1, 0;
               0, 0, 0, 1;
               (mu - 1)/((mu + x)^2 + y^2)^(3/2) - mu/((mu + x - 1)^2 + y^2)^(3/2) - Ms/((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(3/2) + (3*Ms*(2*x - 2*rho*cos(omega_S*t))^2)/(4*((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(5/2)) + (3*mu*(2*mu + 2*x - 2)*(mu + x - 1))/(2*((mu + x - 1)^2 + y^2)^(5/2)) - (3*(2*mu + 2*x)*(mu + x)*(mu - 1))/(2*((mu + x)^2 + y^2)^(5/2)) + 1,                                                                                                   (3*Ms*(2*x - 2*rho*cos(omega_S*t))*(2*y - 2*rho*sin(omega_S*t)))/(4*((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(5/2)) - (3*y*(mu + x)*(mu - 1))/((mu + x)^2 + y^2)^(5/2) + (3*mu*y*(mu + x - 1))/((mu + x - 1)^2 + y^2)^(5/2),  0, 2;
                                                                                                                                      (3*Ms*(2*x - 2*rho*cos(omega_S*t))*(2*y - 2*rho*sin(omega_S*t)))/(4*((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(5/2)) + (3*mu*y*(2*mu + 2*x - 2))/(2*((mu + x - 1)^2 + y^2)^(5/2)) - (3*y*(2*mu + 2*x)*(mu - 1))/(2*((mu + x)^2 + y^2)^(5/2)), (mu - 1)/((mu + x)^2 + y^2)^(3/2) - mu/((mu + x - 1)^2 + y^2)^(3/2) - Ms/((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(3/2) - (3*y^2*(mu - 1))/((mu + x)^2 + y^2)^(5/2) + (3*mu*y^2)/((mu + x - 1)^2 + y^2)^(5/2) + (3*Ms*(2*y - 2*rho*sin(omega_S*t))^2)/(4*((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(5/2)) + 1, -2, 0];
 
    % Compute the derivative of the STM
    Phidot = dfdx*Phi;

    % Assemble right-hand side
    dxdt = zeros(20,1);

    dxdt(1:2) = xx(3:4);
    dxdt(3)   = dUdx + 2*vy;
    dxdt(4)   = dUdy - 2*vx;
    dxdt(5:end) = Phidot(:);
    
end

function [X_i,r0,v0] = FirstGuess(E_Radii, h_i, alpha, beta, mu, DU)
% -------------------------------------------------------------------------
% Calculate the initial guess for the state vector in the PBRFBP.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [X_i,r0,v0] = FirstGuess(E_Radii, h_i, alpha, beta, mu, DU)
% -------------------------------------------------------------------------
% INPUT:
%    E_Radii   [1x1]  Radius of the Earth [km]
%    h_i       [1x1]  Initial altitude above Earth's surface [km]
%    alpha     [1x1]  Initial angle from the x-axis [rad]
%    beta      [1x1]  Initial-to-circular velocity ratio [-]
%    mu        [1x1]  Mass Paramter [-] 
%    DU        [1x1]  Distance unit [km]
% -------------------------------------------------------------------------
% OUTPUT:
%    X_i       [4x1]  Initial state vector: [x; y; vx; vy] [-] 
%    r0        [1x1]  Scaled radius of Earth's circular orbit [-]
%    v0        [1x1]  Initial velocity in scaled units [-]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
%    Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Scaled radius of the Earth circular orbit
    r0 = (E_Radii(1) + h_i) / DU; 
    
    % Initial velocity (
    v0 = beta * sqrt((1 - mu) / r0);  % [km/s]
    
    % Calculate the initial position 
    x0 = r0 * cos(alpha) - mu; 
    y0 = r0 * sin(alpha);       
    
    % Calculate the initial velocity components
    vx0 = -(v0 - r0) * sin(alpha); 
    vy0 = (v0 - r0) * cos(alpha);  
    
    % Assemble the initial state vector [x0; y0; vx0; vy0]
    X_i = [x0; y0; vx0; vy0]; 
    
end

function [dv] = delta_v(x)
% -------------------------------------------------------------------------
% Computes the total delta-v for a two-impulse trajectory from the initial 
% and final state. It is the objective function of the simple shooting
% method
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dv] = delta_v(x)
% -------------------------------------------------------------------------
% INPUT:
%    x     [1x6]  Parameter vector: [x1, x2, x3, x4, ti, tf] where
%                - x1, x2, x3, x4 are state parameters 
%                - ti is the initial time
%                - tf is the final time
% -------------------------------------------------------------------------
% OUTPUT:
%    dv    [1x1]  Total delta-v (sum of two impulses) [-]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
%    Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Gravitational parameter and distance scaling values
    mu = 0.0121505842699404;  % Mass paramter [-]
    rf = 0.004779854580456;   % Final distance [-]
    r0 = 0.017026668747805;   % Initial distance [-]

    % Initialize the state vector 
    X_i = [x(1); x(2); x(3); x(4)];

    % Propagate the system from initial to final time 
    [xf, ~, ~, ~, ~] = propagate_STM(x(5), X_i, x(6), mu);

    % Compute the first impulse (delta_v1)
    delta_v1 = sqrt((X_i(3) - X_i(2))^2 + (X_i(4) + X_i(1) + mu)^2) - sqrt((1 - mu) / r0);  % First impulse

    % Compute the second impulse (delta_v2)
    delta_v2 = sqrt((xf(3) - xf(2))^2 + (xf(4) + xf(1) + mu - 1)^2) - sqrt(mu / rf);  % Second impulse

    % The total delta-v is the sum of both impulses
    dv = delta_v1 + delta_v2;

end

function [c, ceq] = nonlcon(x)
% -------------------------------------------------------------------------
% Defines the nonlinear constraints for the optimization problem 
% -------------------------------------------------------------------------
% PROTOTYPE:
% [c, ceq] = nonlcon(x)
% -------------------------------------------------------------------------
% INPUT:
%    x     [1x6]  Parameter vector: [x1, x2, x3, x4, ti, tf] where
%                - x1, x2, x3, x4 are state parameters 
%                - ti is the initial time
%                - tf is the final time
% -------------------------------------------------------------------------
% OUTPUT:
%    c     [1xN]  Vector of inequality constraints (empty in this case)
%    ceq   [1x4]  Vector of equality constraints
% -------------------------------------------------------------------------
% CONTRIBUTORS:
%    Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Gravitational parameter and distance scaling values
    mu = 0.0121505842699404;  % Mass paramter [-]
    rf = 0.004779854580456;   % Final distance [-]
    r0 = 0.017026668747805;   % Initial distance [-]

    % Initialize the state vector
    X_i = [x(1); x(2); x(3); x(4)];

    % Propagate the system to the final state 
    [xf, ~, ~, ~] = propagate(x(5), X_i, x(6), mu);

    % Equality constraints:
    ceq1 = (X_i(1) + mu)^2 + X_i(2)^2 - r0^2;  % Circular orbit condition at the start
    ceq2 = (X_i(1) + mu) * (X_i(3) - X_i(2)) + (X_i(2) * (X_i(4) + X_i(1) + mu));  % Initial velocity must match circular velocity
    ceq3 = (xf(1) + mu - 1)^2 + xf(2)^2 - rf^2;  % Circular orbit condition at the final position
    ceq4 = (xf(1) + mu - 1) * (xf(3) - xf(2)) + (xf(2) * (xf(4) + xf(1) + mu - 1));  % Final velocity must match desired trajectory

    % Collect all equality constraints into a single vector
    ceq = [ceq1; ceq2; ceq3; ceq4];

    % Inequality constraints: None are defined in this case
    c = [];  

end
 
function [dv,gradient_f] = optdelta_v(x)
% -------------------------------------------------------------------------
% Computes the delta-v required for the transfer and its anlytical gradient 
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dv,gradient_f] = optdelta_v(x)
% -------------------------------------------------------------------------%
% INPUT:
%   x      [1x6]  Optimization vector: [x1, x2, x3, x4, ti, tf] where:
%               - x1, x2, x3, x4 are initial conditions
%               - ti is the initial time
%               - tf is the final time
% -------------------------------------------------------------------------
% OUTPUT:
%   dv     [1x1]  The total delta-v required for the transfer
%   gradient_f  [1x6]  Analytical gradient of the objective function 
% -------------------------------------------------------------------------
% CONTRIBUTORS:
%   Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Gravitational parameter and distance scaling values
    mu = 0.0121505842699404;  % Mass paramter [-]
    rf = 0.004779854580456;   % Final distance [-]
    r0 = 0.017026668747805;   % Initial distance [-]

    % Initialize the state vector 
    X_i = [x(1); x(2); x(3); x(4)];

    % Propagate the system from initial to final time 
    [xf, ~, ~, ~, ~] = propagate_STM(x(5), X_i, x(6), mu);

    % Compute the first impulse (delta_v1)
    delta_v1 = sqrt((X_i(3) - X_i(2))^2 + (X_i(4) + X_i(1) + mu)^2) - sqrt((1 - mu) / r0);  % First impulse

    % Compute the second impulse (delta_v2)
    delta_v2 = sqrt((xf(3) - xf(2))^2 + (xf(4) + xf(1) + mu - 1)^2) - sqrt(mu / rf);  % Second impulse

    % The total delta-v is the sum of both impulses
    dv = delta_v1 + delta_v2;

    % Compute the analytical gradient of the objective function
    [gradient_f]=gradient(x);
   
end

function [gradient_f]=gradient(x)
% -------------------------------------------------------------------------
% Compute the gradient of the objective function using the PBRDBP dynamics.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [gradient_f] = gradient(x)
% -------------------------------------------------------------------------
% INPUT:
%  x  [6x1]  A vector containing the initial state vector [xi, yi, vxi, vyi]
%            and the times [t0, tf] where the trajectory is evaluated.
% -------------------------------------------------------------------------
% OUTPUT:
%  gradient_f  [1x12]  The gradient of the objective function with respect 
%                      to the initial state and the times [xi, yi, vxi, vyi, t0, tf].
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    mu = 0.0121505842699404;  % Mass parameter [-]
   
    % Extract initial state variables
    X_i = [x(1); x(2); x(3); x(4)];
   
    % Propagate the system from t0 to tf 
    [xxf, PHI, tf, ~, ~] = propagate_STM(x(5), X_i, x(6), mu);
    
    % Assigning initial state variables for clarity
    xi = x(1);
    yi = x(2);
    vxi = x(3);
    vyi = x(4);
    
    % Extract the final state values from the propagation result
    xf = xxf(1);
    yf = xxf(2);
    vxf = xxf(3);
    vyf = xxf(4);

    % Calculate the gradient of the objective function with respect to the initial state variables
    dfdx1 =[(mu + vyi + xi)/((vxi - yi)^2 + (mu + vyi + xi)^2)^(1/2), -(vxi - yi)/((vxi - yi)^2 + (mu + vyi + xi)^2)^(1/2), (vxi - yi)/((vxi - yi)^2 + (mu + vyi + xi)^2)^(1/2), (mu + vyi + xi)/((vxi - yi)^2 + (mu + vyi + xi)^2)^(1/2)]+[(mu + vyf + xf - 1)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), -(vxf - yf)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), (vxf - yf)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), (mu + vyf + xf - 1)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2)]*PHI;
    dfdt1 =[(mu + vyf + xf - 1)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), -(vxf - yf)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), (vxf - yf)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), (mu + vyf + xf - 1)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2)]*(-PHI*PBRFBP_RHS(x(5),X_i,mu));
    dfdt2 =[(mu + vyf + xf - 1)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), -(vxf - yf)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), (vxf - yf)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2), (mu + vyf + xf - 1)/((vxf - yf)^2 + (mu + vyf + xf - 1)^2)^(1/2)]*PBRFBP_RHS(tf,xxf,mu);
       
    % Combine the gradients to form the final gradient vector
    gradient_f=[dfdx1 dfdt1 dfdt2];

end

function [c, ceq, gradc, gradceq] = nonlcongrad(x)
% -------------------------------------------------------------------------
% This function computes the nonlinear constraints and their gradients 
% using the PBRDBP dynamics.  The function returns both equality and 
% inequality constraints and their respective gradients.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [c, ceq, gradc, gradceq] = nonlcongrad(x)
% -------------------------------------------------------------------------
% INPUT:
%  x           [6x1]   A vector containing the initial state vector [xi, yi, vxi, vyi]
%                      and the times [t0, tf] where the trajectory is evaluated.
% -------------------------------------------------------------------------
% OUTPUT:
%  c           [1x1]   Inequality constraints (empty for this problem)
%  ceq         [4x1]   Equality constraints 
%  gradc       [1x6]   Gradient of the inequality constraints (empty for this problem)
%  gradceq     [4x6]   Gradient of the equality constraints 
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Gravitational parameter and distance scaling values
    mu = 0.0121505842699404;  % Mass paramter [-]
    rf = 0.004779854580456;   % Final distance [-]
    r0 = 0.017026668747805;   % Initial distance [-]

    % Initialize the initial state vector
    X_i = [x(1); x(2); x(3); x(4)];

    % Propagate to find the final state based on initial conditions
    [xf, PHI, tf, ~, ~] = propagate_STM(x(5), X_i, x(6), mu);

    % Define equality constraints for the initial and final states
    ceq1 = (X_i(1) + mu)^2 + X_i(2)^2 - r0^2; % Initial position constraint
    ceq2 = (X_i(1) + mu)*(X_i(3) - X_i(2)) + (X_i(2)*(X_i(4) + X_i(1) + mu)); % Initial velocity constraint
    ceq3 = (xf(1) + mu - 1)^2 + xf(2)^2 - rf^2; % Final position constraint
    ceq4 = (xf(1) + mu - 1) * (xf(3) - xf(2)) + (xf(2)*(xf(4) + xf(1) + mu - 1)); % Final velocity constraint

    % Combine equality constraints into a vector
    ceq = [ceq1; ceq2; ceq3; ceq4];

    % Compute the gradients of the equality constraints 
    grad1 =[2*mu + 2*X_i(1), 2*X_i(2), 0, 0];
    grad2 =[X_i(3), X_i(4), mu + X_i(1), X_i(2)];
    grad3 =[2*mu + 2*xf(1) - 2, 2*xf(2), 0, 0];
    grad4 =[xf(3), xf(4), mu + xf(1) - 1, xf(2)];
     
    % Combine the gradients for each equality constraint into vectors
    gradceq1=[grad1 0 0];
    gradceq2=[grad2 0 0];
    gradceq3=[grad3*PHI -grad3*PHI*PBRFBP_RHS(x(5),X_i,mu) grad3*PBRFBP_RHS(tf,xf,mu)];
    gradceq4=[grad4*PHI -grad4*PHI*PBRFBP_RHS(x(5),X_i,mu) grad4*PBRFBP_RHS(tf,xf,mu)];


    % Combine all gradients into a single matrix
    gradceq = [gradceq1; gradceq2; gradceq3; gradceq4]';

    % Define inequality constraints 
    c = [];      % No inequality constraints in this case
    gradc = [];  % No gradient for inequality constraints

end

function [gradient_f] = gradient_obj_multiple(x, mu)
% -------------------------------------------------------------------------
% This function computes the gradient of the objective function for an 
% optimization problem using the multiple shooting method. It calculates 
% the partial derivatives of the objective function with respect to the 
% state variables.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [gradient_f] = gradient_obj_multiple(x, mu)
% -------------------------------------------------------------------------
% INPUT:
%  x           [18x1]  A vector containing the state vector [x, y, vx, vy]
%                      at each time of the time grid and the inital and final time 
%  mu          [1x1]  Mass paramter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%  gradient_f  [1x18]  The gradient of the objective function 
%                       
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Extract the initial and final state variables from the input vector 'x'
    x1 = x(1);
    y1 = x(2);
    vx1 = x(3);
    vy1 = x(4);

    xf = x(13);
    yf = x(14);
    vxf = x(15);
    vyf = x(16);

    % Compute the partial derivatives of the objective function with respect to the intial state
    Dfdxi = [(vy1 + x1 + mu), (y1 - vx1), (vx1 - y1), (vy1 + x1 + mu)] / sqrt((vx1 - y1)^2 + (vy1 + x1 + mu)^2);

    % Compute the partial derivatives of the objective function with respect to the final state  
    Dfdxf = [(vyf + xf + mu - 1), (yf - vxf), (vxf - yf), (vyf + xf + mu - 1)] / sqrt((vxf - yf)^2 + (vyf + xf + mu - 1)^2);

    % Combine the gradient vectors for the initial and final states into a single vector
    gradient_f = [Dfdxi, 0, 0, 0, 0, 0, 0, 0, 0, Dfdxf, 0, 0]; 

end

function [c, ceq, gradient_c, gradient_ceq] = nonlcon_multiple(x)
% -------------------------------------------------------------------------
% This function defines the nonlinear constraints and their gradients 
% for the optimization problem using the multiple shooting method. It 
% includes both equality and inequality constraints that must be satisfied
% by the trajectory of the spacecraft.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [c, ceq, gradient_c, gradient_ceq] = nonlcon_multiple(x)
% -------------------------------------------------------------------------
% INPUT:
%  x           [18x1]  A vector containing the initial state vector [x1, y1, vx1, vy1]
%                        and final state vector [xf, yf, vxf, vyf] with additional
%                        elements representing the control variables or parameters.
% -------------------------------------------------------------------------
% OUTPUT:
%  c           [8x1]   Vector of inequality constraints
%  ceq         [16x1]   Vector of equality constraints
%  gradient_c  [18x8]  Gradient of the inequality constraints 
%  gradient_ceq [18x16] Gradient of the equality constraints 
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Constants
    E_Radii = 6378.13660000000;  % Earth Radius [km]
    M_Radii = 1737.40000000000;  % Moon Radius [km]
    DU = 3.84405000 * 1e5;       % Distance Unit [km]
    mu = 0.0121505842699404;     % Mass parameter [-]
    rf = 0.004779854580456;      % Final radius [-]
    r0 = 0.017026668747805;     % Initial radius [-]

    % Number of shots 
    N = 4;

    % Calculate intermediate times for multiple shooting
    tj = [x(end-1), x(end-1) + (2-1) / (N-1) * (x(end) - x(end-1)), x(end-1) + (3-1) / (N-1) * (x(end) - x(end-1)), x(end-1) + (4-1) / (N-1) * (x(end) - x(end-1))];

    % Equality constraints
    % Initial position constraint 
    ceq1 = (x(1) + mu)^2 + x(2)^2 - r0^2;

    %Initial velocity constraint (orbital dynamics)
    ceq2 = (x(1) + mu) * (x(3) - x(2)) + (x(2) * (x(4) + x(1) + mu));

    % Propagate the trajectory for multiple shooting constraints

    % First shot (propagate from t1 to t2)
    [xf_1, ~, ~, ~] = propagate(tj(1), [x(1); x(2); x(3); x(4)], tj(2), mu);
    ceq3 = xf_1' - x(5:8);  % Difference between the propagated and given state

    % Second shot (propagate from t2 to t3)
    [xf_2, ~, ~, ~] = propagate(tj(2), [x(5); x(6); x(7); x(8)], tj(3), mu);
    ceq4 = xf_2' - x(9:12);

    % Third shot (propagate from t3 to t4)
    [xf_3, ~, ~, ~] = propagate(tj(3), [x(9); x(10); x(11); x(12)], tj(4), mu);
    ceq5 = xf_3' - x(13:16);

    % Final state constraints
    ceq15 = (x(13) + mu - 1)^2 + x(14)^2 - rf^2;
    ceq16 = (x(13) + mu - 1) * (x(15) - x(14)) + (x(14) * (x(16) + x(13) + mu - 1));

    % Collect all equality constraints
    ceq = [ceq1; ceq2; ceq3'; ceq4'; ceq5'; ceq15; ceq16];

    % Inequality constraints
    % Earth distance constraints
    cdis1 = (E_Radii / DU)^2 - (x(1) + mu)^2 - x(2)^2;
    cdis2 = (M_Radii / DU)^2 - (x(1) + mu - 1)^2 - x(2)^2;

    % Earth/Moon no collision constraints 
    cdis3 = (E_Radii / DU)^2 - (x(5) + mu)^2 - x(6)^2;
    cdis4 = (M_Radii / DU)^2 - (x(5) + mu - 1)^2 - x(6)^2;
    cdis5 = (E_Radii / DU)^2 - (x(9) + mu)^2 - x(10)^2;
    cdis6 = (M_Radii / DU)^2 - (x(9) + mu - 1)^2 - x(10)^2;
    cdis7 = (E_Radii / DU)^2 - (x(13) + mu)^2 - x(14)^2;
    cdis8 = (M_Radii / DU)^2 - (x(13) + mu - 1)^2 - x(14)^2;

    % Collect all inequality constraints (distance-related)
    c = [cdis1; cdis2; cdis3; cdis4; cdis5; cdis6; cdis7; cdis8];

    % Gradient of equality constraints
    Ri = [2 * (x(1) + mu), 2 * x(2), 0, 0;
          x(3), x(4), x(1) + mu, x(2)];

    Rf = [2 * (x(13) + mu - 1), 2 * x(14), 0, 0;
          x(15), x(16), x(13) + mu - 1, x(14)];

    % Propagate for gradient computation 
    [xf, PHI_1, ~, ~, ~] = propagate_STM(tj(1), [x(1); x(2); x(3); x(4)], tj(2), mu);
    Q1(:, 1) = -(N-1) / (N-1) * PHI_1 * PBRFBP_RHS(tj(1), [x(1); x(2); x(3); x(4)], mu) + (N-1-1) / (N-1) * PBRFBP_RHS(tj(1+1), xf, mu);
    QN(:, 1) = -(1-1) / (N-1) * PHI_1 * PBRFBP_RHS(tj(1), [x(1); x(2); x(3); x(4)], mu) + 1 / (N-1) * PBRFBP_RHS(tj(1+1), xf, mu);
  
    [xf,PHI_2,~, ~, ~]  = propagate_STM(tj(2),[x(5);x(6);x(7);x(8)],tj(3),mu);  %first shoot
    Q1(:,2)=-(N-2)/(N-1)*PHI_2*PBRFBP_RHS(tj(2),[x(5);x(6);x(7);x(8)],mu)+(N-2-1)/(N-1)*PBRFBP_RHS(tj(2+1),xf,mu);
    QN(:,2)=-(2-1)/(N-1)*PHI_2*PBRFBP_RHS(tj(2),[x(5);x(6);x(7);x(8)],mu)+2/(N-1)*PBRFBP_RHS(tj(2+1),xf,mu);

    [xf,PHI_3,~, ~, ~]  = propagate_STM(tj(3),[x(9);x(10);x(11);x(12)],tj(4),mu);  %first shoot
    Q1(:,3)=-(N-3)/(N-1)*PHI_3*PBRFBP_RHS(tj(3),[x(9);x(10);x(11);x(12)],mu)+(N-3-1)/(N-1)*PBRFBP_RHS(tj(3+1),xf,mu);
    QN(:,3)=-(3-1)/(N-1)*PHI_3*PBRFBP_RHS(tj(3),[x(9);x(10);x(11);x(12)],mu)+3/(N-1)*PBRFBP_RHS(tj(3+1),xf,mu);


    % Gradient of equality constraints matrix
    gradient_ceq = [Ri, zeros(2, 4), zeros(2, 4), zeros(2, 4), zeros(2, 2);
                    PHI_1, -eye(4), zeros(4), zeros(4), Q1(:, 1), QN(:, 1);
                    zeros(4), PHI_2, -eye(4), zeros(4), Q1(:, 2), QN(:, 2);
                    zeros(4), zeros(4), PHI_3, -eye(4), Q1(:, 3), QN(:, 3);
                    zeros(2, 4), zeros(2, 4), zeros(2, 4), Rf, zeros(2, 2)]';

    % Gradient of inequality constraints 
    S1 = [-2 * (x(1) + mu), -2 * x(2), 0, 0;
          -2 * (x(1) + mu - 1), -2 * x(2), 0, 0];

    S2 = [-2 * (x(5) + mu), -2 * x(6), 0, 0;
          -2 * (x(5) + mu - 1), -2 * x(6), 0, 0];

    S3 = [-2 * (x(9) + mu), -2 * x(10), 0, 0;
          -2 * (x(9) + mu - 1), -2 * x(10), 0, 0];

    S4 = [-2 * (x(13) + mu), -2 * x(14), 0, 0;
          -2 * (x(13) + mu - 1), -2 * x(14), 0, 0];

    % Compose the matrix for the inequality constraints
      gradient_c=[S1, zeros(2,4), zeros(2,4), zeros(2,4),zeros(2);
      zeros(2,4), S2, zeros(2,4), zeros(2,4),zeros(2);
      zeros(2,4), zeros(2,4), S3, zeros(2,4),zeros(2);
      zeros(2,4), zeros(2,4), zeros(2,4), S4, zeros(2)]';

end

function [dv, gradient_f] = multiple_shot(x)
% -------------------------------------------------------------------------
% This function calculates the total delta velocity  of the spacecraft
% using the multiple shooting method, which is its objective function. 
% It also computes the gradient of the objective function.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dv, gradient_f] = multiple_shot(x)
% -------------------------------------------------------------------------
% INPUT:
%  x           [18x1]  A vector containing the initial state vector [x1, y1, vx1, vy1]
%                        and final state vector [xf, yf, vxf, vyf] with additional
%                        elements representing the control variables or parameters.
% -------------------------------------------------------------------------
% OUTPUT:
%  dv          [1x1]    Total delta velocity (sum of the two computed delta velocities)
%  gradient_f  [18x1]   Gradient of the objective function
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

   % Gravitational parameter and distance scaling values
    mu = 0.0121505842699404;  % Mass paramter [-]
    rf = 0.004779854580456;   % Final distance [-]
    r0 = 0.017026668747805;   % Initial distance [-]

    % Calculate the first delta velocity 
    delta_v1 = sqrt((x(3) - x(2))^2 + (x(4) + x(1) + mu)^2) - sqrt((1 - mu) / r0); 

    % Calculate the last delta velocity 
    delta_v2 = sqrt((x(15) - x(14))^2 + (x(16) + x(13) + mu - 1)^2) - sqrt(mu / rf); 

    % Total delta velocity as the sum of both delta velocities
    dv = delta_v1 + delta_v2;

    % Calculate the gradient of the objective function
    [gradient_f] = gradient_obj_multiple(x, mu);

end

function [theta_difference] = computation_theta_difference(t, theta0)
% -------------------------------------------------------------------------
% This function calculates the difference between the current and reference 
% angles (theta). The function uses SPICE kernels to compute the 
% position of the Sun and Moon in the ECI centerd in EMB  and applies a rotation 
% matrix to convert the coordinates from the ECI frame to a rotating reference frame.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [theta_difference] = computation_theta_difference(t, theta0)
% -------------------------------------------------------------------------
% INPUT:
%  t           [1x1]   Time [s] 
%  theta0      [1x1]   The reference angle for comparison [radians]
% -------------------------------------------------------------------------
% OUTPUT:
%  theta_difference   [1x1]   The difference between the current angle 
%                             and the reference angle theta0. [rad]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % ECI position of the Sun and Moon at time t, centered in EMB
    sun_position = cspice_spkpos('SUN', t, 'J2000', 'NONE', 'EMB');  
    moon_position = cspice_spkezr('MOON', t, 'J2000', 'NONE', 'EMB'); 

    % Rotation matrix from ECI to rotating reference frame
    x_rot = moon_position(1:3) / norm(moon_position(1:3));
    v_rot = moon_position(4:6) / norm(moon_position(4:6));
       h = cross(x_rot, v_rot) / norm(cross(x_rot, v_rot)); 
    y_rot = cross(h, x_rot);  
    
    % Construct the rotation matrix from ECI to the rotating frame
    rotation_matrix_ECI_to_ROT = [x_rot'; y_rot'; h'];

    % Rotate the Sun's position into the rotating reference frame
    sun_position_rot = rotation_matrix_ECI_to_ROT * sun_position;

    % Extract the x and y components of the rotated Sun position
    x_sun_position_rot = sun_position_rot(1);
    y_sun_position_rot = sun_position_rot(2);

    % Calculate the current angle (theta) in the rotating frame
    theta = atan2(y_sun_position_rot, x_sun_position_rot);

    % Compute the difference between the current and reference angles
    theta_difference = theta - theta0;

end

function X_inertial = rotateToInertial(xx, tt, mu)
% -------------------------------------------------------------------------
% This function rotates the position and velocity coordinates of the 
% spacecraft from a rotating frame to the inertial frame. 
% -------------------------------------------------------------------------
% PROTOTYPE:
% X_inertial = rotateToInertial(xx, tt, mu)
% -------------------------------------------------------------------------
% INPUT:
%  xx           [Nx4]   Matrix where each row corresponds to a state vector 
%                       [x, y, vx, vy] in the rotating frame at time step i.
%  tt           [Nx1]   Vector containing the time steps [s]
%  mu           [1x1]   Mass paramter [-].
% -------------------------------------------------------------------------
% OUTPUT:
%  X_inertial   [Nx4]   Matrix where each row contains the position and 
%                       velocity in the inertial frame [x_inertial, y_inertial, 
%                       vx_inertial, vy_inertial].
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Initialize output matrix for inertial coordinates
    X_inertial = zeros(length(tt), 4);

    % Loop over each time step to perform the rotation
    for i = 1:length(tt)
        % Rotate position coordinates from rotating frame to inertial frame
        X_inertial(i, 1) = (xx(i, 1) + mu) * cos(tt(i)) - xx(i, 2) * sin(tt(i));
        X_inertial(i, 2) = (xx(i, 1) + mu) * sin(tt(i)) + xx(i, 2) * cos(tt(i));
        
        % Rotate velocity coordinates from rotating frame to inertial frame
        X_inertial(i, 3) = (xx(i, 3) - xx(i, 2)) * cos(tt(i)) - (xx(i, 4) + xx(i, 1) + mu) * sin(tt(i));
        X_inertial(i, 4) = (xx(i, 3) - xx(i, 2)) * sin(tt(i)) + (xx(i, 4) + xx(i, 1) + mu) * cos(tt(i));
    end
end

function plot_moon_inertial(tt, mu)
% -------------------------------------------------------------------------
% This function plots the trajectory of the Moon in the inertial frame. 
% -------------------------------------------------------------------------
% PROTOTYPE:
% plot_moon_inertial(tt, mu)
% -------------------------------------------------------------------------
% INPUT:
%  tt           [Nx1]   A vector containing the time [s]
%  mu           [1x1]   Mass paramter [-].
% -------------------------------------------------------------------------
% OUTPUT:
%  A plot of the Moon's orbit in the inertial frame, with the trajectory 
%  and the final position
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Initialize the inertial position matrix for the Moon
    X_inertial_m = zeros(2, length(tt));
    
    % Compute the Moon's coordinates in the inertial frame
    for i = 1:length(tt)
        X_inertial_m(1, i) = ((1 - mu) + mu) * cos(tt(i));  
        X_inertial_m(2, i) = ((1 - mu) + mu) * sin(tt(i));  
    end

    % Plot the orbital segment (Moon's path)
    plot(X_inertial_m(1, :), X_inertial_m(2, :), 'LineStyle', '--', 'LineWidth', 3, 'Color', [0 0 0]);

    % Plot the final position of the Moon at time step `t_f`
    plot(X_inertial_m(1, end), X_inertial_m(2, end), 'o', 'MarkerSize', 10, 'MarkerFaceColor', [0.502, 0.502, 0.502], 'MarkerEdgeColor', [0.502, 0.502, 0.502]);
    text(X_inertial_m(1, end) + 0.4, X_inertial_m(2, end) + 0.06, 'Moon at $t_f$', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
end

function [dxdt] = nbody_shift_rhs(t, x, bodies, frame, center)
% -------------------------------------------------------------------------
% This function computes the right-hand side of the N-body problem in a
% specified reference frame and with respect to a selected central body.
% It computes the position and velocity derivatives of the celestial object
% under the influence of gravitational forces from other bodies in the system.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dxdt] = nbody_shift_rhs(t, x, bodies, frame, center)
% -------------------------------------------------------------------------
% INPUT:
%  t             [1x1]    Time at the current step [s].
%  x             [6x1]    State vector of the object (position and velocity).
%  bodies        [cell]   Cell array 
%  frame         [1x1]    Reference frame for computation
%  center        [1x1]    Name of the central body 
% -------------------------------------------------------------------------
% OUTPUT:
%  dxdt          [6x1]    Time derivatives of the state vector [position; velocity].
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    
  % Check if the selected frame is valid
    if not(strcmpi(frame, 'ECLIPJ2000') || strcmpi(frame, 'J2000'))
        msg = ' Invalid integration reference frame, select either ECLIPJ2000 or J2000';
        error(msg);
    end
    
    % Check if the selected central body is valid
    if not(any(strcmp(center, {cell2mat(bodies).name})))
        msg = 'Invalid center selected, select one of the bodies';
        error(msg);
    end
    
    % Initialize right-hand side 
    dxdt = zeros(1,6)';
    
    % Position derivative is the velocity 
    dxdt(1:3) = x(4:6);
    
    % Extract position of the object in the inertial frame
    rr_b0_obj = x(1:3);
    
    % Extract the GM of the central body
    GM0 = bodies{strcmp(center, {cell2mat(bodies).name})}.GM;
    
    % Compute acceleration due to the central body 
    dxdt(4:6) = - GM0 * rr_b0_obj / norm(rr_b0_obj)^3;
    
    % Loop over all other bodies (excluding the central body)
    for i = 1:length(bodies)
        % Skip the central body as it does not contribute additional forces
        if strcmp(center, bodies{i}.name)
            continue
        end
    
        % Retrieve the position and velocity of the i-th body relative to the central body
        rv_b0_body = cspice_spkezr(bodies{i}.name, t, frame, 'NONE', center);
    
        % Calculate position vector of the object relative to the i-th body
        rr_body_obj = rr_b0_obj - rv_b0_body(1:3);
    
        % Compute auxiliary parameters 
        r = rr_b0_obj;
        d = rr_body_obj;
        rho = rv_b0_body(1:3);
        q = dot(r, r - 2 * rho) / dot(rho, rho);
        f = q * (3 + 3 * q + q^2) / (1 + (1 + q)^1.5);
    
        % Compute the acceleration contribution from the i-th body
        aa_grav = - bodies{i}.GM * 1 / norm(d)^3 * (r + rho * f);
    
        % Add this acceleration to the total acceleration (right-hand side)
        dxdt(4:6) = dxdt(4:6) + aa_grav;
    end
end

function [bodies] = nbody_init(labels)
%NBODY_INIT Initialize planetary data for n-body propagation
%   Given a set of labels of planets and/or barycentres, returns a
%   cell array populated with structures containing the body label and the
%   associated gravitational constant.
%
%
% Author
%   Name: ALESSANDRO 
%   Surname: MORSELLI
%   Research group: DART
%   Department: DAER
%   University: Politecnico di Milano 
%   Creation: 26/09/2021
%   Contact: alessandro.morselli@polimi.it
%   Copyright: (c) 2021 A. Morselli, Politecnico di Milano. 
%                  All rights reserved.
%
%
% Notes:
%   This material was prepared to support the course 'Satellite Guidance
%   and Navigation', AY 2021/2022.
%
%
% Inputs:
%   labels : [1,n] cell-array with object labels
%
% Outputs:
%   bodies : [1,n] cell-array with struct elements containing the following
%                  fields
%                  |
%                  |--bodies{i}.name -> body label
%                  |--bodies{i}.GM   -> gravitational constant [km**3/s**2]
%
%
% Prerequisites:
%   - MICE (Matlab SPICE)
%   - Populated kernel pool (PCK kernels)
%

% Initialize output
bodies = cell(size(labels));

% Loop over labels
for i = 1:length(labels)
    % Store body label
    bodies{i}.name = labels{i};
    % Store body gravitational constant
    bodies{i}.GM   = cspice_bodvrd(labels{i}, 'GM', 1);
end

end





