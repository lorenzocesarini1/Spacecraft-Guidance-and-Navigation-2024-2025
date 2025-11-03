% SPACECRAFT GUIDANCE AND NAVIGATION (2024-2025)
% ASSIGNMENT #2
% EXERCISE 1
% AUTHOR: LORENZO CESARINI

clc; clearvars, close all
set(groot, 'defaultTextInterpreter', 'latex')
set(groot, 'defaultAxesTickLabelInterpreter', 'latex')
set(groot, 'defaultLegendInterpreter','latex')
cspice_furnsh('assignment02.tm')
addpath(genpath("sgp4/"))  % the backslash / are for Macbook on which the code has been developed
addpath(genpath("kernels/"))



% DATA
ri=[-0.011965533749906, -0.017025663128129];   % [-]
vi=[10.718855256727338, 0.116502348513671];    % [-]
ti=1.282800225339865;                          % [-]
tf=9.595124551366348;                          % [-]
P0=[1.041e-15, 6.026e-17, 5.647e-16, 4.577e-15;
     6.026e-17, 4.287e-18, 4.312e-17, 1.855e-16;
     5.647e-16, 4.312e-17, 4.432e-16, 1.455e-15;
     4.577e-15, 1.855e-16, 1.455e-15, 2.822e-14];
mu = 0.012150584269940;   % [-]

% Time vector and intial state definition
t_vect=linspace(ti,tf,5);
x0=[ri vi]';

%% POINT 1.1
% LinCov method
for i=2:length(t_vect)

    t0=ti;
    tf=t_vect(i);
    
    [xf,PHIf,tf,~, ~]  = propagate(t0,x0,tf,mu);

    % Compute mean and covariance at each time step
    COV_fieldName = ['P' num2str(i)]; 
    MEAN_fieldName = ['M' num2str(i)]; 
    LinCov.Covariance.(COV_fieldName) = PHIf * P0 * PHIf';
    LinCov.MeanValue.(MEAN_fieldName) = xf;

end


% UT method
n=length(x0);
alpha=1;
beta=2;
L = chol(P0, 'lower');   % Use cholewsky decomposition to copute the sqrt of the covariance
lambda = alpha^2*n-n;
gamma = sqrt((n+lambda));
    
% Compute weights
W_m = [lambda/(n+lambda); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda))];
W_c = [lambda/(n+lambda)+(1-alpha^2+beta); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda)); 1/(2*(n+lambda))];
    
    
% Compute sigma points
sigma0 = [x0, x0+(gamma*L), x0-(gamma*L)];
options = odeset('RelTol', 1e-12, 'AbsTol', 1e-20);
for i = 2:length(t_vect)
    
    t0=ti;
    tf=t_vect(i);
   
    propagated_sigma = zeros(n, size(sigma0, 2)) ;   
    for j=1:length(sigma0)
    
        % Propagate Sigma Points
        x0 = sigma0(:,j);
        [~, xf] = ode78(@RHS, [t0, tf], x0, options, mu);
    
        % Store Propgated Sigma
        propagated_sigma(:,j)=xf(end,:);
    
    end

    % Compute weighted Mean Values
    MEAN_fieldName = ['M' num2str(i)];
    MeanValue = propagated_sigma*W_m;
    UT.MeanValue.(MEAN_fieldName) = MeanValue;

    % Compute weighted Covariance
    Deviations = propagated_sigma - MeanValue;  %[n x (2n+1)]
    Covariance = Deviations * diag(W_c) * Deviations';
    COV_fieldName = ['P' num2str(i)]; 
    UT.Covariance.(COV_fieldName) = Covariance;

end

%% Point 1.2
% MONTE CARLO SIMULATION
nsamples = 1400;     % Number of monte caro samples
R = mvnrnd(x0,P0,nsamples);

for i = 2:length(t_vect)

    t0 = ti;
    tf = t_vect(i);
    meanvalue = zeros(nsamples,4);

    for j=1:nsamples
   
        x0=R(j,:)';
        options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
        [~, xf] = ode78(@(t, x) RHS (t, x, mu), [t0 tf], x0, options);
        meanvalue(j,:) = xf(end,:);

    end
    Samples_fieldName = ['M' num2str(i)]; 
    MC.samples.(Samples_fieldName)=meanvalue;

    % Compute Sample Mean and Covariance
    COV_fieldName = ['P' num2str(i)]; 
    MEAN_fieldName = ['M' num2str(i)]; 
    meanvalue=meanvalue';
    MC.MeanValue.(MEAN_fieldName) = mean(meanvalue,2);
    MC.Covariance.(COV_fieldName) = cov(meanvalue');

end


% PLOT
% Plot covariance ellipses, mean value and samples for each method
for i = 2:length(t_vect)

    COV_fieldName = ['P' num2str(i)]; 
    MEAN_fieldName = ['M' num2str(i)]; 

    figure
    plotellipse(LinCov.Covariance.(COV_fieldName), LinCov.MeanValue.(MEAN_fieldName),3);
    hold on
    plotellipse(UT.Covariance.(COV_fieldName), UT.MeanValue.(MEAN_fieldName),3);
    plotellipse(MC.Covariance.(COV_fieldName), MC.MeanValue.(MEAN_fieldName),3);
    scatter(MC.samples.(MEAN_fieldName)(:,1), MC.samples.(MEAN_fieldName)(:,2), 30, 'filled', 'b');

    legend({'LinCov', 'Mean value LinCov', 'UT', 'Mean value UT', 'MC', 'Mean Value MC', 'MC samples'}, 'Orientation', 'vertical');
    xlabel('x [-]');
    ylabel('y [-]');
    title(['Iteration ' num2str(i)]);

end

% Compute the accuracy of the LinCov and UT
r_MC = [MC.MeanValue.M5(1);MC.MeanValue.M5(2)];
r_LinCov = [LinCov.MeanValue.M5(1);LinCov.MeanValue.M5(2)];
r_UT = [UT.MeanValue.M5(1);UT.MeanValue.M5(2)];
error_LinCov = norm(r_LinCov-r_MC);
error_UT = norm(r_UT-r_MC);


% Plot Position and Velocity uncertainties
r_max = zeros(length(t_vect), 3); % Columns: [LinCov, UT, MC]
v_max = zeros(length(t_vect), 3); % Columns: [LinCov, UT, MC]

% Iteerate to compute for each time step the uncertainty on position and
% velocity
for i = 1:length(t_vect)

    if i == 1
        r_max(i, 1) = 3 * sqrt(max(eig(P0(1:2, 1:2)))); % LinCov
        v_max(i, 1) = 3 * sqrt(max(eig(P0(3:4, 3:4))));
        r_max(i, 2) = r_max(i, 1); % UT
        v_max(i, 2) = v_max(i, 1);
        r_max(i, 3) = r_max(i, 1); % MC
        v_max(i, 3) = v_max(i, 1);
    else
       
        COV_fieldName = ['P' num2str(i)];

        % LinCov
        r_max(i, 1) = 3 * sqrt(max(eig(LinCov.Covariance.(COV_fieldName)(1:2, 1:2))));
        v_max(i, 1) = 3 * sqrt(max(eig(LinCov.Covariance.(COV_fieldName)(3:4, 3:4))));

        % UT
        r_max(i, 2) = 3 * sqrt(max(eig(UT.Covariance.(COV_fieldName)(1:2, 1:2))));
        v_max(i, 2) = 3 * sqrt(max(eig(UT.Covariance.(COV_fieldName)(3:4, 3:4))));

        % MC
        r_max(i, 3) = 3 * sqrt(max(eig(MC.Covariance.(COV_fieldName)(1:2, 1:2))));
        v_max(i, 3) = 3 * sqrt(max(eig(MC.Covariance.(COV_fieldName)(3:4, 3:4))));
    end
end

% Plot uncertainty
figure
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
semilogy(t_vect, r_max(:, 1), 'Marker','x', 'MarkerSize', 8,'LineWidth',3, 'MarkerEdgeColor', 'r', 'DisplayName', 'LinCov','LineStyle','none'); % Blu
hold on;
semilogy(t_vect, r_max(:, 2), 'Marker','*', 'MarkerSize', 8,'LineWidth',3, 'MarkerEdgeColor', 'b', 'DisplayName', 'UT','LineStyle','none'); % Rosso
semilogy(t_vect, r_max(:, 3),  'Marker','diamond', 'MarkerSize', 8,'LineWidth',3, 'MarkerEdgeColor', 'g', 'DisplayName', 'MC','LineStyle','none'); % Giallo
xlabel('Time [-]');
ylabel('$3 \cdot \sqrt{\max(\lambda(P_{r}))}$');
title('Evolution of Position Uncertainty');
legend('show', 'Location', 'best');
grid on;


nexttile;
semilogy(t_vect, v_max(:, 1), 'Marker','x', 'MarkerSize', 8,'LineWidth',3, 'MarkerEdgeColor', 'r', 'DisplayName', 'LinCov','LineStyle','none'); 
hold on;
semilogy(t_vect, v_max(:, 2), 'Marker','*', 'MarkerSize', 8,'LineWidth',3, 'MarkerEdgeColor', 'b', 'DisplayName', 'UT','LineStyle','none'); 
semilogy(t_vect, v_max(:, 3),  'Marker','diamond', 'MarkerSize', 8,'LineWidth',3, 'MarkerEdgeColor', 'g', 'DisplayName', 'MC','LineStyle','none'); 
xlabel('Time [-]');
ylabel('$3 \cdot \sqrt{\max(\lambda(P_{v}))}$');
title('Evolution of Velocity Uncertainty');
legend('show', 'Location', 'best');
grid on;



% QQplot
% Extract the final time state and plot
x_qplot = MC.samples.M5(:,1);
y_qplot = MC.samples.M5(:,2);
vx_qplot = MC.samples.M5(:,3);
vy_qplot = MC.samples.M5(:,4);

figure
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile
h = qqplot(x_qplot);
set(h(1), 'MarkerSize', 12);      
set(h(2), 'LineWidth', 4);         
set(h(3), 'LineWidth', 4);        
title('Q-Q Plot of Position X');
grid on

nexttile
h = qqplot(y_qplot);
set(h(1), 'MarkerSize', 12);      
set(h(2), 'LineWidth', 4);        
set(h(3), 'LineWidth', 4);        
title('Q-Q Plot of Position Y');
grid on


nexttile
h = qqplot(vx_qplot);
set(h(1), 'MarkerSize', 12);       
set(h(2), 'LineWidth', 4);        
set(h(3), 'LineWidth', 4);         
title('Q-Q Plot of Velocity X');
grid on

nexttile
h = qqplot(vy_qplot);
set(h(1), 'MarkerSize', 12);      
set(h(2), 'LineWidth', 4);         
set(h(3), 'LineWidth', 4);         
title('Q-Q Plot of Velocity Y');
grid on


%% FUNCTION

function [xf, PHIf, tf, xx, tt] = propagate(t0, x0, tf, mu)
% -------------------------------------------------------------------------
% Propagate the state of a system under the CR3BP model with state transition matrix (STM)
% -------------------------------------------------------------------------
% PROTOTYPE:
% [xf, PHIf, tf, xx, tt] = propagate(t0, x0, tf, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t0       [1x1]               Initial time of the integration [s]
%  x0       [4x1]               Initial state vector [position, velocity] [km, km/s]
%  tf       [1x1]               Final time of the integration [s]
%  mu       [1x1]               Mass parameter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%  xf       [4x1]               Final state vector [position, velocity] [km, km/s]
%  PHIf     [4x4]               Final state transition matrix (STM) [4x4]
%  tf       [1x1]               Final time [s]
%  xx       [Nx20]               Array of state vectors at each time step [position, velocity]
%  tt       [Nx1]               Array of time values at each time step [s]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Initialize the state transition matrix
    Phi0 = eye(4);              

    x0Phi0 = [x0; Phi0(:)];      

    options_STM = odeset('reltol', 1e-12, 'abstol', 1e-12);  

    % Perform numerical integration 
    [tt, xx] = ode78(@(t,x) xyCR3BP_STM(t,x,mu), [t0 tf], x0Phi0, options_STM);

    % Extract the final state vector and STM from the result
    xf = xx(end, 1:4)';                
    PHIf = reshape(xx(end, 5:end), 4, 4);  
    tf = tt(end);                      
end

function [dxdt] = xyCR3BP_STM(t, xx, mu)
% -------------------------------------------------------------------------
% Compute the right-hand side of the state and state transition matrix (STM)
% for the Circular Restricted Three-Body Problem (CR3BP) with perturbations
% from the Sun's motion.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dxdt] = xyCR3BP_STM(t, xx, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t        [1x1]               Time [s]
%  xx       [20x1]              State vector containing position (x, y),
%                               velocity (vx, vy), and the state transition
%                               matrix (4x4) in a vectorized form.
%  mu       [1x1]               Mass parameter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%  dxdt     [20x1]              Derivative of the state vector and STM
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Extract variables from the state vector
    x  = xx(1);   
    y  = xx(2);   
    vx = xx(3);   
    vy = xx(4);   

    % Define constants 
    Ms = 3.28900541 * 1e5;        
    rho = 3.88811143 * 1e2;       
    omega_S = -9.25195985 * 1e-1; 

    % Reshape the state transition matrix 
    Phi = reshape(xx(5:end), 4, 4);  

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

function [RHS_vect] = RHS(t, xx, mu)
% -------------------------------------------------------------------------
% Compute the right-hand side vector for the differential equations
% governing motion in the Circular Restricted Three-Body Problem (CR3BP).
% -------------------------------------------------------------------------
% PROTOTYPE:
% [RHS_vect] = RHS(t, xx, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t        [1x1]               Time [s]
%  xx       [4x1]               State vector [x, y, vx, vy] [km, km/s]
%  mu       [1x1]               Gravitational parameter [dimensionless]
% -------------------------------------------------------------------------
% OUTPUT:
%  RHS_vect [4x1]               Right-hand side vector of the differential equations
%                               [vx, vy, ax, ay] [km/s, km/s, km^2/s^2, km^2/s^2]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Define constants
    Ms = 3.28900541 * 1e5;  
    rho = 3.88811143 * 1e2; 
    omega_S = -9.25195985 * 1e-1; 

    % Extract position components from the state vector
    x = xx(1);  
    y = xx(2);  

    % Compute distances from bodies 1 and 2
    r1 = sqrt((x + mu)^2 + y^2);
    r2 = sqrt((x + mu - 1)^2 + y^2);

    % Compute derivative of the potential
    dUdx = x - (1-mu)/r1^3*(mu+x) + mu/r2^3*(1-mu-x) - (Ms*cos(omega_S*t))/rho^2 - (Ms*(2*x - 2*rho*cos(omega_S*t)))/(2*((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(3/2));
    dUdy = y - (1-mu)/r1^3*y - mu/r2^3*y  - (Ms*sin(omega_S*t))/rho^2 - (Ms*(2*y - 2*rho*sin(omega_S*t)))/(2*((x - rho*cos(omega_S*t))^2 + (y - rho*sin(omega_S*t))^2)^(3/2));
    
    % Assemble right-hand side
    RHS_vect=[xx(3);xx(4);dUdx + 2*xx(4);dUdy - 2*xx(3)];

end 

function plotellipse(P, x, nsigma)
% -------------------------------------------------------------------------
% Plot an ellipse corresponding to the covariance matrix P centered at the
% point x. The ellipse represents the uncertainty or confidence region
% of a 2D Gaussian distribution.
% -------------------------------------------------------------------------
% PROTOTYPE:
% plotellipse(P, x)
% -------------------------------------------------------------------------
% INPUT:
%  P        [2x2]               Covariance matrix of the distribution
%  x        [2x1]               Center of the ellipse (mean of the distribution) [x, y]
%  nsigma   [1x1]               Scaling factor to adjust the size of the ellipse (usually 1, 2, or 3 for 1-sigma, 2-sigma, 3-sigma)
% -------------------------------------------------------------------------
% OUTPUT:
%  None                         (The function directly plots the ellipse)
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Create unit circle 
    theta = linspace(0, 2*pi, 100);          
    circle = [cos(theta); sin(theta)];       

    % Perform Singular Value Decomposition on the covariance matrix P
    [R, D] = svd(P(1:2, 1:2));              

    % Extract standard deviations (sqrt of eigenvalues in D)
    d = sqrt(diag(D));                     

    % Transform the unit circle into an ellipse
    ellipse = nsigma * R * diag(d) * circle;       

    % Plot the ellipse centered at point x
    x_rotated = x(1) + ellipse(1, :);       
    y_rotated = x(2) + ellipse(2, :);                         

    % Plot the ellipse and the center point
    color = rand(1, 3);      
    plot(x_rotated, y_rotated, 'LineWidth', 4, 'Color', color); 
    hold on;
    plot(x(1), x(2), 'x', 'LineWidth', 4, 'MarkerEdgeColor', color); 
    xlabel('x');                            
    ylabel('y');                            
    axis equal;                            
    grid on;                                
end
